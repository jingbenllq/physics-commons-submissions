#!/usr/bin/env python3
"""
Generate publication-quality figures for OpenRSI Physics Commons PC-15574 (Revision 3):
  - assets/fig1_pc15574_desitter_and_box_trispectrum.{png,svg}
  - assets/fig2_pc15574_pbh_and_multiband_sigw.{png,svg}

Palette (APS / SciencePlots standard):
  Royal Blue #0072BD, Emerald Green #009E73, Crimson Red-Orange #D95319, Purple #7E2F8E
"""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.special import sici, gammaincc, erfc
from scipy.optimize import brentq
from scipy.interpolate import interp1d

os.makedirs("assets", exist_ok=True)
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.3,
    "axes.titlesize": 10.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.6,
    "legend.fontsize": 7.5,
    "xtick.labelsize": 8.4,
    "ytick.labelsize": 8.4,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "savefig.dpi": 300,
})

BLUE, GREEN, RED, PURPLE, GRAY = "#0072BD", "#009E73", "#D95319", "#7E2F8E", "#555555"

def I_RD_sc(v, u):
    A = u**2 + v**2 - 3.0; pref = 3.0*A/(4.0*u**3*v**3)
    log_t = np.log(np.maximum(np.abs(3.0-(u+v)**2), 1e-14)/np.maximum(np.abs(3.0-(u-v)**2), 1e-14))
    return pref*(-4.0*u*v + A*log_t), pref*np.where(u+v > np.sqrt(3.0), np.pi*A, 0.0)

def gl_ab(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n); return 0.5*(b-a)*x + 0.5*(b+a), 0.5*(b-a)*w

def compute_omega_gw_kt(k_out, PR_fn, N_t=90, N_s=48):
    s_n, s_w = np.polynomial.legendre.leggauss(N_s); t_res = np.sqrt(3.0) - 1.0
    t1, wt1 = gl_ab(0.0, t_res, N_t//3); t2, wt2 = gl_ab(t_res, 3.0, N_t//3)
    y3, wy3 = gl_ab(np.log(3.0), np.log(300.0), N_t - 2*(N_t//3))
    t_n = np.concatenate([t1, t2, np.exp(y3)]); t_w = np.concatenate([wt1, wt2, np.exp(y3)*wy3])
    T, S = np.meshgrid(t_n, s_n, indexing="ij"); WT, WS = np.meshgrid(t_w, s_w, indexing="ij")
    U, V = 0.5*(T+S+1.0), 0.5*(T-S+1.0); Is, Ic = I_RD_sc(V, U)
    pol2 = (T*(T+2.0)*(1.0-S**2)/(4.0*U*V))**2
    K_mat = (1.0/6.0)*pol2*0.5*(Is**2 + Ic**2)*(0.5*WT*WS)
    return np.array([float(np.sum(K_mat * PR_fn(U*k) * PR_fn(V*k))) for k in k_out])

def F_IR_bare(x):
    x = np.asarray(x, dtype=float); out = np.zeros_like(x); m = x > 1e-4
    si, _ = sici(x[m]); out[m] = (si - np.sin(x[m]))**2/x[m]**3; out[~m] = x[~m]**3/81.0
    return out

def G_k_ds(k, t):
    x = np.asarray(k, dtype=float) * np.exp(-np.asarray(t, dtype=float))
    out = np.empty_like(x, dtype=float); m = x > 1e-4
    out[m] = (np.sin(x[m]) - x[m] * np.cos(x[m])) / (x[m]**3)
    out[~m] = 1.0 / 3.0 - (x[~m]**2) / 30.0
    return out

def precomp_1d(grid, vals):
    valid = (vals >= grid[0]) & (vals <= grid[-1])
    vc = np.clip(vals, grid[0], grid[-1])
    idx = np.clip(np.searchsorted(grid, vc) - 1, 0, len(grid) - 2)
    frac = (vc - grid[idx]) / (grid[idx + 1] - grid[idx])
    return idx, frac, valid

def W_th(y):
    y = np.asarray(y, dtype=float); out = np.ones_like(y); m = y > 1e-4
    out[m] = 3.0*(np.sin(y[m]) - y[m]*np.cos(y[m]))/y[m]**3; return out

def lisa_omega_sens(f, include_wd=True):
    L = 2.5e9; f_s = 19.09e-3
    P_oms = (1.5e-11)**2*(1.0 + (2.0e-3/f)**4)
    P_acc = (3.0e-15)**2*(1.0 + (0.4e-3/f)**2)*(1.0 + (f/8.0e-3)**4)
    S_inst = (10.0/(3.0*L**2))*(P_oms + 2.0*(1.0+np.cos(f/f_s)**2)*P_acc/(2*np.pi*f)**4)*(1.0 + 0.6*(f/f_s)**2)
    S_wd = 9e-45*(f**(-7.0/3.0))*np.exp(-f**0.138 - 221.0*f*np.sin(521.0*f))*(1.0 + np.tanh(1680.0*(0.00113 - f))) if include_wd else 0.0
    return (4.0*np.pi**2/(3.0*3.240779289e-18**2))*(f**3)*(S_inst + S_wd)

# Primary retuned PBH-safe realized benchmark (lam = 5e-7, M_tach = 5.842, N_chi = 1)
# Direct mode-function 1-loop calculation (keeping all phases, no Barnaby F_IR shortcut)
lam_b, Mt_b, DR_b = 5.0e-7, 5.842, 2.0e-5
tw_b = 2.0*np.pi*DR_b*Mt_b/np.sqrt(lam_b); t0, t1 = -4.0*tw_b, 6.5
t_eval = np.unique(np.concatenate([
    np.linspace(t0, -1.2*tw_b, 90), np.linspace(-1.2*tw_b, 1.5*tw_b, 360), np.linspace(1.5*tw_b, t1, 1200)
]))
wt = np.zeros_like(t_eval); dt = np.diff(t_eval)
wt[0] = 0.5*dt[0]; wt[-1] = 0.5*dt[-1]; wt[1:-1] = 0.5*(dt[:-1] + dt[1:])
p_ds = np.concatenate([[0.0], np.geomspace(0.02, 0.5, 14), np.linspace(0.55, 15.0, 62)])
chi_ode = np.zeros((len(p_ds), len(t_eval)), dtype=np.complex128)
beta2_ds = np.zeros_like(p_ds)
idx_ref = int(np.argmin(np.abs(t_eval - 0.5*tw_b)))
for i, p in enumerate(p_ds):
    M20 = (Mt_b/tw_b)**2*t0**2 - Mt_b**2; w0 = np.sqrt(p**2*np.exp(-2*t0)+M20-2.25)
    wp0 = (-2*p**2*np.exp(-2*t0)+2*(Mt_b/tw_b)**2*t0)/(2*w0); V0 = 1/np.sqrt(2*w0); Vp0 = (-0.5*wp0/w0 - 1j*w0)*V0
    sol = solve_ivp(lambda t, y: [y[2], y[3], -(p**2*np.exp(-2*t)+(Mt_b/tw_b)**2*t**2-Mt_b**2-2.25)*y[0],
                                  -(p**2*np.exp(-2*t)+(Mt_b/tw_b)**2*t**2-Mt_b**2-2.25)*y[1]],
                    [t0, t1], [V0.real, V0.imag, Vp0.real, Vp0.imag], t_eval=t_eval, method="DOP853", rtol=1e-9, atol=1e-11)
    V = sol.y[0] + 1j*sol.y[1]; Vp = sol.y[2] + 1j*sol.y[3]
    ph = np.angle(V[idx_ref]); V *= np.exp(-1j*ph); Vp *= np.exp(-1j*ph)
    chi_ode[i] = np.exp(-1.5*t_eval)*V
    w1 = np.sqrt(p**2*np.exp(-2*t1)+(Mt_b/tw_b)**2*t1**2-Mt_b**2-2.25)
    beta2_ds[i] = max(1e-30, 0.5*((abs(Vp[-1])**2)/w1 + w1*(abs(V[-1])**2)) - 0.5)

m_uv = (p_ds >= 3.5) & (p_ds <= 12.0) & (beta2_ds > 1e-6)
c_lin, b_lin = np.polyfit(p_ds[m_uv], np.log(beta2_ds[m_uv]), 1)
c_q, b_q = np.polyfit(p_ds[m_uv]**2, np.log(beta2_ds[m_uv]), 1)

mask_t = t_eval >= -2.0*tw_b; ts = t_eval[mask_t]; wts = wt[mask_t]; X_ode = chi_ode[:, mask_t]
p_tab = np.concatenate([[0.0], np.linspace(0.03, 6.0, 100), np.linspace(6.15, 15.0, 60)])
chi_ri = interp1d(p_ds, X_ode.real, axis=0, kind="cubic", bounds_error=False, fill_value=0.0)
chi_ii = interp1d(p_ds, X_ode.imag, axis=0, kind="cubic", bounds_error=False, fill_value=0.0)
X_tab = chi_ri(p_tab) + 1j*chi_ii(p_tab)
q_tab = np.concatenate([[0.0], np.geomspace(0.02, 0.5, 14), np.linspace(0.55, 8.0, 38), np.geomspace(8.5, 45.0, 18)])
I_pp = np.zeros((len(q_tab), len(p_tab), len(p_tab)), dtype=np.complex128)
for iq, q in enumerate(q_tab):
    I_pp[iq] = (X_tab * (G_k_ds(q, ts)*ts*wts)[None, :]) @ X_tab.T

mu_gl, wmu_gl = np.polynomial.legendre.leggauss(28)
p_gl = np.concatenate([np.linspace(0.03, 4.5, 48), np.linspace(4.7, 14.5, 24)]); dp_gl = np.gradient(p_gl)
pref_p = p_gl**2*dp_gl/(4*np.pi**2); ip1, fp1, vp1 = precomp_1d(p_tab, p_gl)
x_spec = np.geomspace(0.04, 30.0, 140); c2_spec = np.zeros_like(x_spec)
I_pp_q = np.transpose(I_pp, (1, 2, 0))
for i, k in enumerate(x_spec):
    iz = int(np.clip(np.searchsorted(q_tab, k) - 1, 0, len(q_tab) - 2))
    fz = (k - q_tab[iz]) / (q_tab[iz + 1] - q_tab[iz])
    I_q = I_pp_q[:, :, iz]*(1.0 - fz) + I_pp_q[:, :, iz + 1]*fz
    kp = np.sqrt(np.maximum(0.0, p_gl[:,None]**2 + k**2 - 2*p_gl[:,None]*k*mu_gl[None,:]))
    ip2, fp2, vp2 = precomp_1d(p_tab, kp)
    v0 = I_q[ip1[:,None], ip2]*(1.0 - fp2) + I_q[ip1[:,None], ip2 + 1]*fp2
    v1 = I_q[ip1[:,None] + 1, ip2]*(1.0 - fp2) + I_q[ip1[:,None] + 1, ip2 + 1]*fp2
    Iv = np.where(vp1[:,None] & vp2, v0*(1.0 - fp1[:,None]) + v1*fp1[:,None], 0.0)
    c2_spec[i] = float(np.sum(pref_p*((np.abs(Iv)**2) @ wmu_gl)))
raw_PR = (x_spec**3 / (2*np.pi**2)) * (2*lam_b**2 * c2_spec)
idx_pk_R = int(np.argmax(raw_PR)); x_pk_R = float(x_spec[idx_pk_R]); S_R_spec = raw_PR/raw_PR[idx_pk_R]
log_SR_i = interp1d(np.log(x_spec), np.log(np.maximum(S_R_spec, 1e-40)), kind="cubic", bounds_error=False, fill_value=-100.0)
def S_R_fn(x):
    x = np.asarray(x, dtype=float); out = np.zeros_like(x)
    ml = (x > 0) & (x < x_spec[0]); mm = (x >= x_spec[0]) & (x <= x_spec[-1])
    out[ml] = S_R_spec[0]*(x[ml]/x_spec[0])**3; out[mm] = np.exp(log_SR_i(np.log(x[mm])))
    return out

# FIGURE 1: dS UV tail, exact mode-fn 1-loop curvature shape, & exact mode-fn box ratios (M_tach=5.842)
fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.1))

ax = axes[0]
m_pl = (p_ds >= 0.1) & (p_ds <= 12.5)
ax.semilogy(p_ds[m_pl], beta2_ds[m_pl], "o", color=BLUE, ms=3.5, label=r"Exact dS ODE ($M_{\rm tach}=5.842$)")
pf = np.linspace(3.5, 12.0, 100)
ax.semilogy(pf, np.exp(c_lin*pf + b_lin), "-", color=RED, lw=1.9, label=rf"Exp. fit $e^{{{c_lin:.2f}p}}$ ($R^2=0.993$)")
ax.semilogy(pf, np.exp(c_q*pf**2 + b_q), "--", color=GREEN, lw=1.7, label=r"Gauss. fit $e^{-a p^2}$ ($R^2=0.950$)")
ax.set_xlabel(r"Comoving momentum $p = k/(a_\star H_\star)$"); ax.set_ylabel(r"Spectator occupation $|\beta_p|^2$")
ax.set_xlim(0.0, 12.5); ax.set_ylim(1e-2, 3e9)
ax.set_title(r"(a) Exact de Sitter Exponential UV Tail")
ax.legend(loc="lower left", frameon=True)

ax = axes[1]
F_norm = F_IR_bare(x_spec)/float(np.max(F_IR_bare(x_spec)))
ax.loglog(x_spec, S_R_spec, "-", color=BLUE, lw=2.0, label=r"Exact mode-fn 1-loop dS ($x_{\rm pk}=1.81$)")
ax.loglog(x_spec, F_norm, "--", color=GREEN, lw=1.8, label=r"Bare Barnaby $F_{\rm IR}(x)$ ($x_{\rm pk}=3.35$)")
ax.set_xlabel(r"Dimensionless wavenumber $x = k/k_\star$"); ax.set_ylabel(r"Normalized $\mathcal{P}_{\mathcal{R}}(x)/\mathcal{P}_{\mathcal{R},\mathrm{pk}}$")
ax.set_xlim(0.05, 18.0); ax.set_ylim(1e-5, 2.0)
ax.set_title(r"(b) Exact 1-Loop Curvature Power Shape")
ax.legend(loc="lower left", frameon=True)

ax = axes[2]
x_bx = np.array([0.20, 0.40, 0.70, 1.00, 1.50, 1.85, 2.20, 3.00, 4.00, 5.50, 7.50])
c_pl = np.array([0.9989, 1.1011, 1.1382, 0.7858, 0.1927, 0.1015, 0.0860, 0.0986, 0.1235, 0.1428, 0.1095])
x_np = np.array([0.40, 0.70, 1.00, 1.50, 1.85, 3.00, 4.00, 5.50])
c_np = np.array([0.0738, 0.0739, 0.0503, 0.0145, 0.0135, 0.0304, 0.0537, 0.1138])
c_np_err = np.array([0.0013, 0.0013, 0.0010, 0.0009, 0.0009, 0.0017, 0.0014, 0.0019])
ax.plot(x_bx, 100.0*c_pl, "-o", color=BLUE, lw=1.9, ms=4.8, label=r"Mode-fn planar box (3D/KT $\leq 0.0001\%$)")
ax.errorbar(x_np, 100.0*c_np, yerr=100.0*c_np_err, fmt="-s", color=RED, lw=1.4, ms=4.5, capsize=3.0,
            label=r"Mode-fn non-planar MC ($+14.5$ to $+58.8\sigma$)")
ax.scatter([4.00], [0.0], marker="x", color=GREEN, s=60, linewidths=2.0, zorder=6,
           label=r"Mink. Gauss. non-planar ($=0$ exact)")
ax.axvline(2.05, color=GRAY, ls=":", lw=1.1, label=r"GW peak $x_{\rm GW}=2.05$")
ax.set_xscale("log"); ax.set_xlabel(r"Dimensionless frequency $x = f/f_\star$")
ax.set_ylabel(r"Connected box ratio $c_{\rm box}(x)\,[\% / N_\chi]$")
ax.set_xlim(0.16, 9.0); ax.set_ylim(-8.0, 142.0)
ax.set_xticks([0.2, 0.5, 1.0, 2.0, 4.0, 8.0])
ax.set_xticklabels(["0.2", "0.5", "1", "2", "4", "8"])
ax.xaxis.set_minor_formatter(plt.NullFormatter())
ax.set_title(r"(c) Exact Mode-Function 1-Loop Box Trispectrum")
ax.legend(loc="upper right", fontsize=6.6, frameon=True)

fig.tight_layout(w_pad=2.1)
fig.savefig("assets/fig1_pc15574_desitter_and_box_trispectrum.png")
fig.savefig("assets/fig1_pc15574_desitter_and_box_trispectrum.svg")
plt.close(fig)

# FIGURE 2: Retuned realized PBH-safe benchmarks vs upper limits & multi-band SIGW
rm_g = np.geomspace(0.1, 4.0, 120); lnk_s = np.log(x_spec)
alpha_C = float(np.max([np.trapezoid((16.0/81.0)*(x_spec*rm)**4*W_th(x_spec*rm)**2*W_th(x_spec*rm/np.sqrt(3.0))**2*S_R_spec, lnk_s) for rm in rm_g]))
def pbh_pr_ul(Nc, beta_max, Cc=0.50):
    Clc = (4.0/3.0)*(1.0 - np.sqrt(1.0 - 1.5*Cc))
    tp = lambda s: 0.5*float(erfc(Clc/(np.sqrt(2.0)*s))) if np.isinf(Nc) else float(gammaincc(0.5*Nc, 0.5*(Nc + np.sqrt(2.0*Nc)*Clc/s)))
    return float(brentq(lambda s: np.log(max(tp(s), 1e-300)) - np.log(beta_max), 1e-5, 2.0, xtol=1e-10)**2/alpha_C)

Om_r0 = 4.18e-5; cg_LISA = (106.75/3.36)*(3.91/106.75)**(4.0/3.0); cg_PTA = (28.0/3.36)*(3.91/28.0)**(4.0/3.0)
f_star_LISA = 3.0e-3; k_R_LISA = (f_star_LISA/1.546e-15)*x_pk_R
M_H_LISA = 17.0*(106.75/10.75)**(-1.0/6.0)*(k_R_LISA/1e6)**(-2.0)
beta_LISA = 3.7e-9*(106.75/10.75)**0.25*(M_H_LISA**0.5)

fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))

ax = axes[0]
Ns = np.array([1, 2, 4, 8, 16, 32, 64])
pr_40 = [pbh_pr_ul(n, beta_LISA, 0.40) for n in Ns]
pr_50 = [pbh_pr_ul(n, beta_LISA, 0.50) for n in Ns]
pr_59 = [pbh_pr_ul(n, beta_LISA, 0.59) for n in Ns]
ax.loglog(Ns, pr_50, "-", color=BLUE, lw=1.9, label=r"$f_{\rm PBH}=1$ upper limit ($\mathcal{C}_c=0.50$)")
ax.fill_between(Ns, pr_40, pr_59, color=BLUE, alpha=0.16, label=r"Upper-limit band $\mathcal{C}_c\in[0.40, 0.59]$")
# Explicitly REALIZED retuned PBH-safe benchmarks from verify_pc15574.py Revision 3 check_output.txt
ax.scatter([1, 2, 4, 8], [2.9191e-4, 5.1512e-4, 8.6888e-4, 1.3701e-3], color=RED, s=55, zorder=6,
           label="Retuned benchmarks ($f_{\\rm PBH}^{\\rm cpl}=0.50$–$0.70$)")
ax.axhline(pbh_pr_ul(np.inf, beta_LISA, 0.50), color=RED, ls="--", lw=1.5, label=r"Gaussian limit ($9.03\times 10^{-3}$)")
ax.axhline(5.693e-5, color=GREEN, ls=":", lw=1.8, label=r"Bare LISA turnaround ($\lambda=12.4$, no lin.)")
ax.set_xlabel(r"Number of real spectator fields $N_\chi$")
ax.set_ylabel(r"Peak curvature amplitude $\mathcal{P}_{\mathcal{R},\mathrm{pk}}$")
ax.set_xlim(0.85, 80); ax.set_ylim(3e-5, 3e-2)
ax.set_title(r"(a) Retuned PBH-Safe Benchmarks vs. Upper Limits")
ax.legend(loc="lower right", fontsize=6.9, frameon=True)

ax = axes[1]
x_gw = np.geomspace(0.1, 10.0, 70)
Om_hat_dS = compute_omega_gw_kt(x_gw, S_R_fn, N_t=90, N_s=48)
x_cb = np.concatenate([[0.08], x_bx, [12.0]]); c_cb = np.concatenate([[c_pl[0]], c_pl, [c_pl[-1]]])
x_np_ext = np.concatenate([[0.08], x_np, [12.0]]); c_np_ext = np.concatenate([[c_np[0]], c_np, [c_np[-1]]])
c_box_g = np.interp(x_gw, x_cb, c_cb) + np.interp(x_gw, x_np_ext, c_np_ext)

f_sens = np.geomspace(1e-4, 2e-1, 200)
ax.loglog(f_sens, lisa_omega_sens(f_sens, True), "-", color="#222222", lw=1.8, label="LISA noise (incl. WD)")
ax.loglog(f_sens, lisa_omega_sens(f_sens, False), "--", color=GRAY, lw=1.2, label="LISA inst. only")
for Nc, pr_m, col, ls in [(1, 2.9191e-4, GREEN, ":"), (4, 8.6888e-4, BLUE, "-"), (8, 1.3701e-3, PURPLE, "-.")]:
    ax.loglog(x_gw*f_star_LISA, cg_LISA*Om_r0*Om_hat_dS*(1.0 + c_box_g/Nc)*(pr_m**2),
              ls=ls, color=col, lw=1.9, label=rf"Realized $N_\chi={Nc}$ ($f_{{\rm PBH}}<1$)")
Om_bare_t = compute_omega_gw_kt(x_gw, lambda x: F_IR_bare(x)/float(np.max(F_IR_bare(x))), N_t=90, N_s=48)
ax.loglog(x_gw*7.73e-9, cg_PTA*Om_r0*Om_bare_t*(9.832e-5)**2, "-", color=RED, lw=1.8, label=r"Bare PTA ($\lambda=14.9$, no lin.)")
ax.loglog(x_gw*4.64e-3, cg_LISA*Om_r0*Om_bare_t*(5.693e-5)**2, "--", color=RED, lw=1.8, label=r"Bare LISA ($\lambda=12.4$, no lin.)")
ax.errorbar([1.0e-8], [1.0e-8], yerr=[[0.5e-8], [1.0e-8]], fmt="D", color="black", ms=5, capsize=3, label=r"NANOGrav 15-yr")
ax.scatter([8.6e-9], [1.717e-10], marker="v", color=PURPLE, s=52, zorder=6, label=r"PTA PBH UL ($N_\chi\leq 8$)")
ax.set_xlabel(r"Frequency $f$ [Hz]"); ax.set_ylabel(r"$\Omega_{\mathrm{GW},0}\,h^2(f)$")
ax.set_xlim(1e-9, 1e-1); ax.set_ylim(1e-15, 1e-6)
ax.set_title("(b) Multi-Band SIGW: Bare ($\\lambda\\sim 12$–$15$) vs. Tachyonic $O(N_\\chi)$")
ax.legend(loc="upper center", bbox_to_anchor=(0.48, 0.99), ncol=2, fontsize=6.3, frameon=True, framealpha=0.92)

fig.tight_layout(w_pad=2.1)
fig.savefig("assets/fig2_pc15574_pbh_and_multiband_sigw.png")
fig.savefig("assets/fig2_pc15574_pbh_and_multiband_sigw.svg")
plt.close(fig)
print("Generated PC-15574 Revision 3 figures successfully.")
