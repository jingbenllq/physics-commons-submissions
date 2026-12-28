#!/usr/bin/env python3
"""
Generate publication-quality figures for OpenRSI Physics Commons PC-15574:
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
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "savefig.dpi": 300,
})

BLUE = "#0072BD"
GREEN = "#009E73"
RED = "#D95319"
PURPLE = "#7E2F8E"
GRAY = "#555555"

# Shared helpers
def I_RD_sc(v, u):
    A = u**2 + v**2 - 3.0
    pref = 3.0*A/(4.0*u**3*v**3)
    log_t = np.log(np.maximum(np.abs(3.0-(u+v)**2), 1e-14)/np.maximum(np.abs(3.0-(u-v)**2), 1e-14))
    return pref*(-4.0*u*v + A*log_t), pref*np.where(u+v > np.sqrt(3.0), np.pi*A, 0.0)

def gl_ab(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5*(b-a)*x + 0.5*(b+a), 0.5*(b-a)*w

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

def G_resc_unit(x):
    x = np.asarray(x, dtype=float); out = np.ones_like(x); m = x > 1e-4
    si, _ = sici(x[m]); out[m] = 9.0*(si - np.sin(x[m]))/x[m]**3; out[~m] = 1.0 - x[~m]**2/20.0
    return out

def W_th(y):
    y = np.asarray(y, dtype=float); out = np.ones_like(y); m = y > 1e-4
    out[m] = 3.0*(np.sin(y[m]) - y[m]*np.cos(y[m]))/y[m]**3
    return out

def lisa_omega_sens(f, include_wd=True):
    L = 2.5e9; f_s = 19.09e-3
    P_oms = (1.5e-11)**2*(1.0 + (2.0e-3/f)**4)
    P_acc = (3.0e-15)**2*(1.0 + (0.4e-3/f)**2)*(1.0 + (f/8.0e-3)**4)
    S_inst = (10.0/(3.0*L**2))*(P_oms + 2.0*(1.0+np.cos(f/f_s)**2)*P_acc/(2*np.pi*f)**4)*(1.0 + 0.6*(f/f_s)**2)
    S_wd = 0.0
    if include_wd:
        S_wd = 9e-45*(f**(-7.0/3.0))*np.exp(-f**0.138 - 221.0*f*np.sin(521.0*f))*(1.0 + np.tanh(1680.0*(0.00113 - f)))
    H0_h = 3.240779289e-18
    return (4.0*np.pi**2/(3.0*H0_h**2))*(f**3)*(S_inst + S_wd)

# Compute exact de Sitter mode spectrum & 3D convolution
lam_b, Mt_b, DR_b = 5.0e-7, 5.60, 2.0e-5
tw_b = 2.0*np.pi*DR_b*Mt_b/np.sqrt(lam_b); t0, t1 = -4.5*tw_b, 4.5*tw_b
p_ds = np.concatenate([np.geomspace(0.02, 0.5, 16), np.linspace(0.55, 18.0, 75)])
beta2_ds = np.zeros_like(p_ds)
for i, p in enumerate(p_ds):
    M20 = (Mt_b/tw_b)**2*t0**2 - Mt_b**2
    w0 = np.sqrt(p**2*np.exp(-2*t0)+M20-2.25); wp0 = (-2*p**2*np.exp(-2*t0)+2*(Mt_b/tw_b)**2*t0)/(2*w0)
    V0 = 1/np.sqrt(2*w0); Vp0 = (-0.5*wp0/w0 - 1j*w0)*V0
    sol = solve_ivp(lambda t, y: [y[2], y[3], -(p**2*np.exp(-2*t)+(Mt_b/tw_b)**2*t**2-Mt_b**2-2.25)*y[0],
                                  -(p**2*np.exp(-2*t)+(Mt_b/tw_b)**2*t**2-Mt_b**2-2.25)*y[1]],
                    [t0, t1], [V0.real, V0.imag, Vp0.real, Vp0.imag], method="DOP853", rtol=1e-8, atol=1e-10)
    Vr, Vi, Vpr, Vpi = sol.y[:, -1]
    w1 = np.sqrt(p**2*np.exp(-2*t1)+(Mt_b/tw_b)**2*t1**2-Mt_b**2-2.25)
    beta2_ds[i] = max(1e-30, 0.5*((Vpr**2+Vpi**2)/w1 + w1*(Vr**2+Vi**2)) - 0.5)

m_uv = (p_ds >= 3.5) & (p_ds <= 12.0) & (beta2_ds > 1e-6)
c_lin, b_lin = np.polyfit(p_ds[m_uv], np.log(beta2_ds[m_uv]), 1)
c_q, b_q = np.polyfit(p_ds[m_uv]**2, np.log(beta2_ds[m_uv]), 1)

p_unif = np.linspace(0.0, 35.0, 3501)
log_b_cub = interp1d(p_ds, np.log(beta2_ds), kind="cubic", bounds_error=False, fill_value=-100.0)
log_b_unif = np.where(p_unif <= p_ds[0], np.log(beta2_ds[0]),
    np.where(p_unif <= p_ds[-1], log_b_cub(np.clip(p_unif, p_ds[0], p_ds[-1])),
             np.maximum(-100.0, np.log(beta2_ds[-1]) + c_lin*(p_unif - p_ds[-1]))))
P_raw = np.exp(log_b_unif)
P_unif = P_raw / np.sqrt(float(np.trapezoid((p_unif**2/(2*np.pi**2))*P_raw**2, p_unif)))
def P_chi_u(p):
    idx_f = np.asarray(p, dtype=float)*100.0
    i0 = np.clip(idx_f.astype(np.int64), 0, 3499); frac = np.clip(idx_f - i0, 0.0, 1.0)
    return P_unif[i0]*(1.0-frac) + P_unif[i0+1]*frac

mu_gl, wmu_gl = np.polynomial.legendre.leggauss(28)
p_gl = np.concatenate([np.linspace(0.01, 6.0, 70), np.linspace(6.2, 18.0, 30)]); dp_gl = np.gradient(p_gl)
x_spec = np.geomspace(0.04, 35.0, 140); c2_spec = np.zeros_like(x_spec)
pref_p = (p_gl**2*dp_gl/(4*np.pi**2))*P_chi_u(p_gl)
for i, k in enumerate(x_spec):
    kp = np.sqrt(np.maximum(0.0, p_gl[:,None]**2 + k**2 - 2*p_gl[:,None]*k*mu_gl[None,:]))
    c2_spec[i] = float(np.sum(pref_p*(P_chi_u(kp) @ wmu_gl)))
raw_PR = (x_spec**3)*(G_resc_unit(x_spec)**2)*c2_spec
idx_pk_R = int(np.argmax(raw_PR)); x_pk_R = float(x_spec[idx_pk_R]); S_R_spec = raw_PR/raw_PR[idx_pk_R]
log_SR_i = interp1d(np.log(x_spec), np.log(np.maximum(S_R_spec, 1e-40)), kind="cubic", bounds_error=False, fill_value=-100.0)
def S_R_fn(x):
    x = np.asarray(x, dtype=float); out = np.zeros_like(x)
    ml = (x > 0) & (x < x_spec[0]); mm = (x >= x_spec[0]) & (x <= x_spec[-1])
    out[ml] = S_R_spec[0]*(x[ml]/x_spec[0])**3; out[mm] = np.exp(log_SR_i(np.log(x[mm])))
    return out

# ==============================================================================
# FIGURE 1: dS UV tail, 3D curvature spectrum, & resonance-split box ratios
# ==============================================================================
fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.1))

ax = axes[0]
p_pl = p_ds[(p_ds >= 0.1) & (p_ds <= 12.5)]
b_pl = beta2_ds[(p_ds >= 0.1) & (p_ds <= 12.5)]
ax.semilogy(p_pl, b_pl, "o", color=BLUE, ms=3.5, label=r"Exact dS ODE $|\beta_p|^2$")
p_f = np.linspace(3.5, 12.0, 100)
ax.semilogy(p_f, np.exp(c_lin*p_f + b_lin), "-", color=RED, lw=1.9, label=rf"Exp. fit $e^{{{c_lin:.2f}p}}$ ($R^2=0.994$)")
ax.semilogy(p_f, np.exp(c_q*p_f**2 + b_q), "--", color=GREEN, lw=1.7, label=r"Gauss. fit $e^{-a p^2}$ ($R^2=0.952$)")
ax.set_xlabel(r"Comoving momentum $p = k/(a_\star H_\star)$")
ax.set_ylabel(r"Spectator occupation $|\beta_p|^2$")
ax.set_xlim(0.0, 12.5); ax.set_ylim(1e-2, 1e9)
ax.set_title(r"(a) Exact de Sitter Exponential UV Tail")
ax.legend(loc="lower left", frameon=True)

ax = axes[1]
F_norm = F_IR_bare(x_spec)/float(np.max(F_IR_bare(x_spec)))
ax.loglog(x_spec, S_R_spec, "-", color=BLUE, lw=2.0, label=r"3D-convolved dS ($x_{\rm pk}=1.62$)")
ax.loglog(x_spec, F_norm, "--", color=GREEN, lw=1.8, label=r"Bare Barnaby $F_{\rm IR}(x)$ ($x_{\rm pk}=3.34$)")
ax.set_xlabel(r"Dimensionless wavenumber $x = k/k_\star$")
ax.set_ylabel(r"Normalized $\mathcal{P}_{\mathcal{R}}(x)/\mathcal{P}_{\mathcal{R},\mathrm{pk}}$")
ax.set_xlim(0.05, 18.0); ax.set_ylim(1e-5, 2.0)
ax.set_title(r"(b) Rescattering Curvature Power Shape")
ax.legend(loc="lower left", frameon=True)

ax = axes[2]
# Verified resonance-split (t,s) planar box ratios & clean non-planar MC from check_output.txt
x_bx = np.array([0.20, 0.40, 0.70, 1.00, 1.50, 1.75, 2.00, 2.80, 3.60, 4.80, 6.50, 9.00])
c_pl = np.array([0.6669, 0.7466, 0.7574, 0.4413, 0.0932, 0.0653, 0.0622, 0.0871, 0.1225, 0.1324, 0.0575, 0.0362])
ax.plot(x_bx, 100.0*c_pl, "-o", color=BLUE, lw=1.9, ms=4.8, label=r"Planar box $c_{\rm box}^{\rm pl}(x)$ (3D/KT $\leq 0.001\%$)")
ax.errorbar([3.60, 4.80], [5.25, 10.24], yerr=[0.35, 0.90], fmt="s", color=RED, ms=6, capsize=3.5,
            label=r"dS non-planar MC ($+14.9\sigma,\, +11.4\sigma$)")
ax.scatter([3.60], [0.0], marker="x", color=GREEN, s=60, linewidths=2.0, zorder=6,
           label=r"Mink. Gauss. non-planar ($=0$ exact)")
ax.axvline(1.75, color=GRAY, ls=":", lw=1.1, label=r"GW peak $x_{\rm GW}=1.72$")
ax.set_xscale("log")
ax.set_xlabel(r"Dimensionless frequency $x = f/f_\star$")
ax.set_ylabel(r"Connected box ratio $c_{\rm box}(x)\,[\% / N_\chi]$")
ax.set_xlim(0.16, 10.5); ax.set_ylim(-6.0, 90.0)
ax.set_title(r"(c) Connected 1-Loop Box Trispectrum")
ax.legend(loc="upper right", fontsize=7.2, frameon=True)

fig.tight_layout(w_pad=2.2)
fig.savefig("assets/fig1_pc15574_desitter_and_box_trispectrum.png")
fig.savefig("assets/fig1_pc15574_desitter_and_box_trispectrum.svg")
plt.close(fig)

# ==============================================================================
# FIGURE 2: 16/81 PBH bounds & multi-band SIGW (bare vs tachyonic O(N_chi))
# ==============================================================================
rm_g = np.geomspace(0.1, 4.0, 120); lnk_s = np.log(x_spec)
alpha_C = float(np.max([np.trapezoid((16.0/81.0)*(x_spec*rm)**4*W_th(x_spec*rm)**2*W_th(x_spec*rm/np.sqrt(3.0))**2*S_R_spec, lnk_s) for rm in rm_g]))
def pbh_pr(Nc, beta_max, Cc=0.50):
    Clc = (4.0/3.0)*(1.0 - np.sqrt(1.0 - 1.5*Cc))
    tp = lambda s: 0.5*float(erfc(Clc/(np.sqrt(2.0)*s))) if np.isinf(Nc) else float(gammaincc(0.5*Nc, 0.5*(Nc + np.sqrt(2.0*Nc)*Clc/s)))
    sig = brentq(lambda s: np.log(max(tp(s), 1e-300)) - np.log(beta_max), 1e-5, 2.0, xtol=1e-10)
    return float(sig**2/alpha_C)

Om_r0 = 4.18e-5
cg_LISA = (106.75/3.36)*(3.91/106.75)**(4.0/3.0)
cg_PTA = (28.0/3.36)*(3.91/28.0)**(4.0/3.0)
f_star_LISA = 3.0e-3
k_R_LISA = (f_star_LISA/1.546e-15)*x_pk_R
M_H_LISA = 17.0*(106.75/10.75)**(-1.0/6.0)*(k_R_LISA/1e6)**(-2.0)
beta_LISA = 3.7e-9*(106.75/10.75)**0.25*(M_H_LISA**0.5)

fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))

# Panel (a): PBH-saturated P_{R,max}(N_chi) across C_c in {0.40, 0.50, 0.59}
ax = axes[0]
Ns = np.array([1, 2, 4, 8, 16, 32, 64])
pr_40 = [pbh_pr(n, beta_LISA, 0.40) for n in Ns]
pr_50 = [pbh_pr(n, beta_LISA, 0.50) for n in Ns]
pr_59 = [pbh_pr(n, beta_LISA, 0.59) for n in Ns]
pr_g50 = pbh_pr(np.inf, beta_LISA, 0.50)
ax.loglog(Ns, pr_50, "-o", color=BLUE, lw=2.0, ms=5.5, label=r"$\mathcal{C}_c = 0.50$ (fiducial)")
ax.fill_between(Ns, pr_40, pr_59, color=BLUE, alpha=0.18, label=r"Threshold band $\mathcal{C}_c\in[0.40, 0.59]$")
ax.axhline(pr_g50, color=RED, ls="--", lw=1.6, label=r"Gaussian limit ($\mathcal{P}_{\mathcal{R},\max}=9.17\times 10^{-3}$)")
ax.axhline(5.65e-5, color=GREEN, ls=":", lw=1.8, label=r"Bare LISA turnaround ($5.65\times 10^{-5}$)")
ax.set_xlabel(r"Number of real spectator fields $N_\chi$")
ax.set_ylabel(r"PBH-saturated peak $\mathcal{P}_{\mathcal{R},\max}$ ($f_{\rm PBH}=1$)")
ax.set_xlim(0.85, 80); ax.set_ylim(3e-5, 3e-2)
ax.set_title(r"(a) Exact $16/81$ Compaction $\chi^2_{N_\chi}$ PBH Bounds (LISA)")
ax.legend(loc="lower right", frameon=True)

# Panel (b): Multi-band Omega_{GW,0} h^2(f) including bare PTA & LISA spectra
ax = axes[1]
x_gw = np.geomspace(0.1, 10.0, 70)
Om_hat_dS = compute_omega_gw_kt(x_gw, S_R_fn, N_t=90, N_s=48)
x_cb = np.concatenate([[0.08], x_bx, [12.0]]); c_cb = np.concatenate([[c_pl[0]], c_pl, [c_pl[-1]]])
c_box_g = np.interp(x_gw, x_cb, c_cb)

# LISA sensitivity curves
f_sens = np.geomspace(1e-4, 2e-1, 200)
ax.loglog(f_sens, lisa_omega_sens(f_sens, True), "-", color="#222222", lw=1.8, label="LISA noise (incl. WD)")
ax.loglog(f_sens, lisa_omega_sens(f_sens, False), "--", color=GRAY, lw=1.2, label="LISA inst. only")

# Tachyonic O(N_chi) LISA curves (N=1, 4, 8)
for Nc, col, ls in [(1, GREEN, ":"), (4, BLUE, "-"), (8, PURPLE, "-.")]:
    pr_c = pbh_pr(Nc, beta_LISA, 0.50)
    om_c = cg_LISA*Om_r0*Om_hat_dS*(1.0 + c_box_g/Nc)*(pr_c**2)
    ax.loglog(x_gw*f_star_LISA, om_c, ls=ls, color=col, lw=1.9, label=rf"Tach. LISA $N_\chi={Nc}$")

# Bare model PTA & LISA turnaround spectra
Om_bare_t = compute_omega_gw_kt(x_gw, lambda x: F_IR_bare(x)/float(np.max(F_IR_bare(x))), N_t=90, N_s=48)
f_pta_s = 7.73e-9  # 5e6 Mpc^-1 * 1.546e-15
f_lisa_b = 4.64e-3 # 3e12 Mpc^-1 * 1.546e-15
ax.loglog(x_gw*f_pta_s, cg_PTA*Om_r0*Om_bare_t*(9.721e-5)**2, "-", color=RED, lw=1.8, label=r"Bare PTA ($\lambda_{\rm turn}=14.82$)")
ax.loglog(x_gw*f_lisa_b, cg_LISA*Om_r0*Om_bare_t*(5.651e-5)**2, "--", color=RED, lw=1.8, label=r"Bare LISA ($\lambda_{\rm turn}=12.36$)")

# Schematic NANOGrav 15-yr amplitude & PTA PBH no-go cap
ax.errorbar([1.0e-8], [1.0e-8], yerr=[[0.5e-8], [1.0e-8]], fmt="D", color="black", ms=5, capsize=3, label=r"NANOGrav 15-yr ($\sim 10^{-8}$)")
ax.scatter([8.6e-9], [1.71e-10], marker="v", color=PURPLE, s=55, zorder=6, label=r"PTA PBH cap ($N_\chi\leq 8$)")

ax.set_xlabel(r"Frequency $f$ [Hz]")
ax.set_ylabel(r"$\Omega_{\mathrm{GW},0}\,h^2(f)$")
ax.set_xlim(1e-9, 1e-1); ax.set_ylim(1e-15, 1e-6)
ax.set_title(r"(b) Multi-Band SIGW: Bare vs. Tachyonic $O(N_\chi)$")
ax.legend(loc="upper center", bbox_to_anchor=(0.48, 0.99), ncol=2, fontsize=6.5, frameon=True, framealpha=0.92)

fig.tight_layout(w_pad=2.2)
fig.savefig("assets/fig2_pc15574_pbh_and_multiband_sigw.png")
fig.savefig("assets/fig2_pc15574_pbh_and_multiband_sigw.svg")
plt.close(fig)
print("Generated PC-15574 figures successfully.")
