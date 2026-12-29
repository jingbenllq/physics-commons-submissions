#!/usr/bin/env python3
"""
Generate publication-quality figures for OpenRSI Physics Commons PC-15575 (Revision 3):
  - assets/fig1_pc15575_coupling_and_saturation.{png,svg}
  - assets/fig2_pc15575_quantum_control_and_escape.{png,svg}

Palette (APS / SciencePlots standard):
  Royal Blue #0072BD, Emerald Green #009E73, Crimson Red-Orange #D95319, Purple #7E2F8E
"""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.special import loggamma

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

def lambda_crit_ana(DR, N_chi=1):
    return (3.0 * np.e * (2.0 * np.pi)**3.5 * np.sqrt(DR) / N_chi)**0.8

def run_coupled_gmin(lam, DR=3.0e-5, N_k=70, lc_4f=0.0):
    kH = (np.sqrt(lam) / (2.0 * np.pi * DR))**0.5
    qk = np.linspace(0.05, 4.2, N_k); dq = qk[1] - qk[0]; wk = (qk**2)*dq/(2*np.pi**2)
    s0, sm, se = -8.0, 14.0, 0.70*kH; q0, qp0 = -s0, -1.0
    a0 = np.exp(s0/kH); pk0 = qk/a0
    w2_0 = pk0**2 + q0**2 - 2.25/kH**2; w0 = np.sqrt(w2_0)
    dw2_0 = -2.0*(pk0**2)/kH + 2.0*q0*qp0; d2w2_0 = 4.0*(pk0**2)/kH**2 + 2.0*(qp0**2)
    wp0 = dw2_0/(2*w0); wpp0 = (d2w2_0 - 2*wp0**2)/(2*w0)
    W0 = w0*np.sqrt(1.0 - wpp0/(2*w0**3) + 0.75*wp0**2/w0**4)
    u0 = 1.0/np.sqrt(2*W0); up0 = (-0.5*wp0/w0 - 1j*W0)*u0
    y0 = np.concatenate([[q0, qp0], u0.real, u0.imag, up0.real, up0.imag])
    def rhs1(s, y):
        q, qp = y[0], y[1]; ur, ui = y[2:2+N_k], y[2+N_k:2+2*N_k]; upr, upi = y[2+2*N_k:2+3*N_k], y[2+3*N_k:]
        ar = np.exp(s/kH); pk = qk/ar; w2b = pk**2 + q**2
        Sig = 0.0
        if lc_4f > 0.0:
            wb = np.sqrt(w2b); nk_i = np.maximum(0.0, 0.5*((upr**2+upi**2)/wb + wb*(ur**2+ui**2)) - 0.5)
            Sig = 0.5*lc_4f*(ar**(-3.0))*float(np.sum(wk*nk_i/wb))
        w2_eff = w2b + Sig - 2.25/kH**2; w = np.sqrt(w2_eff); wp = (q*qp - (pk**2)/kH)/w
        qpp = -(3/kH)*(qp + 1)
        for _ in range(2):
            d2w2 = 4.0*(pk**2)/kH**2 + 2.0*(qp**2) + 2.0*q*qpp
            wpp = (d2w2 - 2*wp**2)/(2*w)
            u2a = (0.5/w)*(1.0 + wpp/(4*w**3) - 3*wp**2/(8*w**4))
            Ic = (ar**(-3.0))*float(np.sum(wk*((ur**2+ui**2) - u2a)))
            qpp = -(3/kH)*(qp + 1) - lam*q*Ic
        return np.concatenate([[qp, qpp], upr, upi, -w2_eff*ur, -w2_eff*ui])
    s1 = solve_ivp(rhs1, [s0, sm], y0, method='DOP853', rtol=1e-9, atol=1e-11, max_step=0.1)
    qm, qpm = s1.y[0,-1], s1.y[1,-1]; am = np.exp(sm/kH); pkm = qk/am
    urm, uim = s1.y[2:2+N_k,-1], s1.y[2+N_k:2+2*N_k,-1]; uprm, upim = s1.y[2+2*N_k:2+3*N_k,-1], s1.y[2+3*N_k:,-1]
    wm = np.sqrt(pkm**2 + qm**2 - 2.25/kH**2); wpm = (qm*qpm - pkm**2/kH)/wm
    um = urm + 1j*uim; upm = uprm + 1j*upim; uadm = 1/np.sqrt(2*wm); uadpm = (-0.5*wpm/wm - 1j*wm)*uadm
    nk = np.abs(um*uadpm - upm*uadm)**2
    def rhs2(s, y):
        q, qp = y[0], y[1]; ar = np.exp(s/kH)
        return [qp, -(3/kH)*(qp+1) - lam*q*(ar**(-3.0))*float(np.sum(wk*nk/np.sqrt((qk/ar)**2+q**2)))]
    s2 = solve_ivp(rhs2, [sm, se], [qm, qpm], method='DOP853', rtol=1e-9, atol=1e-11, max_step=0.5)
    return float(np.min(-np.concatenate([s1.y[1], s2.y[1]])))

def solve_pert_peaks(g_min):
    B = np.e*(1.0 - g_min); k_vals = np.concatenate([[0.05], np.geomspace(1.0, 12.0, 40)])
    ps, p0, p1 = [], [], []
    for k in k_vals:
        te = max(6.0, np.log(max(k, 1.0)) + 5.5)
        y0 = (1.0 + 1j*k)*np.exp(-1j*k); ypm = -(k**2)*np.exp(-1j*k)
        ic = [y0.real, y0.imag, (ypm - 3*B*y0).real, (ypm - 3*B*y0).imag]
        src0 = 9*B*y0; src1 = 9*B*y0 - 4.5*B*ypm
        s0 = solve_ivp(lambda t, s: [s[2], s[3], -3*s[2]-k**2*np.exp(-2*t)*s[0]+src0.real*np.exp(-3*t),
                                     -3*s[3]-k**2*np.exp(-2*t)*s[1]+src0.imag*np.exp(-3*t)], [0, te], ic, method='DOP853', rtol=1e-8, atol=1e-10)
        s1 = solve_ivp(lambda t, s: [s[2], s[3], -3*s[2]-k**2*np.exp(-2*t)*s[0]+src1.real*np.exp(-3*t),
                                     -3*s[3]-k**2*np.exp(-2*t)*s[1]+src1.imag*np.exp(-3*t)], [0, te], ic, method='DOP853', rtol=1e-8, atol=1e-10)
        p0.append(s0.y[0,-1]**2 + s0.y[1,-1]**2); p1.append(s1.y[0,-1]**2 + s1.y[1,-1]**2)
        if g_min > 0:
            ss = solve_ivp(lambda t, s: [s[2], s[3], -3*s[2]-(k**2*np.exp(-2*t)-9*B*np.exp(-3*t)/(1-3*B*t*np.exp(-3*t)))*s[0],
                                         -3*s[3]-(k**2*np.exp(-2*t)-9*B*np.exp(-3*t)/(1-3*B*t*np.exp(-3*t)))*s[1]], [0, te], ic, method='DOP853', rtol=1e-8, atol=1e-10)
            ps.append(ss.y[0,-1]**2 + ss.y[1,-1]**2)
    return (max(ps) if ps else np.nan), max(p0), max(p1)

# FIGURE 1: Bare vs Hartree ODE, multi-N_chi scaling & causal saturation
fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.1))

ax = axes[0]
lam_d = np.linspace(0.5, 16.0, 200)
B_d = (lam_d**1.25)/(3*(2*np.pi)**3.5*np.sqrt(3e-5))
ax.plot(lam_d, 1.0 - B_d/np.e, color=GREEN, ls="--", lw=1.9, label=r"Analytic $1 - B/e$")
lam_ode = np.array([1.0, 5.0, 10.0, 12.411, 14.664, 14.919, 15.5])
g_bare = np.array([run_coupled_gmin(L) for L in lam_ode])
g_hart = np.array([run_coupled_gmin(L, lc_4f=3*L**2/(4*np.pi**2)) for L in lam_ode])
ax.scatter(lam_ode, g_bare, color=BLUE, s=36, zorder=5, label=r"Bare ODE ($\lambda_{\rm turn}=14.66$)")
ax.plot(lam_ode, g_hart, "-^", color=RED, ms=5.0, lw=1.5, zorder=6, label=r"Spec-only Hartree ($\lambda_{\rm turn}^H=15.39$)")
ax.axhline(0.0, color=GRAY, ls=":", lw=1.0)
ax.set_xlabel(r"Coupling $\lambda$"); ax.set_ylabel(r"Minimum velocity ratio $g_{\min}$")
ax.set_ylim(-0.15, 1.08)
ax.set_title(r"(a) Bare vs. Spec-Only Hartree ODE ($\Delta_{\mathcal{R},\mathrm{SR}}=3\times10^{-5}$)")
ax.legend(loc="lower left", frameon=True)

ax = axes[1]
N_vals = np.array([1, 2, 4, 10, 30, 100])
lc_N = lambda_crit_ana(3.127e-5, N_vals)
ax.loglog(N_vals, lc_N, "-o", color=BLUE, lw=2.0, ms=5.5, label=r"$\lambda_{\rm crit}(N_\chi)\propto N_\chi^{-4/5}$ (PTA)")
ax.axhline(1.0, color=GREEN, ls="--", lw=1.3, label=r"$\lambda = 1$ (crossed at $N_\chi\approx 29$)")
ax.axhline(14.52, color=GRAY, ls=":", lw=1.1, label=r"$N_\chi=1$: $\lambda_{\rm crit}=14.52$")
ax.text(0.42, 0.72, r"Even at $N_\chi=100$:" "\n" r"$R_{\rm CW}(x_{\min})=603\gg 1$",
        transform=ax.transAxes, fontsize=7.4, bbox=dict(boxstyle="round,pad=0.28", fc="white", ec=RED, alpha=0.90))
ax.set_xlabel(r"Number of spectators $N_\chi$")
ax.set_ylabel(r"Turnaround coupling $\lambda_{\rm crit}$")
ax.set_xlim(0.85, 125); ax.set_ylim(0.2, 25)
ax.set_title(r"(b) Multi-Spectator Scaling ($N_\chi$ Dependence)")
ax.legend(loc="lower left", frameon=True)

ax = axes[2]
g_pts = np.array([0.50, 0.20, 0.10, 0.0517, 0.01, 0.005, 0.002])
ps_v, p0_v, p1_v = zip(*[solve_pert_peaks(g) for g in g_pts])
ax.loglog(g_pts, ps_v, "-^", color=RED, lw=1.8, ms=5, label=r"Static $V_{\rm eff}$ ($\propto g_{\min}^{-3.1}$)")
ax.loglog(g_pts, p1_v, "-o", color=PURPLE, lw=1.8, ms=5, label=r"Causal + $\delta n_{\chi,\star}$ (sat. $65.2$)")
ax.loglog(g_pts, p0_v, "--s", color=BLUE, lw=1.8, ms=5, label=r"Causal fixed $n_{\chi,\star}$ (sat. $7.02$)")
ax.axvline(0.0517, color=GREEN, ls=":", lw=1.2, label=r"Spec-only Hartree $g_{\min}=0.052$")
ax.set_xlabel(r"Minimum velocity ratio $g_{\min}$"); ax.set_ylabel(r"Peak $\mathcal{P}_{\mathcal{R}} / \mathcal{P}_{\mathcal{R},\mathrm{SR}}$")
ax.invert_xaxis(); ax.set_ylim(1.0, 2e9)
ax.set_title(r"(c) Causal Saturation vs. Static-$V_{\rm eff}$ Artifact")
ax.legend(loc="upper left", fontsize=7.0, frameon=True)

fig.tight_layout(w_pad=2.1)
fig.savefig("assets/fig1_pc15575_coupling_and_saturation.png")
fig.savefig("assets/fig1_pc15575_coupling_and_saturation.svg")
plt.close(fig)

# FIGURE 2: Printed V_int ODE, spectator-only Hartree vs inflaton CW (Part b open), retuned tachyonic benchmark
def beta2_S9(kp, g):
    k2 = kp**2
    lg1 = loggamma(0.5 - 0.5j*k2)
    lt1 = loggamma(0.25 + 0.25j*k2) - 0.25*np.log(g) - loggamma(0.25 + 0.25j*g*k2)
    lt2 = 0.25*np.log(g) + loggamma(0.75 + 0.25j*k2) - loggamma(0.75 + 0.25j*g*k2)
    m = max(lt1.real, lt2.real); diff = np.exp(lt1-m) - np.exp(lt2-m)
    lp = np.log(1/(8*np.pi)) + np.pi*k2*(3-g)/4 + 2*np.log1p(np.exp(-np.pi*k2))
    lv = lp + 2*(lg1.real + m) + 2*np.log(max(abs(diff), 1e-300))
    return float(np.exp(lv)) if lv > -700 else 0.0

Irad_005, _ = quad(lambda kp: kp**2*beta2_S9(kp, 0.005), 0.0, 60.0, limit=200)
pref_005 = 0.005**1.5 * 4.0*np.pi*Irad_005
def g_printed(lam):
    B = (lam**1.25)/(3*(2*np.pi)**3.5*np.sqrt(3e-5)); C = 0.75*B*pref_005
    sol = solve_ivp(lambda t, y: [y[1], -3*(y[1]-1) - (0.0 if y[0]<=0 else C*(1-3*y[0]/0.005)*np.exp(-3*y[0]/0.005))],
                    [0, 0.3], [0.0, 1.0], method='DOP853', rtol=1e-9, atol=1e-11, max_step=5e-4)
    return float(np.min(sol.y[1]))

def hartree_eq_bound(lam):
    lc = 3*lam**2/(4*np.pi**2)
    def Ig(y):
        v, _ = quad(lambda q: q**2*np.exp(-np.pi*q**2)/np.sqrt(q**2+y), 0.0, 8.0)
        return np.exp(-np.pi*y)*v/(2*np.pi**2)
    yh = 1.0
    while yh - 0.5*lc*Ig(yh) < 0: yh *= 2.0
    return float(np.exp(-np.pi*brentq(lambda y_: y_ - 0.5*lc*Ig(y_), 0.0, yh, xtol=1e-11)))

fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.1))

ax = axes[0]
lam_p = np.geomspace(200.0, 5000.0, 35)
gp_v = np.array([g_printed(L) for L in lam_p])
ax.semilogx(lam_p, gp_v, color=BLUE, lw=2.0, label=r"Printed $V_{\rm int}(\phi)$ ODE ($g=0.005$)")
ax.scatter([612, 990.2, 3822.8], [0.9479, 0.9030, 0.005], color=RED, s=42, zorder=5, label=r"$\lambda=612,\,990,\,3823$")
ax.axhline(0.005, color=GREEN, ls="--", lw=1.2, label=r"Target $g=0.005$")
ax.set_xlabel(r"Coupling $\lambda$"); ax.set_ylabel(r"Resulting $g_{\min}$ from printed $V_{\rm int}$")
ax.set_xticks([200, 500, 1000, 2000, 4000])
ax.set_xticklabels(["200", "500", "1000", "2000", "4000"])
ax.xaxis.set_minor_formatter(plt.NullFormatter())
ax.set_ylim(-0.05, 1.05); ax.set_title(r"(a) Printed arXiv:2608.26920v2 $V_{\rm int}(\phi)$")
ax.legend(loc="lower left", frameon=True)

ax = axes[1]
lam_c = np.linspace(1.0, 35.0, 40)
eq_b = np.array([hartree_eq_bound(L) for L in lam_c])
lam_rt = np.array([5.0, 10.0, 12.411, 14.664, 14.919, 15.5])
n_rt = np.array([0.9934, 0.9745, 0.9617, 0.9479, 0.9463, 0.9424])
ax.plot(lam_c, eq_b, "--", color=GREEN, lw=1.8, label=r"Static $q=0$ bound $e^{-\pi y}$")
ax.plot(lam_rt, n_rt, "-o", color=BLUE, ms=5.0, lw=1.9, label=r"Spec-only RT Hartree $n_H/n_0$")
ax.axvspan(16.0, 35.0, color=RED, alpha=0.14, label=r"Spec. non-pert. ($\Lambda_{\rm LP}/\mu_0\lesssim 2.8$)")
ax.axvspan(1.0, 16.0, color="#F2B705", alpha=0.10, label=r"Inflaton CW $R_{\rm CW}(x_{\min})\sim 10^4\gg 1$")
ax.text(0.04, 0.30, r"Part (b) OPEN across all $\lambda\gtrsim 1$:" "\n" r"tree $V(\phi)$ fixed in Hartree ODE;" "\n" r"$R_{\rm CW}(x_{\min})=1.05\times10^4$ at $\lambda=14.7$",
        transform=ax.transAxes, fontsize=7.0, bbox=dict(boxstyle="round,pad=0.28", fc="white", ec=RED, alpha=0.92))
ax.set_xlabel(r"Bare coupling $\lambda$"); ax.set_ylabel(r"Particle ratio $n_\chi^H / n_\chi^{\rm bare}$")
ax.set_xlim(1.0, 35.0); ax.set_ylim(0.55, 1.03)
ax.set_title(r"(b) Spec-Only Hartree vs. Inflaton CW (Part b Open)")
ax.legend(loc="lower left", fontsize=6.7, frameon=True)

ax = axes[2]
lam_b, Mt_b, DR_b = 5.0e-7, 5.842, 2.0e-5
tw = 2.0*np.pi*DR_b*Mt_b/np.sqrt(lam_b); t0, t1 = -4.0*tw, 6.5
p_grid = np.geomspace(0.05, 15.0, 55); b2 = []
for p in p_grid:
    M20 = (Mt_b/tw)**2*t0**2 - Mt_b**2; w0 = np.sqrt(p**2*np.exp(-2*t0)+M20-2.25)
    wp0 = (-2*p**2*np.exp(-2*t0)+2*(Mt_b/tw)**2*t0)/(2*w0)
    V0 = 1/np.sqrt(2*w0); Vp0 = (-0.5*wp0/w0 - 1j*w0)*V0
    sol = solve_ivp(lambda t, y: [y[2], y[3], -(p**2*np.exp(-2*t)+(Mt_b/tw)**2*t**2-Mt_b**2-2.25)*y[0],
                                  -(p**2*np.exp(-2*t)+(Mt_b/tw)**2*t**2-Mt_b**2-2.25)*y[1]],
                    [t0, t1], [V0.real, V0.imag, Vp0.real, Vp0.imag], method='DOP853', rtol=1e-9, atol=1e-11)
    Vr, Vi, Vpr, Vpi = sol.y[:, -1]; w1 = np.sqrt(p**2*np.exp(-2*t1)+(Mt_b/tw)**2*t1**2-Mt_b**2-2.25)
    b2.append(max(1e-6, 0.5*((Vpr**2+Vpi**2)/w1 + w1*(Vr**2+Vi**2)) - 0.5))
ax.semilogy(p_grid, b2, color=BLUE, lw=2.0, label=r"$\lambda=5\times10^{-7},\,M_{\rm tach}=5.842$")
ax.set_xlabel(r"Comoving momentum $p = k/(a_\star H_\star)$"); ax.set_ylabel(r"Occupation number $|\beta_p|^2$")
ax.set_xlim(0.0, 14.0); ax.set_ylim(1e-1, 3e9)
ax.text(0.32, 0.58, r"Retuned PBH-safe $N_\chi=1$ (PC-15574)" "\n" r"$\tau_w=1.038,\;g_{\min}^{\rm cpl}=0.983$" "\n" r"$\mathcal{P}_{\mathcal{R}}^{\rm exact}=2.92\times10^{-4}$" "\n" r"$R_{\rm CW,bump}=3.7\times10^{-8},\;R_{\rm CW,CMB}=6.4\times10^{-4}$",
        transform=ax.transAxes, fontsize=6.9, bbox=dict(boxstyle="round,pad=0.28", fc="white", ec=GRAY, alpha=0.92))
ax.set_title(r"(c) Retuned Tachyonic-Window Escape")
ax.legend(loc="upper right", frameon=True)

fig.tight_layout(w_pad=2.1)
fig.savefig("assets/fig2_pc15575_quantum_control_and_escape.png")
fig.savefig("assets/fig2_pc15575_quantum_control_and_escape.svg")
plt.close(fig)
print("Generated PC-15575 Revision 3 figures successfully.")
