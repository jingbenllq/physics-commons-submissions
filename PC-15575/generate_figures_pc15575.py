#!/usr/bin/env python3
"""
Generate publication-quality figures for OpenRSI Physics Commons PC-15575:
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
from scipy.special import sici

os.makedirs("assets", exist_ok=True)
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "legend.fontsize": 8.0,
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

# ==============================================================================
# FIGURE 1: Continuous coupling, alpha-invariance & causal saturation
# ==============================================================================
def lambda_crit_ana(DR):
    return (3.0 * np.e * (2.0 * np.pi)**3.5 * np.sqrt(DR))**0.8

def run_coupled_gmin(lam, DR=3.0e-5, N_k=60):
    kappa_H = (np.sqrt(lam) / (2.0 * np.pi * DR))**0.5
    qk = np.linspace(0.05, 4.2, N_k); dq = qk[1] - qk[0]
    w_k = (qk**2) * dq / (2.0 * np.pi**2)
    s0, s_mid, s_end = -6.0, 14.0, 0.70 * kappa_H
    q0, qp0 = -s0, -1.0
    w0 = np.sqrt(qk**2 + q0**2); wp0 = q0*qp0/w0; wpp0 = (qp0**2*qk**2)/w0**3
    W0 = w0 * np.sqrt(1.0 - wpp0/(2*w0**3) + 0.75*wp0**2/w0**4)
    u0 = 1.0/np.sqrt(2*W0); up0 = (-0.5*wp0/w0 - 1j*W0)*u0
    y0 = np.concatenate([[q0, qp0], u0.real, u0.imag, up0.real, up0.imag])
    def rhs1(s, y):
        q, qp = y[0], y[1]
        ur, ui = y[2:2+N_k], y[2+N_k:2+2*N_k]
        upr, upi = y[2+2*N_k:2+3*N_k], y[2+3*N_k:]
        a_rel = np.exp(s/kappa_H); w2 = (qk/a_rel)**2 + q**2; w = np.sqrt(w2)
        wp = (q*qp - (qk/a_rel)**2/kappa_H)/w
        u2_ad = (0.5/w)*(1.0 + (qp**2*(qk/a_rel)**2)/(4*w**6) - 3*wp**2/(8*w**4))
        I_c = (a_rel**(-3.0))*float(np.sum(w_k*((ur**2+ui**2) - u2_ad)))
        return np.concatenate([[qp, -(3/kappa_H)*(qp+1) - lam*q*I_c], upr, upi,
                               -(w2 - 2.25/kappa_H**2)*ur, -(w2 - 2.25/kappa_H**2)*ui])
    s1 = solve_ivp(rhs1, [s0, s_mid], y0, method='RK45', rtol=1e-7, atol=1e-9, max_step=0.1)
    qm, qpm = s1.y[0,-1], s1.y[1,-1]; am = np.exp(s_mid/kappa_H)
    urm, uim = s1.y[2:2+N_k,-1], s1.y[2+N_k:2+2*N_k,-1]
    uprm, upim = s1.y[2+2*N_k:2+3*N_k,-1], s1.y[2+3*N_k:,-1]
    wm = np.sqrt((qk/am)**2 + qm**2)
    nk = np.maximum(0.0, 0.5*((uprm**2+upim**2)/wm + wm*(urm**2+uim**2)) - 0.5)
    def rhs2(s, y):
        q, qp = y[0], y[1]; a_rel = np.exp(s/kappa_H)
        It = (a_rel**(-3.0))*float(np.sum(w_k*nk/np.sqrt((qk/a_rel)**2 + q**2)))
        return [qp, -(3/kappa_H)*(qp+1) - lam*q*It]
    s2 = solve_ivp(rhs2, [s_mid, s_end], [qm, qpm], method='DOP853', rtol=1e-9, atol=1e-11, max_step=0.5)
    return float(np.min(-np.concatenate([s1.y[1], s2.y[1]])))

def alpha_pt(alpha, N_star, N_cmb=55.0, A_s=2.2e-9):
    M = np.sqrt(6.0*alpha); cosh_end = np.sqrt(1.0 + 8.0/M**2)
    phi_N = lambda N: 0.5*M*np.arccosh(cosh_end + 8.0*N/M**2)
    eps_p = lambda p: 8.0/(M**2*np.sinh(2*p/M)**2)
    Vh = lambda p: 0.5*M**2*np.tanh(p/M)**2
    pc = phi_N(N_cmb); m2 = A_s*24*np.pi**2*eps_p(pc)/Vh(pc)
    ps = phi_N(N_star); DR = np.sqrt(m2*Vh(ps)/(24*np.pi**2*eps_p(ps)))
    lc = lambda_crit_ana(DR)
    Vp = m2*M*np.tanh(pc/M)/np.cosh(pc/M)**2
    cwr = (lc**2*(pc - ps)**3/(16*np.pi**2))/abs(Vp)
    return lc, cwr

def solve_pert_peaks(g_min):
    B = np.e*(1.0 - g_min)
    k_vals = np.concatenate([[0.05], np.geomspace(1.0, 12.0, 40)])
    ps, p0, p1 = [], [], []
    for k in k_vals:
        te = max(6.0, np.log(max(k, 1.0)) + 5.5)
        y0 = (1.0 + 1j*k)*np.exp(-1j*k)
        ypm = -(k**2)*np.exp(-1j*k); ic = [y0.real, y0.imag, (ypm - 3*B*y0).real, (ypm - 3*B*y0).imag]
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

fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.1))

# Panel (a)
ax = axes[0]
lam_dense = np.linspace(0.5, 16.0, 200)
B_dense = (lam_dense**1.25)/(3*(2*np.pi)**3.5*np.sqrt(3e-5))
ax.plot(lam_dense, 1.0 - B_dense/np.e, color=GREEN, ls="--", lw=1.9, label=r"Analytic $1 - B/e$")
lam_ode = np.array([1.0, 4.0, 7.0, 10.0, 12.5, 13.5, 14.3, 14.94, 15.5])
g_ode = np.array([run_coupled_gmin(L) for L in lam_ode])
ax.scatter(lam_ode, g_ode, color=BLUE, s=36, zorder=5, label=r"Coupled ODE ($N_k=60$)")
ax.axhline(0.0, color=GRAY, ls=":", lw=1.0)
ax.axvline(14.565, color=RED, ls="-.", lw=1.2, label=r"$\lambda_{\rm turn}=14.57$")
ax.set_xlabel(r"Coupling $\lambda$")
ax.set_ylabel(r"Minimum velocity ratio $g_{\min}$")
ax.set_title(r"(a) Continuous Backreaction ($\Delta_{\mathcal{R},\mathrm{SR}}=3\times10^{-5}$)")
ax.set_ylim(-0.18, 1.08)
ax.legend(loc="lower left", frameon=True)

# Panel (b)
ax = axes[1]
alphas = np.array([1e-3, 1e-2, 1/6, 1.0, 10.0, 100.0])
lc_pta, cw_pta = zip(*[alpha_pt(a, 36.58) for a in alphas])
lc_lisa, cw_lisa = zip(*[alpha_pt(a, 23.27) for a in alphas])
ax.plot(alphas, lc_pta, "-o", color=BLUE, lw=1.8, ms=5, label=r"$\lambda_{\rm crit}$ PTA ($N_\star=36.58$)")
ax.plot(alphas, lc_lisa, "-s", color=GREEN, lw=1.8, ms=5, label=r"$\lambda_{\rm crit}$ LISA ($N_\star=23.27$)")
ax.set_xscale("log")
ax.set_xlabel(r"$\alpha$-attractor parameter $\alpha$")
ax.set_ylabel(r"Critical coupling $\lambda_{\rm crit}$", color=BLUE)
ax.set_ylim(9.0, 17.5)
ax2 = ax.twinx()
ax2.plot(alphas, cw_pta, "--^", color=RED, lw=1.5, ms=4.5, label=r"$V_{\rm CW}'/|V'|$ PTA")
ax2.plot(alphas, cw_lisa, ":v", color=PURPLE, lw=1.5, ms=4.5, label=r"$V_{\rm CW}'/|V'|$ LISA")
ax2.set_yscale("log")
ax2.set_ylabel(r"CMB 1-loop ratio $V_{\rm CW}'/|V'|$", color=RED)
ax2.set_ylim(1e9, 1e13)
h1, l1 = ax.get_legend_handles_labels()
h2, l2 = ax2.get_legend_handles_labels()
ax.legend(h1 + h2, l1 + l2, loc="lower left", fontsize=7.4, frameon=True)
ax.set_title(r"(b) $\alpha$-Invariance & CMB Loop Obstruction")

# Panel (c)
ax = axes[2]
g_pts = np.array([0.50, 0.20, 0.10, 0.05, 0.01, 0.005, 0.002])
ps_v, p0_v, p1_v = zip(*[solve_pert_peaks(g) for g in g_pts])
ax.loglog(g_pts, ps_v, "-^", color=RED, lw=1.8, ms=5, label=r"Static $V_{\rm eff}$ ($\propto g_{\min}^{-3.1}$)")
ax.loglog(g_pts, p1_v, "-o", color=PURPLE, lw=1.8, ms=5, label=r"Causal + $\delta n_{\chi,\star}$ (sat. $65.2$)")
ax.loglog(g_pts, p0_v, "--s", color=BLUE, lw=1.8, ms=5, label=r"Causal fixed $n_{\chi,\star}$ (sat. $7.02$)")
ax.set_xlabel(r"Minimum velocity ratio $g_{\min}$")
ax.set_ylabel(r"Peak $\mathcal{P}_{\mathcal{R}} / \mathcal{P}_{\mathcal{R},\mathrm{SR}}$")
ax.invert_xaxis()
ax.set_ylim(1.0, 2e9)
ax.set_title(r"(c) Causal Saturation vs Static-$V_{\rm eff}$ Artifact")
ax.legend(loc="upper left", frameon=True)

fig.tight_layout(w_pad=2.2)
fig.savefig("assets/fig1_pc15575_coupling_and_saturation.png")
fig.savefig("assets/fig1_pc15575_coupling_and_saturation.svg")
plt.close(fig)

# ==============================================================================
# FIGURE 2: 4!-norm RG, Hartree, 2PI sunset & Tachyonic-window escape
# ==============================================================================
def beta_4f(l, lc, lp):
    c = 1.0/(16*np.pi**2)
    return [c*(8*l**2 + l*lp + l*lc), c*(12*l**2 + 3*lc**2), c*(12*l**2 + 3*lp**2)]

def rg_lp(lam0):
    ev = lambda t, y: 1e7 - max(y); ev.terminal = True
    sol = solve_ivp(lambda t, y: beta_4f(y[0], y[1], y[2]), [0.0, 80.0], [lam0, 0.0, 0.0],
                    method="Radau", events=ev, rtol=1e-10, atol=1e-12)
    return float(np.exp(sol.t_events[0][0])) if len(sol.t_events[0]) else np.inf

def hartree_alg(lam):
    lc = 3.0*lam**2/(4*np.pi**2)
    def Ig(y):
        v, _ = quad(lambda q: q**2*np.exp(-np.pi*q**2)/np.sqrt(q**2 + y), 0.0, 8.0)
        return np.exp(-np.pi*y)*v/(2*np.pi**2)
    yh = 1.0
    while yh - 0.5*lc*Ig(yh) < 0: yh *= 2.0
    y = brentq(lambda y_: y_ - 0.5*lc*Ig(y_), 0.0, yh, xtol=1e-11)
    return float(np.exp(-np.pi*y))

fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.1))

# Panel (a)
ax = axes[0]
lam_rg = np.geomspace(2.0, 5000.0, 55)
lp_vals = np.array([rg_lp(L) for L in lam_rg])
ax.loglog(lam_rg, lp_vals, color=BLUE, lw=2.0, label=r"$\Lambda_{\rm LP}/\mu_0$ (exact $4!$ norm)")
ax.axhline(1.0, color=RED, ls="--", lw=1.2, label=r"No cutoff separation ($\Lambda_{\rm LP}=\mu_0$)")
ax.axvline(14.94, color=GREEN, ls=":", lw=1.3, label=r"$\lambda=14.94$ ($\Lambda_{\rm LP}/\mu_0=3.07$)")
ax.axvline(612.0, color=PURPLE, ls="-.", lw=1.3, label=r"$\lambda=612$ ($\Lambda_{\rm LP}/\mu_0=1.03$)")
ax.set_xlabel(r"Bare coupling $\lambda(\mu_0)$")
ax.set_ylabel(r"Landau pole ratio $\Lambda_{\rm LP}/\mu_0$")
ax.set_ylim(0.8, 1e6)
ax.set_title(r"(a) 1-Loop RG Landau-Pole Collapse")
ax.legend(loc="upper right", fontsize=7.5, frameon=True)

# Panel (b)
ax = axes[1]
lam_h = np.geomspace(1.0, 5000.0, 40)
sup_h = np.array([hartree_alg(L) for L in lam_h])
lam_rt = np.array([1.0, 5.0, 10.0, 14.94, 30.0])
n_rt = np.array([0.9997, 0.9937, 0.9773, 0.9545, 0.8702])
g2pi_v = np.array([(3*L**2/(4*np.pi**2))**2/(256*np.pi)/(2*np.pi)**3*(np.sqrt(L)/(2*np.pi*3e-5))**0.5 for L in lam_h])
ax.semilogx(lam_h, sup_h, color=BLUE, lw=2.0, label=r"Alg. Hartree $e^{-\pi y}$ ($4!$ norm)")
ax.scatter(lam_rt, n_rt, color=GREEN, s=36, zorder=5, label=r"Real-time $SU(1,1)$ Hartree")
ax.set_xlabel(r"Bare coupling $\lambda$")
ax.set_ylabel(r"Burst suppression $n_\chi / n_{\rm LZ}$", color=BLUE)
ax.set_ylim(-0.04, 1.08)
ax2 = ax.twinx()
ax2.loglog(lam_h, g2pi_v, color=RED, ls="--", lw=1.8, label=r"2PI sunset $\Gamma_{\rm 2PI}/H_\star$")
ax2.axhline(1.0, color=GRAY, ls=":", lw=1.0)
ax2.set_ylabel(r"Thermalization rate $\Gamma_{\rm 2PI}/H_\star$", color=RED)
ax2.set_ylim(1e-6, 1e11)
h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
ax.legend(h1 + h2, l1 + l2, loc="center left", fontsize=7.4, frameon=True)
ax.set_title(r"(b) Hartree Screening & 2PI Thermalization")

# Panel (c): exact de Sitter tachyonic mode spectrum at benchmark (lam=5e-7, M_tach=5.60)
ax = axes[2]
lam_b, Mt_b, DR_b = 5.0e-7, 5.60, 2.0e-5
tw = 2.0*np.pi*DR_b*Mt_b/np.sqrt(lam_b)
t0, t1 = -4.5*tw, 4.5*tw
p_grid = np.geomspace(0.05, 16.0, 55)
b2 = []
for p in p_grid:
    M20 = (Mt_b/tw)**2*t0**2 - Mt_b**2
    w0 = np.sqrt(p**2*np.exp(-2*t0) + M20 - 2.25)
    wp0 = (-2*p**2*np.exp(-2*t0) + 2*(Mt_b/tw)**2*t0)/(2*w0)
    V0 = 1/np.sqrt(2*w0); Vp0 = (-0.5*wp0/w0 - 1j*w0)*V0
    sol = solve_ivp(lambda t, y: [y[2], y[3], -(p**2*np.exp(-2*t)+(Mt_b/tw)**2*t**2-Mt_b**2-2.25)*y[0],
                                  -(p**2*np.exp(-2*t)+(Mt_b/tw)**2*t**2-Mt_b**2-2.25)*y[1]],
                    [t0, t1], [V0.real, V0.imag, Vp0.real, Vp0.imag], method="DOP853", rtol=1e-8, atol=1e-10)
    Vr, Vi, Vpr, Vpi = sol.y[:, -1]
    w1 = np.sqrt(p**2*np.exp(-2*t1) + (Mt_b/tw)**2*t1**2 - Mt_b**2 - 2.25)
    b2.append(max(1e-6, 0.5*((Vpr**2+Vpi**2)/w1 + w1*(Vr**2+Vi**2)) - 0.5))
b2 = np.array(b2)
ax.semilogy(p_grid, b2, color=BLUE, lw=2.0, label=r"$\lambda=5\times10^{-7},\,M_{\rm tach}=5.60$")
ax.set_xlabel(r"Comoving momentum $p = k/(a_\star H_\star)$")
ax.set_ylabel(r"Occupation number $|\beta_p|^2$")
ax.set_xlim(0.0, 14.0)
ax.set_ylim(1e-1, 1e9)
ax.text(0.05, 0.08, r"$\tau_{w}=0.995,\;\Delta N_{\rm full}=1.990$" "\n"
        r"$B=0.0928 \ll e,\;\mathcal{P}_{\mathcal{R}}^{\rm env}=1.15\times10^{-2}$",
        transform=ax.transAxes, fontsize=7.8, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=GRAY, alpha=0.85))
ax.set_title(r"(c) Perturbative Tachyonic-Window Escape")
ax.legend(loc="upper right", fontsize=7.8, frameon=True)

fig.tight_layout(w_pad=2.2)
fig.savefig("assets/fig2_pc15575_quantum_control_and_escape.png")
fig.savefig("assets/fig2_pc15575_quantum_control_and_escape.svg")
plt.close(fig)
print("Generated PC-15575 figures successfully.")
