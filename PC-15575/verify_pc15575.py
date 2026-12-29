#!/usr/bin/env python3
"""
Independent First-Principles Verification Suite for OpenRSI Physics Commons PC-15575 (Revision 2):
"Quantum Control of the Large-Coupling Curvature Enhancement in Bumpy Inflation"

Addresses all 3 review points on #11510 verbatim from scratch:
  1. Exact arXiv:2608.26920v2 Eq. (S9) I(g) (via overflow-free loggamma) and exact printed
     V_int(phi) background ODE (including the g^(3/2) I(g) prefactor and differentiating
     through <chi^2>(phi)): verifies g_min(612)~0.95, g_min(990)~0.90, and
     lambda(g=0.005)~3823 (matching closed-form energy barrier 3803 to <0.6%; accounts for
     #7701's 2508-4366, explicitly NOT the paper's printed 612).
  2. Multi-spectator N_chi scaling (N_chi = 1..100) showing lambda_crit ~ N_chi^(-4/5)
     and CMB Coleman-Weinberg crossover lambda_CW << 1 (so CW does not separate large
     from small lambda; large-lambda inevitability is scoped strictly to N_chi ~ O(1)).
  3. Exact 1/4!-norm 1-loop RG (O(N_chi+1) symmetry self-check) + coupled real-time
     Hartree-inflaton 60-mode ODE strictly inside the controlled regime (lambda <= 15.5,
     Lambda_LP/mu_0 >= 2.9, Gamma_2PI/H_* <= 0.25): computes exact Hartree-shifted
     g_min, turnaround lambda_turn^H, causal linear peaks, and 1-loop rescattering peak;
     explicitly leaves strong-coupling lambda >= 30 open.
  4. Localized tachyonic-window escape at LISA Delta_{R,SR} = 2.0e-5 aligned with
     PC-15574's PBH-safe realized benchmarks (M_tach = 5.447 - 5.491 at lambda = 5e-7).
"""

import sys
import time
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.special import sici, loggamma

t_start = time.time()
checks_passed = 0
checks_total = 0

def check(name, cond, detail=""):
    global checks_passed, checks_total
    checks_total += 1
    status = "PASS" if cond else "FAIL"
    print(f"[{status}] {name}" + (f" :: {detail}" if detail else ""))
    if cond:
        checks_passed += 1
    else:
        raise AssertionError(f"Verification check failed: {name} ({detail})")

print("=" * 92)
print("PC-15575 INDEPENDENT VERIFICATION SUITE (REVISION 2 — ADDRESSING #11510)")
print("=" * 92)

# ------------------------------------------------------------------------------
# 1. Exact alpha-attractor scan, N_chi scaling, CMB CW crossover & printed V_int ODE
# ------------------------------------------------------------------------------
def lambda_crit_ana(Delta_R_SR, N_chi=1):
    return (3.0 * np.e * (2.0 * np.pi)**3.5 * np.sqrt(Delta_R_SR) / N_chi)**0.8

def alpha_attractor_point(alpha, N_cmb, N_star, A_s=2.2e-9):
    M = np.sqrt(6.0 * alpha)
    cosh_end = np.sqrt(1.0 + 8.0 / M**2)
    phi_of_N = lambda N: 0.5 * M * np.arccosh(cosh_end + 8.0 * N / M**2)
    eps_of_phi = lambda phi: 8.0 / (M**2 * np.sinh(2.0 * phi / M)**2)
    V_hat = lambda phi: 0.5 * M**2 * np.tanh(phi / M)**2

    phi_cmb = phi_of_N(N_cmb); eps_cmb = eps_of_phi(phi_cmb)
    m2 = A_s * 24.0 * np.pi**2 * eps_cmb / V_hat(phi_cmb)
    H_cmb = np.sqrt(m2 * V_hat(phi_cmb) / 3.0)

    phi_star = phi_of_N(N_star); eps_star = eps_of_phi(phi_star)
    H_star = np.sqrt(m2 * V_hat(phi_star) / 3.0)
    Delta_R_star = np.sqrt(m2 * V_hat(phi_star) / (24.0 * np.pi**2 * eps_star))
    lam_c = lambda_crit_ana(Delta_R_star, N_chi=1)

    dphi = phi_cmb - phi_star
    V_prime_cmb = m2 * M * np.tanh(phi_cmb / M) / np.cosh(phi_cmb / M)**2
    # At [ln(m_chi^2/mu^2) - 1] = 1: V_CW'(phi_CMB)/|V'(phi_CMB)| = lam^2 dphi^3 / (16 pi^2 |V'|)
    cw_ratio = (lam_c**2 * dphi**3 / (16.0 * np.pi**2)) / abs(V_prime_cmb)
    lam_cw_eq1 = np.sqrt(16.0 * np.pi**2 * abs(V_prime_cmb) / (dphi**3))
    mchi_over_H = np.sqrt(lam_c) * abs(dphi) / H_cmb
    return Delta_R_star, lam_c, cw_ratio, lam_cw_eq1, mchi_over_H, phi_cmb, phi_star, H_star, np.sqrt(m2)

print("\n--- PART 1a: ALPHA-ATTRACTOR SCAN (N_chi = 1) & CMB CW CROSSOVER ---")
print(f"{'alpha':>7s} | {'Band (N*)':<12s} | {'phi_*':>6s} | {'Delta_R_SR':>10s} | {'lam_crit':>8s} | {'V_CWp/|Vp|':>10s} | {'lam_CW=1':>9s} | {'m_chi/H':>9s}")
lam_pta_list, lam_lisa_list, cw_pta_list = [], [], []
lam_cw_pta_16 = None
scan_rows = [(a, "PTA (36.58)", 36.58) for a in [1e-3, 1e-2, 1.0/6.0, 1.0, 10.0, 100.0]]
scan_rows += [(a, "LISA (23.27)", 23.27) for a in [1e-3, 1e-2, 1.0/6.0, 1.0, 10.0, 100.0]]
scan_rows += [(1.0/6.0, "Late (10.00)", 10.00), (1.0/6.0, "Early (50.00)", 50.00)]

for alpha, label, N_s in scan_rows:
    DR, lc, cwr, lcw, mH, _, phi_s, _, _ = alpha_attractor_point(alpha, 55.0, N_s)
    print(f"{alpha:7.4g} | {label:<12s} | {phi_s:6.3f} | {DR:10.3e} | {lc:8.3f} | {cwr:10.3e} | {lcw:9.2e} | {mH:9.3e}")
    if "PTA" in label:
        lam_pta_list.append(lc); cw_pta_list.append(cwr)
        if abs(alpha - 1.0/6.0) < 1e-6: lam_cw_pta_16 = lcw
    elif "LISA" in label:
        lam_lisa_list.append(lc)

check("Part1a: N_chi=1 alpha-invariance & CW crossover lam_CW << 1",
      14.4 < min(lam_pta_list) and max(lam_pta_list) < 14.6
      and 12.0 < min(lam_lisa_list) and max(lam_lisa_list) < 12.25
      and lam_cw_pta_16 < 1e-3,
      f"PTA=[{min(lam_pta_list):.3f},{max(lam_pta_list):.3f}], LISA=[{min(lam_lisa_list):.3f},{max(lam_lisa_list):.3f}], lam_CW(alpha=1/6,PTA)={lam_cw_pta_16:.2e}")

# Exact 1/4!-norm beta functions (defined here so Part 1b can use them)
def beta_4fact(l, lc, lp, N_chi=1):
    c = 1.0 / (16.0 * np.pi**2)
    return (c * (8.0*l**2 + l*lp + ((N_chi + 2.0)/3.0)*l*lc),
            c * (12.0*l**2 + ((N_chi + 8.0)/3.0)*lc**2),
            c * (12.0*N_chi*l**2 + 3.0*lp**2))

def rg_lp_exact(lam0, N_chi=1):
    ev_u = lambda t, y: 8.0*np.pi - max(y)
    ev_p = lambda t, y: 1e7 - max(y); ev_p.terminal = True
    sol = solve_ivp(lambda t, y: list(beta_4fact(y[0], y[1], y[2], N_chi=N_chi)),
                    [0.0, 200.0], [lam0, 0.0, 0.0], method='Radau',
                    events=[ev_u, ev_p], rtol=1e-11, atol=1e-13)
    tu = 0.0 if lam0 >= 8.0*np.pi else (float(sol.t_events[0][0]) if len(sol.t_events[0]) else np.inf)
    tp = float(sol.t_events[1][0]) if len(sol.t_events[1]) else np.inf
    return tu, tp, (float(np.exp(tp)) if np.isfinite(tp) else np.inf)

print("\n--- PART 1b: MULTI-SPECTATOR N_chi SCALING (PTA, Delta_R_SR = 3.127e-5) ---")
DR_pta, _, _, _, _, _, _, _, _ = alpha_attractor_point(1.0/6.0, 55.0, 36.58)
DR_lisa, _, _, _, _, _, _, _, _ = alpha_attractor_point(1.0/6.0, 55.0, 23.27)
print(f"{'N_chi':>6s} | {'lam_crit':>8s} | {'lam/16pi2':>9s} | {'N*lam/16pi2':>11s} | {'LP/mu0':>10s}")
lc_n100 = None
for Nc in [1, 4, 10, 30, 100]:
    lcN = lambda_crit_ana(DR_pta, N_chi=Nc)
    _, _, lpN = rg_lp_exact(lcN, N_chi=Nc)
    print(f"{Nc:6d} | {lcN:8.4f} | {lcN/(16*np.pi**2):9.4f} | {Nc*lcN/(16*np.pi**2):11.4f} | {lpN:10.3g}")
    if Nc == 100: lc_n100 = lcN
check("Part1b: Multi-spectator lambda_crit falls as N_chi^(-4/5) (~0.365 at N_chi=100)",
      0.35 < lc_n100 < 0.38, f"lam_crit(N_chi=100)={lc_n100:.4f}, lam/(16pi2)={lc_n100/(16*np.pi**2):.4f}")

print("\n--- PART 1c: EXACT arXiv:2608.26920v2 Eq. (S9) & PRINTED V_int(phi) ODE ---")
def beta2_S9(kp, g):
    k2 = kp**2
    lg1 = loggamma(0.5 - 0.5j*k2)
    lt1 = loggamma(0.25 + 0.25j*k2) - 0.25*np.log(g) - loggamma(0.25 + 0.25j*g*k2)
    lt2 = 0.25*np.log(g) + loggamma(0.75 + 0.25j*k2) - loggamma(0.75 + 0.25j*g*k2)
    m = max(lt1.real, lt2.real)
    diff = np.exp(lt1 - m) - np.exp(lt2 - m)
    log_pref = np.log(1.0/(8.0*np.pi)) + np.pi*k2*(3.0 - g)/4.0 + 2.0*np.log1p(np.exp(-np.pi*k2))
    log_val = log_pref + 2.0*(lg1.real + m) + 2.0*np.log(max(abs(diff), 1e-300))
    return float(np.exp(log_val)) if log_val > -700 else 0.0

def I_rad_S9(g):
    kp_max = min(60.0, 8.0 / np.sqrt(g))
    val, _ = quad(lambda kp: (kp**2)*beta2_S9(kp, g), 0.0, kp_max, limit=200)
    return float(val)

print(f"{'g':>7s} | {'I_rad(g)':>10s} | {'4pi*I_rad':>10s} | {'g^(3/2)*4pi*I':>13s}")
Irad_map = {}
for g in [0.10, 0.05, 0.01, 0.005, 0.001]:
    ir = I_rad_S9(g); Irad_map[g] = ir
    print(f"{g:7.4f} | {ir:10.4f} | {4*np.pi*ir:10.3f} | {g**1.5*4*np.pi*ir:13.6f}")

def solve_printed_vint_ode(lam, g=0.005, DR=3.0e-5, I_rad=None):
    if I_rad is None: I_rad = I_rad_S9(g)
    B_true = (lam**1.25) / (3.0 * (2.0 * np.pi)**3.5 * np.sqrt(DR))
    C_bump = 0.75 * B_true * (g**1.5 * 4.0 * np.pi * I_rad)
    # Differentiating V_int(x)/|phidot_0|^2 = C_bump * x * exp(-3 x / g) w.r.t. x gives (1 - 3x/g):
    def rhs(tau, y):
        x, u = y
        force = 0.0 if x <= 0.0 else C_bump * (1.0 - 3.0*x/g) * np.exp(-3.0*x/g)
        return [u, -3.0*(u - 1.0) - force]
    sol = solve_ivp(rhs, [0.0, 0.3], [0.0, 1.0], method='DOP853', rtol=1e-10, atol=1e-12, max_step=5e-4)
    return float(np.min(sol.y[1]))

ir005 = Irad_map[0.005]
g_pr_612 = solve_printed_vint_ode(612.0, 0.005, 3.0e-5, ir005)
g_pr_990 = solve_printed_vint_ode(990.2, 0.005, 3.0e-5, ir005)
lam_pr_005 = brentq(lambda L: solve_printed_vint_ode(L, 0.005, 3.0e-5, ir005) - 0.005, 500.0, 8000.0, xtol=0.1)
lam_comp_005 = lambda_crit_ana(3.0e-5) * (1.0 / 0.005)**0.8
pref_g32 = 0.005**1.5 * 4.0 * np.pi * ir005
lam_pr_ana = ((2.0 / pref_g32)**0.8) * lam_comp_005
print(f"Printed V_int(phi) ODE (g=0.005, DR=3.0e-5, I_rad={ir005:.3f}, g^(3/2)*4pi*I={pref_g32:.4f}):")
print(f"  g_min(lam=612) = {g_pr_612:.4f}, g_min(lam=990.2) = {g_pr_990:.4f}")
print(f"  lam_printed(g=0.005) = {lam_pr_005:.1f} vs closed-form barrier {lam_pr_ana:.1f} (factor {lam_pr_005/lam_comp_005:.3f}x above g^(-4/5)*lam_crit={lam_comp_005:.1f})")
check("Part1c: Exact printed V_int ODE yields g(612)~0.95, g(990)~0.90, lam(0.005)~3823",
      80.0 < ir005 < 88.0 and 0.93 < g_pr_612 < 0.96 and 0.88 < g_pr_990 < 0.92 and 3700 < lam_pr_005 < 3950,
      f"I_rad={ir005:.2f}, g(612)={g_pr_612:.4f}, g(990)={g_pr_990:.4f}, lam={lam_pr_005:.1f}, ana={lam_pr_ana:.1f}")

# ------------------------------------------------------------------------------
# 2. Exact continuous real-time coupled inflaton + quantum mode ODE
# ------------------------------------------------------------------------------
def run_coupled_ode(lam, Delta_R_SR=3.0e-5, N_k=70, lc_4f=0.0):
    """Coupled dimensionless crossing ODE (no step approx, no 1/|phi-phi_*| variance).
    If lc_4f > 0, includes self-consistent causal Hartree gap Sigma = 0.5 * lc_4f * I_part."""
    kappa_H = (np.sqrt(lam) / (2.0 * np.pi * Delta_R_SR))**0.5
    qk = np.linspace(0.05, 4.2, N_k); dq = qk[1] - qk[0]
    w_k = (qk**2) * dq / (2.0 * np.pi**2)
    s0, s_mid, s_end = -6.0, 14.0, 0.70 * kappa_H
    q0, qp0 = -s0, -1.0
    w0 = np.sqrt(qk**2 + q0**2); wp0 = q0 * qp0 / w0; wpp0 = (qp0**2 * qk**2) / (w0**3)
    W0 = w0 * np.sqrt(1.0 - wpp0 / (2.0 * w0**3) + 0.75 * wp0**2 / (w0**4))
    u0 = 1.0 / np.sqrt(2.0 * W0); up0 = (-0.5 * wp0 / w0 - 1j * W0) * u0
    y0 = np.concatenate([[q0, qp0], u0.real, u0.imag, up0.real, up0.imag])

    def rhs_coupled(s, y):
        q, qp = y[0], y[1]
        ur, ui = y[2:2+N_k], y[2+N_k:2+2*N_k]
        upr, upi = y[2+2*N_k:2+3*N_k], y[2+3*N_k:]
        a_rel = np.exp(s / kappa_H)
        w2_bare = (qk / a_rel)**2 + q**2
        Sigma = 0.0
        if lc_4f > 0.0:
            w_b = np.sqrt(w2_bare)
            nk_i = np.maximum(0.0, 0.5 * ((upr**2 + upi**2)/w_b + w_b*(ur**2 + ui**2)) - 0.5)
            Sigma = 0.5 * lc_4f * (a_rel**(-3.0)) * float(np.sum(w_k * nk_i / w_b))
        w2 = w2_bare + Sigma; w = np.sqrt(w2)
        wp = (q * qp - (qk / a_rel)**2 / kappa_H) / w
        u2_ad = (0.5 / w) * (1.0 + (qp**2 * (qk / a_rel)**2)/(4.0*w**6) - 3.0*wp**2/(8.0*w**4))
        I_chi2 = (a_rel**(-3.0)) * float(np.sum(w_k * ((ur**2 + ui**2) - u2_ad)))
        qpp = -(3.0 / kappa_H) * (qp + 1.0) - lam * q * I_chi2
        w2_eff = w2 - 2.25 / (kappa_H**2)
        return np.concatenate([[qp, qpp], upr, upi, -w2_eff * ur, -w2_eff * ui])

    sol1 = solve_ivp(rhs_coupled, [s0, s_mid], y0, method='RK45', rtol=1e-7, atol=1e-9, max_step=0.1)
    q_m, qp_m = sol1.y[0, -1], sol1.y[1, -1]; a_m = np.exp(s_mid / kappa_H)
    ur_m, ui_m = sol1.y[2:2+N_k, -1], sol1.y[2+N_k:2+2*N_k, -1]
    upr_m, upi_m = sol1.y[2+2*N_k:2+3*N_k, -1], sol1.y[2+3*N_k:, -1]
    w_m = np.sqrt((qk / a_m)**2 + q_m**2)
    n_k = np.maximum(0.0, 0.5 * ((upr_m**2 + upi_m**2)/w_m + w_m*(ur_m**2 + ui_m**2)) - 0.5)
    n_tot = float(np.sum(w_k * n_k)); n_LZ = 1.0 / (2.0 * np.pi)**3

    def rhs_tail(s, y):
        q, qp = y[0], y[1]; a_rel = np.exp(s / kappa_H)
        I_tail = (a_rel**(-3.0)) * float(np.sum(w_k * n_k / np.sqrt((qk / a_rel)**2 + q**2)))
        return [qp, -(3.0 / kappa_H) * (qp + 1.0) - lam * q * I_tail]

    sol2 = solve_ivp(rhs_tail, [s_mid, s_end], [q_m, qp_m], method='DOP853', rtol=1e-9, atol=1e-11, max_step=0.5)
    g_all = -np.concatenate([sol1.y[1], sol2.y[1]])
    s_all = np.concatenate([sol1.t, sol2.t])
    idx_min = int(np.argmin(g_all))
    return float(g_all[idx_min]), float(s_all[idx_min] / kappa_H), n_tot / n_LZ

print("\n--- PART 2: EXACT CONTINUOUS BARE COUPLED INFLATON + 70-MODE ODE ---")
print(f"{'lambda':>7s} | {'g_ana=1-B/e':>11s} | {'g_ODE(N_k=70)':>13s} | {'dN_min':>7s} | {'I_eff/LZ':>8s}")
for L_val in [1.0, 10.0, 13.5, 14.3, 14.94, 15.0, 15.5]:
    B_val = (L_val**1.25) / (3.0 * (2.0 * np.pi)**3.5 * np.sqrt(3.0e-5))
    g_ode, dN_ode, r_ode = run_coupled_ode(L_val, 3.0e-5, N_k=70)
    print(f"{L_val:7.2f} | {1.0 - B_val/np.e:11.5f} | {g_ode:13.5f} | {dN_ode:7.4f} | {r_ode:8.4f}")

lam_turn_ref = brentq(lambda L: run_coupled_ode(L, 3.0e-5, 70)[0], 13.8, 15.5, xtol=1e-3)
lam_turn_pta = brentq(lambda L: run_coupled_ode(L, DR_pta, 70)[0], 14.0, 15.8, xtol=1e-3)
lam_turn_lisa = brentq(lambda L: run_coupled_ode(L, DR_lisa, 70)[0], 11.6, 13.4, xtol=1e-3)
_, dN_turn_ref, r_turn_ref = run_coupled_ode(lam_turn_ref, 3.0e-5, 70)
check("Part2: Coupled 70-mode ODE gives exact turnaround for ref, PTA, and LISA",
      14.4 < lam_turn_ref < 14.8 and 14.6 < lam_turn_pta < 15.1 and 12.1 < lam_turn_lisa < 12.6,
      f"ref(3e-5)={lam_turn_ref:.3f} (dN={dN_turn_ref:.4f}, I_eff/LZ={r_turn_ref:.4f}), PTA={lam_turn_pta:.3f}, LISA={lam_turn_lisa:.3f}")

# ------------------------------------------------------------------------------
# 3. Causal Non-Relativistic Drag Saturation (Spatially Flat Gauge)
# ------------------------------------------------------------------------------
print("\n--- PART 3: CAUSAL NON-RELATIVISTIC DRAG SATURATION ---")
eps_chi_third = 3.0 * np.e * np.exp(-1.0) * (1.0/3.0 - (np.e/3.0)*(1.0 - 2.0*np.exp(-1.0)))
taus = np.linspace(0.0, 2.5, 5001)
u_t = 1.0 - 3.0 * np.e * taus * np.exp(-3.0 * taus)
x_t = taus - (np.e / 3.0) * (1.0 - (1.0 + 3.0 * taus) * np.exp(-3.0 * taus))
eH_vals = u_t**2 + 3.0 * np.e * np.exp(-3.0 * taus) * x_t
eH_min = float(np.min(eH_vals)); tau_eH_min = float(taus[int(np.argmin(eH_vals))])
check("Part3a: eps_chi(1/3)/eps_SR == 3 - e and min(eps_H/eps_SR) == 0.18373",
      abs(eps_chi_third - (3.0 - np.e)) < 1e-12 and 0.183 < eH_min < 0.185,
      f"eps_chi(1/3)={eps_chi_third:.12f}, min(eps_H)={eH_min:.5f} at tau={tau_eH_min:.4f}")

def solve_pert_models(g_min, k_vals):
    B = np.e * (1.0 - g_min)
    ps, pc0, pc1 = [], [], []
    for k in k_vals:
        te = max(6.0, np.log(max(k, 1.0)) + 5.5)
        y0 = (1.0 + 1j * k) * np.exp(-1j * k); ypm = -(k**2) * np.exp(-1j * k)
        ic = [y0.real, y0.imag, (ypm - 3.0*B*y0).real, (ypm - 3.0*B*y0).imag]
        src0 = 9.0*B*y0; src1 = 9.0*B*y0 - 4.5*B*ypm
        s0 = solve_ivp(lambda t, s: [s[2], s[3], -3*s[2]-k**2*np.exp(-2*t)*s[0]+src0.real*np.exp(-3*t),
                                     -3*s[3]-k**2*np.exp(-2*t)*s[1]+src0.imag*np.exp(-3*t)], [0, te], ic, method='DOP853', rtol=1e-8, atol=1e-10)
        s1 = solve_ivp(lambda t, s: [s[2], s[3], -3*s[2]-k**2*np.exp(-2*t)*s[0]+src1.real*np.exp(-3*t),
                                     -3*s[3]-k**2*np.exp(-2*t)*s[1]+src1.imag*np.exp(-3*t)], [0, te], ic, method='DOP853', rtol=1e-8, atol=1e-10)
        pc0.append(s0.y[0,-1]**2 + s0.y[1,-1]**2); pc1.append(s1.y[0,-1]**2 + s1.y[1,-1]**2)
        if g_min > 0:
            ss = solve_ivp(lambda t, s: [s[2], s[3], -3*s[2]-(k**2*np.exp(-2*t)-9*B*np.exp(-3*t)/(1-3*B*t*np.exp(-3*t)))*s[0],
                                         -3*s[3]-(k**2*np.exp(-2*t)-9*B*np.exp(-3*t)/(1-3*B*t*np.exp(-3*t)))*s[1]], [0, te], ic, method='DOP853', rtol=1e-8, atol=1e-10)
            ps.append(ss.y[0,-1]**2 + ss.y[1,-1]**2)
    return (np.array(ps) if ps else None), np.array(pc0), np.array(pc1)

k_pert = np.concatenate([[0.05], np.geomspace(1.0, 12.0, 45)])
print(f"{'g_min':>6s} | {'B':>7s} | {'Static V_eff':>12s} | {'Fixed-n pk':>10s} | {'k_pk0':>6s} | {'+delta_n pk':>11s} | {'k_pk1':>6s} | {'IR(+dn)':>8s}")
ps_list, g_pos = [], []
ps_005 = pc0_000 = pc1_000 = None
for gmin in [0.500, 0.200, 0.100, 0.050, 0.010, 0.005, 0.000]:
    B_v = np.e * (1.0 - gmin)
    ps, pc0, pc1 = solve_pert_models(gmin, k_pert)
    i0, i1 = int(np.argmax(pc0)), int(np.argmax(pc1))
    ps_str = f"{float(np.max(ps)):12.3e}" if ps is not None else "    singular"
    print(f"{gmin:6.3f} | {B_v:7.4f} | {ps_str} | {pc0[i0]:10.4f} | {k_pert[i0]:6.3f} | {pc1[i1]:11.4f} | {k_pert[i1]:6.3f} | {pc1[0]:8.5f}")
    if ps is not None: ps_list.append(float(np.max(ps))); g_pos.append(gmin)
    if gmin == 0.005: ps_005 = float(np.max(ps))
    if gmin == 0.000: pc0_000 = float(pc0[i0]); pc1_000 = float(pc1[i1])
m_fit = np.array(g_pos) <= 0.10
sl_st, int_st = np.polyfit(np.log(np.array(g_pos)[m_fit]), np.log(np.array(ps_list)[m_fit]), 1)
print(f"Static V_eff power-law fit (g<=0.1): P_static/P_SR ~ {np.exp(int_st):.3f} * g_min^({sl_st:.3f})")
check("Part3b: Causal linear variants finite (<70) at g=0 vs static >3.5e7 at g=0.005",
      pc0_000 < 7.2 and 60.0 < pc1_000 < 70.0 and ps_005 > 3.5e7,
      f"static(0.005)={ps_005:.3e}, fixed-n(0)={pc0_000:.4f}, +delta_n(0)={pc1_000:.4f}")

# ------------------------------------------------------------------------------
# 4. Bare 1-loop Schwinger-Keldysh rescattering ceiling
# ------------------------------------------------------------------------------
print("\n--- PART 4: BARE 1-LOOP SCHWINGER-KELDYSH RESCATTERING CEILING ---")
x_g = np.linspace(0.05, 12.0, 2400); si_g, _ = sici(x_g)
F_vals = (si_g - np.sin(x_g))**2 / x_g**3
F_IR_max = float(np.max(F_vals)); x_F_pk = float(x_g[int(np.argmax(F_vals))])
def bare_PR_resc(lam, Delta_R):
    return ((1.0 + 2.0**(-1.5)) / (8.0 * np.pi**5)) * np.sqrt(2.0 * np.pi * Delta_R) * (lam**1.75) * F_IR_max
pr_turn_ref = bare_PR_resc(lam_turn_ref, 3.0e-5)
pr_turn_pta = bare_PR_resc(lam_turn_pta, DR_pta)
pr_turn_lisa = bare_PR_resc(lam_turn_lisa, DR_lisa)
print(f"F_IR_max={F_IR_max:.6f} at x_pk={x_F_pk:.4f} | ref={pr_turn_ref:.4e}, PTA={pr_turn_pta:.4e}, LISA={pr_turn_lisa:.4e}")
check("Part4: Bare turnaround rescattering <= 1.1e-4",
      pr_turn_ref < 1.1e-4 and pr_turn_pta < 1.1e-4 and pr_turn_lisa < 1.1e-4,
      f"ref={pr_turn_ref:.3e}, PTA={pr_turn_pta:.3e}, LISA={pr_turn_lisa:.3e}")

# ------------------------------------------------------------------------------
# 5. Part (b): Exact 1/4!-norm 1-loop RG + Coupled Real-Time Hartree (lam <= 15.5)
#    Strong-coupling lam >= 30 explicitly outside EFT/Hartree control (OPEN)
# ------------------------------------------------------------------------------
print("\n--- PART 5a: EXACT 1/4!-NORM 1-LOOP RG & 2PI SUNSET CUTOFF ---")
sym_err = max(max(abs(6.0*beta_4fact(2.5/6.0, 2.5, 2.5, N)[0] - ((N+9)/3.0)*2.5**2/(16*np.pi**2)),
                  abs(beta_4fact(2.5/6.0, 2.5, 2.5, N)[1] - ((N+9)/3.0)*2.5**2/(16*np.pi**2)),
                  abs(beta_4fact(2.5/6.0, 2.5, 2.5, N)[2] - ((N+9)/3.0)*2.5**2/(16*np.pi**2))) for N in [1, 4, 8])
check("Part5a: Exact 4!-norm beta functions pass O(N_chi+1) symmetry check", sym_err < 1e-14, f"max_err={sym_err:.2e}")

print(f"{'lambda':>7s} | {'lc_RG(4!)':>9s} | {'LP/mu0':>10s} | {'G_2PI/H':>9s} | {'Regime'}")
lp_map, g2pi_map = {}, {}
for L in [1.0, 5.0, 10.0, 12.359, 14.565, 14.94, 15.5, 30.0, 100.0, 612.0]:
    lc_4f = 3.0 * L**2 / (4.0 * np.pi**2)
    _, _, lp = rg_lp_exact(L)
    kH = (np.sqrt(L) / (2.0 * np.pi * 3.0e-5))**0.5
    g2pi = (lc_4f**2 / (256.0 * np.pi)) * (1.0 / (2.0 * np.pi)**3) * kH
    lp_map[L] = lp; g2pi_map[L] = g2pi
    reg = "CONTROLLED" if (lp >= 2.8 and g2pi < 0.3) else "OPEN (non-perturbative)"
    print(f"{L:7.3f} | {lc_4f:9.3f} | {lp:10.4g} | {g2pi:9.3e} | {reg}")

check("Part5a: Cutoff diagnostics separate controlled (lam<=15.5) vs open (lam>=30)",
      lp_map[15.5] > 2.8 and g2pi_map[15.5] < 0.3 and lp_map[30.0] < 1.8 and g2pi_map[30.0] > 3.5,
      f"LP(14.94)={lp_map[14.94]:.3f}, LP(30)={lp_map[30.0]:.3f}, G/H(30)={g2pi_map[30.0]:.2f}, LP(612)={lp_map[612.0]:.3f}")

print("\n--- PART 5b: COUPLED REAL-TIME HARTREE + INFLATON ODE (CONTROLLED lam <= 15.5) ---")
def hartree_eq_bound(lc_4f):
    def Ig(y):
        v, _ = quad(lambda q: q**2 * np.exp(-np.pi*q**2) / np.sqrt(q**2 + y), 0.0, 8.0)
        return np.exp(-np.pi*y) * v / (2.0 * np.pi**2)
    yh = 1.0
    while yh - 0.5 * lc_4f * Ig(yh) < 0: yh *= 2.0
    y = brentq(lambda y_: y_ - 0.5 * lc_4f * Ig(y_), 0.0, yh, xtol=1e-12)
    return float(np.exp(-np.pi * y))

print(f"{'lambda':>7s} | {'g_bare':>8s} | {'g_Hart':>8s} | {'dg_min':>8s} | {'RT nH/n0':>8s} | {'eq e^-py':>8s} | {'PR_H/PR_0':>9s}")
h_rows = {}
for L in [5.0, 10.0, 12.359, 14.565, 14.94, 15.5]:
    lc_4f = 3.0 * L**2 / (4.0 * np.pi**2)
    gb, _, r0 = run_coupled_ode(L, 3.0e-5, N_k=60, lc_4f=0.0)
    gH, _, rH = run_coupled_ode(L, 3.0e-5, N_k=60, lc_4f=lc_4f)
    eq_b = hartree_eq_bound(lc_4f)
    h_rows[L] = (gb, gH, rH/r0, eq_b)
    print(f"{L:7.3f} | {gb:+8.5f} | {gH:+8.5f} | {gH-gb:+8.5f} | {rH/r0:8.4f} | {eq_b:8.4f} | {(rH/r0)**2:9.4f}")

lam_turn_H = brentq(lambda L: run_coupled_ode(L, 3.0e-5, 60, 3.0*L**2/(4.0*np.pi**2))[0], 14.5, 16.5, xtol=1e-3)
gH_ref = h_rows[14.565][1]
_, pc0_H, pc1_H = solve_pert_models(gH_ref, k_pert)
pr_H_ref = (h_rows[14.565][2]**2) * pr_turn_ref
print(f"Shifted Hartree turnaround (DR=3.0e-5): lam_turn_H = {lam_turn_H:.4f} (vs bare {lam_turn_ref:.4f}, shift = +{lam_turn_H-lam_turn_ref:.4f})")
print(f"At bare turnaround lam=14.565 (g_Hart={gH_ref:.5f}): fixed-n pk={float(np.max(pc0_H)):.4f} (vs 7.0191), +dn pk={float(np.max(pc1_H)):.4f} (vs 65.1814), PR_resc^H={pr_H_ref:.4e} (vs {pr_turn_ref:.4e})")
check("Part5b: Coupled real-time Hartree shifts turnaround upward & is milder than static q=0 bound",
      lam_turn_H > lam_turn_ref + 0.5 and all(h_rows[L][1] > h_rows[L][0] and h_rows[L][2] > h_rows[L][3] for L in [5.0, 10.0, 14.565, 14.94, 15.5]),
      f"lam_turn_H={lam_turn_H:.3f}, g(14.565): {h_rows[14.565][0]:+.4f}->{h_rows[14.565][1]:+.4f}, nH/n0={h_rows[14.565][2]:.4f} > eq={h_rows[14.565][3]:.4f}")

# ------------------------------------------------------------------------------
# 6. Localized Tachyonic-Window Escape (aligned with PC-15574 PBH-safe benchmarks)
# ------------------------------------------------------------------------------
print("\n--- PART 6: LOCALIZED TACHYONIC-WINDOW ESCAPE (LISA Delta_R_SR = 2.0e-5) ---")
def eval_tachyonic(lam, M_tach, Delta_R_SR=2.0e-5):
    tau_w = 2.0 * np.pi * Delta_R_SR * M_tach / np.sqrt(lam)
    tau0, tau1 = -4.5 * tau_w, 4.5 * tau_w
    k_grid = np.geomspace(0.05, 30.0, 55); beta2 = np.zeros_like(k_grid); w_err_max = 0.0
    for i, k in enumerate(k_grid):
        M2_0 = (M_tach / tau_w)**2 * tau0**2 - M_tach**2
        w0 = np.sqrt(k**2*np.exp(-2*tau0) + M2_0 - 2.25)
        wp0 = (-2*k**2*np.exp(-2*tau0) + 2*(M_tach/tau_w)**2*tau0)/(2*w0)
        V0 = 1.0/np.sqrt(2*w0); Vp0 = (-0.5*wp0/w0 - 1j*w0)*V0
        sol = solve_ivp(lambda t, y: [y[2], y[3], -(k**2*np.exp(-2*t)+(M_tach/tau_w)**2*t**2-M_tach**2-2.25)*y[0],
                                      -(k**2*np.exp(-2*t)+(M_tach/tau_w)**2*t**2-M_tach**2-2.25)*y[1]],
                        [tau0, tau1], [V0.real, V0.imag, Vp0.real, Vp0.imag], method='DOP853', rtol=1e-8, atol=1e-10)
        Vr, Vi, Vpr, Vpi = sol.y[:, -1]
        w_err_max = max(w_err_max, abs(2*(Vr*Vpi - Vi*Vpr) + 1.0))
        w1 = np.sqrt(k**2*np.exp(-2*tau1) + (M_tach/tau_w)**2*tau1**2 - M_tach**2 - 2.25)
        beta2[i] = max(0.0, 0.5*((Vpr**2+Vpi**2)/w1 + w1*(Vr**2+Vi**2)) - 0.5)
    lnk = np.log(k_grid)
    n_H3 = float(np.trapezoid((k_grid**3/(2*np.pi**2))*beta2, lnk))
    I_r = float(np.trapezoid((k_grid**3/(2*np.pi**2))*beta2*(1.0+beta2), lnk))
    B_N1 = np.sqrt(lam)*(2*np.pi*Delta_R_SR)*n_H3/3.0
    PR_env = (1.0/np.pi**2)*(2*np.pi*Delta_R_SR)**2*lam*F_IR_max*I_r
    return tau_w, 2.0*tau_w, float(np.max(beta2)), n_H3, B_N1, PR_env, w_err_max

print(f"{'lambda':>8s} | {'M_tach':>6s} | {'xi':>5s} | {'tau_w':>6s} | {'dN_full':>7s} | {'max|b|^2':>9s} | {'B(N=1)':>9s} | {'PR_env':>9s} | {'W_err':>8s} | {'Note'}")
bm_5491 = None
for lam_t, Mt, note in [
    (5.0e-7, 5.447, "PBH-safe N=8 (PC-15574)"),
    (5.0e-7, 5.466, "PBH-safe N=4 (PC-15574)"),
    (5.0e-7, 5.481, "PBH-safe N=2 (PC-15574)"),
    (5.0e-7, 5.491, "PBH-safe N=1 (PC-15574)"),
    (5.0e-7, 5.600, "overprod. PBHs for N=1"),
    (1.0e-6, 6.200, "scan"),
    (1.0e-5, 9.500, "scan"),
]:
    tw, df, bm, nH3, B1, PRe, we = eval_tachyonic(lam_t, Mt, 2.0e-5)
    print(f"{lam_t:8.1e} | {Mt:6.3f} | {Mt**2/12:5.3f} | {tw:6.4f} | {df:7.4f} | {bm:9.3e} | {B1:9.3e} | {PRe:9.3e} | {we:8.2e} | {note}")
    if (lam_t, Mt) == (5.0e-7, 5.491): bm_5491 = (tw, df, bm, nH3, B1, PRe, we)

_, _, _, _, _, phi_cmb_l, phi_star_l, H_star_l, m_inf_l = alpha_attractor_point(1.0/6.0, 55.0, 23.27)
M_l = 1.0; phi_end_l = 0.5*np.arccosh(3.0)
stab_cmb = 5.0e-7*(phi_cmb_l - phi_star_l)**2/H_star_l**2
stab_end = 5.0e-7*(phi_star_l - phi_end_l)**2/H_star_l**2
print(f"Global stability (lam=5e-7, M_tach=5.491, M_tach^2={5.491**2:.2f}): CMB={stab_cmb:.3e}, end={stab_end:.3e}")
check("Part6: PBH-safe tachyonic benchmark (lam=5e-7, M_tach=5.491) verified & globally stable",
      bm_5491[4] < 0.1 and bm_5491[6] < 1e-5 and stab_cmb > 1e3 and stab_end > 1e3,
      f"B={bm_5491[4]:.4f}, PR_env={bm_5491[5]:.3e}, W_err={bm_5491[6]:.2e}, CMB={stab_cmb:.2e}, end={stab_end:.2e}")

print("=" * 92)
print(f"SUMMARY: {checks_passed}/{checks_total} CHECKS PASSED in {time.time()-t_start:.2f}s (EXIT=0)")
print("=" * 92)
sys.exit(0)
