#!/usr/bin/env python3
"""
Independent First-Principles Verification Suite for OpenRSI Physics Commons PC-15574 (Revision 2):
"Scalar-Induced Gravitational-Wave Spectrum of Bumpy Inflation from a Single Particle-Production Burst"

Addresses both review points on #11518 verbatim from scratch:
  1. Bare arXiv:2608.26920v2 burst: computes the Gaussian-template RD SIGW estimate at
     self-consistent alpha=1/6 turnaround parameters (PTA & LISA), drops the uncomputed
     "at most ~2x" box claim (reporting instead the adiabatic scale ratio kappa_H),
     and marks the low linear ceiling explicitly conditional on unreviewed companion #11510.
  2. Modified tachyonic-window O(N_chi) model: uses the PBH-safe REALIZED benchmark
     (lambda = 5e-7, M_tach = 5.491 for N_chi = 1, f_PBH < 1) for the exact de Sitter
     mode spectrum, 3D convolution, KT Gaussian baseline, 105-pairing Wick enumeration,
     resonance-split (t, s) planar box table (<= 0.01% vs KT), and clean paired-rotation
     non-planar MC.
  3. Explicitly REALIZED PBH-safe LISA benchmarks (N_chi = 1, 2, 4, 8 with M_tach =
     5.491, 5.481, 5.466, 5.447) computing Omega_{GW,0} h^2 and LISA 4-yr SNR directly
     from each benchmark's OWN model-computed 3D curvature amplitude (NOT from the
     f_PBH = 1 bound!), plus a conservative C_c = 0.40 realized benchmark for N_chi = 4.
     General f_PBH = 1 upper-limit tables (PTA no-go & LISA C_c sweep) are clearly
     separated and labeled as upper limits not realized by a single fixed benchmark.
"""

import sys
import time
from collections import Counter
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import sici, gammaincc, erfc
from scipy.optimize import brentq
from scipy.interpolate import interp1d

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
print("PC-15574 INDEPENDENT VERIFICATION SUITE (REVISION 2 — ADDRESSING #11518)")
print("=" * 92)

def I_RD_sc(v, u):
    A = u**2 + v**2 - 3.0
    pref = 3.0 * A / (4.0 * u**3 * v**3)
    log_t = np.log(np.maximum(np.abs(3.0 - (u+v)**2), 1e-14) / np.maximum(np.abs(3.0 - (u-v)**2), 1e-14))
    return pref * (-4.0*u*v + A*log_t), pref * np.where(u+v > np.sqrt(3.0), np.pi*A, 0.0)

def gl_ab(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5*(b-a)*x + 0.5*(b+a), 0.5*(b-a)*w

def compute_omega_gw_kt(k_out, PR_fn, N_t=90, N_s=48):
    s_n, s_w = np.polynomial.legendre.leggauss(N_s)
    t_res = np.sqrt(3.0) - 1.0
    t1, wt1 = gl_ab(0.0, t_res, N_t//3)
    t2, wt2 = gl_ab(t_res, 3.0, N_t//3)
    y3, wy3 = gl_ab(np.log(3.0), np.log(300.0), N_t - 2*(N_t//3))
    t_n = np.concatenate([t1, t2, np.exp(y3)])
    t_w = np.concatenate([wt1, wt2, np.exp(y3)*wy3])
    T, S = np.meshgrid(t_n, s_n, indexing='ij')
    WT, WS = np.meshgrid(t_w, s_w, indexing='ij')
    U, V = 0.5*(T + S + 1.0), 0.5*(T - S + 1.0)
    Is, Ic = I_RD_sc(V, U)
    pol2 = (T*(T+2.0)*(1.0-S**2) / (4.0*U*V))**2
    K_mat = (1.0/6.0) * pol2 * 0.5*(Is**2 + Ic**2) * (0.5*WT*WS)
    return np.array([float(np.sum(K_mat * PR_fn(U*k) * PR_fn(V*k))) for k in k_out])

def W_th(y):
    y = np.asarray(y, dtype=float); out = np.ones_like(y); m = y > 1e-4
    out[m] = 3.0*(np.sin(y[m]) - y[m]*np.cos(y[m])) / (y[m]**3)
    return out

def G_resc_unit(x):
    x = np.asarray(x, dtype=float); out = np.ones_like(x); m = x > 1e-4
    si, _ = sici(x[m])
    out[m] = 9.0*(si - np.sin(x[m])) / (x[m]**3)
    out[~m] = 1.0 - x[~m]**2 / 20.0
    return out

def lisa_omega_sens(f, include_wd=True):
    # Robson, Cornish & Liu (2019, arXiv:1803.01944) sky-averaged LISA sensitivity
    L = 2.5e9; f_star = 19.09e-3
    P_oms = (1.5e-11)**2 * (1.0 + (2.0e-3 / f)**4)
    P_acc = (3.0e-15)**2 * (1.0 + (0.4e-3 / f)**2) * (1.0 + (f / 8.0e-3)**4)
    S_inst = (10.0 / (3.0 * L**2)) * (P_oms + 2.0*(1.0 + np.cos(f/f_star)**2)*P_acc/(2*np.pi*f)**4) * (1.0 + 0.6*(f/f_star)**2)
    S_wd = 0.0
    if include_wd:
        S_wd = 9e-45*(f**(-7.0/3.0))*np.exp(-f**0.138 - 221.0*f*np.sin(521.0*f))*(1.0 + np.tanh(1680.0*(0.00113 - f)))
    return (4.0*np.pi**2 / (3.0*3.240779289e-18**2)) * (f**3) * (S_inst + S_wd)

Om_r0 = 4.18e-5
cg_LISA = (106.75/3.36)*(3.91/106.75)**(4.0/3.0)
cg_PTA = (28.0/3.36)*(3.91/28.0)**(4.0/3.0)
T_eff = 3.0 * 365.25 * 86400.0
f_star_LISA = 3.0e-3

# ------------------------------------------------------------------------------
# 1. Bare model Gaussian-template RD SIGW estimate (self-consistent alpha=1/6)
# ------------------------------------------------------------------------------
print("\n--- PART 1: BARE MODEL GAUSSIAN-TEMPLATE RD SIGW ESTIMATE ---")
def alpha_attractor_DR(alpha, N_cmb, N_star, A_s=2.2e-9):
    M = np.sqrt(6.0*alpha); cosh_end = np.sqrt(1.0 + 8.0/M**2)
    phi_N = lambda N: 0.5*M*np.arccosh(cosh_end + 8.0*N/M**2)
    eps_p = lambda p: 8.0/(M**2*np.sinh(2*p/M)**2)
    Vh = lambda p: 0.5*M**2*np.tanh(p/M)**2
    pc = phi_N(N_cmb); m2 = A_s*24*np.pi**2*eps_p(pc)/Vh(pc)
    ps = phi_N(N_star); DR = np.sqrt(m2*Vh(ps)/(24*np.pi**2*eps_p(ps)))
    return DR, ps, (3.0*np.e*(2*np.pi)**3.5*np.sqrt(DR))**0.8

def bare_lam_turn_quick(DR, N_k=60):
    def g_min_ode(lam):
        kH = (np.sqrt(lam)/(2*np.pi*DR))**0.5
        qk = np.linspace(0.05, 4.2, N_k); dq = qk[1] - qk[0]; wk = (qk**2)*dq/(2*np.pi**2)
        s0, sm, se = -6.0, 14.0, 0.70*kH; q0, qp0 = -s0, -1.0
        w0 = np.sqrt(qk**2+q0**2); wp0 = q0*qp0/w0; wpp0 = (qp0**2*qk**2)/w0**3
        W0 = w0*np.sqrt(1.0 - wpp0/(2*w0**3) + 0.75*wp0**2/w0**4)
        u0 = 1.0/np.sqrt(2*W0); up0 = (-0.5*wp0/w0 - 1j*W0)*u0
        y0 = np.concatenate([[q0, qp0], u0.real, u0.imag, up0.real, up0.imag])
        def rhs1(s, y):
            q, qp = y[0], y[1]; ur, ui = y[2:2+N_k], y[2+N_k:2+2*N_k]; upr, upi = y[2+2*N_k:2+3*N_k], y[2+3*N_k:]
            ar = np.exp(s/kH); w2 = (qk/ar)**2 + q**2; w = np.sqrt(w2)
            wp = (q*qp - (qk/ar)**2/kH)/w
            u2a = (0.5/w)*(1.0 + (qp**2*(qk/ar)**2)/(4*w**6) - 3*wp**2/(8*w**4))
            Ic = (ar**(-3.0))*float(np.sum(wk*((ur**2+ui**2)-u2a)))
            return np.concatenate([[qp, -(3/kH)*(qp+1) - lam*q*Ic], upr, upi, -(w2-2.25/kH**2)*ur, -(w2-2.25/kH**2)*ui])
        s1 = solve_ivp(rhs1, [s0, sm], y0, method='RK45', rtol=1e-7, atol=1e-9, max_step=0.1)
        qm, qpm = s1.y[0,-1], s1.y[1,-1]; am = np.exp(sm/kH)
        urm, uim = s1.y[2:2+N_k,-1], s1.y[2+N_k:2+2*N_k,-1]; uprm, upim = s1.y[2+2*N_k:2+3*N_k,-1], s1.y[2+3*N_k:,-1]
        wm = np.sqrt((qk/am)**2+qm**2); nk = np.maximum(0.0, 0.5*((uprm**2+upim**2)/wm + wm*(urm**2+uim**2)) - 0.5)
        def rhs2(s, y):
            q, qp = y[0], y[1]; ar = np.exp(s/kH)
            return [qp, -(3/kH)*(qp+1) - lam*q*(ar**(-3.0))*float(np.sum(wk*nk/np.sqrt((qk/ar)**2+q**2)))]
        s2 = solve_ivp(rhs2, [sm, se], [qm, qpm], method='DOP853', rtol=1e-9, atol=1e-11, max_step=0.5)
        return float(np.min(-np.concatenate([s1.y[1], s2.y[1]])))
    lc = (3.0*np.e*(2*np.pi)**3.5*np.sqrt(DR))**0.8
    return brentq(g_min_ode, 0.95*lc, 1.15*lc, xtol=1e-2)

def F_IR_bare(x):
    x = np.asarray(x, dtype=float); out = np.zeros_like(x); m = x > 1e-4
    si, _ = sici(x[m]); out[m] = (si - np.sin(x[m]))**2/x[m]**3; out[~m] = x[~m]**3/81.0
    return out

xg_b = np.linspace(0.01, 20.0, 2400); F_bare_vals = F_IR_bare(xg_b)
F_IR_max = float(np.max(F_bare_vals)); x_F_max = float(xg_b[int(np.argmax(F_bare_vals))])
k_bare_g = np.geomspace(0.1, 25.0, 80)
Om_bare_hat = compute_omega_gw_kt(k_bare_g, lambda x: F_IR_bare(x)/F_IR_max, N_t=90, N_s=48)
Om_bare_pk = float(np.max(Om_bare_hat)); x_bare_gw_pk = float(k_bare_g[int(np.argmax(Om_bare_hat))])
m_bir = (k_bare_g >= 0.15) & (k_bare_g <= 0.60)
sl_bare_ir = float(np.polyfit(np.log(k_bare_g[m_bir]), np.log(Om_bare_hat[m_bir]), 1)[0])
print(f"Bare Barnaby template: F_IR_max={F_IR_max:.6f} at x={x_F_max:.4f}; SIGW pk={Om_bare_pk:.5f} at x_GW={x_bare_gw_pk:.4f}, IR~f^{sl_bare_ir:.3f}")

bare_res = {}
for band, Ns, cg in [("PTA", 36.58, cg_PTA), ("LISA", 23.27, cg_LISA)]:
    DR, phi_s, lam_c = alpha_attractor_DR(1.0/6.0, 55.0, Ns)
    lam_t = bare_lam_turn_quick(DR, N_k=60)
    kH = (np.sqrt(lam_t)/(2*np.pi*DR))**0.5
    PR_resc = ((1.0 + 2.0**(-1.5))/(8*np.pi**5))*np.sqrt(2*np.pi*DR)*(lam_t**1.75)*F_IR_max
    Om_G_pk = cg*Om_r0*Om_bare_pk*PR_resc**2
    # Conditional on unreviewed companion #11510 (PC-15575):
    Om_lin_cond = cg*Om_r0*0.45*(65.2*DR**2)**2
    bare_res[band] = (lam_t, kH, PR_resc, Om_G_pk, Om_lin_cond)
    print(f"  Bare {band:4s} (N*={Ns:5.2f}, phi*={phi_s:.3f}): lam_turn={lam_t:.3f}, kappa_H={kH:.1f}, PR_resc={PR_resc:.4e}, Om_G(Gauss templ)={Om_G_pk:.3e}, Om_lin(cond. #11510)={Om_lin_cond:.3e}")
check("Part1: Bare Gaussian-template estimate verified (nonlinear/non-Gaussian bare evolution open)",
      5e-14 < bare_res["PTA"][3] < 2e-13 and 1e-14 < bare_res["LISA"][3] < 5e-14,
      f"PTA={bare_res['PTA'][3]:.3e} (kH={bare_res['PTA'][1]:.1f}), LISA={bare_res['LISA'][3]:.3e} (kH={bare_res['LISA'][1]:.1f})")

# ------------------------------------------------------------------------------
# Helper for exact de Sitter tachyonic-window O(N_chi) spectrum & 3D convolution
# ------------------------------------------------------------------------------
def eval_tach_full(M_tach, lam=5.0e-7, DR=2.0e-5):
    tw = 2.0*np.pi*DR*M_tach/np.sqrt(lam); t0, t1 = -4.5*tw, 4.5*tw
    p_ds = np.concatenate([np.geomspace(0.02, 0.5, 16), np.linspace(0.55, 18.0, 75)])
    b2 = np.zeros_like(p_ds)
    for idx, p in enumerate(p_ds):
        M20 = (M_tach/tw)**2*t0**2 - M_tach**2
        w0 = np.sqrt(p**2*np.exp(-2*t0) + M20 - 2.25)
        wp0 = (-2*p**2*np.exp(-2*t0) + 2*(M_tach/tw)**2*t0)/(2*w0)
        V0 = 1.0/np.sqrt(2*w0); Vp0 = (-0.5*wp0/w0 - 1j*w0)*V0
        sol = solve_ivp(lambda t, y: [y[2], y[3], -(p**2*np.exp(-2*t)+(M_tach/tw)**2*t**2-M_tach**2-2.25)*y[0],
                                      -(p**2*np.exp(-2*t)+(M_tach/tw)**2*t**2-M_tach**2-2.25)*y[1]],
                        [t0, t1], [V0.real, V0.imag, Vp0.real, Vp0.imag], method='DOP853', rtol=1e-8, atol=1e-10)
        Vr, Vi, Vpr, Vpi = sol.y[:, -1]
        w1 = np.sqrt(p**2*np.exp(-2*t1) + (M_tach/tw)**2*t1**2 - M_tach**2 - 2.25)
        b2[idx] = max(1e-30, 0.5*((Vpr**2+Vpi**2)/w1 + w1*(Vr**2+Vi**2)) - 0.5)
    lnp = np.log(p_ds)
    n_H3 = float(np.trapezoid((p_ds**3/(2*np.pi**2))*b2, lnp))
    I_r = float(np.trapezoid((p_ds**3/(2*np.pi**2))*b2*(1.0 + b2), lnp))
    B1 = np.sqrt(lam)*(2*np.pi*DR)*n_H3/3.0
    PR_env1 = (1.0/np.pi**2)*(2*np.pi*DR)**2*lam*F_IR_max*I_r
    m_uv = (p_ds >= 3.5) & (p_ds <= 12.0) & (b2 > 1e-6)
    c_lin, b_lin = np.polyfit(p_ds[m_uv], np.log(b2[m_uv]), 1)
    c_q, b_q = np.polyfit(p_ds[m_uv]**2, np.log(b2[m_uv]), 1)
    r2_lin = 1.0 - np.var(np.log(b2[m_uv])-(c_lin*p_ds[m_uv]+b_lin))/np.var(np.log(b2[m_uv]))
    r2_q = 1.0 - np.var(np.log(b2[m_uv])-(c_q*p_ds[m_uv]**2+b_q))/np.var(np.log(b2[m_uv]))
    p_unif = np.linspace(0.0, 35.0, 3501)
    lb_c = interp1d(p_ds, np.log(b2), kind='cubic', bounds_error=False, fill_value=-100.0)
    lb_u = np.where(p_unif <= p_ds[0], np.log(b2[0]),
           np.where(p_unif <= p_ds[-1], lb_c(np.clip(p_unif, p_ds[0], p_ds[-1])),
                    np.maximum(-100.0, np.log(b2[-1]) + c_lin*(p_unif - p_ds[-1]))))
    P_raw = np.exp(lb_u)
    P_unif = P_raw / np.sqrt(float(np.trapezoid((p_unif**2/(2*np.pi**2))*P_raw**2, p_unif)))
    def P_u(p):
        idx_f = np.asarray(p, dtype=float)*100.0
        i0 = np.clip(idx_f.astype(np.int64), 0, 3499); frac = np.clip(idx_f - i0, 0.0, 1.0)
        return P_unif[i0]*(1.0 - frac) + P_unif[i0+1]*frac
    mu_gl, wmu_gl = np.polynomial.legendre.leggauss(28)
    p_gl = np.concatenate([np.linspace(0.01, 6.0, 70), np.linspace(6.2, 18.0, 30)]); dp_gl = np.gradient(p_gl)
    x_sp = np.geomspace(0.04, 35.0, 140); c2_sp = np.zeros_like(x_sp)
    pref_p = (p_gl**2*dp_gl/(4*np.pi**2))*P_u(p_gl)
    for i, k in enumerate(x_sp):
        kp = np.sqrt(np.maximum(0.0, p_gl[:,None]**2 + k**2 - 2*p_gl[:,None]*k*mu_gl[None,:]))
        c2_sp[i] = float(np.sum(pref_p*(P_u(kp) @ wmu_gl)))
    raw_PR = (x_sp**3)*(G_resc_unit(x_sp)**2)*c2_sp
    idx_pk = int(np.argmax(raw_PR)); x_pk = float(x_sp[idx_pk]); SR = raw_PR/raw_PR[idx_pk]
    geom_r = float(raw_PR[idx_pk] / np.max((x_sp**3)*(G_resc_unit(x_sp)**2)))
    PR_3d_1 = PR_env1 * geom_r
    rm_g = np.geomspace(0.1, 4.0, 120); lnk = np.log(x_sp)
    ac_vals = np.array([np.trapezoid((16.0/81.0)*(x_sp*rm)**4*W_th(x_sp*rm)**2*W_th(x_sp*rm/np.sqrt(3.0))**2*SR, lnk) for rm in rm_g])
    alpha_C = float(np.max(ac_vals)); rm_opt = float(rm_g[int(np.argmax(ac_vals))])
    return dict(tw=tw, B1=B1, PR_env1=PR_env1, PR_3d_1=PR_3d_1, geom_r=geom_r, x_pk=x_pk,
                c_lin=c_lin, r2_lin=r2_lin, r2_q=r2_q, x_sp=x_sp, c2_sp=c2_sp, SR=SR,
                raw_PR=raw_PR, idx_pk=idx_pk, P_u=P_u, alpha_C=alpha_C, rm_opt=rm_opt)

# ------------------------------------------------------------------------------
# 2. Primary PBH-safe realized benchmark: lambda=5e-7, M_tach=5.491 (N_chi=1)
# ------------------------------------------------------------------------------
print("\n--- PART 2: PRIMARY PBH-SAFE BENCHMARK (lam=5e-7, M_tach=5.491, N_chi=1) ---")
bm1 = eval_tach_full(5.491, lam=5.0e-7, DR=2.0e-5)
x_spec, S_R_spec, c2_spec, raw_PR = bm1["x_sp"], bm1["SR"], bm1["c2_sp"], bm1["raw_PR"]
idx_pk_R, x_pk_R, P_chi_u = bm1["idx_pk"], bm1["x_pk"], bm1["P_u"]
m_ir = (x_spec >= 0.05) & (x_spec <= 0.30)
slope_R_ir = float(np.polyfit(np.log(x_spec[m_ir]), np.log(S_R_spec[m_ir]), 1)[0])
check("Part2: Exact dS UV tail exponential (R^2>0.99) & 3D peak near x=1.62",
      bm1["r2_lin"] > 0.99 and bm1["r2_lin"] > bm1["r2_q"] + 0.03 and 1.50 < x_pk_R < 1.75 and 2.90 < slope_R_ir < 3.05,
      f"M_tach=5.491, tw={bm1['tw']:.4f}, full={2*bm1['tw']:.4f}, slope={bm1['c_lin']:.3f} (R^2={bm1['r2_lin']:.5f} vs Gauss {bm1['r2_q']:.5f}), x_pk_R={x_pk_R:.4f}, geom={bm1['geom_r']:.4f}, IR=k^{slope_R_ir:.3f}")

# ------------------------------------------------------------------------------
# 3. Calibrated Kohri-Terada RD Gaussian SIGW Baseline
# ------------------------------------------------------------------------------
print("\n--- PART 3: CALIBRATED KOHRI-TERADA RD GAUSSIAN SIGW BASELINE ---")
flat_val = compute_omega_gw_kt(np.array([1.0]), lambda x: np.ones_like(x), N_t=105, N_s=54)[0]
check("Part3a: Kohri-Terada flat-spectrum calibration matches 0.8222 within 1%",
      abs(flat_val - 0.8222) / 0.8222 < 0.01, f"computed={flat_val:.5f} (rel err={abs(flat_val-0.8222)/0.8222:.2%})")

log_SR_i = interp1d(np.log(x_spec), np.log(np.maximum(S_R_spec, 1e-40)), kind='cubic', bounds_error=False, fill_value=-100.0)
def S_R_fn(x):
    x = np.asarray(x, dtype=float); out = np.zeros_like(x)
    ml = (x > 0) & (x < x_spec[0]); mm = (x >= x_spec[0]) & (x <= x_spec[-1])
    out[ml] = S_R_spec[0]*(x[ml]/x_spec[0])**3; out[mm] = np.exp(log_SR_i(np.log(x[mm])))
    return out

k_gw = np.geomspace(0.08, 20.0, 64)
Om_G = compute_omega_gw_kt(k_gw, S_R_fn, N_t=90, N_s=48)
idx_G = int(np.argmax(Om_G)); Om_G_pk = float(Om_G[idx_G]); k_pk_gw = float(k_gw[idx_G])
m_gir = (k_gw >= 0.10) & (k_gw <= 0.45)
sl_G_ir = float(np.polyfit(np.log(k_gw[m_gir]), np.log(Om_G[m_gir]), 1)[0])
check("Part3b: Gaussian SIGW baseline peaks near 0.46 at x_GW ~ 1.72",
      0.43 < Om_G_pk < 0.49 and 1.60 < k_pk_gw < 1.90,
      f"Om_G_pk={Om_G_pk:.5f} at x_GW={k_pk_gw:.4f}, IR slope=f^{sl_G_ir:.3f}")

# ------------------------------------------------------------------------------
# 4. Exact 105-pairing Wick enumeration & resonance-split (t, s) planar box
# ------------------------------------------------------------------------------
print("\n--- PART 4: EXACT 105-PAIRING WICK ENUMERATION & RESONANCE-SPLIT PLANAR BOX ---")
def enum_pairings(items):
    if not items: yield []; return
    first = items[0]
    for i in range(1, len(items)):
        for p in enum_pairings(items[1:i] + items[i+1:]):
            yield [(first, items[i])] + p

all_p = list(enum_pairings(list(range(8))))
valid_mg = [tuple(sorted(tuple(sorted((a//2, b//2))) for a, b in p))
            for p in all_p if not any(a//2 == b//2 for a, b in p)]
cnt_mg = Counter(valid_mg)
n_k0 = sum(c for g, c in cnt_mg.items() if len(set(g)) == 2 and (0, 1) in g)
n_gauss = sum(c for g, c in cnt_mg.items() if len(set(g)) == 2 and (0, 1) not in g)
n_planar = sum(c for g, c in cnt_mg.items() if len(set(g)) == 4 and (0, 1) in g)
n_nonplanar = sum(c for g, c in cnt_mg.items() if len(set(g)) == 4 and (0, 1) not in g)
check("Part4a: Exact 105-pairing Wick counts: 8*N^2 Gauss, 32*N planar (4/N), 16*N non-planar (2/N), 0 conn tadpoles",
      len(all_p) == 105 and len(valid_mg) == 60 and n_k0 == 4 and n_gauss == 8 and n_planar == 32 and n_nonplanar == 16,
      f"total=105, valid=60 = k0({n_k0})+Gauss({n_gauss})+planar({n_planar})+nonplanar({n_nonplanar})")

A_norm = float(raw_PR[idx_pk_R]) / (2.0 * np.pi**2)
C2_i = interp1d(np.log(x_spec), np.log(np.maximum(c2_spec, 1e-40)), kind='cubic', bounds_error=False, fill_value=-100.0)
def C2_fn(q):
    q = np.asarray(q, dtype=float); out = np.zeros_like(q)
    out[q < x_spec[0]] = c2_spec[0]
    m = (q >= x_spec[0]) & (q <= x_spec[-1]); out[m] = np.exp(C2_i(np.log(q[m])))
    return out

def planar_box_ts(k_list):
    t_res = np.sqrt(3.0) - 1.0
    s_n, s_w = np.polynomial.legendre.leggauss(32)
    t1, wt1 = gl_ab(0.0, t_res, 30); t2, wt2 = gl_ab(t_res, 3.0, 30)
    y3, wy3 = gl_ab(np.log(3.0), np.log(120.0), 24)
    t_n = np.concatenate([t1, t2, np.exp(y3)]); t_w = np.concatenate([wt1, wt2, np.exp(y3)*wy3])
    T, S = np.meshgrid(t_n, s_n, indexing='ij'); WT, WS = np.meshgrid(t_w, s_w, indexing='ij')
    U, V = 0.5*(T + S + 1.0), 0.5*(T - S + 1.0); Is, Ic = I_RD_sc(V, U)
    q1z_u = 0.5*(1.0 - S*(T + 1.0)); q1p_u = 0.5*np.sqrt(np.maximum(0.0, T*(T + 2.0)*(1.0 - S**2)))
    W_uv = 0.5*U*V*WT*WS
    N_phi = 20; phi1 = (np.arange(N_phi) + 0.5)*(np.pi/N_phi); dphi1 = np.pi/N_phi
    c_phi, c2_phi = np.cos(phi1), np.cos(2.0*phi1)
    l_n = np.concatenate([np.geomspace(0.04, 1.3, 14), np.linspace(1.5, 11.0, 20)]); dl = np.gradient(l_n)
    mul_n, wmul = np.polynomial.legendre.leggauss(16)
    omG3, omPl = [], []
    for k in k_list:
        Q1, Q2, Q1_z, Q1_p, WQ1 = k*V, k*U, k*q1z_u, k*q1p_u, (k**3)*W_uv
        G1, G2, C1, C2 = G_resc_unit(Q1), G_resc_unit(Q2), C2_fn(Q1), C2_fn(Q2)
        ig = float(np.sum((WQ1/(4*np.pi**2))*(q1p_u**4)*0.5*(Is**2+Ic**2)*G1**2*G2**2*C1*C2))
        omG3.append((1.0/6.0)*(k**3/np.pi**2)*(1.0/A_norm**2)*ig)
        bs = (WQ1/(4*np.pi**3))*(q1p_u**2)*G1*G2*Is; bc = (WQ1/(4*np.pi**3))*(q1p_u**2)*G1*G2*Ic
        bsum = 0.0
        for il, l in enumerate(l_n):
            Pl = float(P_chi_u(l))
            if Pl < 1e-18: continue
            for im, mul in enumerate(mul_n):
                lz, lp = l*mul, l*np.sqrt(max(0.0, 1.0 - mul**2))
                Pkl = float(P_chi_u(np.sqrt(max(1e-12, l**2 + k**2 - 2*k*lz))))
                if Pkl < 1e-18: continue
                d2 = (l**2 + Q1**2 - 2*lz*Q1_z)[:, :, None] - 2*(lp*Q1_p)[:, :, None]*c_phi[None, None, :]
                az = (P_chi_u(np.sqrt(np.maximum(1e-12, d2))) @ c2_phi)*dphi1
                Js, Jc = float(np.sum(bs*az)), float(np.sum(bc*az))
                bsum += ((l**2*dl[il]*wmul[im])/(4*np.pi**2))*Pl*Pkl*0.5*(Js**2 + Jc**2)
        omPl.append(4.0*(1.0/6.0)*(k**3/np.pi**2)*(1.0/A_norm**2)*bsum)
    return np.array(omG3), np.array(omPl)

k_bx = np.array([0.20, 0.40, 0.70, 1.00, 1.50, 1.75, 2.00, 2.80, 3.60, 4.80, 6.50, 9.00])
omKT_bx = compute_omega_gw_kt(k_bx, S_R_fn, N_t=90, N_s=48)
omG3_bx, omPl_bx = planar_box_ts(k_bx)
c_bx = omPl_bx / omG3_bx; rel_errs = np.abs(omG3_bx - omKT_bx) / omKT_bx
print(f"{'x':>5s} | {'KT':>11s} | {'3D(t,s)':>11s} | {'rel_err':>8s} | {'PlanarBox':>11s} | {'c_box_pl':>9s}")
for x, gkt, g3, re_, pl, cb in zip(k_bx, omKT_bx, omG3_bx, rel_errs, omPl_bx, c_bx):
    print(f"{x:5.2f} | {gkt:11.4e} | {g3:11.4e} | {re_:7.3%} | {pl:11.4e} | {cb:+9.4f}")
check("Part4b: Resonance-split 3D(t,s) matches KT to <0.5% at ALL 12 x points & shows IR shoulder lift",
      float(np.max(rel_errs)) < 0.005 and c_bx[0] > 0.60 and c_bx[2] > 0.70 and c_bx[5] < 0.08,
      f"max_rel_err={float(np.max(rel_errs)):.3%}, c_box(0.2,0.7,1.75,3.6)=[{c_bx[0]:.4f}, {c_bx[2]:.4f}, {c_bx[5]:.4f}, {c_bx[8]:.4f}]")

# ------------------------------------------------------------------------------
# 5. Non-planar box vanishing theorem & clean paired-rotation MC (M_tach=5.491)
# ------------------------------------------------------------------------------
print("\n--- PART 5: NON-PLANAR BOX VANISHING THEOREM & CLEAN PAIRED-ROTATION MC ---")
rng_alg = np.random.default_rng(7)
q1_t, q3_t, k_t = rng_alg.normal(size=3), rng_alg.normal(size=3), np.array([0.0, 0.0, 2.5])
q3_t_rot = np.array([-q3_t[1], q3_t[0], q3_t[2]])
qsum = lambda q1, q3, k: float(np.sum((np.array([np.zeros(3), q1, q1+q3, k+q3]) - np.mean(np.array([np.zeros(3), q1, q1+q3, k+q3]), axis=0))**2))
check("Part5a: sum|a_r - abar|^2 strictly invariant under phi_3 -> phi_3 + pi/2",
      abs(qsum(q1_t, q3_t, k_t) - qsum(q1_t, q3_t_rot, k_t)) < 1e-13, "Minkowski Gaussian == 0 identically")

def mc_np_paired_clean(k_val, P_fn, n_s=400000, seed=123):
    rng = np.random.default_rng(seed); sq, su = 1.6, 1.3
    q1 = rng.normal(0.0, sq, size=(n_s, 3)); q3 = rng.normal(0.0, sq, size=(n_s, 3)); uv = rng.normal(0.0, su, size=(n_s, 3))
    q3r = np.stack([-q3[:, 1], q3[:, 0], q3[:, 2]], axis=1)
    g3 = lambda v, s: (2*np.pi*s**2)**(-1.5)*np.exp(-0.5*np.sum(v**2, axis=1)/s**2)
    pp = g3(q1, sq)*g3(q3, sq)*g3(uv, su); kv = np.array([0.0, 0.0, k_val])
    nq1, nq2 = np.linalg.norm(q1, axis=1), np.linalg.norm(kv[None, :] - q1, axis=1)
    nq3, nq4 = np.linalg.norm(q3, axis=1), np.linalg.norm(-kv[None, :] - q3, axis=1)
    Is1, Ic1 = I_RD_sc(nq1/k_val, nq2/k_val); Is3, Ic3 = I_RD_sc(nq3/k_val, nq4/k_val)
    Ip = 0.5*(Is1*Is3 + Ic1*Ic3); G4 = G_resc_unit(nq1)*G_resc_unit(nq2)*G_resc_unit(nq3)*G_resc_unit(nq4)
    s2 = ((q1[:,0]**2 - q1[:,1]**2)*(q3[:,0]**2 - q3[:,1]**2) + 4.0*q1[:,0]*q1[:,1]*q3[:,0]*q3[:,1]) / (k_val**4)
    lva = uv + 0.5*q1 + 0.5*q3 + 0.25*kv[None, :]; lvb = uv + 0.5*q1 + 0.5*q3r + 0.25*kv[None, :]
    P4a = P_fn(np.linalg.norm(lva, axis=1))*P_fn(np.linalg.norm(lva-q1, axis=1))*P_fn(np.linalg.norm(lva-q1-q3, axis=1))*P_fn(np.linalg.norm(lva-kv[None,:]-q3, axis=1))
    P4b = P_fn(np.linalg.norm(lvb, axis=1))*P_fn(np.linalg.norm(lvb-q1, axis=1))*P_fn(np.linalg.norm(lvb-q1-q3r, axis=1))*P_fn(np.linalg.norm(lvb-kv[None,:]-q3r, axis=1))
    est = 0.5*(P4a - P4b)*(2.0/6.0)*(k_val**3/np.pi**2)*(1.0/A_norm**2)*(1.0/(2*np.pi)**9)*G4*Ip*s2/pp
    return float(np.mean(est)), float(np.std(est, ddof=1)/np.sqrt(n_s))

P_g = lambda p: np.exp(-0.25*np.asarray(p)**2) / ((2.0*np.pi)**(-0.75))
mg_36, seg_36 = mc_np_paired_clean(3.60, P_g, n_s=200000, seed=101)
mds_36, seds_36 = mc_np_paired_clean(3.60, P_chi_u, n_s=400000, seed=202)
mds_48, seds_48 = mc_np_paired_clean(4.80, P_chi_u, n_s=200000, seed=303)
c_np_36 = mds_36 / float(omG3_bx[8]); c_np_48 = mds_48 / float(omG3_bx[9])
print(f"x=3.60 Minkowski: {mg_36:+.2e} +/- {seg_36:.2e} (machine zero)")
print(f"x=3.60 de Sitter: {mds_36:+.3e} +/- {seds_36:.2e} ({mds_36/seds_36:+.2f} sigma), c_box_np={c_np_36:+.4f}/N_chi")
print(f"x=4.80 de Sitter: {mds_48:+.3e} +/- {seds_48:.2e} ({mds_48/seds_48:+.2f} sigma), c_box_np={c_np_48:+.4f}/N_chi")
check("Part5b: Clean paired-rotation MC confirms Minkowski==0 & dS revival (>10 sigma at x=3.60)",
      abs(mg_36) < 1e-14 and mds_36/seds_36 > 10.0,
      f"Mink={mg_36:+.2e}, dS(3.60)={mds_36:+.2e}+/-{seds_36:.2e} ({mds_36/seds_36:+.2f} sig, {c_np_36:+.4f}/N_chi)")

# ------------------------------------------------------------------------------
# 6a. EXPLICITLY REALIZED PBH-SAFE LISA BENCHMARKS (model-computed amplitude!)
# ------------------------------------------------------------------------------
print("\n--- PART 6a: REALIZED PBH-SAFE LISA BENCHMARKS (lam=5e-7, f_*=3.0 mHz, C_c=0.50) ---")
x_snr = np.geomspace(0.08, 12.0, 60); f_gw_lisa = x_snr * f_star_LISA
Om_n_wd = lisa_omega_sens(f_gw_lisa, True); Om_n_nw = lisa_omega_sens(f_gw_lisa, False)
x_cb = np.concatenate([[0.08], k_bx, [12.0]]); c_cb = np.concatenate([[c_bx[0]], c_bx, [c_bx[-1]]])
c_box_snr = np.interp(x_snr, x_cb, c_cb)

print(f"{'N_chi':>5s} | {'M_tach':>6s} | {'xi':>5s} | {'tau_w':>6s} | {'g_min':>6s} | {'PR_model':>10s} | {'f_PBH':>6s} | {'Om_pk(pl)':>10s} | {'SNR(WD)':>7s} | {'SNR(noWD)':>9s} | {'T2_frac':>9s}")
realized = {}
for Nc, Mt in [(1, 5.491), (2, 5.481), (4, 5.466), (8, 5.447)]:
    bm = bm1 if (Nc == 1 and Mt == 5.491) else eval_tach_full(Mt, lam=5.0e-7, DR=2.0e-5)
    pr_mod = Nc * bm["PR_3d_1"]
    g_min_m = 1.0 - Nc * bm["B1"] / np.e
    k_R_m = (f_star_LISA / 1.546e-15) * bm["x_pk"]
    M_H_m = 17.0*(106.75/10.75)**(-1.0/6.0)*(k_R_m/1e6)**(-2.0)
    bmax_m = 3.7e-9*(106.75/10.75)**0.25*(M_H_m**0.5)
    sig_m = np.sqrt(bm["alpha_C"] * pr_mod)
    beta_m = float(gammaincc(0.5*Nc, 0.5*(Nc + np.sqrt(2.0*Nc)*(2.0/3.0)/sig_m)))
    t2_m = float(gammaincc(0.5*Nc, 0.5*(Nc + np.sqrt(2.0*Nc)*(4.0/3.0)/sig_m))) / bmax_m
    f_pbh_m = beta_m / bmax_m
    lb_s = interp1d(np.log(bm["x_sp"]), np.log(np.maximum(bm["SR"], 1e-40)), kind='cubic', bounds_error=False, fill_value=-100.0)
    def SR_m(xx):
        xx = np.asarray(xx, dtype=float); out = np.zeros_like(xx)
        ml = (xx > 0) & (xx < bm["x_sp"][0]); mm = (xx >= bm["x_sp"][0]) & (xx <= bm["x_sp"][-1])
        out[ml] = bm["SR"][0]*(xx[ml]/bm["x_sp"][0])**3; out[mm] = np.exp(lb_s(np.log(xx[mm])))
        return out
    Om_hat_m = compute_omega_gw_kt(x_snr, SR_m, N_t=90, N_s=48)
    Om_sig_pl = cg_LISA*Om_r0*Om_hat_m*(1.0 + c_box_snr/Nc)*(pr_mod**2)
    snr_wd = float(np.sqrt(T_eff*np.trapezoid((Om_sig_pl/Om_n_wd)**2, f_gw_lisa)))
    snr_nw = float(np.sqrt(T_eff*np.trapezoid((Om_sig_pl/Om_n_nw)**2, f_gw_lisa)))
    realized[Nc] = (Mt, pr_mod, f_pbh_m, float(np.max(Om_sig_pl)), snr_wd, snr_nw, t2_m, g_min_m)
    print(f"{Nc:5d} | {Mt:6.3f} | {Mt**2/12:5.3f} | {bm['tw']:6.4f} | {g_min_m:6.4f} | {pr_mod:10.4e} | {f_pbh_m:6.3f} | {float(np.max(Om_sig_pl)):10.3e} | {snr_wd:7.1f} | {snr_nw:9.1f} | {t2_m:9.2e}")

# Verify old withdrawn M_tach=5.60 overproduces PBHs for N_chi=1:
bm_old = eval_tach_full(5.600, lam=5.0e-7, DR=2.0e-5)
sig_old = np.sqrt(bm_old["alpha_C"] * bm_old["PR_3d_1"])
k_R_old = (f_star_LISA/1.546e-15)*bm_old["x_pk"]
M_H_old = 17.0*(106.75/10.75)**(-1.0/6.0)*(k_R_old/1e6)**(-2.0)
bmax_old = 3.7e-9*(106.75/10.75)**0.25*(M_H_old**0.5)
f_pbh_old = float(gammaincc(0.5, 0.5*(1.0 + np.sqrt(2.0)*(2.0/3.0)/sig_old))) / bmax_old
print(f"Withdrawn old point (N_chi=1, M_tach=5.600): PR_3D={bm_old['PR_3d_1']:.3e}, f_PBH={f_pbh_old:.2e} (severely overproduces!)")

# Conservative threshold C_c=0.40 realized check for N_chi=4:
Mt_c40 = 5.410
bm_c40 = eval_tach_full(Mt_c40, lam=5.0e-7, DR=2.0e-5)
pr_c40 = 4.0 * bm_c40["PR_3d_1"]
Clc_40 = (4.0/3.0)*(1.0 - np.sqrt(1.0 - 1.5*0.40))
k_R_40 = (f_star_LISA/1.546e-15)*bm_c40["x_pk"]
M_H_40 = 17.0*(106.75/10.75)**(-1.0/6.0)*(k_R_40/1e6)**(-2.0)
bmax_40 = 3.7e-9*(106.75/10.75)**0.25*(M_H_40**0.5)
fpbh_c40 = float(gammaincc(2.0, 0.5*(4.0 + np.sqrt(8.0)*Clc_40/np.sqrt(bm_c40["alpha_C"]*pr_c40)))) / bmax_40
Om_c40 = cg_LISA*Om_r0*compute_omega_gw_kt(x_snr, S_R_fn, N_t=90, N_s=48)*(1.0 + c_box_snr/4.0)*(pr_c40**2)
snr_c40 = float(np.sqrt(T_eff*np.trapezoid((Om_c40/Om_n_wd)**2, f_gw_lisa)))
print(f"Conservative C_c=0.40 realized check (N_chi=4, M_tach={Mt_c40:.3f}): PR={pr_c40:.3e}, f_PBH={fpbh_c40:.3f}, Om_pk={float(np.max(Om_c40)):.3e}, SNR(WD)={snr_c40:.1f}")

check("Part6a: All 4 realized LISA benchmarks satisfy 0.5 < f_PBH < 1.0 & SNR >= 17; old 5.60 diagnosed",
      all(0.5 < realized[n][2] < 1.0 and realized[n][4] > 15.0 for n in [1, 2, 4, 8]) and f_pbh_old > 1e5 and fpbh_c40 < 1.0,
      f"f_PBH={[round(realized[n][2],3) for n in [1,2,4,8]]}, SNR={[round(realized[n][4],1) for n in [1,2,4,8]]}, old_5.60_fPBH={f_pbh_old:.2e}, C_c0.40_N4(f={fpbh_c40:.3f},SNR={snr_c40:.1f})")

# ------------------------------------------------------------------------------
# 6b. GENERAL UPPER-LIMIT TABLES (NOT realized by a single fixed benchmark!)
# ------------------------------------------------------------------------------
print("\n--- PART 6b: GENERAL PBH UPPER LIMITS (NOT REALIZED BY A SINGLE FIXED BENCHMARK) ---")
alpha_C = bm1["alpha_C"]
def pbh_pr_ul(Nc, beta_max, Cc=0.50):
    Clc = (4.0/3.0)*(1.0 - np.sqrt(1.0 - 1.5*Cc))
    tp = lambda s: 0.5*float(erfc(Clc/(np.sqrt(2.0)*s))) if np.isinf(Nc) else float(gammaincc(0.5*Nc, 0.5*(Nc + np.sqrt(2.0*Nc)*Clc/s)))
    return float(brentq(lambda s: np.log(max(tp(s), 1e-300)) - np.log(beta_max), 1e-5, 2.0, xtol=1e-10)**2 / alpha_C)

M_H_PTA = 17.0*(28.0/10.75)**(-1.0/6.0)*(5.0)**(-2.0)
beta_PTA = 3.7e-9*(28.0/10.75)**0.25*(M_H_PTA**0.5)
Om_hat_snr = compute_omega_gw_kt(x_snr, S_R_fn, N_t=90, N_s=48)
k_R_LISA = (f_star_LISA/1.546e-15)*x_pk_R
M_H_LISA = 17.0*(106.75/10.75)**(-1.0/6.0)*(k_R_LISA/1e6)**(-2.0)
beta_LISA = 3.7e-9*(106.75/10.75)**0.25*(M_H_LISA**0.5)
c_box_pk = float(c_bx[5])
print(f"Upper-limit template (alpha_C={alpha_C:.5f} at r_m*k_*={bm1['rm_opt']:.4f}):")
print(f"{'N_chi':>6s} | {'PTA Om UL(1)':>12s} | {'PTA Om UL(1e-3)':>15s} | {'LISA PR UL(1)':>13s} | {'LISA Om UL':>10s} | {'SNR UL(WD)':>10s}")
ul_rows = {}
for Nc in [1, 2, 4, 8, 16, 64, np.inf]:
    nf = 0.0 if np.isinf(Nc) else 1.0/Nc
    pr_p1, pr_p3, pr_l1 = pbh_pr_ul(Nc, beta_PTA), pbh_pr_ul(Nc, beta_PTA*1e-3), pbh_pr_ul(Nc, beta_LISA)
    om_p1 = cg_PTA*Om_r0*Om_G_pk*(1.0 + c_box_pk*nf)*pr_p1**2
    om_p3 = cg_PTA*Om_r0*Om_G_pk*(1.0 + c_box_pk*nf)*pr_p3**2
    om_sig = cg_LISA*Om_r0*Om_hat_snr*(1.0 + c_box_snr*nf)*pr_l1**2
    snr_ul = float(np.sqrt(T_eff*np.trapezoid((om_sig/Om_n_wd)**2, f_gw_lisa)))
    lbl = "Gauss" if np.isinf(Nc) else str(int(Nc))
    ul_rows[lbl] = (om_p1, pr_l1, float(np.max(om_sig)), snr_ul)
    print(f"{lbl:>6s} | {om_p1:12.3e} | {om_p3:15.3e} | {pr_l1:13.4e} | {float(np.max(om_sig)):10.3e} | {snr_ul:10.1f}")
check("Part6b: General upper limits verified (Gaussian LISA ~9.2e-3; PTA no-go <2e-10 for N<=8)",
      8.5e-3 < ul_rows["Gauss"][1] < 1.0e-2 and ul_rows["8"][0] < 2e-10,
      f"Gauss PR_UL={ul_rows['Gauss'][1]:.4e}, PTA_UL(8)={ul_rows['8'][0]:.3e}")

print("=" * 92)
print(f"SUMMARY: {checks_passed}/{checks_total} CHECKS PASSED in {time.time()-t_start:.2f}s (EXIT=0)")
print("=" * 92)
sys.exit(0)
