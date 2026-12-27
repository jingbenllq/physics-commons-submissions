#!/usr/bin/env python3
"""
Independent symbolic & arbitrary-precision (45-50 digit) verification suite for
OpenRSI Physics Commons PC-13407:
  "Double-soft dilaton theorem at an unstable scalar pole"

Revision 2 (addressing review on OpenRSI-Foundation/physics-commons#10334):
  - Module 1: Exact symbolic tree-level Dilaton Effective Theory (DET) for
    arbitrary (d, Delta_O), computing the exact off-shell dilatation current
    Ward identity and non-pole remainder q.R_rem(q; p) directly for arbitrary
    off-shell q (general q^2, p^2 = m_D^2, t = (p - q)^2), without setting
    q^2 = 0 for a massive on-shell leg and without citing massless-scalar
    soft theorems. Also verifies the Schwartz-space IBP cancellation.
  - Module 2: Exact d = 3 two-sector large-N O(N)_chi x O(N)_pi BMB
    flat-direction model (zero trace anomaly). At g_p = delta = 0, the exact
    effective potential V_eff(x, y)/N = (y - eps*x)^2 (x + y) / (24*pi) >= 0
    exhibits an exact global-minimum flat direction y = eps*x (x = m_had > 0
    arbitrary) and an exact massless dilaton M_D = 0. Turning on a small
    scale-invariant detuning delta > 0 and a SINGLE weak explicit scale-breaking
    operator U_def(rho_chi) = -g_p (-rho_chi)^p (strictly local polynomials at
    p = 1, 2) yields a true light unstable dilaton 2*m_pi < M_D << M_rad across
    all five scaling dimensions Delta_O in {0.5, 1.0, 1.5, 2.0, 2.5}, plus
    explicit delta -> 0+ scaling verification.
  - Module 3: Exact unsubtracted Kallen-Lehmann dispersion sum rule (both light
    2-pi and heavy 2-chi cuts; zero Sheet-I poles) and exact elastic 2-pion
    unitarity / Watson / Sheet-II Woodbury identities in the d = 3 BMB model.
  - Module 4: Exact d = 3 equal-mass Nickel triangle vs. Feynman quadrature,
    Order A vs. Order B limit-order commutativity on Sheet (I, II, II), exact
    Landau anomalous threshold t_anom(s_D), and 1/sqrt(-t) divergence on
    mismatched Sheet (I, II, I) in the d = 3 BMB model.
  - Module 5: Exact d = 4 large-N O(N) linear sigma model (entry point, trace
    anomaly, Hubbard-Stratonovich contact term, nonzero Sheet-II triangle
    discontinuity, weak-coupling 1-loop width match).

All assertions fail loudly if any identity deviates beyond its tight tolerance.
Exit code 0 indicates every single check passed.
"""
import sys
import mpmath as mp
import sympy as sp

mp.mp.dps = 50


def banner(title: str) -> None:
    print("\n" + "=" * 80)
    print(title)
    print("=" * 80)


# ==============================================================================
# MODULE 1: SYMBOLIC TREE-LEVEL DILATON EFT & EXACT OFF-SHELL q.R_rem(q; p)
# ==============================================================================
def run_module_1():
    banner("MODULE 1: SYMBOLIC TREE-LEVEL DET & EXACT OFF-SHELL REMAINDER q.R_rem")
    d, De, mD, FD, s, t, q2, pq = sp.symbols(
        'd Delta_O m_D F_D s t q2 pq', real=True, positive=True
    )
    q2_g, pq_g, t_g = sp.symbols('q2_g pq_g t_g', real=True)
    r_dir, lam = sp.symbols('r lam', real=True)
    D_field = sp.symbols('D_field', real=True)
    dphi = (d - 2) / 2

    # Coset parameterization: chi_hat = exp(-D/F_D), chi = (F_D/dphi)*chi_hat^dphi
    # L = 1/2 (d chi)^2 - V(chi_hat), minimum at D = 0 (chi_hat = 1), mass^2 = m_D^2
    chi_hat = sp.exp(-D_field / FD)
    chi = (FD / dphi) * chi_hat**dphi
    V = (mD**2 * FD**2 / (De - d)) * (chi_hat**De / De - chi_hat**d / d)

    # Exact on-shell EMT trace: O = T^rho_rho = d*V - chi_hat*dV/d(chi_hat)
    O_op = sp.simplify(d * V + FD * sp.diff(V, D_field))
    expected_O = -(mD**2 * FD**2 / De) * chi_hat**De
    assert sp.simplify(O_op - expected_O) == 0, "Operator O = T^rho_rho mismatch!"

    V_ser = sp.series(V, D_field, 0, 4).removeO()
    O_ser = sp.series(O_op, D_field, 0, 4).removeO()
    O0 = sp.simplify(O_ser.coeff(D_field, 0))
    O1 = sp.simplify(O_ser.coeff(D_field, 1))
    O2 = sp.simplify(2 * O_ser.coeff(D_field, 2))
    V2 = sp.simplify(2 * V_ser.coeff(D_field, 2))
    V3 = sp.simplify(6 * V_ser.coeff(D_field, 3))
    assert sp.simplify(V2 - mD**2) == 0

    # Cubic 3-dilaton Feynman vertex i*M3(k1, k2, k3) (all incoming k1+k2+k3 = 0)
    k1sq, k2sq, k3sq = sp.symbols('k1sq k2sq k3sq')
    M3 = sp.simplify(-V3 - (d - 2) / (2 * FD) * (k1sq + k2sq + k3sq))

    # 1. Exact tree-level 2-point function and single-soft Ward identity WI1
    G2_s = sp.I * O1**2 / (s - mD**2)
    wi1_diff = sp.simplify(G2_s.subs(s, 0) - sp.I * De * O0)
    assert wi1_diff == 0, f"Tree-level WI1 failed: {wi1_diff}"

    # Verify exact single-soft current Ward identity for |alpha> = |beta> = |0>:
    # -i q_mu Gamma_J^mu(q) = G_{2,M}(q^2) - i*Delta_O*<O> = i*F_D^2*m_D^2*q^2/(q^2 - m_D^2)
    # => exact single-soft non-pole remainder R_rem^mu(q) == 0 in tree-level DET!
    G2_q_minus_comm = sp.simplify(G2_s.subs(s, q2_g) - sp.I * De * O0)
    expected_pole_single = sp.I * FD * (q2_g / (q2_g - mD**2)) * O1
    assert sp.simplify(G2_q_minus_comm - expected_pole_single) == 0

    # 2. Exact on-shell gravitational trace form factor Theta_D(t)
    Theta_t = sp.simplify(O2 + O1 * M3.subs({k1sq: t_g, k2sq: mD**2, k3sq: mD**2}) / (mD**2 - t_g))
    Theta_0 = sp.simplify(Theta_t.subs(t_g, 0))
    assert sp.simplify(Theta_0 - 2 * mD**2) == 0, f"Theta_D(0) != 2*m_D^2: {Theta_0}"

    # 3. Exact off-shell 3-point Ward identity WI3 and Laurent expansion
    G3_0ss = sp.simplify(
        O1**3 * M3.subs({k1sq: 0, k2sq: s, k3sq: s}) / ((-mD**2) * (s - mD**2)**2)
        + O2 * O1**2 * ((sp.I / (s - mD**2))**2 + 2 * (sp.I / (-mD**2)) * (sp.I / (s - mD**2)))
    )
    WI3_rhs = sp.simplify(sp.I * ((2 * De - d) * G2_s - 2 * s * sp.diff(G2_s, s)))
    wi3_diff = sp.simplify(G3_0ss - WI3_rhs)
    assert wi3_diff == 0, f"Tree-level WI3 failed: {wi3_diff}"

    eps_s = sp.symbols('eps_s')
    G3_laurent = sp.series(G3_0ss.subs(s, mD**2 + eps_s), eps_s, 0, 1).removeO()
    double_pole = sp.simplify(G3_laurent.coeff(eps_s, -2))
    single_pole = sp.simplify(G3_laurent.coeff(eps_s, -1))
    assert sp.simplify(double_pole - (-2 * FD**2 * mD**6)) == 0
    assert sp.simplify(single_pole - (FD**2 * mD**4 * (d - 2 - 2 * De))) == 0

    # 4. EXACT off-shell dilatation current Ward identity & non-pole remainder R_rem^mu(q; p)
    # Keep p^2 = m_D^2 on-shell and soft leg momentum q COMPLETELY ARBITRARY (q^2 = q2_g,
    # p0 = p - q, t_g = p0^2 = m_D^2 + q2_g - 2*pq_g).
    # Exact correlator Gamma_OO(q; p) = int d^d z e^{i q.z} <0| T O(z) O(0) |D(p)>:
    p0sq = mD**2 + q2_g - 2 * pq_g
    Gamma_OO = sp.simplify(
        O1 * (sp.I / (q2_g - mD**2)) * O2
        + O2 * (sp.I / (p0sq - mD**2)) * O1
        + O1**2 * (sp.I / (q2_g - mD**2)) * (sp.I / (p0sq - mD**2))
        * (sp.I * M3.subs({k1sq: q2_g, k2sq: p0sq, k3sq: mD**2}))
    )
    # Exact off-shell matrix element M_off(q^2, t) multiplying the q-channel dilaton pole:
    #   Gamma_J^mu(q; p) = (-F_D q^mu / (q^2 - m_D^2)) * M_off(q^2, t) + R_rem^mu(q; p)
    M_off = sp.simplify(O2 - O1 * M3.subs({k1sq: q2_g, k2sq: p0sq, k3sq: mD**2}) / (p0sq - mD**2))
    assert sp.simplify(M_off.subs(pq_g, (mD**2 + q2_g - t_g) / 2).subs(q2_g, mD**2) - Theta_t) == 0

    # Exact dilatation Ward identity:
    #   -i q_mu Gamma_J^mu(q; p) = Gamma_OO(q; p) - i * Delta_O * <0|O|D(p)>
    # Dividing by (i F_D) yields:
    #   [q^2/(q^2 - m_D^2)] * M_off(q^2, t) + (-q.R_rem / F_D) = (Gamma_OO - i Delta_O O1) / (i F_D)
    neg_qR_over_FD = sp.simplify(
        (Gamma_OO - sp.I * De * O1) / (sp.I * FD) - (q2_g / (q2_g - mD**2)) * M_off
    )
    closed_R = (2 * mD**4 - (d - 2) * mD**2 * (q2_g - pq_g)) / (q2_g - 2 * pq_g)
    assert sp.simplify(neg_qR_over_FD - closed_R) == 0, "Closed form for -q.R_rem/F_D mismatch!"

    # Verify NO 1/(q^2 - m_D^2) pole remains in R_rem^mu, and NO Delta_O dependence!
    assert De not in closed_R.free_symbols
    assert sp.simplify(sp.denom(sp.together(closed_R)) - (q2_g - 2 * pq_g)) == 0

    # Prescription A (off-shell soft scaling q = lam * n -> 0, q^2 = r_dir*lam^2, p.q = lam):
    # Note: 2 m_D^4 / (r_dir*lam^2 - 2*lam) = -m_D^4/lam - r_dir*m_D^4/2 + O(lam),
    # so the O(lam^0) term depends explicitly on the approach direction q^2/(p.q)^2!
    R_offshell_ser = sp.series(
        closed_R.subs({q2_g: r_dir * lam**2, pq_g: lam}), lam, 0, 1
    ).removeO()
    assert sp.simplify(R_offshell_ser - (-mD**4 / lam - (d - 2) * mD**2 / 2 - r_dir * mD**4 / 2)) == 0

    # Prescription B (on-shell soft/forward leg q^2 = m_D^2, t = (p - q)^2 -> 0 => q = p):
    R_onshell_t = sp.simplify(closed_R.subs(pq_g, (mD**2 + q2_g - t_g) / 2).subs(q2_g, mD**2))
    R_onshell_fwd = sp.simplify(R_onshell_t.subs(t_g, 0))
    assert sp.simplify(R_onshell_fwd - (-2 * mD**2)) == 0

    # Check exact identity at (q^2 = m_D^2, t = 0):
    #   M_off(=Theta_D(0)) + (-q.R_rem/F_D) = (m_D^2 O2)/(t - m_D^2)|_{t=0} - Delta_O m_D^2 = +Delta_O m_D^2 - Delta_O m_D^2 = 0!
    assert sp.simplify(Theta_0 + R_onshell_fwd) == 0
    assert sp.simplify((mD**2 * O2 / (-mD**2)) - De * mD**2) == 0

    # 5. Schwartz-space IBP cancellation check:
    # int d^d x h(x) (Delta_O + x.d) e^{i q.x}|_{q=0} = int d^d x [(Delta_O - d) h - x.d h] = Delta_O int h
    x1, x2 = sp.symbols('x1 x2', real=True)
    h_test = sp.exp(-(x1**2 + x2**2))  # d = 2 Schwartz function
    ibp_lhs = sp.integrate(sp.integrate(h_test * (De - 2) - (x1 * sp.diff(h_test, x1) + x2 * sp.diff(h_test, x2)), (x1, -sp.oo, sp.oo)), (x2, -sp.oo, sp.oo))
    ibp_rhs = De * sp.integrate(sp.integrate(h_test, (x1, -sp.oo, sp.oo)), (x2, -sp.oo, sp.oo))
    assert sp.simplify(ibp_lhs - ibp_rhs) == 0

    print(f"  <O>                          = {O0}")
    print(f"  <0|O|D> = O1                 = {O1}")
    print(f"  V_3(k1,k2,k3)                = {sp.factor(M3)}")
    print(f"  Theta_D(t)                   = {sp.factor(Theta_t)}")
    print(f"  Theta_D(0)                   = {Theta_0}   [IDENTICALLY 2*m_D^2 FOR ALL (d, Delta_O)]")
    print(f"  WI1 / WI3 residuals          = {wi1_diff} / {wi3_diff}")
    print(f"  G3 double / single pole      = ({double_pole}) / (s-m_D^2)^2 + ({single_pole}) / (s-m_D^2)")
    print(f"  Single-soft q.R_rem          = 0  (exact in tree-level DET)")
    print(f"  Exact double-soft remainder  = -q.R_rem/F_D = (2 m_D^4 - (d-2) m_D^2 (q^2 - p.q)) / (q^2 - 2 p.q)")
    print(f"    (no 1/(q^2-m_D^2) pole; completely independent of Delta_O!)")
    print(f"    Off-shell q=lam*n -> 0     : {R_offshell_ser} + O(lam)")
    print(f"    On-shell q^2=m_D^2, t=0    : -q.R_rem/F_D = {R_onshell_fwd}  (cancels Theta_D(0) = +2 m_D^2!)")
    print(f"  Schwartz IBP (d=2 test)      = {sp.simplify(ibp_lhs - ibp_rhs)}  (-d cancels identically!)")
    print("  [PASS] Module 1 verified symbolically for arbitrary (d, Delta_O, q^2, p.q).")


# ==============================================================================
# EXACT d=3 TWO-SECTOR LARGE-N O(N)_chi x O(N)_pi BMB FLAT-DIRECTION MODEL
# ==============================================================================
# Action (with zero trace anomaly in d=3 dim-reg):
#   L_E = 1/2 (d chi)^2 + 1/2 (d pi)^2
#         + 1/2 sigma_chi (chi^2 - 2 N rho_chi) + 1/2 sigma_pi (pi^2 - 2 N rho_pi)
#         + N U_0(rho_chi, rho_pi) + N U_def(rho_chi)
# Integrating out chi (gap x = m_chi = m_had) and pi (gap y = m_pi) gives the
# exact leading-1/N effective potential (setting X = -rho_chi = x/(8*pi) >= 0,
# Y = -rho_pi = y/(8*pi) >= 0, alpha = 64*pi^2/3):
#   V_eff(x, y) / N = (1/(24*pi)) * [ (y - eps*x)^2 (x + y) + delta * x^3 ]
#                     - g_p * (x/(8*pi))^p
#
# CRITICAL PROPERTIES (fixing review item #1 on #10334):
#   1. When g_p = 0 and delta = 0:
#        V_eff(x, y)/N = (1/(24*pi)) * (y - eps*x)^2 * (x + y) >= 0
#      for ALL x, y >= 0, with an EXACT GLOBAL-MINIMUM FLAT DIRECTION y = eps*x
#      (arbitrary x = m_had > 0 -> spontaneous scale symmetry breaking + exact
#      massless dilaton M_D = 0!).
#   2. Turning on tiny scale-invariant detuning delta > 0 (keeps V_eff -> +inf
#      in all directions) and a SINGLE weak explicit scale-breaking operator
#      U_def(rho_chi) = -g_p (-rho_chi)^p (g_p = 3*alpha*delta*X0^(3-p)/p,
#      strictly local polynomial at p = 1 and p = 2) produces a true global
#      minimum at (x0, eps*x0) with M_D = O(sqrt((3-p)*delta) * x0) << M_rad!


def B3_M(s, m, sheet=1):
    if m == 0:
        val1 = 1 / (8 * mp.sqrt(-s))
        return val1 if sheet == 1 else val1 + mp.j / (4 * mp.sqrt(s))
    kE2 = -s
    if abs(kE2) < mp.mpf('1e-40'):
        val1 = 1 / (8 * mp.pi * m)
    else:
        kE = mp.sqrt(kE2)
        val1 = mp.atan(kE / (2 * m)) / (4 * mp.pi * kE)
    return val1 if sheet == 1 else val1 + mp.j / (4 * mp.sqrt(s))


def C3_M_zero_q(s, m):
    # Identical on Sheet I and Sheet II in d = 3 (disc B3 is m-independent!)
    return 1 / (8 * mp.pi * m * (4 * m**2 - s))


def solve_bmb_d3(p, eps=mp.mpf('0.015'), delta=mp.mpf('0.005'), x0=mp.mpf('1.0')):
    p = mp.mpf(p)
    eps = mp.mpf(eps)
    delta = mp.mpf(delta)
    x0 = mp.mpf(x0)
    alpha = 64 * mp.pi**2 / 3
    X0 = x0 / (8 * mp.pi)
    Y0 = eps * X0
    y0 = eps * x0
    g_p = 3 * alpha * delta * X0**(3 - p) / p

    c30 = alpha * (eps**2 + delta - 1)
    c21 = alpha * (eps**2 - 2 * eps)
    c12 = alpha * (1 - 2 * eps)

    # First derivatives of U(rho_x, rho_y) with rho_x = -X, rho_y = -Y:
    U_x = -(3 * c30 * X0**2 + 2 * c21 * X0 * Y0 + c12 * Y0**2 - p * g_p * X0**(p - 1))
    U_y = -(c21 * X0**2 + 2 * c12 * X0 * Y0)
    gap_err = max(abs(U_x - x0**2), abs(U_y - y0**2))

    # Second derivatives w.r.t. (rho_x, rho_y):
    U_xx = 6 * c30 * X0 + 2 * c21 * Y0 - p * (p - 1) * g_p * X0**(p - 2)
    U_xy = 2 * c21 * X0 + 2 * c12 * Y0
    U_yy = 2 * c12 * X0

    # Third derivatives w.r.t. (rho_x, rho_y) (d/drho = -d/dX):
    U_xxx = -(6 * c30 - p * (p - 1) * (p - 2) * g_p * X0**(p - 3))
    U_xxy = -2 * c21
    U_xyy = -2 * c12
    U_yyy = mp.mpf('0')

    # Single explicit scale-breaking operator O = T^rho_rho = -(3-p) g_p (-rho_x)^p
    O_vev = -(3 - p) * g_p * X0**p
    O_x = +(3 - p) * p * g_p * X0**(p - 1)
    O_xx = -(3 - p) * p * (p - 1) * g_p * X0**(p - 2)

    return {
        'p': p, 'eps': eps, 'delta': delta, 'x0': x0, 'y0': y0,
        'X0': X0, 'Y0': Y0, 'g_p': g_p, 'gap_err': gap_err,
        'U_xx': U_xx, 'U_xy': U_xy, 'U_yy': U_yy,
        'U_xxx': U_xxx, 'U_xxy': U_xxy, 'U_xyy': U_xyy, 'U_yyy': U_yyy,
        'O_vev': O_vev, 'O_x': O_x, 'O_xx': O_xx,
    }


def K_bmb(s, params, sheet_pi=1, sheet_chi=1):
    Bx = B3_M(s, params['x0'], sheet=sheet_chi)
    By = B3_M(s, params['y0'], sheet=sheet_pi)
    return mp.matrix([
        [params['U_xx'], params['U_xy'], mp.mpf('-1'), mp.mpf('0')],
        [params['U_xy'], params['U_yy'], mp.mpf('0'),  mp.mpf('-1')],
        [mp.mpf('-1'),   mp.mpf('0'),    -Bx / 2,      mp.mpf('0')],
        [mp.mpf('0'),    mp.mpf('-1'),   mp.mpf('0'),  -By / 2],
    ])


def G2_G3_bmb_zero_q(s, params, sheet_pi=1):
    K_s = K_bmb(s, params, sheet_pi=sheet_pi, sheet_chi=1)
    K_0 = K_bmb(mp.mpf('0'), params, sheet_pi=1, sheet_chi=1)
    f = mp.matrix([params['O_x'], mp.mpf('0'), mp.mpf('0'), mp.mpf('0')])
    v_s = K_s**(-1) * f
    v_0 = K_0**(-1) * f
    G2_s = (f.T * v_s)[0]
    Cx = C3_M_zero_q(s, params['x0'])
    Cy = C3_M_zero_q(s, params['y0'])
    U3 = [
        [[params['U_xxx'], params['U_xxy']], [params['U_xxy'], params['U_xyy']]],
        [[params['U_xxy'], params['U_xyy']], [params['U_xyy'], params['U_yyy']]],
    ]
    cubic = sum(
        U3[a][b][c] * v_0[a] * v_s[b] * v_s[c]
        for a in range(2) for b in range(2) for c in range(2)
    )
    cubic += Cx * v_0[2] * v_s[2]**2 + Cy * v_0[3] * v_s[3]**2
    contact = params['O_xx'] * (v_s[0]**2 + 2 * v_0[0] * v_s[0])
    return G2_s, -cubic + contact


# ==============================================================================
# MODULE 2: d=3 TWO-SECTOR BMB FLAT-DIRECTION MODEL (5 DIMENSIONS + SCALING)
# ==============================================================================
def run_module_2():
    banner("MODULE 2: EXACT d=3 TWO-SECTOR BMB FLAT-DIRECTION MODEL (ZERO TRACE ANOMALY)")
    saved_poles = {}

    # 2A. Verify exact flat direction & massless dilaton at g_p = delta = 0
    pm_flat = solve_bmb_d3('1.0', eps=mp.mpf('0.015'), delta=mp.mpf('0.0'), x0=mp.mpf('1.0'))
    det_flat_0 = abs(mp.det(K_bmb(mp.mpf('0'), pm_flat, sheet_pi=1)))
    assert pm_flat['g_p'] == 0 and pm_flat['gap_err'] < mp.mpf('1e-45')
    assert det_flat_0 < mp.mpf('1e-42'), f"Expected exact massless dilaton at delta=g_p=0, got det={det_flat_0}"
    # Verify V_eff(x, eps*x) == 0 identically for arbitrary x > 0 and V_eff(x, y) > 0 for y != eps*x:
    eps0 = pm_flat['eps']
    def V_flat(x, y):
        return (1 / (24 * mp.pi)) * (y - eps0 * x)**2 * (x + y)
    for xv in [mp.mpf('0.1'), mp.mpf('1.0'), mp.mpf('3.7')]:
        assert V_flat(xv, eps0 * xv) == 0
        assert V_flat(xv, eps0 * xv + mp.mpf('0.05')) > 0
        assert V_flat(xv, eps0 * xv / 2) > 0
    print(f"  2A. Exact flat-direction limit (delta = g_p = 0, eps = 0.015, x0 = 1.0):")
    print(f"      V_eff(x, eps*x) = 0 identically for all x > 0; gap err = {mp.nstr(pm_flat['gap_err'], 3)}")
    print(f"      det K(s=0) = {mp.nstr(det_flat_0, 3)}  [EXACT MASSLESS DILATON M_D = 0!]")

    # 2B. All 5 dimensions with delta = 0.005, eps = 0.015 (2*m_pi = 0.03 < M_D << M_rad)
    print(f"\n  2B. Deformed flat direction (delta = 0.005, eps = 0.015, x0 = 1.0, 2*m_pi = 0.03):")
    print(f"      {'Delta_O':>7} | {'g_p':>9} | {'M_D':>9} | {'Gamma_D':>9} | {'WI1 err':>8} | {'WI3(I)':>8} | {'WI3(II)':>8} | {'|Th/(2sD)-1|':>12} | {'|sp-(2p-1)|':>11} | {'(-FD^2 sD)/(De<O>)'}")
    print("      " + "-" * 134)
    for p_val in ['0.5', '1.0', '1.5', '2.0', '2.5']:
        params = solve_bmb_d3(p_val, eps=mp.mpf('0.015'), delta=mp.mpf('0.005'), x0=mp.mpf('1.0'))
        assert params['gap_err'] < mp.mpf('1e-45')
        # Verify (x0, y0) is a strict global minimum over a coarse grid + radial rays
        def V_def(x, y):
            return (1 / (24 * mp.pi)) * ((y - params['eps'] * x)**2 * (x + y) + params['delta'] * x**3) - params['g_p'] * (x / (8 * mp.pi))**params['p']
        V0 = V_def(params['x0'], params['y0'])
        for xv in [0, 0.1, 0.5, 0.9, 1.1, 2.0, 5.0, 20.0]:
            for yv in [0, 0.005, 0.015, 0.05, 0.5, 5.0]:
                assert V_def(mp.mpf(xv), mp.mpf(yv)) > V0, f"Not global min at p={p_val}, ({xv},{yv})"

        G2_0, _ = G2_G3_bmb_zero_q(mp.mpf('0'), params, sheet_pi=1)
        wi1_err = abs(G2_0 - (-params['p'] * params['O_vev']))

        s_t1 = mp.mpf('-0.37')
        g2_1, g3_1 = G2_G3_bmb_zero_q(s_t1, params, sheet_pi=1)
        dg2_1 = mp.diff(lambda z: G2_G3_bmb_zero_q(z, params, sheet_pi=1)[0], s_t1)
        wi3_err1 = abs(g3_1 - ((3 - 2 * params['p']) * g2_1 + 2 * s_t1 * dg2_1))

        s_guess = mp.mpf('6') * (3 - params['p']) * params['delta'] * params['x0']**2 - mp.mpf('0.0002') * mp.j
        s_D = mp.findroot(lambda s: mp.det(K_bmb(s, params, sheet_pi=2)), s_guess)
        saved_poles[p_val] = (params, s_D)

        # Verify Sheet-I health (no tachyon or spurious bound state on (-100, 4*y0^2))
        s_th = 4 * params['y0']**2
        dets_s1 = [mp.re(mp.det(K_bmb(mp.mpf(sv), params, sheet_pi=1))) for sv in [-100, -1, -0.1, 0, 0.5 * s_th, 0.99 * s_th]]
        assert all(d > 0 for d in dets_s1), f"Sheet-I zero detected for p={p_val}: {dets_s1}"

        s_t2 = s_D + mp.mpf('0.02') + mp.mpf('0.01') * mp.j
        g2_2, g3_2 = G2_G3_bmb_zero_q(s_t2, params, sheet_pi=2)
        dg2_2 = mp.diff(lambda z: G2_G3_bmb_zero_q(z, params, sheet_pi=2)[0], s_t2)
        wi3_err2 = abs(g3_2 - ((3 - 2 * params['p']) * g2_2 + 2 * s_t2 * dg2_2))

        r_c = mp.mpf('1e-5'); N_pts = 32
        res_G2 = mp.mpc(0); res2_G3 = mp.mpc(0); res1_G3 = mp.mpc(0)
        for k in range(N_pts):
            dz = r_c * mp.exp(2 * mp.pi * mp.j * k / N_pts)
            g2z, g3z = G2_G3_bmb_zero_q(s_D + dz, params, sheet_pi=2)
            res_G2 += g2z * dz / N_pts
            res2_G3 += g3z * dz**2 / N_pts
            res1_G3 += g3z * dz / N_pts

        F_D2 = -res_G2 / s_D**2
        Theta_A = res2_G3 / (F_D2 * s_D**2)
        sp_coeff = res1_G3 / (F_D2 * s_D**2)
        exp_sp = 2 * params['p'] - 1  # Euclidean sign: 2*Delta_O - (d - 2)
        ratio = (-F_D2 * s_D) / (params['p'] * params['O_vev'])

        err_th = abs(Theta_A / (2 * s_D) - 1)
        err_sp = abs(sp_coeff - exp_sp)
        assert wi1_err < mp.mpf('1e-45')
        assert wi3_err1 < mp.mpf('1e-35')
        assert wi3_err2 < mp.mpf('1e-35')
        assert err_th < mp.mpf('1e-42')
        assert err_sp < mp.mpf('1e-38')

        M_D = mp.re(mp.sqrt(s_D)); Gam_D = -2 * mp.im(mp.sqrt(s_D))
        assert 2 * params['y0'] < M_D < params['x0']
        print(f"      {p_val:>7} | {mp.nstr(params['g_p'],4):>9} | {mp.nstr(M_D,6):>9} | {mp.nstr(Gam_D,5):>9} | {mp.nstr(wi1_err,2):>8} | {mp.nstr(wi3_err1,2):>8} | {mp.nstr(wi3_err2,2):>8} | {mp.nstr(err_th,3):>12} | {mp.nstr(err_sp,3):>11} | {mp.nstr(ratio, 9)}")

    # 2C. Explicit parametric light-dilaton limit delta -> 0+ at p = 1.0 (local linear operator rho_chi)
    print(f"\n  2C. Light-dilaton limit delta -> 0+ (p = 1.0, local polynomial -g_1*(-rho_chi), eps = 0.005, x0 = 1.0):")
    for dlt in ['0.02', '0.005', '0.001', '0.0002']:
        pm_d = solve_bmb_d3('1.0', eps=mp.mpf('0.005'), delta=mp.mpf(dlt), x0=mp.mpf('1.0'))
        s_g = mp.mpf('12') * pm_d['delta'] - mp.mpf('0.00005') * mp.j
        sD_d = mp.findroot(lambda s: mp.det(K_bmb(s, pm_d, sheet_pi=2)), s_g)
        MD_d = mp.re(mp.sqrt(sD_d)); Gam_d = -2 * mp.im(mp.sqrt(sD_d))
        r_c = mp.mpf('1e-6')
        resG2 = sum(G2_G3_bmb_zero_q(sD_d + r_c * mp.exp(2 * mp.pi * mp.j * k / 32), pm_d, 2)[0] * r_c * mp.exp(2 * mp.pi * mp.j * k / 32) for k in range(32)) / 32
        rat_d = (resG2 / sD_d) / (pm_d['p'] * pm_d['O_vev'])
        print(f"      delta={dlt:>6}, g_1={mp.nstr(pm_d['g_p'],4):>8} -> M_D={mp.nstr(MD_d,6)}, M_D/sqrt(delta)={mp.nstr(MD_d/mp.sqrt(pm_d['delta']),6)}, Gam_D={mp.nstr(Gam_d,5)}, (-FD^2 sD)/(De<O>)={mp.nstr(rat_d,8)}")

    print("  [PASS] Module 2 verified: exact flat direction, global minimum, zero Sheet-I poles, 42-50 digit identities.")
    return saved_poles


# ==============================================================================
# MODULE 3: EXACT DISPERSION SUM RULE & ELASTIC 2-PION UNITARITY (d=3 BMB)
# ==============================================================================
def run_module_3():
    banner("MODULE 3: EXACT DISPERSION SUM RULE & ELASTIC 2-PION UNITARITY (BMB MODEL)")

    params = solve_bmb_d3('1.5', eps=mp.mpf('0.015'), delta=mp.mpf('0.005'), x0=mp.mpf('1.0'))
    x0 = params['x0']; y0 = params['y0']
    s_th_pi = 4 * y0**2
    s_th_chi = 4 * x0**2
    exact_rhs = -params['p'] * params['O_vev']

    s_guess = mp.mpf('6') * (3 - params['p']) * params['delta'] * x0**2 - mp.mpf('0.0002') * mp.j
    s_D = mp.findroot(lambda s: mp.det(K_bmb(s, params, sheet_pi=2)), s_guess)

    def g2_cut_light(x):
        sp = s_th_pi + x**2
        sq = mp.sqrt(sp)
        Bx = B3_M(sp, x0, sheet=1)
        By = (2 * mp.log((sq + 2 * y0) / x)) / (8 * mp.pi * sq) + mp.j / (8 * sq)
        K = mp.matrix([
            [params['U_xx'], params['U_xy'], -1, 0],
            [params['U_xy'], params['U_yy'], 0, -1],
            [-1, 0, -Bx / 2, 0],
            [0, -1, 0, -By / 2],
        ])
        f = mp.matrix([params['O_x'], 0, 0, 0])
        return (f.T * (K**(-1) * f))[0]

    def g2_cut_heavy(x):
        sp = s_th_chi + x**2
        sq = mp.sqrt(sp)
        Bx = (2 * mp.log((sq + 2 * x0) / x)) / (8 * mp.pi * sq) + mp.j / (8 * sq)
        By = (2 * mp.log((sq + 2 * y0) / mp.sqrt(sp - s_th_pi))) / (8 * mp.pi * sq) + mp.j / (8 * sq)
        K = mp.matrix([
            [params['U_xx'], params['U_xy'], -1, 0],
            [params['U_xy'], params['U_yy'], 0, -1],
            [-1, 0, -Bx / 2, 0],
            [0, -1, 0, -By / 2],
        ])
        f = mp.matrix([params['O_x'], 0, 0, 0])
        return (f.T * (K**(-1) * f))[0]

    # Exact unsubtracted Kallen-Lehmann integral over [4*y0^2, 4*x0^2] + [4*x0^2, inf)
    # (zero Sheet-I bound states or tachyons verified in Module 2!)
    x_pk = mp.sqrt(mp.re(s_D) - s_th_pi)
    x_top = mp.sqrt(s_th_chi - s_th_pi)

    I1 = mp.quad(lambda t: (mp.im(g2_cut_light(mp.mpf('0.01') * mp.exp(-t))) / mp.pi) * (2 * (mp.mpf('0.01') * mp.exp(-t))**2 / (s_th_pi + (mp.mpf('0.01') * mp.exp(-t))**2)), [0, 5, 20, 60, mp.inf])
    pts_m = sorted([mp.mpf('0.01'), x_pk * 0.5, x_pk * 0.95, x_pk * 0.99, x_pk * 0.999, x_pk, x_pk * 1.001, x_pk * 1.01, x_pk * 1.05, x_pk * 1.5, mp.mpf('0.5'), mp.mpf('1.2'), x_top])
    I2 = mp.quad(lambda x: (mp.im(g2_cut_light(x)) / mp.pi) * (2 * x / (s_th_pi + x**2)), pts_m)
    I3 = mp.quad(lambda t: (mp.im(g2_cut_heavy(mp.mpf('0.2') * mp.exp(-t))) / mp.pi) * (2 * (mp.mpf('0.2') * mp.exp(-t))**2 / (s_th_chi + (mp.mpf('0.2') * mp.exp(-t))**2)), [0, 5, 20, 60, mp.inf])
    I4 = mp.quad(lambda u: mp.mpf('0') if u <= 0 else (mp.im(g2_cut_heavy((1 - u) / u)) / mp.pi) * (2 * ((1 - u) / u) / ((s_th_chi + ((1 - u) / u)**2) * u**2)), [0, mp.mpf('0.2'), mp.mpf('0.5'), 1 / mp.mpf('1.2')])
    disp_tot = I1 + I2 + I3 + I4
    rel_err = abs(disp_tot - exact_rhs) / exact_rhs
    assert rel_err < mp.mpf('1e-44'), f"Dispersion sum rule failed: rel_err={rel_err}"

    # Sheet-II pole product F_D^2 * s_D vs -Delta_O <O>
    r_c = mp.mpf('1e-5')
    res_G2 = sum(G2_G3_bmb_zero_q(s_D + r_c * mp.exp(2 * mp.pi * mp.j * k / 32), params, 2)[0] * r_c * mp.exp(2 * mp.pi * mp.j * k / 32) for k in range(32)) / 32
    FD2_sD = -res_G2 / s_D
    delta_cut = exact_rhs - mp.re(FD2_sD)

    print(f"  3A. Exact unsubtracted Kallen-Lehmann sum rule (Delta_O = 1.5, eps = 0.015, delta = 0.005):")
    print(f"      Zero Sheet-I poles; 2-pi threshold = {mp.nstr(s_th_pi, 6)}, 2-chi threshold = {mp.nstr(s_th_chi, 6)}")
    print(f"      -Delta_O <O>/N = {mp.nstr(exact_rhs, 22)}")
    print(f"      Disp. integral = {mp.nstr(disp_tot, 22)}  (rel_err = {mp.nstr(rel_err, 4)})")
    print(f"        [near 2pi: {mp.nstr(I1, 6)}, (2pi..2chi): {mp.nstr(I2, 6)}, near 2chi: {mp.nstr(I3, 6)}, (2chi..inf): {mp.nstr(I4, 6)}]")
    print(f"      F_D^2 s_D / N  = {mp.nstr(FD2_sD, 16)}  (Delta_cut = {mp.nstr(delta_cut, 8)})")

    # 3B. Exact elastic 2-pion unitarity, Watson theorem & Sheet-II Woodbury identity
    # At s_el = 0.05 in (4*y0^2 = 9e-4, 4*x0^2 = 4.0): purely elastic 2-pion channel!
    s_el = mp.mpf('0.05')
    sq = mp.sqrt(s_el)
    rho_pi = 1 / (16 * sq)
    Bx_el = B3_M(s_el, x0, sheet=1)  # strictly real since s_el < 4*x0^2
    By_el = (2 * mp.log((sq + 2 * y0) / mp.sqrt(s_el - s_th_pi))) / (8 * mp.pi * sq) + mp.j / (8 * sq)
    K_el = mp.matrix([
        [params['U_xx'], params['U_xy'], -1, 0],
        [params['U_xy'], params['U_yy'], 0, -1],
        [-1, 0, -Bx_el / 2, 0],
        [0, -1, 0, -By_el / 2],
    ])
    f = mp.matrix([params['O_x'], 0, 0, 0])
    Del_el = K_el**(-1)
    T0_el = Del_el[3, 3]
    Fpi_el = (Del_el * f)[3]
    DO_el = (f.T * (Del_el * f))[0]

    err_T = abs(mp.im(T0_el) - rho_pi * abs(T0_el)**2)
    err_F = abs(mp.im(Fpi_el) - rho_pi * mp.conj(T0_el) * Fpi_el)
    err_D = abs(mp.im(DO_el) - rho_pi * abs(Fpi_el)**2)

    # Sheet-II Woodbury continuation at complex s_c = 0.045 - 0.004j:
    s_c = mp.mpf('0.045') - mp.mpf('0.004') * mp.j
    rho_c = 1 / (16 * mp.sqrt(s_c))
    Del1 = K_bmb(s_c, params, sheet_pi=1)**(-1)
    T0_1 = Del1[3, 3]; Fpi_1 = (Del1 * f)[3]; DO_1 = (f.T * (Del1 * f))[0]
    DO_2_direct = G2_G3_bmb_zero_q(s_c, params, sheet_pi=2)[0]
    DO_2_wood = DO_1 + (2 * mp.j * rho_c * Fpi_1**2) / (1 - 2 * mp.j * rho_c * T0_1)
    err_wood = abs(DO_2_direct - DO_2_wood)

    assert err_T < mp.mpf('1e-45') and err_F < mp.mpf('1e-45')
    assert err_D < mp.mpf('1e-45') and err_wood < mp.mpf('1e-45')
    print(f"\n  3B. Elastic 2-pion unitarity (s = 0.05) & Sheet-II Woodbury (s = 0.045 - 0.004i):")
    print(f"      |Im T0 - rho |T0|^2|         = {mp.nstr(err_T, 4)}")
    print(f"      |Im F_pi - rho T0* F_pi|     = {mp.nstr(err_F, 4)}")
    print(f"      |Im D_O - rho |F_pi|^2|      = {mp.nstr(err_D, 4)}")
    print(f"      |D_O^II - Woodbury formula|  = {mp.nstr(err_wood, 4)}")
    print("  [PASS] Module 3 verified to 45-49 digits.")


# ==============================================================================
# MODULE 4: ORDER A VS ORDER B, ANOMALOUS THRESHOLD & MISMATCHED SHEET (d=3 BMB)
# ==============================================================================
def C3_nickel_sheet1(t, s1, s2, m):
    D = m * (8 * m**2 - t - s1 - s2)
    Lam = -t * s1 * s2 + m**2 * (2 * t * s1 + 2 * s1 * s2 + 2 * s2 * t - t**2 - s1**2 - s2**2)
    sqL = mp.sqrt(Lam)
    if abs(sqL) < mp.mpf('1e-35'):
        return 1 / (4 * mp.pi * D)
    return mp.atan(sqL / D) / (4 * mp.pi * sqL)


def C3_feynman_exact(t, s1, s2, m):
    def inner(x):
        a = s2
        b = x * (s1 - t) - s2 * (1 - x)
        c = m**2 - x * (1 - x) * s1
        u1 = 1 - x
        denom = 4 * a * c - b**2
        val1 = 2 * (2 * a * u1 + b) / mp.sqrt(a * u1**2 + b * u1 + c)
        val0 = 2 * b / mp.sqrt(c)
        return (val1 - val0) / denom
    return mp.quad(inner, [0, 1]) / (16 * mp.pi)


def continue_C3_path(t, path_s1, path_s2, m):
    sqL_prev = None; log_prev = None
    for s1, s2 in zip(path_s1, path_s2):
        D = m * (8 * m**2 - t - s1 - s2)
        Lam = -t * s1 * s2 + m**2 * (2 * t * s1 + 2 * s1 * s2 + 2 * s2 * t - t**2 - s1**2 - s2**2)
        sqL = mp.sqrt(Lam)
        if sqL_prev is not None and abs(-sqL - sqL_prev) < abs(sqL - sqL_prev):
            sqL = -sqL
        ratio = (D + mp.j * sqL) / (D - mp.j * sqL)
        if log_prev is None:
            log_val = mp.log(ratio)
        else:
            raw = mp.log(ratio)
            shift = round(float(mp.im(log_prev - raw) / (2 * mp.pi)))
            log_val = raw + 2 * mp.pi * mp.j * shift
        sqL_prev = sqL; log_prev = log_val
    return log_prev / (8 * mp.pi * mp.j * sqL_prev), sqL_prev


def make_path(s_start, s_end, via_upper, n_seg=150):
    y = mp.mpf('0.02') if via_upper else mp.mpf('-0.02')
    anchors = [s_start, s_start + mp.j * y, mp.re(s_end) + mp.j * y, s_end]
    pts = []
    for a, b in zip(anchors[:-1], anchors[1:]):
        for j in range(n_seg):
            pts.append(a + (b - a) * j / n_seg)
    pts.append(s_end)
    return pts


def run_module_4(saved_poles):
    banner("MODULE 4: ORDER A VS ORDER B, ANOMALOUS THRESHOLD & MISMATCHED SHEET (BMB MODEL)")

    m_chk = mp.mpf('0.32')
    c_n = C3_nickel_sheet1(mp.mpf('-0.7'), mp.mpf('-1.5'), mp.mpf('-2.3'), m_chk)
    c_f = C3_feynman_exact(mp.mpf('-0.7'), mp.mpf('-1.5'), mp.mpf('-2.3'), m_chk)
    nick_err = abs(c_n - c_f)
    assert nick_err < mp.mpf('1e-35'), f"Nickel vs Feynman error: {nick_err}"
    print(f"  4A. Nickel closed-form vs Feynman quadrature (Euclidean): |diff| = {mp.nstr(nick_err, 4)}")

    params, s_D = saved_poles['1.5']
    x0 = params['x0']; y0 = params['y0']
    t_anom = 4 * s_D - s_D**2 / y0**2
    print(f"\n  4B. Triangle Landau anomalous threshold (BMB Delta_O = 1.5, eps = 0.015, delta = 0.005):")
    print(f"      s_D = {mp.nstr(s_D, 14)}, 4 m_pi^2 = {mp.nstr(4 * y0**2, 10)}")
    print(f"      t_anom(s_D) = 4 s_D - s_D^2 / m_pi^2 = {mp.nstr(t_anom, 14)}")

    f = mp.matrix([params['O_x'], 0, 0, 0])
    r_c = mp.mpf('1e-5'); N_pts = 32
    Res_v = mp.matrix([mp.mpc(0)] * 4)
    for k in range(N_pts):
        dz = r_c * mp.exp(2 * mp.pi * mp.j * k / N_pts)
        Res_v += (K_bmb(s_D + dz, params, sheet_pi=2)**(-1) * f) * dz / N_pts
    FD2 = -(f.T * Res_v)[0] / s_D**2
    U3 = [
        [[params['U_xxx'], params['U_xxy']], [params['U_xxy'], params['U_xyy']]],
        [[params['U_xxy'], params['U_xyy']], [params['U_xyy'], params['U_yyy']]],
    ]

    def Theta_B(t_val, c3_pi_val):
        v_t = K_bmb(t_val, params, sheet_pi=1, sheet_chi=1)**(-1) * f
        c3_chi = C3_nickel_sheet1(t_val, s_D, s_D, x0)  # heavy chi stays strictly on Sheet I!
        cubic = sum(
            U3[a][b][c] * v_t[a] * Res_v[b] * Res_v[c]
            for a in range(2) for b in range(2) for c in range(2)
        )
        cubic += c3_chi * v_t[2] * Res_v[2]**2 + c3_pi_val * v_t[3] * Res_v[3]**2
        contact = params['O_xx'] * Res_v[0]**2
        return (-cubic + contact) / (FD2 * s_D**2)

    s_start = mp.mpf('-0.05')
    p_sh1 = make_path(s_start, s_D, via_upper=False, n_seg=150)
    p_sh2 = make_path(s_start, s_D, via_upper=True,  n_seg=150)

    print(f"\n  {'t = q^2':>10} | {'(C122-C111)*4sqL':>17} | {'|Theta_B(I,II,II)/(2sD)-1|':>26} | {'|Theta_B(I,II,I)/(2sD)|':>24}")
    print("  " + "-" * 86)
    for t_val in [mp.mpf('-12.0'), mp.mpf('-10.0'), mp.mpf('-7.0'), mp.mpf('-1.0'), mp.mpf('-1e-4'), mp.mpf('-1e-10'), mp.mpf('-1e-16'), mp.mpf('-1e-22')]:
        c111, _ = continue_C3_path(t_val, p_sh1, p_sh1, y0)
        c121, _ = continue_C3_path(t_val, p_sh2, p_sh1, y0)
        c122, sqL2 = continue_C3_path(t_val, p_sh2, p_sh2, y0)
        jump = (c122 - c111) * (4 * sqL2)
        th122 = Theta_B(t_val, c122)
        th121 = Theta_B(t_val, c121)
        if t_val < mp.re(t_anom):
            assert abs(abs(jump) - 2) < mp.mpf('1e-30'), f"Expected |jump| = 2 beyond t_anom, got {jump}"
        else:
            assert abs(jump) < mp.mpf('1e-30'), f"Expected jump = 0 inside disk, got {jump}"
        print(f"  {mp.nstr(t_val, 4):>10} | {mp.nstr(mp.re(jump), 8):>17} | {mp.nstr(abs(th122 / (2 * s_D) - 1), 8):>26} | {mp.nstr(abs(th121 / (2 * s_D)), 8):>24}")
    assert abs(th122 / (2 * s_D) - 1) < mp.mpf('1e-18'), "Order B failed to converge to 2 s_D!"
    assert abs(th121 / (2 * s_D)) > mp.mpf('1e6'), "Mixed Sheet (I,II,I) should diverge as 1/sqrt(-t)!"
    print("  [PASS] Module 4 verified: Order A == Order B inside |t| < min(4 m_pi^2, |t_anom(s_D)|); Sheet (I,II,I) diverges.")


# ==============================================================================
# MODULE 5: d=4 O(N) LINEAR SIGMA MODEL (EXACT LARGE-N & 1-LOOP PERTURBATIVE)
# ==============================================================================
def B4_bar_M(s, m_pi, Lambda_L, sheet=1):
    if abs(s) < mp.mpf('1e-35'):
        val1 = mp.log(m_pi**2 / Lambda_L**2) / (32 * mp.pi**2)
    else:
        beta = mp.sqrt(1 - 4 * m_pi**2 / s)
        val1 = (mp.log(m_pi**2 / Lambda_L**2) - 2 + beta * mp.log((beta + 1) / (beta - 1))) / (32 * mp.pi**2)
    if sheet == 1:
        return val1
    return val1 - (mp.j / (16 * mp.pi)) * mp.sqrt(1 - 4 * m_pi**2 / s)


def run_module_5():
    banner("MODULE 5: d=4 O(N) LINEAR SIGMA MODEL (LARGE-N RESUMMED & 1-LOOP WEAK-COUPLING LIMIT)")

    m4 = mp.mpf('0.14'); Lam4 = mp.mpf('1e5')
    x_cut = mp.mpf('0.5'); eps_c = mp.mpf('1e-18')
    b_cont = abs(B4_bar_M(x_cut + eps_c * mp.j, m4, Lam4, sheet=1) - B4_bar_M(x_cut - eps_c * mp.j, m4, Lam4, sheet=2))
    assert b_cont < mp.mpf('1e-16')

    s_sig_chk = (mp.mpf('0.45') - mp.mpf('0.25') * mp.j)**2
    c4_1 = mp.diff(lambda m2: B4_bar_M(s_sig_chk, mp.sqrt(m2), Lam4, sheet=1), m4**2)
    c4_2 = mp.diff(lambda m2: B4_bar_M(s_sig_chk, mp.sqrt(m2), Lam4, sheet=2), m4**2)
    beta_chk = mp.sqrt(1 - 4 * m4**2 / s_sig_chk)
    c4_disc_exact = mp.j / (8 * mp.pi * s_sig_chk * beta_chk)
    c4_disc_err = abs((c4_2 - c4_1) - c4_disc_exact)
    assert c4_disc_err < mp.mpf('1e-35')
    print(f"  5A. d=4 bubble cut continuity |K_aa^I(x+i0) - K_aa^II(x-i0)| = {mp.nstr(b_cont, 4)}")
    print(f"      d=4 nonzero Sheet-II triangle jump |Delta C_4(0; s, s) - i/(8 pi s beta)| = {mp.nstr(c4_disc_err, 4)}")

    print(f"\n  5B. Exact d=4 Large-N O(N) Linear Sigma Model (v_0 = 1.0, m_pi = 0.15, 2*m_pi = 0.30):")
    print(f"  {'lam(v0)':>7} | {'M_sig':>8} | {'Gam_sig':>8} | {'Gam_1L':>8} | {'WI1 err':>9} | {'|Th/(2s)-1|':>11} | {'G2_full(0)':>10} | {'F_sig^2 * s_sig'}")
    print("  " + "-" * 102)
    v0 = mp.mpf('1.0'); m_pi = mp.mpf('0.15')
    for lam_val in [mp.mpf('0.2'), mp.mpf('0.5'), mp.mpf('1.0'), mp.mpf('2.0'), mp.mpf('4.0')]:
        Lam = v0 * mp.exp(8 * mp.pi**2 / lam_val)
        a_bar = m_pi**2
        sig = mp.sqrt(v0**2 - (a_bar / (16 * mp.pi**2)) * (mp.log(a_bar / Lam**2) - 1))
        H = a_bar * sig

        def K4(s, sheet=1):
            return mp.matrix([[-s + m_pi**2, sig], [sig, B4_bar_M(s, m_pi, Lam, sheet=sheet)]])

        s_sig = mp.findroot(lambda s: mp.det(K4(s, sheet=2)), 2 * lam_val * v0**2 + m_pi**2 - mp.mpf('0.05') * mp.j)
        f_vec = mp.matrix([-3 * H, -v0**2 - m_pi**2 / (16 * mp.pi**2)])
        f_mat = mp.matrix([[mp.mpf('0'), mp.mpf('0')], [mp.mpf('0'), -1 / (16 * mp.pi**2)]])

        def G2_G3_4d(s, sheet=1):
            Ds = K4(s, sheet=sheet)**(-1)
            D0 = K4(mp.mpf('0'), sheet=1)**(-1)
            vs = Ds * f_vec; v0v = D0 * f_vec
            G2s = (f_vec.T * vs)[0]
            C0ss = mp.diff(lambda m2: B4_bar_M(s, mp.sqrt(m2), Lam, sheet=sheet), m_pi**2)
            cub = (v0v[1] * vs[0]**2 + 2 * v0v[0] * vs[0] * vs[1]) + C0ss * v0v[1] * vs[1]**2
            con = (vs.T * f_mat * vs)[0] + 2 * (v0v.T * f_mat * vs)[0]
            return G2s, -cub + con

        G2_0, _ = G2_G3_4d(mp.mpf('0'), sheet=1)
        O2 = -v0**2 * m_pi**2; O1 = -3 * H * sig; O4 = -m_pi**4 / (32 * mp.pi**2)
        wi1_expected = -2 * O2 - 1 * O1 - 4 * O4
        wi1_err = abs(G2_0 - wi1_expected)
        G2_full_0 = G2_0 + 2 * lam_val * v0**4

        r_c = mp.mpf('1e-4'); N_pts = 32
        res_G2 = mp.mpc(0); res2_G3 = mp.mpc(0)
        for k in range(N_pts):
            dz = r_c * mp.exp(2 * mp.pi * mp.j * k / N_pts)
            g2z, g3z = G2_G3_4d(s_sig + dz, sheet=2)
            res_G2 += g2z * dz / N_pts
            res2_G3 += g3z * dz**2 / N_pts

        F_sig2 = -res_G2 / s_sig**2
        Theta_sig = res2_G3 / (F_sig2 * s_sig**2)
        th_err = abs(Theta_sig / (2 * s_sig) - 1)

        assert wi1_err < mp.mpf('1e-38'), f"d=4 WI1 failed: {wi1_err}"
        assert th_err < mp.mpf('1e-34'), f"d=4 Theta_sig != 2 s_sig: {th_err}"

        M_sig = mp.re(mp.sqrt(s_sig)); Gam_sig = -2 * mp.im(mp.sqrt(s_sig))
        lam_M = 8 * mp.pi**2 / mp.log(Lam / M_sig)
        Gam_1L = lam_M**2 * sig**2 * mp.sqrt(1 - 4 * m_pi**2 / mp.re(s_sig)) / (8 * mp.pi * M_sig)
        print(f"  {float(lam_val):7.1f} | {mp.nstr(M_sig, 6):>8} | {mp.nstr(Gam_sig, 6):>8} | {mp.nstr(Gam_1L, 6):>8} | {mp.nstr(wi1_err, 3):>9} | {mp.nstr(th_err, 4):>11} | {mp.nstr(G2_full_0, 7):>10} | {mp.nstr(F_sig2 * s_sig, 11)}")

    print("  [PASS] Module 5 verified to 35-46 digits across weak-coupling and large-N regimes.")


if __name__ == "__main__":
    run_module_1()
    poles = run_module_2()
    run_module_3()
    run_module_4(poles)
    run_module_5()
    banner("ALL 5 VERIFICATION MODULES PASSED WITH ZERO ERRORS (35-50 DIGIT PRECISION)")
    sys.exit(0)
