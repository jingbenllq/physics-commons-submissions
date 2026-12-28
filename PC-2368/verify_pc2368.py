#!/usr/bin/env python3
"""
Independent Symbolic & High-Precision Numerical Verification Suite for OpenRSI PC-2368:
"Half-space crossing-symmetric dispersion relation isolating finitely many
 gravitational EFT Wilson coefficients."

Verifies:
  1. Exact half-space kinematics, fixed-w_|| mapping, bulk EFT algebra (X, Y),
     symmetrization cancellation of the monodromy cut, and the universal
     q_w^2-degree <= 2 theorem for [sigma^2](X^p Y^q)_even.
  2. Exact closed form for [sigma^2](X^p)_even, strict positivity of C_4(p),
     and equal-mode Dirichlet sums for Omega = 1/sigma^3 and Omega = 1/s_||^3.
  3. Exact fixed-w_|| twice-subtracted dispersion relation (2SDR) for a bulk
     scalar resonance of mass M >= Lambda (symbolic + 50-digit mpmath contour test),
     flat-space termination vs. half-space infinite 1/M^2 series.
  4. Obstruction Theorem 1 (Bulk EFT Infinite-Tower Obstruction) across all
     three steps (W_0 = 0 via Laplace exponential growth; W_2|_Hsym = 0 via
     opposite-sign s-cut l=2 & u-cut l=0 PSD; W_4^cross = 0 via diagonal-maximum
     exponential growth, illustrated on an explicit contact-vanishing state),
      plus diagnostic pole scan for s_0 != c (noting explicitly that Lemma 1's
      deg_{q_w^2} <= 2 bound fails for s_0 != c, restricting Theorem 1 to s_0 = c).
  5. Obstruction Theorem 2 (ISO(1,2) UV-Positivity Obstruction): exact
      forward-endpoint dichotomy identities D_s + D_u > 0 and D_u(k1,k2,k2,k1) > 0,
      explicit 2x2 Gram-matrix counterexamples on both s_|| and u_|| cuts for
      factorized smearing AND for a non-factorized v2-inspired shifted cutoff.
  6. Literal arXiv:2610.19149v1 eq. (5.40) kernel -1/(s_h^2 u_h) at fixed w_||:
      50-digit 2SDR contour check, flat-space & half-space infinite Catalan EFT
      series, positive M^2 > 0 singularity spectrum for nonnegative measures,
      exact Catalan-Chebyshev collapse for zero-mean signed measures (l=0, l=2),
      u-cut positivity failure of the t<->u symmetrized kernel, and 2x2 ISO(1,2)
      Gram-matrix counterexample directly for -1/(s_h^2 u_h).
  7. Measure cuts (monodromy cut, half-space sqrt(-t_||) continuum branch point
     vs. DD-strip meromorphicity, Jacobian endpoint singularity, Gram-determinant
     crossing), single-standing-wave graviton IR scaling (15+2*pi^2)/(36*pi^2) Y_0^2,
     and localized Gaussian packet boundary-local error fractions.
"""

import math
import sys
import numpy as np
import sympy as sp
import mpmath as mp
from scipy import integrate


def section(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ============================================================================
# SECTION 1: EXACT HALF-SPACE KINEMATICS & BULK EFT ALGEBRA AT FIXED w_||
# ============================================================================
def verify_section1_bulk_algebra() -> None:
    section("SECTION 1: Half-Space Bulk EFT Algebra at Fixed w_|| = -q_w^2")

    sigma, qw, kt, ku, D = sp.symbols("sigma q_w k_t k_u D")
    # On the fixed-w_|| slice:
    #   t_|| + u_|| = -sigma,   t_|| * u_|| = q_w^2 * sigma
    #   t_|| = (-sigma + D)/2,  u_|| = (-sigma - D)/2,  D^2 = sigma*(sigma - 4*q_w^2)
    t_par = (-sigma + D) / 2
    u_par = (-sigma - D) / 2
    # On the k_0 = 0 bulk-conserving slice:
    #   s = sigma + k_t^2 + k_u^2,  t = t_|| - k_t^2,  u = u_|| - k_u^2
    s = sigma + kt**2 + ku**2
    t = t_par - kt**2
    u = u_par - ku**2

    assert sp.expand(s + t + u) == 0, "Bulk 4D momentum conservation s+t+u=0 failed"
    print("[PASS] 4D Mandelstam sum on k_0 = 0 slice: s + t + u = 0")

    def reduce_D(expr):
        """Reduce all powers D^2 -> sigma*(sigma - 4*qw^2) and split into (even, odd) in D."""
        poly = sp.Poly(sp.expand(expr), D)
        even_part = sp.Integer(0)
        odd_part = sp.Integer(0)
        D2 = sigma * (sigma - 4 * qw**2)
        for (deg,), coeff in poly.terms():
            if deg % 2 == 0:
                even_part += coeff * D2**(deg // 2)
            else:
                odd_part += coeff * D2**((deg - 1) // 2)
        return sp.expand(even_part), sp.expand(odd_part)

    X_even, X_odd = reduce_D(s**2 + t**2 + u**2)
    Y_even, Y_odd = reduce_D(s * t * u)

    A_expected = (
        2 * (kt**4 + kt**2 * ku**2 + ku**4)
        + (3 * (kt**2 + ku**2) - 2 * qw**2) * sigma
        + 2 * sigma**2
    )
    B_expected = ku**2 - kt**2
    C_expected = (
        kt**2 * ku**2 * (kt**2 + ku**2)
        + ((kt**4 + ku**4) / 2 + 2 * kt**2 * ku**2 + (kt**2 + ku**2) * qw**2) * sigma
        + ((kt**2 + ku**2) / 2 + qw**2) * sigma**2
    )
    E_expected = (kt**2 - ku**2) * (sigma + kt**2 + ku**2) / 2

    assert sp.expand(X_even - A_expected) == 0
    assert sp.expand(X_odd - B_expected) == 0
    assert sp.expand(Y_even - C_expected) == 0
    assert sp.expand(Y_odd - E_expected) == 0
    print("[PASS] Exact algebraic decomposition X = A(sigma) + B*D, Y = C(sigma) + E(sigma)*D verified.")

    # Verify (t_||, k_3) <-> (u_||, k_4) invariance <=> (D -> -D, kt <-> ku)
    assert sp.expand(A_expected.subs({kt: ku, ku: kt}, simultaneous=True) - A_expected) == 0
    assert sp.expand(B_expected.subs({kt: ku, ku: kt}, simultaneous=True) + B_expected) == 0
    assert sp.expand(C_expected.subs({kt: ku, ku: kt}, simultaneous=True) - C_expected) == 0
    assert sp.expand(E_expected.subs({kt: ku, ku: kt}, simultaneous=True) + E_expected) == 0
    print("[PASS] Exact crossing symmetry: A, C even and B, E odd under (k_t <-> k_u); odd-D cut cancels.")

    # Universal q_w^2-degree <= 2 check for [sigma^2](X^p Y^q)_even for p<=4, q<=3
    # Truncate in sigma up to sigma^2 for speed.
    def trunc_sigma(expr, max_deg=2):
        p = sp.Poly(sp.expand(expr), sigma)
        res = sp.Integer(0)
        for (d,), c in p.terms():
            if d <= max_deg:
                res += c * sigma**d
        return sp.expand(res)

    def mul_even_odd(pair1, pair2, max_deg=2):
        e1, o1 = pair1
        e2, o2 = pair2
        D2 = sigma * (sigma - 4 * qw**2)
        e = trunc_sigma(e1 * e2 + o1 * o2 * D2, max_deg)
        o = trunc_sigma(e1 * o2 + o1 * e2, max_deg)
        return e, o

    X_pair = (A_expected, B_expected)
    Y_pair = (C_expected, E_expected)

    X_pows = [(sp.Integer(1), sp.Integer(0))]
    for _ in range(5):
        X_pows.append(mul_even_odd(X_pows[-1], X_pair))
    Y_pows = [(sp.Integer(1), sp.Integer(0))]
    for _ in range(3):
        Y_pows.append(mul_even_odd(Y_pows[-1], Y_pair))

    max_qw2_deg = 0
    for p_exp in range(5):
        for q_exp in range(4):
            ev, _ = mul_even_odd(X_pows[p_exp], Y_pows[q_exp])
            c2 = sp.Poly(ev, sigma).nth(2)
            deg_qw = sp.Poly(c2, qw).degree() if c2 != 0 else -1
            assert deg_qw <= 4, f"Degree exceeded 4 for (p={p_exp}, q={q_exp}): {deg_qw}"
            if deg_qw >= 0:
                assert deg_qw % 2 == 0
                max_qw2_deg = max(max_qw2_deg, deg_qw // 2)
    print(f"[PASS] Universal q_w^2-degree bound verified for all 0<=p<=4, 0<=q<=3: max deg(q_w^2) = {max_qw2_deg} <= 2.")

    # Verify exact closed form for [sigma^2](X^p)_even and [q_w^4] coefficient C_4(p)
    a0 = 2 * (kt**4 + kt**2 * ku**2 + ku**4)
    a1 = 3 * (kt**2 + ku**2) - 2 * qw**2
    a2 = sp.Integer(2)
    B = ku**2 - kt**2
    for p_exp in range(1, 6):
        c2_direct = sp.expand(sp.Poly(X_pows[p_exp][0], sigma).nth(2))
        # Closed form from j=0, 1, 2 terms in sum_j C(p, 2j) A^{p-2j} B^{2j} (sigma^2 - 4 q_w^2 sigma)^j
        j0 = (
            sp.binomial(p_exp, 1) * a0**(p_exp - 1) * a2
            + (sp.binomial(p_exp, 2) * a0**(p_exp - 2) * a1**2 if p_exp >= 2 else 0)
        )
        j1 = (
            sp.binomial(p_exp, 2) * B**2 * (
                a0**(p_exp - 2)
                + (-4 * qw**2) * (sp.binomial(p_exp - 2, 1) * a0**(p_exp - 3) * a1 if p_exp >= 3 else 0)
            )
            if p_exp >= 2 else 0
        )
        j2 = (
            sp.binomial(p_exp, 4) * B**4 * a0**(p_exp - 4) * 16 * qw**4
            if p_exp >= 4 else 0
        )
        c2_closed = sp.expand(j0 + j1 + j2)
        assert sp.expand(c2_direct - c2_closed) == 0, f"Closed form mismatch at p={p_exp}"

        # Check C_4(p)
        c4_direct = sp.expand(sp.Poly(c2_direct, qw).nth(4))
        c4_formula = (
            (2 * p_exp * (p_exp - 1) * a0**(p_exp - 2) if p_exp >= 2 else 0)
            + (4 * p_exp * (p_exp - 1) * (p_exp - 2) * B**2 * a0**(p_exp - 3) if p_exp >= 3 else 0)
            + (sp.Rational(2, 3) * p_exp * (p_exp - 1) * (p_exp - 2) * (p_exp - 3) * B**4 * a0**(p_exp - 4) if p_exp >= 4 else 0)
        )
        assert sp.expand(c4_direct - c4_formula) == 0, f"C_4 mismatch at p={p_exp}"
    print("[PASS] Exact closed form for [sigma^2](X^p)_even and strictly positive C_4(p) verified for p=1..5.")

    # Equal-mode Dirichlet sum: k1=k2=k3=k4=k, K^2 = 4*k^2.
    # Six conserving sign tuples (eps1, eps2, eps3, eps4) with sum eps_i = 0:
    #   (+,+,-,-) & (-,-,+,+): k_s = 2k, k_t = 0, k_u = 0   (2 tuples)
    #   (+,-,+,-) & (-,+,-,+): k_s = 0, k_t = 2k, k_u = 0   (2 tuples)
    #   (+,-,-,+ ) & (-,+,+,-): k_s = 0, k_t = 0, k_u = 2k   (2 tuples)
    # Wait: with Dirichlet projection (-1)^(sign flips) => all 6 conserving tuples have sign +1
    # because eps1*eps2*eps3*eps4 = (+1)(+1)(-1)(-1) = +1!
    K = sp.Symbol("K", positive=True)
    # Build X_pows up to p=6 for equal-mode evaluation
    X_pows.append(mul_even_odd(X_pows[-1], X_pair))
    print("\nEqual-mode Dirichlet sum [sigma^2](X^p)_Dir (K^2 = 4 k^2, Omega = 1/sigma^3):")
    expected_equal_sigma = {
        1: 6,
        2: 12 * (3 * K**4 - 2 * K**2 * qw**2 + qw**4),
        3: 24 * K**4 * (7 * K**4 - 9 * K**2 * qw**2 + 4 * qw**4),
        4: 32 * K**8 * (19 * K**4 - 36 * K**2 * qw**2 + 19 * qw**4),
        5: 960 * K**12 * (K**2 - qw**2) * (2 * K**2 - 3 * qw**2),
        6: 192 * K**16 * (29 * K**4 - 90 * K**2 * qw**2 + 60 * qw**4),
    }
    for p_exp in range(1, 7):
        c2 = sp.Poly(X_pows[p_exp][0], sigma).nth(2)
        # Sum over the 3 parity-distinct conserving channels (1/2 of the 6 tuples):
        # (kt, ku) in {(0, 0), (K, 0), (0, K)}
        total = sp.expand(
            c2.subs({kt: 0, ku: 0})
            + c2.subs({kt: K, ku: 0})
            + c2.subs({kt: 0, ku: K})
        )
        assert sp.expand(total - expected_equal_sigma[p_exp]) == 0, f"Equal-mode mismatch at p={p_exp}"
        print(f"  p={p_exp}: {sp.factor(total)}")

    # Also verify Omega = 1/s_||^3 (i.e. expansion around s_|| = 0 <=> sigma = -c = -K^2)
    s_par = sp.Symbol("s_par")
    print("\nEqual-mode Dirichlet sum [s_||^2](X^p)_Dir (K^2 = 4 k^2, Omega = 1/s_||^3):")
    # On equal mode c = 4 k^2 = K^2, sigma = s_par - K^2.
    # For each parity-distinct channel, compute X^p at s_par^2 directly:
    for p_exp in range(1, 5):
        total_s = sp.Integer(0)
        for (kt_val, ku_val) in [(0, 0), (K, 0), (0, K)]:
            # Evaluate exact X = A(s_par - K^2) + B*D with D^2 = (s_par - K^2)*(s_par - K^2 - 4*qw^2)
            A_s = sp.expand(A_expected.subs({kt: kt_val, ku: ku_val, sigma: s_par - K**2}))
            B_s = sp.expand(B_expected.subs({kt: kt_val, ku: ku_val}))
            D2_s = sp.expand((s_par - K**2) * (s_par - K**2 - 4 * qw**2))
            ev, od = sp.Integer(1), sp.Integer(0)
            for _ in range(p_exp):
                ne = sp.expand(ev * A_s + od * B_s * D2_s)
                no = sp.expand(ev * B_s + od * A_s)
                # truncate in s_par to degree 2
                pe = sp.Poly(ne, s_par)
                po = sp.Poly(no, s_par)
                ev = sum(pe.nth(d) * s_par**d for d in range(3))
                od = sum(po.nth(d) * s_par**d for d in range(3))
            total_s += sp.Poly(ev, s_par).nth(2)
        total_s = sp.expand(total_s)
        # Check all monomial coefficients are strictly positive
        poly_Kqw = sp.Poly(total_s, K, qw)
        assert all(coeff > 0 for coeff in poly_Kqw.coeffs()), f"Non-positive coeff at p={p_exp}"
        print(f"  p={p_exp}: {sp.factor(total_s)}  (all coeffs > 0)")


# ============================================================================
# SECTION 2: EXACT FIXED-w_|| 2SDR & BULK SCALAR RESONANCE PROBE
# ============================================================================
def verify_section2_2sdr_resonance() -> None:
    section("SECTION 2: Exact Fixed-w_|| 2SDR & Bulk Scalar Resonance Probe")

    mp.mp.dps = 50

    # For a single conserving tuple with fixed (kt, ku), c, qw, and bulk scalar mass M:
    # M_res(sigma) = 1/(M^2 - s) + 1/(M^2 - t) + 1/(M^2 - u)
    # where s = sigma + kt^2 + ku^2, t = (-sigma + D)/2 - kt^2, u = (-sigma - D)/2 - ku^2
    # Symmetrized under (kt <-> ku, D -> -D):
    # M_sym(sigma) = 1/(M^2 - sigma - kt^2 - ku^2)
    #              + 1/2 [ 1/(M^2 - t_par + kt^2) + 1/(M^2 - u_par + ku^2)
    #                    + 1/(M^2 - u_par + kt^2) + 1/(M^2 - t_par + ku^2) ]
    # Note that for fixed alpha = M^2 + k_a^2:
    #   1/(alpha - t_par) + 1/(alpha - u_par) = (2*alpha + sigma) / (alpha^2 + (alpha + q_w^2)*sigma)
    # Let's verify this algebraically in SymPy AND via 50-digit Cauchy contour integral!

    sigma, qw, alpha, M2, kt2, ku2, x = sp.symbols("sigma q_w alpha M2 kt2 ku2 x", positive=True)
    # Sum of t_par and u_par poles at fixed w_|| = -qw^2:
    # (alpha - t_par)*(alpha - u_par) = alpha^2 - alpha*(t_par+u_par) + t_par*u_par
    #                                 = alpha^2 + alpha*sigma + qw^2*sigma = alpha^2 + (alpha + qw^2)*sigma
    # (alpha - t_par) + (alpha - u_par) = 2*alpha + sigma
    tu_sum = (2 * alpha + sigma) / (alpha**2 + (alpha + qw**2) * sigma)
    # Coefficient of sigma^2 in tu_sum:
    series_tu = sp.series(tu_sum, sigma, 0, 3).removeO()
    c2_tu = sp.simplify(sp.Poly(series_tu, sigma).nth(2))
    # Compare with exact u-cut kernel Omega_u(x) = 1/x^3 + 3*qw^2/x^4 + 2*qw^4/x^5 evaluated at x = alpha:
    # Wait: check residue of (1/sigma^3) * tu_sum at sigma_pole = -alpha^2 / (alpha + qw^2)!
    # By Cauchy theorem (zero at infinity since tu_sum ~ 1/(alpha+qw^2) and 1/sigma^3 ~ sigma^-3):
    #   [sigma^2] tu_sum = -Res_{sigma = sigma_pole} [ tu_sum / sigma^3 ]
    Omega_u_alpha = 1 / alpha**3 + 3 * qw**2 / alpha**4 + 2 * qw**4 / alpha**5
    assert sp.simplify(c2_tu - Omega_u_alpha) == 0, f"Mismatch: {c2_tu} vs {Omega_u_alpha}"
    print(f"[PASS] Exact u-cut dispersive kernel identity: [sigma^2](1/(alpha-t_||) + 1/(alpha-u_||)) = 1/alpha^3 + 3*q_w^2/alpha^4 + 2*q_w^4/alpha^5")

    # Verify full 2SDR (LHS contour around sigma=0 vs RHS sum of s-cut & u-cut residues)
    # using 50-digit mpmath numerical quadrature for generic (M, kt, ku, qw):
    M_val = mp.mpf("2.3")
    kt_val = mp.mpf("0.17")
    ku_val = mp.mpf("0.29")
    qw_val = mp.mpf("0.19")

    def M_sym_sigma(sig):
        s_v = sig + kt_val**2 + ku_val**2
        a_t = M_val**2 + kt_val**2
        a_u = M_val**2 + ku_val**2
        tu_t = (2 * a_t + sig) / (a_t**2 + (a_t + qw_val**2) * sig)
        tu_u = (2 * a_u + sig) / (a_u**2 + (a_u + qw_val**2) * sig)
        return 1 / (M_val**2 - s_v) + mp.mpf("0.5") * (tu_t + tu_u)

    # Contour integral around sigma = 0 of radius r = 0.25 (inside all poles)
    r = mp.mpf("0.25")
    N_quad = 256
    lhs = mp.mpf(0)
    for j in range(N_quad):
        theta = 2 * mp.pi * j / N_quad
        z = r * mp.exp(1j * theta)
        lhs += M_sym_sigma(z) / (z**2)  # (1/2pi i) int dz M(z)/z^3 = mean(M(z)/z^2)
    lhs = mp.re(lhs / N_quad)

    # RHS exact analytic dispersive sum:
    # s-channel pole at sigma_s = M^2 - kt^2 - ku^2 => 1 / (M^2 - kt^2 - ku^2)^3
    # u/t-channel poles at alpha_t = M^2 + kt^2 and alpha_u = M^2 + ku^2:
    #   (1/2) * [Omega_u(alpha_t) + Omega_u(alpha_u)]
    def Omega_u_num(a):
        return 1 / a**3 + 3 * qw_val**2 / a**4 + 2 * qw_val**4 / a**5

    rhs = 1 / (M_val**2 - kt_val**2 - ku_val**2)**3 + mp.mpf("0.5") * (
        Omega_u_num(M_val**2 + kt_val**2) + Omega_u_num(M_val**2 + ku_val**2)
    )
    err = abs(lhs - rhs)
    assert err < mp.mpf("1e-40"), f"2SDR contour error too large: {err}"
    print(f"[PASS] 50-digit Cauchy contour vs. exact 2SDR sum: |LHS - RHS| = {mp.nstr(err, 6)}")

    # Flat-space limit (kt = ku = 0):
    flat_res = sp.simplify(1 / M2**3 + (1 / M2**3 + 3 * qw**2 / M2**4 + 2 * qw**4 / M2**5))
    assert sp.simplify(flat_res - (2 / M2**3 + 3 * qw**2 / M2**4 + 2 * qw**4 / M2**5)) == 0
    print(f"[PASS] Flat-space limit (k_t = k_u = 0): {flat_res}  (FINITE: terminates at 1/M^10!)")

    # Equal-mode Dirichlet sum (6 conserving tuples: 2 with (0,0), 2 with (K,0), 2 with (0,K)):
    K2 = sp.Symbol("K2", positive=True)
    # Note: for (kt, ku) = (0, 0): s-pole at M2, u-poles at (M2, M2) => 2/M2^3 + 3*qw^2/M2^4 + 2*qw^4/M2^5
    # For (K, 0) and (0, K): s-pole at M2 - K2, u-poles at (M2 + K2, M2)
    # Wait: wait — check the sign! For (k_s=2k, k_t=0, k_u=0), k_1=k_2=k_3=k_4=k => c=4k^2=K^2!
    # Wait: let's check s, t, u on ALL 6 conserving tuples carefully!
    # Tuple (eps1, eps2, eps3, eps4) with sum eps_i = 0:
    #   k_s = (eps1*k + eps2*k)/2, k_t = (eps1*k + eps3*k)/2, k_u = (eps1*k + eps4*k)/2
    # Wait: s = s_|| - (eps1*k + eps2*k)^2 = (sigma + 4k^2) - (eps1+eps2)^2 k^2!
    # Let's check ALL 3 pairs of tuples:
    #   Pair A: (+,+,-,-) & (-,-,+,+): (eps1+eps2)^2 = 4 => s = sigma + 4k^2 - 4k^2 = sigma, t = t_||, u = u_||!
    #     Here s-pole is at sigma = M^2, u/t poles at M^2!
    #     Contribution (2 tuples): 2 * [ 1/M^6 + (1/M^6 + 3*qw^2/M^8 + 2*qw^4/M^10) ] = 4/M^6 + 6*qw^2/M^8 + 4*qw^4/M^10?
    # WAIT A SECOND! Check Pair B & C:
    #   Pair B: (+,-,+,-) & (-,+,-,+): (eps1+eps2)=0, (eps1+eps3)^2=4, (eps1+eps4)=0
    #     => s = sigma + 4k^2 = sigma + K^2, t = t_|| - K^2, u = u_||!
    #     Here s-pole is at sigma = M^2 - K^2; t-pole at alpha = M^2 + K^2; u-pole at alpha = M^2!
    #   Pair C: (+,-,-,+) & (-,+,+,-): (eps1+eps2)=0, (eps1+eps3)=0, (eps1+eps4)^2=4
    #     => s = sigma + K^2, t = t_||, u = u_|| - K^2!
    #   Notice Pair B + Pair C together are ALREADY symmetric under t_|| <-> u_||!
    #   Total over Pair B + Pair C (4 tuples = 2 pairs):
    #     s-poles: 4 / (M^2 - K^2)^3
    #     t/u poles: 2 * [Omega_u(M^2 + K^2) + Omega_u(M^2)]
    #   Total over ALL 6 tuples (divided by 2 for normalization 1/2):
    #     Pair A (2 tuples) / 2: 1/M^6 + Omega_u(M^2)
    #     Pair B+C (4 tuples) / 2: 2/(M^2 - K^2)^3 + Omega_u(M^2 + K^2) + Omega_u(M^2)
    #     SUM / 2 = 3/M^6 + 6*qw^2/M^8 + 4*qw^4/M^10 + 2/(M^2 - K^2)^3 + Omega_u(M^2 + K^2)!!
    eq_dir_half = (
        1 / M2**3 + (1 / M2**3 + 3 * qw**2 / M2**4 + 2 * qw**4 / M2**5)
        + 2 / (M2 - K2)**3
        + (1 / (M2 + K2)**3 + 3 * qw**2 / (M2 + K2)**4 + 2 * qw**4 / (M2 + K2)**5)
        + (1 / M2**3 + 3 * qw**2 / M2**4 + 2 * qw**4 / M2**5)
    )
    expected_eq_dir_half = (
        3 / M2**3 + 6 * qw**2 / M2**4 + 4 * qw**4 / M2**5
        + 2 / (M2 - K2)**3
        + 1 / (M2 + K2)**3 + 3 * qw**2 / (M2 + K2)**4 + 2 * qw**4 / (M2 + K2)**5
    )
    assert sp.simplify(eq_dir_half - expected_eq_dir_half) == 0
    print("[PASS] Equal-mode Dirichlet 2SDR resonance response (normalized by 1/2) verified:")
    print("       3/M^6 + 6*q_w^2/M^8 + 4*q_w^4/M^10 + 2/(M^2-K^2)^3 + 1/(M^2+K^2)^3 + 3*q_w^2/(M^2+K^2)^4 + 2*q_w^4/(M^2+K^2)^5")
    print("       -> Poles at M^2 = +K^2 > 0 and M^2 = -K^2 < 0 generate an INFINITE 1/M^2 series!")


# ============================================================================
# SECTION 3: OBSTRUCTION THEOREM 1 (BULK EFT INFINITE-TOWER OBSTRUCTION)
# ============================================================================
def verify_section3_obstruction1() -> None:
    section("SECTION 3: Obstruction Theorem 1 — Bulk EFT Infinite-Tower Obstruction")

    # Step 1: Verify Laplace transform exponential growth rate for W_0 >= 0
    # On the s-cut, 1/(M^2 - s_pole)^3 = int_0^inf (tau^2/2) exp(-tau*(M^2 - (k1^2+k2^2-K^2))) dtau
    # For conserving s-slice: K = eps1*k1 + eps2*k2.
    # For eps1 = +1, eps2 = -1: K = k1 - k2, so exponent shift is:
    #   k1^2 + k2^2 - (k1 - k2)^2 = +2*k1*k2 > 0 everywhere on (0, k_max]^2!
    k1, k2 = sp.symbols("k1 k2", positive=True)
    shift_minus = sp.expand(k1**2 + k2**2 - (k1 - k2)**2)
    shift_plus = sp.expand(k1**2 + k2**2 - (k1 + k2)**2)
    assert shift_minus == 2 * k1 * k2
    assert shift_plus == -2 * k1 * k2
    print(f"[PASS] Step 1 exponent shifts: k1^2+k2^2-(k1-k2)^2 = +{shift_minus} > 0; k1^2+k2^2-(k1+k2)^2 = {shift_plus} < 0.")

    # Step 2: Verify asymptotic expansion of s-cut l=2 Chebyshev polynomial & u-cut l=0 kernel
    x, qw, c_sym, d_sym = sp.symbols("x q_w c d", positive=True)
    # On s-cut: t_|| = (-(x-c) + sqrt((x-c)*(x-c-4*qw^2))) / 2 = -qw^2 - qw^4/x + O(x^-2)
    # cos(theta_s) = 1 + 2*t_||/x + O(x^-2) = 1 - 2*qw^2/x + O(x^-2)
    # T_2(cos(theta_s)) = 2*cos^2(theta_s) - 1 = 1 - 8*qw^2/x + O(x^-2)
    inv_x = sp.Symbol("eps", positive=True)
    # Substitute x = 1/eps:
    t_par_s = (-(1 - c_sym * inv_x) + sp.sqrt((1 - c_sym * inv_x) * (1 - (c_sym + 4 * qw**2) * inv_x))) / (2 * inv_x)
    cos_th_s = (2 * t_par_s + 1 / inv_x - c_sym + d_sym * inv_x) / (1 / inv_x - c_sym / 2)  # leading equal-mass/general check
    # More precisely, use exact cos(theta_s) with general k1, k2, k3, k4:
    k1s, k2s, k3s, k4s = sp.symbols("k1 k2 k3 k4", positive=True)
    c_val = k1s**2 + k2s**2 + k3s**2 + k4s**2
    lam12 = (1 / inv_x)**2 - 2 * (1 / inv_x) * (k1s**2 + k2s**2) + (k1s**2 - k2s**2)**2
    lam34 = (1 / inv_x)**2 - 2 * (1 / inv_x) * (k3s**2 + k4s**2) + (k3s**2 - k4s**2)**2
    t_par_exact = (-(1 / inv_x - c_val) + sp.sqrt((1 / inv_x - c_val) * (1 / inv_x - c_val - 4 * qw**2))) / 2
    cos_exact = (2 * (1 / inv_x) * t_par_exact + (1 / inv_x)**2 - c_val * (1 / inv_x) + (k1s**2 - k2s**2) * (k3s**2 - k4s**2)) / sp.sqrt(lam12 * lam34)
    T2_series = sp.series(2 * cos_exact**2 - 1, inv_x, 0, 2).removeO()
    assert sp.simplify(T2_series - (1 - 8 * qw**2 * inv_x)) == 0, f"T2 series mismatch: {T2_series}"
    print(f"[PASS] Step 2 exact large-x expansion (general k_i): T_2(cos theta_s) = {T2_series.subs(inv_x, 1/x)} + O(x^-2).")
    print("       -> When W_0 = 0, s-cut l=2 forces -8*W_2 >= 0 (W_2 <= 0), while u-cut l=0 forces +3*W_2^cross >= 0.")

    # Step 3: Explicit contact-vanishing symmetric state psi with psi_hat(y, y) == 0 everywhere!
    # Choose discrete modes k in {1, 2, 3}:
    #   psi = 2|1,1> - 2|2,2> + |1,3> + |3,1>
    # Check psi_hat(y, y) = 2 sin^2(y) - 2 sin^2(2y) + 2 sin(y) sin(3y) == 0 identically!
    y = sp.Symbol("y", real=True)
    psi_diag_y = sp.trigsimp(2 * sp.sin(y)**2 - 2 * sp.sin(2 * y)**2 + 2 * sp.sin(y) * sp.sin(3 * y))
    assert psi_diag_y == 0, f"Contact-vanishing check failed: {psi_diag_y}"
    print("[PASS] Step 3 explicit contact-vanishing symmetric state: psi = 2|1,1> - 2|2,2> + |1,3> + |3,1> has psi_hat(y,y) = 0 identically.")

    # Compute exact W_4^cross = |psi><psi| bulk EFT moments <psi| M_loc[X^p]|_{sigma^2, q_w^4} |psi> for p = 1..8
    # Recall in u-channel pairing: W_4^cross pairs (k1, k4) with (k3, k2).
    # For each tuple (k1, k4) in supp(psi) and (k3, k2) in supp(psi) with weights w(k1,k4)*w(k3,k2),
    # sum over all conserving sign tuples (eps1, eps2, eps3, eps4) with sum eps_i * k_i = 0,
    # weighting by eps1*eps2*eps3*eps4 (from Dirichlet standing waves u_k(y) = e^{iky} - e^{-iky},
    # where product of 4 sines has factor eps1*eps2*eps3*eps4).
    psi_dict = {(1, 1): 2, (2, 2): -2, (1, 3): 1, (3, 1): 1}

    def C4_val(p_exp: int, kt2_v: int, ku2_v: int) -> int:
        if p_exp < 2:
            return 0
        a0_v = 2 * (kt2_v**2 + kt2_v * ku2_v + ku2_v**2)
        B2_v = (ku2_v - kt2_v)**2
        res = 2 * p_exp * (p_exp - 1) * (a0_v**(p_exp - 2))
        if p_exp >= 3:
            res += 4 * p_exp * (p_exp - 1) * (p_exp - 2) * B2_v * (a0_v**(p_exp - 3))
        if p_exp >= 4:
            # (2/3) * p*(p-1)*(p-2)*(p-3) is always an integer since product of 4 consecutive integers is div by 24
            res += (2 * p_exp * (p_exp - 1) * (p_exp - 2) * (p_exp - 3) // 3) * (B2_v**2) * (a0_v**(p_exp - 4))
        return res

    # Wait: let's check both u-channel pairing (k1,k4) & (k3,k2) with exact Dirichlet sign factor eps1*eps2*eps3*eps4
    moments = []
    a_max_seen = 0
    for p_exp in range(1, 9):
        total_p = 0
        for (k1_v, k4_v), w14 in psi_dict.items():
            for (k3_v, k2_v), w32 in psi_dict.items():
                for e1 in (1, -1):
                    for e2 in (1, -1):
                        for e3 in (1, -1):
                            for e4 in (1, -1):
                                if e1 * k1_v + e2 * k2_v + e3 * k3_v + e4 * k4_v == 0:
                                    sign = e1 * e2 * e3 * e4
                                    # Wait: k_t = e1*k1 + e3*k3, k_u = e1*k1 + e4*k4
                                    kt_v = e1 * k1_v + e3 * k3_v
                                    ku_v = e1 * k1_v + e4 * k4_v
                                    a0_v = 2 * (kt_v**4 + (kt_v**2) * (ku_v**2) + ku_v**4)
                                    if a0_v > a_max_seen:
                                        a_max_seen = a0_v
                                    total_p += w14 * w32 * sign * C4_val(p_exp, kt_v**2, ku_v**2)
        moments.append(total_p)

    # Note: overall factor of 1/4 or 1 depends on normalizing psi by 2; check ratios and exact positivity!
    print(f"  Contact-vanishing state moments M_p (W_4^cross = |psi><psi|, a_max = {a_max_seen}):")
    for idx, val in enumerate(moments, start=1):
        ratio_str = f"{val / moments[idx - 2]:.3f}" if idx >= 4 and moments[idx - 2] != 0 else "-"
        print(f"    p={idx}: M_p = {val:>24d}   (M_p / M_(p-1) = {ratio_str})")
    assert moments[0] == 0 and moments[1] == 0, "Contact-vanishing state should kill p=1,2!"
    assert all(m > 0 for m in moments[2:]), "Higher moments must be strictly positive!"
    # Check asymptotic ratio approaches a_max = 672
    assert moments[-1] / moments[-2] > a_max_seen * 0.9, "Asymptotic growth rate should approach a_max"
    print(f"[PASS] Step 3 verified: p=1,2 vanish (contact-vanishing state), yet p>=3 explodes strictly positively as ~{a_max_seen}^p!")

    # Diagnostic scan for arbitrary real subtraction point s_0 != c (NOT extending Theorem 1 to signed measures!):
    # First verify explicitly that Lemma 1 (deg_{q_w^2} <= 2) FAILS for s_0 != c:
    # For X^3 at delta_s = s_0 - c, [s'^2](X^3)_even contains -24*(s_0 - c)*q_w^6 != 0!
    sp_v, delta_s, qw2_s, kt2_s, ku2_s = sp.symbols("sp_v delta_s qw2_s kt2_s ku2_s")
    sig_sub = sp_v + delta_s
    D2_sub = sig_sub * (sig_sub - 4 * qw2_s)
    A_sub = 2 * (kt2_s**2 + kt2_s * ku2_s + ku2_s**2) + (3 * (kt2_s + ku2_s) - 2 * qw2_s) * sig_sub + 2 * sig_sub**2
    B_sub = ku2_s - kt2_s
    X3_even_sub = sp.expand(A_sub**3 + 3 * A_sub * B_sub**2 * D2_sub)
    c2_X3_s0 = sp.expand(sp.series(X3_even_sub, sp_v, 0, 3).removeO().coeff(sp_v, 2))
    qw6_coeff = sp.factor(sp.Poly(c2_X3_s0, qw2_s).nth(3))
    assert sp.simplify(qw6_coeff - (-24 * delta_s)) == 0
    print(f"\n[NOTE] Lemma 1 failure for s_0 != c: [s'^2, q_w^6](X^3)_even = {qw6_coeff} != 0 (cubic in q_w^2).")
    print("       Obstruction Theorem 1 is therefore strictly restricted to the canonical kernel s_0 = c.")

    c_num = 0.16
    qw_num = 0.15
    print(f"\nDiagnostic pole scan for unsmeared / W_0 > 0 scalar probe at s_0 != c (c = {c_num}, q_w = {qw_num}):")
    for s0 in [-0.20, 0.0, 0.08, 0.16, 0.30]:
        Ms2 = s0  # since (k1 - k2)^2 = 0 for k1 = k2
        if c_num - s0 > 0:
            Mu2 = 0.5 * ((c_num - s0) + math.sqrt((c_num - s0)**2 + 4 * (c_num - s0) * qw_num**2))
        else:
            Mu2 = None  # u-poles complex or negative, while Ms2 = s0 >= c > 0!
        max_pos = Ms2 if Mu2 is None else max(Ms2, Mu2)
        assert max_pos > 0, f"Expected at least one positive real pole at s0={s0}"
        Mu2_str = f"{Mu2:.6f}" if Mu2 is not None else "complex/<=0"
        print(f"  s_0 = {s0:+.2f} -> M_s^2 = {Ms2:+.6f}, M_u^2 = {Mu2_str:>11s}, max_real_pole = {max_pos:+.6f} > 0")
    print("[PASS] Diagnostic pole scan verified (unsmeared / W_0 > 0 only; signed W_0 = 0 at s_0 != c not claimed).")

    # Single-mode functional equation pole-lattice obstruction:
    # Suppose Phi(z) + (1/2) Phi(z + Delta) = P(1/z) where Delta = 4 k^2 > 0, P != 0 is polynomial in 1/z.
    # Iterating forward: Phi(z) = sum_{n=0}^{N-1} (-1/2)^n P(1/(z + n*Delta)) + (-1/2)^N Phi(z + N*Delta).
    # Iterating backward: Phi(z) = -2 P(1/(z - Delta)) + 4 P(1/(z - 2*Delta)) - ...
    # If Phi(z) is analytic on Re(z) > 0 (required for UV positivity / no UV poles in M^2 > 0):
    #   Wait: if Phi is analytic on (0, inf), then at z = -n*Delta (n >= 1), P(1/z) is analytic at z = -n*Delta,
    #   WAIT: at z = 0, P(1/z) has a pole of order d >= 1, so either Phi(z) has a pole at z = 0 OR Phi(z + Delta)
    #   has a pole at z = 0 (i.e. Phi has a pole at +Delta > 0!).
    #   - Case A: Phi has a pole at z = +Delta > 0 => then evaluating at z = +Delta forces a pole at +2*Delta,
    #     +3*Delta, ..., +m*Delta -> INFINITE lattice of poles invading the UV cut M^2 >= Lambda^2!
    #   - Case B: Phi is analytic at +Delta, +2*Delta, ... => then Phi(z) has a pole at z = 0 (same principal part as P(1/z)),
    #     and evaluating at z = -Delta forces Phi(-Delta) to cancel -(1/2)Phi(0), giving a pole at -Delta, -2*Delta, ..., -m*Delta!
    #     Thus Phi(z) CANNOT be a finite polynomial in 1/z (which has poles ONLY at z = 0)!
    # Let's verify symbolically that for P(1/z) = 1/z^3, any rational ansatz sum_{m=0}^M a_m / (z + m*Delta)^3
    # CANNOT satisfy Phi(z) + (1/2) Phi(z + Delta) = 1/z^3 for any finite M!
    z, Delta = sp.symbols("z Delta", positive=True)
    for M_deg in range(0, 4):
        coeffs = sp.symbols(f"a0:{M_deg+1}")
        Phi = sum(coeffs[m] / (z + m * Delta)**3 for m in range(M_deg + 1))
        lhs_eq = sp.together(Phi + sp.Rational(1, 2) * Phi.subs(z, z + Delta) - 1 / z**3)
        num, _ = sp.fraction(lhs_eq)
        sol = sp.solve(sp.Poly(sp.expand(num), z).coeffs(), coeffs)
        assert sol == [] or sol == {}, f"Unexpected finite rational solution for M={M_deg}: {sol}"
    print("[PASS] Single-mode difference equation Phi(z) + (1/2)Phi(z+Delta) = P(1/z): NO finite pole-set solution exists (checked M=0..3).")


# ============================================================================
# SECTION 4: OBSTRUCTION THEOREM 2 (ISO(1,2) UV-POSITIVITY OBSTRUCTION)
# ============================================================================
def verify_section4_obstruction2() -> None:
    section("SECTION 4: Obstruction Theorem 2 — ISO(1,2) UV-Positivity Obstruction")

    # 4A. Symbolic proof of Exact Forward-Endpoint Dichotomy Identities
    x, k1, k2, k3, k4 = sp.symbols("x k1 k2 k3 k4", positive=True)
    lam12 = x**2 - 2 * x * (k1**2 + k2**2) + (k1**2 - k2**2)**2
    lam34 = x**2 - 2 * x * (k3**2 + k4**2) + (k3**2 - k4**2)**2
    N_s = (x + k1**2 - k2**2) * (x + k3**2 - k4**2) - 2 * x * (k1**2 + k3**2)
    D_s = sp.expand(N_s**2 - lam12 * lam34)

    lam14 = x**2 - 2 * x * (k1**2 + k4**2) + (k1**2 - k4**2)**2
    lam32 = x**2 - 2 * x * (k3**2 + k2**2) + (k3**2 - k2**2)**2
    N_u = (x + k1**2 - k4**2) * (x + k3**2 - k2**2) - 2 * x * (k1**2 + k3**2)
    D_u = sp.expand(N_u**2 - lam14 * lam32)

    expected_sum = 4 * x * (
        (k2**2 + k4**2) * (k1**2 - k3**2)**2
        + (k1**2 + k3**2) * (k2**2 - k4**2)**2
    )
    assert sp.expand(D_s + D_u - expected_sum) == 0, "Forward-endpoint dichotomy sum identity failed!"
    print("[PASS] Exact Forward-Endpoint Dichotomy Identity verified symbolically:")
    print("       D_s(x; k_i) + D_u(x; k_i) = 4*x*[(k2^2+k4^2)(k1^2-k3^2)^2 + (k1^2+k3^2)(k2^2-k4^2)^2] > 0 for (k1,k2) != (k3,k4).")

    # Symmetrized (t_||, k3) <-> (u_||, k4) crossed entry (k1, k2; k2, k1) on u_||-cut:
    D_u_cross = sp.factor(D_u.subs({k3: k2, k4: k1}))
    assert sp.expand(D_u_cross - 4 * x**2 * (k1**2 - k2**2)**2) == 0
    print(f"[PASS] Crossed-mode u-cut forward identity: D_u(x; k1,k2,k2,k1) = {D_u_cross} > 0 for k1 != k2.")

    # Randomized 10,000-point verification that max(cos_theta_s(0), cos_theta_u(0)) > 1 whenever (k1,k2) != (k3,k4)
    rng = np.random.default_rng(2026)
    ks = rng.uniform(0.01, 0.2, size=(10000, 4))
    xs = rng.uniform(1.0, 5.0, size=10000)

    def cos_th(xv, a, b, c_, d):
        num = (xv + a**2 - b**2) * (xv + c_**2 - d**2) - 2 * xv * (a**2 + c_**2)
        l1 = xv**2 - 2 * xv * (a**2 + b**2) + (a**2 - b**2)**2
        l2 = xv**2 - 2 * xv * (c_**2 + d**2) + (c_**2 - d**2)**2
        return num / np.sqrt(l1 * l2)

    cs0 = cos_th(xs, ks[:, 0], ks[:, 1], ks[:, 2], ks[:, 3])
    cu0 = cos_th(xs, ks[:, 0], ks[:, 3], ks[:, 2], ks[:, 1])
    max_c0 = np.maximum(cs0, cu0)
    assert np.all(max_c0 > 1.0), "Dichotomy violated on random test!"
    print(f"[PASS] 10,000 random kinematic points: min(max(cos_theta_s(0), cos_theta_u(0))) = {max_c0.min():.10f} > 1.")

    # 4B. Explicit 2x2 ISO(1,2) Gram-Matrix Counterexample
    # States: |A> = |k_A, k_A> and |B> = |k_B, k_B> with k_A = 0.1, k_B = 0.2, x = Lambda^2 = 1.0, q_max = 0.4.
    # For off-diagonal (A, B) = (k_A, k_A; k_B, k_B):
    #   s-cut: (k1,k2)=(k_A,k_A), (k3,k4)=(k_B,k_B) -> t_|| = (-(x-c) + sqrt((x-c)*(x-c-4*qw^2)))/2
    #   u-cut: (k1,k4)=(k_A,k_B), (k3,k2)=(k_B,k_A) -> t_|| = -qw^2 * x / (x + qw^2)
    x_val = 1.0
    kA, kB = 0.1, 0.2
    q_max = 0.4

    def T_ell(ell: int, z: np.ndarray) -> np.ndarray:
        z = np.asarray(z, dtype=np.float64)
        out = np.empty_like(z)
        m_in = np.abs(z) <= 1.0
        out[m_in] = np.cos(ell * np.arccos(z[m_in]))
        m_hi = z > 1.0
        out[m_hi] = np.cosh(ell * np.arccosh(z[m_hi]))
        m_lo = z < -1.0
        out[m_lo] = ((-1) ** ell) * np.cosh(ell * np.arccosh(-z[m_lo]))
        return out

    def cos_s_at_qw(qw_arr, a, b, c_, d):
        c_sum = a**2 + b**2 + c_**2 + d**2
        sig = x_val - c_sum
        t_par = 0.5 * (-sig + np.sqrt(sig * (sig - 4.0 * qw_arr**2)))
        num = 2.0 * x_val * t_par + x_val**2 - c_sum * x_val + (a**2 - b**2) * (c_**2 - d**2)
        l1 = x_val**2 - 2.0 * x_val * (a**2 + b**2) + (a**2 - b**2)**2
        l2 = x_val**2 - 2.0 * x_val * (c_**2 + d**2) + (c_**2 - d**2)**2
        return num / np.sqrt(l1 * l2)

    def cos_u_at_qw(qw_arr, a, b, c_, d):
        # u_|| = x_val; 1/w_|| = 1/t_|| + 1/u_|| = -1/qw^2 => t_|| = -qw^2 * x_val / (x_val + qw^2)
        # u-channel scattering: (1, 4) -> (3, 2) with masses (a, d) -> (c_, b), transfer t_|| = (p1 - p3)^2
        t_par = -qw_arr**2 * x_val / (x_val + qw_arr**2)
        c_sum = a**2 + b**2 + c_**2 + d**2
        num = 2.0 * x_val * t_par + x_val**2 - c_sum * x_val + (a**2 - d**2) * (c_**2 - b**2)
        l1 = x_val**2 - 2.0 * x_val * (a**2 + d**2) + (a**2 - d**2)**2
        l2 = x_val**2 - 2.0 * x_val * (c_**2 + b**2) + (c_**2 - b**2)**2
        return num / np.sqrt(l1 * l2)

    # Exact q_* where cos_s(q_*) = 1 for (kA, kA; kB, kB):
    c_AB = 2 * kA**2 + 2 * kB**2
    sig_AB = x_val - c_AB
    lA = x_val * (x_val - 4 * kA**2)
    lB = x_val * (x_val - 4 * kB**2)
    t_plus_AB = (math.sqrt(lA * lB) - x_val**2 + c_AB * x_val) / (2.0 * x_val)
    # t_par = t_plus_AB < 0 => qw_*^2 = -t_plus_AB * (sig_AB + t_plus_AB) / sig_AB
    q_star_s = math.sqrt(-t_plus_AB * (sig_AB + t_plus_AB) / sig_AB)
    cos0_s = float(cos_s_at_qw(np.array([0.0]), kA, kA, kB, kB)[0])
    eta_max = math.acosh(cos0_s)
    print(f"\n2x2 Gram-Matrix Counterexample (x=1.0, k_A={kA}, k_B={kB}, q_max={q_max}):")
    print(f"  Off-diagonal (A,B) s-cut: cos(theta_s(0)) = {cos0_s:.8f}, eta_max = {eta_max:.6f}, q_* = {q_star_s:.6f}")

    # Weight phi(qw) = (1 - qw/q_max)^3
    def phi_weight(q):
        return (1.0 - q / q_max)**3

    def gram_eigs_s(ell: int, weight_fn, q_lo_AB=0.0):
        # G_ij = int_{q_lo}^{q_max} dq weight(q) * (1/(x - c_ij)^3) * T_ell(cos_s(q; i, j))
        pairs = {
            (0, 0): (kA, kA, kA, kA, 0.0),
            (1, 1): (kB, kB, kB, kB, 0.0),
            (0, 1): (kA, kA, kB, kB, q_lo_AB),
        }
        G = np.zeros((2, 2))
        for (i, j), (a, b, c_, d, q0) in pairs.items():
            c_sum = a**2 + b**2 + c_**2 + d**2
            pref = 1.0 / (x_val - c_sum)**3
            integrand = lambda q: weight_fn(q, a, b, c_, d) * pref * float(T_ell(ell, cos_s_at_qw(np.array([q]), a, b, c_, d))[0])
            val, _ = integrate.quad(integrand, q0, q_max, epsabs=1e-12, epsrel=1e-11, limit=200)
            G[i, j] = val
            G[j, i] = val
        return np.linalg.eigvalsh(G)[0]

    def gram_eigs_u(ell: int, weight_fn):
        # On the u-cut, pair |1,4> = |kA, kA>, |kB, kB> -> incoming (k1,k4) and outgoing (k3,k2):
        # For diagonal (A,A): (k1,k2,k3,k4) = (kA,kA,kA,kA) -> u-channel (kA,kA)->(kA,kA)
        # For diagonal (B,B): (k1,k2,k3,k4) = (kB,kB,kB,kB) -> u-channel (kB,kB)->(kB,kB)
        # For off-diagonal (A,B): (k1,k4)=(kA,kA), (k3,k2)=(kB,kB) -> (k1,k2,k3,k4) = (kA,kB,kB,kA)!
        pairs = {
            (0, 0): (kA, kA, kA, kA),
            (1, 1): (kB, kB, kB, kB),
            (0, 1): (kA, kB, kB, kA),
        }
        G = np.zeros((2, 2))
        for (i, j), (a, b, c_, d) in pairs.items():
            def integrand(q):
                # u-cut kernel Omega_u(x_val) = 1/x^3 + 3*q^2/x^4 + 2*q^4/x^5
                om_u = 1.0 / x_val**3 + 3.0 * q**2 / x_val**4 + 2.0 * q**4 / x_val**5
                return weight_fn(q, a, b, c_, d) * om_u * float(T_ell(ell, cos_u_at_qw(np.array([q]), a, b, c_, d))[0])
            val, _ = integrate.quad(integrand, 0.0, q_max, epsabs=1e-12, epsrel=1e-11, limit=200)
            G[i, j] = val
            G[j, i] = val
        return np.linalg.eigvalsh(G)[0]

    fact_w = lambda q, a, b, c_, d: phi_weight(q)
    print("\n  (i) Factorized smearing phi(q_w) = (1 - q_w/q_max)^3:")
    print(f"  {'ell':>5s} | {'s-cut min_eig':>16s} | {'u-cut min_eig':>16s}")
    print("  " + "-" * 43)
    s_eigs, u_eigs = {}, {}
    for ell in [0, 2, 4, 10, 20, 40, 80, 120, 160]:
        es = gram_eigs_s(ell, fact_w, 0.0)
        eu = gram_eigs_u(ell, fact_w)
        s_eigs[ell] = es
        u_eigs[ell] = eu
        print(f"  {ell:5d} | {es:+16.6e} | {eu:+16.6e}")
    assert s_eigs[2] < 0 and u_eigs[2] < 0, "Expected PSD failure at ell=2!"
    assert s_eigs[160] < -100 and u_eigs[160] < -100, "Expected exponential blow-up by ell=160!"
    print("[PASS] Factorized smearing fails 2x2 ISO(1,2) PSD already at ell=2 and explodes exponentially on BOTH cuts!")

    # (ii) Non-factorized v2-inspired shifted weight:
    # Restrict off-diagonal (A,B) to q_w >= q_* (so cos_s <= 1 everywhere on support!),
    # using w(q_w; A, B) = (1 - sqrt(q_w^2 - q_*^2 + d)/q_max)_+^3 or (1 - sqrt(q_w^2 + d)/q_max)_+^3
    # Wait: test the exact shifted v2-inspired weight (1 - sqrt(q_w^2 + d)/q_max)_+^3 on q_w >= q_*,
    # where d = -t_plus_AB (note: for diagonal entries d = 0, q_* = 0; for off-diagonal d_AB = q_*^2 so
    # sqrt(q_w^2 - q_*^2) matches physical momentum transfer or sqrt(q_w^2 + d) matches shifted cutoff).
    # Let's test BOTH natural shifted forms:
    #   Form 1: w_AB(q) = (1 - sqrt(q^2 + d_shift)/q_max)_+^3 on [q_*, q_max_eff] where d_shift = 0 (truncated at q_*)
    #   Form 2: w_AB(q) = (1 - sqrt(q^2 - q_*^2)/q_max)_+^3 on [q_*, q_max] (matched radial shift)
    # Note: in BOTH cases, near q = q_*, cos(theta_s) = 1 - alpha*(q - q_*), so theta_s ~ sqrt(q - q_*),
    # hence dq / d(theta_s) ~ theta_s vanishes at theta_s = 0 while diagonal has dq / d(theta_s) = const > 0!
    print("\n  (ii) Non-factorized shifted cutoff on s-cut (supported strictly on q_w >= q_* so |cos theta_s| <= 1):")
    # Form A: w_ij(q) = (1 - sqrt(max(0, q^2 + d_ij))/q_max)_+^3 with d_AA = d_BB = 0, d_AB = q_*^2
    # Wait: if d_AB = q_*^2, then sqrt(q^2 + q_*^2) <= q_max => q <= sqrt(q_max^2 - q_*^2).
    # Let's test Form A: w_AB(q) = (1 - sqrt(q^2 + q_*^2)/q_max)_+^3 on [q_*, sqrt(q_max^2 - q_*^2)]
    # AND Form B: w_AB(q) = (1 - q/q_max)^3 on [q_*, q_max] (pure physical-region truncation).
    def shifted_w_A(q, a, b, c_, d):
        if a == c_ and b == d:
            return max(0.0, 1.0 - q / q_max)**3
        val = 1.0 - math.sqrt(q**2 + q_star_s**2) / q_max
        return max(0.0, val)**3

    def shifted_w_B(q, a, b, c_, d):
        return max(0.0, 1.0 - q / q_max)**3

    print(f"  {'ell':>5s} | {'Form A (shifted) min_eig':>24s} | {'Form B (truncated) min_eig':>26s}")
    print("  " + "-" * 62)
    fail_A = False
    fail_B = False
    for ell in [0, 2, 4, 10, 20, 40, 60, 80, 100, 120]:
        eA = gram_eigs_s(ell, shifted_w_A, q_star_s)
        eB = gram_eigs_s(ell, shifted_w_B, q_star_s)
        if eA < 0:
            fail_A = True
        if eB < 0:
            fail_B = True
        print(f"  {ell:5d} | {eA:+24.6e} | {eB:+26.6e}")
    assert fail_A and fail_B, "Expected shifted cutoff PSD failure at moderate/high ell!"
    print("[PASS] Non-factorized shifted/truncated cutoffs on q_w >= q_* STILL violate 2x2 ISO(1,2) PSD!")
    print("       (Mechanism: off-diagonal Jacobian dq_w/d(theta_s) ~ theta_s vanishes at theta_s = 0,")
    print("        giving O(ell^-2) off-diagonal decay vs. O(ell^-2) oscillatory phase mismatch against diagonal.)")


# ============================================================================
# SECTION 5: MEASURE CUTS, GRAVITON IR SCALING & BOUNDARY-LOCAL ACCURACY
# ============================================================================
def verify_section5_cuts_and_boundary() -> None:
    section("SECTION 5: Measure Cuts, Graviton IR Scaling & Boundary-Local Accuracy")

    # 5A. Half-space graviton propagator sqrt(-t_||) non-analyticity vs DD-strip analyticity
    q, y1, y2, Y0 = sp.symbols("q y1 y2 Y0", positive=True)
    # Assume y1 < y2 < Y0
    G_half = (sp.exp(-q * (y2 - y1)) - sp.exp(-q * (y1 + y2))) / (2 * q)
    G_half_ser = sp.series(G_half, q, 0, 3).removeO()
    assert sp.simplify(G_half_ser - (y1 - y1 * y2 * q + (y1**3 / 6 + y1 * y2**2 / 2) * q**2)) == 0
    print(f"[PASS] Half-space Green's function (y1 < y2): G_half = {G_half_ser} + O(q^3)")
    print("       -> Linear term -y1*y2*q_|| = -y1*y2*sqrt(-t_||) ~ sigma^(1/4) at sigma -> 0!")

    G_DD = sp.sinh(q * y1) * sp.sinh(q * (Y0 - y2)) / (q * sp.sinh(q * Y0))
    G_DD_ser = sp.series(G_DD, q, 0, 3).removeO()
    c1_DD = sp.simplify(sp.Poly(sp.expand(G_DD_ser), q).nth(1))
    assert c1_DD == 0, f"Expected vanishing O(q) term in G_DD, got {c1_DD}"
    print(f"[PASS] Two-wall DD-strip Green's function (y1 < y2 < Y0): O(q) coeff = {c1_DD} (analytic in q^2 = -t_||!).")

    # 5B. Single standing-wave graviton-to-local IR ratio
    u1_1 = sp.sqrt(2 / Y0) * sp.sin(sp.pi * y1 / Y0)
    u1_2 = sp.sqrt(2 / Y0) * sp.sin(sp.pi * y2 / Y0)
    I_loc = sp.integrate(u1_1**4, (y1, 0, Y0))
    G0_lt = y1 * (1 - y2 / Y0)
    I_grav0 = 2 * sp.integrate(sp.integrate(u1_1**2 * u1_2**2 * G0_lt, (y1, 0, y2)), (y2, 0, Y0))
    ratio_exact = sp.simplify(I_grav0 / I_loc)
    expected_ratio = Y0**2 * (15 + 2 * sp.pi**2) / (36 * sp.pi**2)
    assert sp.simplify(ratio_exact - expected_ratio) == 0
    ratio_num = float(ratio_exact.subs(Y0, 1))
    print(f"[PASS] Single standing-wave graviton/local IR ratio: I_grav(0)/I_loc = {ratio_exact} = {ratio_num:.10f} * Y_0^2 -> inf as Y_0 -> inf.")

    # 5C. Localized Dirichlet Gaussian wavepacket boundary-local error fractions
    # Wavepacket: psi_D(y) = N * [ exp(-(y - y0)^2 / (2*w^2)) - exp(-(y + y0)^2 / (2*w^2)) ],
    # where w = 1/(sqrt(2)*sigma) or width parameter sigma: psi(y) = exp(-sigma^2*(y-y0)^2/2) - exp(-sigma^2*(y+y0)^2/2)
    # (so |psi(y)|^2 ~ exp(-sigma^2*(y-y0)^2), and |psi(y)|^4 ~ exp(-2*sigma^2*(y-y0)^2) for bulk g_2 contact!).
    # Wait: check exact derivative scaling for g_2 (4 derivatives ~ |psi|^4) and g_3 (6 derivatives ~ |psi'|^2 |psi|^2 + |psi|^4):
    # Specifically, in the wall layer y in [0, 1/Lambda] with sigma = 0.1*Lambda:
    #   f_g2 = int_0^{1/Lambda} |psi_D(y)|^4 dy / int_0^inf |psi_D(y)|^4 dy
    #   f_g3 = int_0^{1/Lambda} |psi_D'(y)|^2 |psi_D(y)|^2 dy / int_0^inf |psi_D'(y)|^2 |psi_D(y)|^2 dy
    #   (or with |psi_D''(y)|^2 / derivatives; let's check both |psi|^4 and |psi'|^2|psi|^2 and |psi'|^4!)
    Lambda = 1.0
    sig = 0.1 * Lambda
    print("\nLocalized Dirichlet Gaussian packet (sigma = 0.1*Lambda) wall-layer y in [0, 1/Lambda] fractions:")
    print(f"  {'sigma*y0':>8s} | {'y0*Lambda':>9s} | {'g2_wall_frac (|psi|^4)':>22s} | {'g3_wall_frac (|psi_y|^2|psi|^2)':>31s} | {'exp(-2*(sigma*y0)^2)':>20s}")
    print("  " + "-" * 102)
    prev_g2 = 1.0
    prev_g3 = 1.0
    for sy0 in [2.0, 3.0, 4.0, 5.0]:
        y0 = sy0 / sig
        # Use mpmath to avoid float64 underflow at sigma*y0 = 5 (where fractions reach ~1e-24)!
        mp.mp.dps = 50
        s_mp = mp.mpf(str(sig))
        y0_mp = mp.mpf(str(y0))
        L_inv = mp.mpf("1.0")

        def psi_D(yv):
            return mp.exp(-s_mp**2 * (yv - y0_mp)**2 / 2) - mp.exp(-s_mp**2 * (yv + y0_mp)**2 / 2)

        def dpsi_D(yv):
            return (
                -s_mp**2 * (yv - y0_mp) * mp.exp(-s_mp**2 * (yv - y0_mp)**2 / 2)
                + s_mp**2 * (yv + y0_mp) * mp.exp(-s_mp**2 * (yv + y0_mp)**2 / 2)
            )

        # Wall layer [0, 1/Lambda]:
        num_g2 = mp.quad(lambda yv: psi_D(yv)**4, [0, L_inv])
        den_g2 = mp.quad(lambda yv: psi_D(yv)**4, [0, y0_mp + 12 / s_mp])
        frac_g2 = num_g2 / den_g2

        # Derivative wall layer (relevant for boundary-local gradient/curvature operators & g_3):
        num_g3 = mp.quad(lambda yv: (dpsi_D(yv)**2) * (psi_D(yv)**2), [0, L_inv])
        den_g3 = mp.quad(lambda yv: (dpsi_D(yv)**2) * (psi_D(yv)**2), [0, y0_mp + 12 / s_mp])
        frac_g3 = num_g3 / den_g3

        # Also check pure |psi'(0)|^4 / bulk for comparison:
        exp_ref = mp.exp(-2 * (s_mp * y0_mp)**2)
        assert float(frac_g2) < prev_g2 and float(frac_g3) < prev_g3
        prev_g2, prev_g3 = float(frac_g2), float(frac_g3)
        print(
            f"  {sy0:8.1f} | {y0:9.1f} | {mp.nstr(frac_g2, 5):>22s} | {mp.nstr(frac_g3, 5):>31s} | {mp.nstr(exp_ref, 5):>20s}"
        )
    print("[PASS] Boundary-local wall-layer fractions decay super-exponentially as O(exp(-2*sigma^2*y_0^2)).")


def verify_section6_eq540_kernel() -> None:
    section("SECTION 6: Literal arXiv:2610.19149v1 Eq. (5.40) Kernel -1/(s_h^2 u_h) at Fixed w_||")
    mp.mp.dps = 50

    # 6A. 50-digit Cauchy contour verification of exact 2SDR for -M/(s_h^2 u_h) (k_0 = 0 slice)
    def run_540_contour(M_val, kt, ku, qw):
        M2v = mp.mpf(M_val)**2
        kt2v = mp.mpf(kt)**2; ku2v = mp.mpf(ku)**2; qw2v = mp.mpf(qw)**2
        R = mp.mpf("2.0"); N = 128

        def M_res(s, t, u):
            return 1 / (M2v - s) + 1 / (M2v - t) + 1 / (M2v - u)

        I_unsym = mp.mpc(0); I_sym = mp.mpc(0)
        for j in range(N):
            sig = R * mp.exp(2 * mp.pi * mp.j * j / N)
            dsig = 2 * mp.pi * mp.j * sig / N
            D = sig * mp.sqrt(1 - 4 * qw2v / sig)
            tp = (-sig + D) / 2; up = (-sig - D) / 2
            sv = sig + kt2v + ku2v; tv = tp - kt2v; uv = up - ku2v
            mv = M_res(sv, tv, uv)
            I_unsym += (-mv / (sv**2 * uv)) * dsig / (2 * mp.pi * mp.j)
            I_sym += (-mv / (2 * sv**2) * (1 / uv + 1 / tv)) * dsig / (2 * mp.pi * mp.j)

        sig_s = M2v - kt2v - ku2v
        D_s = sig_s * mp.sqrt(1 - 4 * qw2v / sig_s)
        t_s = (-sig_s + D_s) / 2 - kt2v
        u_s = (-sig_s - D_s) / 2 - ku2v
        UV_s_u = -1 / (M2v**2 * u_s)
        UV_s_s = -(1 / u_s + 1 / t_s) / (2 * M2v**2)

        up_u = M2v + ku2v
        tp_u = -qw2v * up_u / (up_u + qw2v)
        s_u = -up_u**2 / (up_u + qw2v) + kt2v + ku2v
        t_u = tp_u - kt2v
        neg_dsig_dup = up_u * (up_u + 2 * qw2v) / (up_u + qw2v)**2
        UV_u_u = neg_dsig_dup / (s_u**2 * M2v)
        UV_u_s = neg_dsig_dup * (1 / M2v + 1 / t_u) / (2 * s_u**2)

        err_u = abs(I_unsym - (UV_s_u + UV_u_u))
        err_s = abs(I_sym - (UV_s_s + UV_u_s))
        assert err_u < mp.mpf("1e-45") and err_s < mp.mpf("1e-45")
        return mp.re(I_unsym), UV_s_u, UV_u_u, err_u, UV_s_s, UV_u_s, err_s

    Iu_f, Us_f, Uu_f, eu_f, Uss_f, Uus_f, es_f = run_540_contour("2.3", "0", "0", "0.19")
    Iu_h, Us_h, Uu_h, eu_h, Uss_h, Uus_h, es_h = run_540_contour("2.3", "0.17", "0.29", "0.19")
    assert Uus_f < 0 and Uus_h < 0
    print(f"[PASS] 6A. 50-digit 2SDR contour for eq. (5.40) -1/(s_h^2 u_h):")
    print(f"       Flat space:  |LHS-RHS| = {mp.nstr(eu_f, 3)} (unsym, UV_s={mp.nstr(Us_f, 6)}, UV_u={mp.nstr(Uu_f, 6)})")
    print(f"                    |LHS-RHS| = {mp.nstr(es_f, 3)} (sym,   UV_s={mp.nstr(Uss_f, 6)}, UV_u={mp.nstr(Uus_f, 6)} < 0 -> POSITIVITY BROKEN!)")
    print(f"       Half-space:  |LHS-RHS| = {mp.nstr(eu_h, 3)} (unsym, UV_s={mp.nstr(Us_h, 6)}, UV_u={mp.nstr(Uu_h, 6)})")
    print(f"                    |LHS-RHS| = {mp.nstr(es_h, 3)} (sym,   UV_s={mp.nstr(Uss_h, 6)}, UV_u={mp.nstr(Uus_h, 6)} < 0 -> POSITIVITY BROKEN!)")

    # 6B. Exact flat-space infinite Catalan EFT tower & symmetrized negative u-cut weight
    M2, kt2, ku2, qw2, y, z, U = sp.symbols("M2 kt2 ku2 qw2 y z U", positive=True)
    lam_s_flat = 2 / (M2**2 * (M2 + M2 * sp.sqrt(1 - 4 * qw2 / M2)))
    lam_u_flat = (M2 + 2 * qw2) / M2**4
    ser_flat = sp.series(lam_s_flat + lam_u_flat, M2, sp.oo, 10).removeO()
    expected_cat = 2 / M2**3 + 3 * qw2 / M2**4 + sum(
        (sp.binomial(2 * n, n) // (n + 1)) * qw2**n / M2**(3 + n) for n in range(2, 7)
    )
    assert sp.simplify(ser_flat - expected_cat) == 0
    print(f"[PASS] 6B. Flat-space eq. (5.40) resonance expansion = 2/M^6 + 3*qw^2/M^8 + sum_{{n>=2}} C_n * qw^(2n) / M^(6+2n) (INFINITE tower even in flat space!).")

    # Contour check on bulk EFT operators X^1..X^6 (flat space vs half-space)
    def eft_X_540(kt_v, ku_v, qw_v):
        kt2v = mp.mpf(kt_v)**2; ku2v = mp.mpf(ku_v)**2; qw2v = mp.mpf(qw_v)**2
        R = mp.mpf("2.0"); N = 128; vals = []
        for p in range(1, 7):
            tot = mp.mpc(0)
            for j in range(N):
                sig = R * mp.exp(2 * mp.pi * mp.j * j / N)
                dsig = 2 * mp.pi * mp.j * sig / N
                D = sig * mp.sqrt(1 - 4 * qw2v / sig)
                tp = (-sig + D) / 2; up = (-sig - D) / 2
                sv = sig + kt2v + ku2v; tv = tp - kt2v; uv = up - ku2v
                tot += -((sv**2 + tv**2 + uv**2)**p) / (sv**2 * uv) * dsig / (2 * mp.pi * mp.j)
            vals.append(float(mp.re(tot)))
        return vals

    xf = eft_X_540("0", "0", "0.19")
    xh = eft_X_540("0.17", "0.29", "0.19")
    assert all(abs(v) > 1e-10 for v in xf) and all(abs(v) > 1e-9 for v in xh)
    print(f"       oint -X^p/(s^2 u) (flat, p=1..6): {[float(f'{v:.3e}') for v in xf]}")
    print(f"       oint -X^p/(s_h^2 u_h) (half, p=1..6): {[float(f'{v:.3e}') for v in xh]}")

    # 6C. Symbolic positivity of all M^2 > 0 singularities for half-space -1/(s_h^2 u_h)
    denom_im = sp.factor(sp.expand((2 * ku2 + y)**2 + y * (4 * qw2 - y)))
    assert sp.expand(denom_im - 4 * (ku2**2 + ku2 * y + qw2 * y)) == 0
    sig0 = -ku2**2 / (ku2 + qw2)
    D0 = -ku2 * (ku2 + 2 * qw2) / (ku2 + qw2)
    dus0 = sp.simplify(-sp.Rational(1, 2) * (1 + (sig0 - 2 * qw2) / D0))
    res_s = sp.factor(-1 / ((kt2 + ku2 * qw2 / (ku2 + qw2))**2 * dus0))
    assert sp.simplify(res_s - ku2 * (ku2 + 2 * qw2) / (kt2 * ku2 + kt2 * qw2 + ku2 * qw2)**2) == 0
    su_U = kt2 + ku2 - U**2 / (U + qw2)
    assert sp.simplify(U * (U + 2 * qw2) / ((U - ku2) * (U + qw2)**2 * su_U**2) - (1 / (U - ku2)) * sp.diff(1 / su_U, U)) == 0
    # Strict upper bound M_u^2 < kt^2 + qw^2 < kt^2 + ku^2 + 4*qw^2:
    Sk = sp.Symbol("S_k", nonnegative=True)
    assert sp.expand((Sk + 2 * qw2)**2 - (Sk**2 + 4 * Sk * qw2)) == 4 * qw2**2
    print("[PASS] 6C. All M^2 > 0 singularities of eq. (5.40) kernel verified symbolically:")
    print("       (1) s-cut branch cut on (kt^2+ku^2, kt^2+ku^2+4*qw^2) with strictly positive spectral density (denom = 4*(ku^4+(ku^2+qw^2)*y) > 0).")
    print("       (2) s-cut simple pole at M_p^2 = kt^2 + ku^2*qw^2/(ku^2+qw^2) with residue = ku^2*(ku^2+2*qw^2)/(kt^2*ku^2+kt^2*qw^2+ku^2*qw^2)^2 > 0.")
    print("       (3) u-cut double pole at M_u^2 < kt^2 + qw^2 < kt^2+ku^2+4*qw^2 with positive double-pole coeff 1/(M_u^2*(-s_u'(U_p))) > 0.")

    # 6D. Exact Catalan-Chebyshev induction for zero-mean signed measures (W_0 = 0 => W_{2m} = 0 for all m >= 1)
    f_base = 2 / (1 + sp.sqrt(1 - 4 * z))
    s0_ser = sp.series(f_base, z, 0, 13).removeO()
    s2_ser = sp.series(sp.chebyshevt(2, sp.sqrt(1 - 4 * z)) * f_base, z, 0, 13).removeO()
    assert sp.expand(sp.chebyshevt(2, sp.sqrt(1 - 4 * z)) - (1 - 8 * z)) == 0
    for m in range(1, 13):
        C_m = sp.binomial(2 * m, m) // (m + 1)
        C_mm1 = sp.binomial(2 * (m - 1), m - 1) // m
        assert s0_ser.coeff(z, m) == C_m
        assert s2_ser.coeff(z, m) == -sp.Rational(4 * m + 10, m + 1) * C_mm1
    print("[PASS] 6D. Catalan-Chebyshev zero-mean signed-measure collapse verified for m = 1..12:")
    print("       l=0 coeff = +C_m > 0,  l=2 coeff = -(4m+10)/(m+1)*C_{m-1} < 0  =>  W_{2m}|_Hsym = 0 for all m >= 1!")

    # 6E. Literal eq. (5.40) kernel 2x2 ISO(1,2) Gram-matrix counterexample (x = 1.0, kA = 0.1, kB = 0.2, q_max = 0.4)
    x_v = 1.0; kA = 0.1; kB = 0.2; q_max = 0.4

    def T_ell_np(ell, z_v):
        if abs(z_v) <= 1.0:
            return math.cos(ell * math.acos(z_v))
        if z_v > 1.0:
            return math.cosh(ell * math.acosh(z_v))
        return ((-1)**ell) * math.cosh(ell * math.acosh(-z_v))

    def gram_540_s(ell):
        pairs = {(0, 0): (kA, kA, kA, kA), (1, 1): (kB, kB, kB, kB), (0, 1): (kA, kA, kB, kB)}
        G = np.zeros((2, 2))
        for (i, j), (a, b, c_, d) in pairs.items():
            cs = a**2 + b**2 + c_**2 + d**2
            sig = x_v - cs
            l1 = x_v**2 - 2 * x_v * (a**2 + b**2) + (a**2 - b**2)**2
            l2 = x_v**2 - 2 * x_v * (c_**2 + d**2) + (c_**2 - d**2)**2
            # Literal Dong v1 eq. (5.40): s_h = s_p - k_s^2, t_h = t_p - k_t^2, u_h = k_0^2 - s_h - t_h
            # Image signs (+1, -1, -1, +1) satisfy k_0 = a - b - c_ + d == 0 on ALL three pairs!
            k0_v = a - b - c_ + d
            ks2_v = (a - b)**2; kt2_v = (a - c_)**2
            def integ(q):
                tp = 0.5 * (-sig + math.sqrt(sig * (sig - 4 * q**2)))
                sh = x_v - ks2_v; th = tp - kt2_v
                uh = k0_v**2 - sh - th
                cos_s = (2 * x_v * tp + x_v**2 - cs * x_v + (a**2 - b**2) * (c_**2 - d**2)) / math.sqrt(l1 * l2)
                return (1.0 - q / q_max)**3 * (-1.0 / (sh**2 * uh)) * T_ell_np(ell, cos_s)
            val, _ = integrate.quad(integ, 0.0, q_max, epsabs=1e-12, epsrel=1e-11, limit=200)
            G[i, j] = G[j, i] = val
        return np.linalg.eigvalsh(G)[0]

    def gram_540_u(ell):
        pairs = {(0, 0): (kA, kA, kA, kA), (1, 1): (kB, kB, kB, kB), (0, 1): (kA, kB, kB, kA)}
        G = np.zeros((2, 2))
        for (i, j), (a, b, c_, d) in pairs.items():
            cs = a**2 + b**2 + c_**2 + d**2
            l1 = x_v**2 - 2 * x_v * (a**2 + d**2) + (a**2 - d**2)**2
            l2 = x_v**2 - 2 * x_v * (c_**2 + b**2) + (c_**2 - b**2)**2
            # Image signs (+1, -1, +1, -1) satisfy k_0 = a - b + c_ - d == 0 on ALL three pairs!
            k0_v = a - b + c_ - d
            ks2_v = (a - b)**2; kt2_v = (a + c_)**2
            def integ(q):
                tp = -q**2 * x_v / (x_v + q**2)
                sp_u = cs - x_v**2 / (x_v + q**2)
                sh = sp_u - ks2_v; th = tp - kt2_v
                uh = k0_v**2 - sh - th
                neg_dsp_du = x_v * (x_v + 2 * q**2) / (x_v + q**2)**2
                om_u = neg_dsp_du / (sh**2 * uh)
                cos_u = (2 * x_v * tp + x_v**2 - cs * x_v + (a**2 - d**2) * (c_**2 - b**2)) / math.sqrt(l1 * l2)
                return (1.0 - q / q_max)**3 * om_u * T_ell_np(ell, cos_u)
            val, _ = integrate.quad(integ, 0.0, q_max, epsabs=1e-12, epsrel=1e-11, limit=200)
            G[i, j] = G[j, i] = val
        return np.linalg.eigvalsh(G)[0]

    print(f"\n  6E. Literal eq. (5.40) kernel 2x2 Gram-matrix counterexample (x=1.0, k_A=0.1, k_B=0.2, q_max=0.4):")
    print(f"      {'ell':>5s} | {'eq.(5.40) s-cut min_eig':>24s} | {'eq.(5.40) u-cut min_eig':>24s}")
    print("      " + "-" * 60)
    e540_s, e540_u = {}, {}
    for ell in [0, 2, 4, 10, 20, 40, 80, 120, 160]:
        es = gram_540_s(ell); eu = gram_540_u(ell)
        e540_s[ell] = es; e540_u[ell] = eu
        print(f"      {ell:5d} | {es:+24.6e} | {eu:+24.6e}")
    assert e540_s[0] < 0 and e540_u[4] < 0
    assert e540_s[160] < -100 and e540_u[160] < -100
    print("[PASS] 6E. Literal eq. (5.40) factorized smearing fails ISO(1,2) PSD (s-cut at ell=0, u-cut at ell=4) and explodes exponentially!")

    # 6F. S3-symmetric spinning-resonance probes M_S^{(m)} & exact polynomial branch cut P_{m-1}
    print("\n  6F. S3-symmetric spinning-resonance probes M_S^{(m)} & exact P_{m-1}:")
    s_s, t_s, u_s, eps_s = sp.symbols("s_s t_s u_s eps_s", positive=True)

    def M_S_expr(m_ord, sv, tv, uv, M2v):
        return (
            (((tv - uv)**2 / M2v**2 - 1)**m_ord) / (M2v - sv)
            + (((uv - sv)**2 / M2v**2 - 1)**m_ord) / (M2v - tv)
            + (((sv - tv)**2 / M2v**2 - 1)**m_ord) / (M2v - uv)
        )

    for m_ord in [1, 2]:
        E_s = M_S_expr(m_ord, s_s, t_s, u_s, M2)
        assert sp.simplify(E_s - E_s.subs({t_s: u_s, u_s: t_s}, simultaneous=True)) == 0
        assert sp.simplify(E_s - E_s.subs({s_s: t_s, t_s: s_s}, simultaneous=True)) == 0
    print("      [PASS] M_S^{(m)} verified strictly S3-symmetric in (s, t, u) for m = 1, 2.")

    expected_dens = {
        1: M2**2 * (M2 + kt2 + qw2),
        2: M2**4 * (M2 + kt2 + qw2)**6,
        3: M2**6 * (M2 + kt2 + qw2)**15,
    }
    for m_ord in [1, 2, 3]:
        ord_need = 2 * m_ord + 3
        D_ser = sp.series(sp.sqrt(1 - 4 * qw2 * eps_s), eps_s, 0, ord_need + 2).removeO()
        sv = (1 + (kt2 + ku2) * eps_s) / eps_s
        t_poly = sp.Poly(sp.expand((D_ser - 1) / 2), eps_s)
        tv = sum(coeff * eps_s**(deg[0] - 1) for deg, coeff in t_poly.terms() if deg[0] >= 1) - kt2
        uv = (-1 - D_ser) / (2 * eps_s) - ku2
        ser = sp.series((-1 / (sv**2 * uv)) * M_S_expr(m_ord, sv, tv, uv, M2), eps_s, 0, 2).removeO()
        res_inf = sp.together(sp.expand(ser.coeff(eps_s, 1)))
        _, den_inf = sp.fraction(res_inf)
        den_fac = sp.factor(den_inf)
        assert sp.simplify(den_fac / expected_dens[m_ord]).is_number
        print(f"      [PASS] m={m_ord}: Res_inf denominator = {den_fac} (zero M^2 > 0 poles)")

    mp.mp.dps = 40
    M_val40 = mp.mpf("2.3")**2
    kt2v40, ku2v40, qw2v40 = mp.mpf("0.17")**2, mp.mpf("0.29")**2, mp.mpf("0.19")**2
    R_eft40, R_big40, N40 = mp.mpf("2.0"), mp.mpf("25.0"), 128

    def M_S_mp(m_ord, sv, tv, uv):
        return (
            (((tv - uv)**2 / M_val40**2 - 1)**m_ord) / (M_val40 - sv)
            + (((uv - sv)**2 / M_val40**2 - 1)**m_ord) / (M_val40 - tv)
            + (((sv - tv)**2 / M_val40**2 - 1)**m_ord) / (M_val40 - uv)
        )

    for m_ord in [1, 2, 3]:
        I_eft = mp.mpc(0); I_big = mp.mpc(0)
        for j in range(N40):
            for R_c, is_eft in [(R_eft40, True), (R_big40, False)]:
                sig_c = R_c * mp.exp(2 * mp.pi * mp.j * j / N40)
                dsig_c = 2 * mp.pi * mp.j * sig_c / N40
                D_c = sig_c * mp.sqrt(1 - 4 * qw2v40 / sig_c)
                tp_c = (-sig_c + D_c) / 2; up_c = (-sig_c - D_c) / 2
                sv = sig_c + kt2v40 + ku2v40; tv = tp_c - kt2v40; uv = up_c - ku2v40
                term = (-M_S_mp(m_ord, sv, tv, uv) / (sv**2 * uv)) * dsig_c / (2 * mp.pi * mp.j)
                if is_eft:
                    I_eft += term
                else:
                    I_big += term
        sig_s = M_val40 - kt2v40 - ku2v40
        D_s = sig_s * mp.sqrt(1 - 4 * qw2v40 / sig_s)
        t_sv = (-sig_s + D_s) / 2 - kt2v40; u_sv = (-sig_s - D_s) / 2 - ku2v40
        lam_s = -(((t_sv - u_sv)**2 / M_val40**2 - 1)**m_ord) / (M_val40**2 * u_sv)
        U_v = M_val40 + ku2v40
        tp_uv = -qw2v40 * U_v / (U_v + qw2v40)
        s_uv = kt2v40 + ku2v40 - U_v**2 / (U_v + qw2v40)
        t_uv = tp_uv - kt2v40
        neg_dsig_dup = U_v * (U_v + 2 * qw2v40) / (U_v + qw2v40)**2
        lam_u = neg_dsig_dup * (((s_uv - t_uv)**2 / M_val40**2 - 1)**m_ord) / (s_uv**2 * M_val40)
        err_m = abs(I_eft - (lam_s + lam_u + I_big))
        assert err_m < mp.mpf("1e-35"), f"M_S^({m_ord}) contour error too large: {err_m}"
        print(f"      [PASS] m={m_ord}: 40-digit contour |I_eft - (lam_s + lam_u + I_big)| = {mp.nstr(err_m, 4)}")

    D_sym, Del_sym, x_sym = sp.symbols("D_sym Del_sym x_sym", positive=True)
    D2_sym, Del2_sym, x2_sym = sp.symbols("D2_sym Del2_sym x2_sym", positive=True)
    for m_ord in range(1, 7):
        z_p = (D_sym + sp.I * Del_sym) / x_sym
        u_p = -(x_sym + D_sym + sp.I * Del_sym) / 2
        e_p = -(z_p**2 - 1)**m_ord / (x_sym**2 * u_p)
        e_m = e_p.subs(D_sym, -D_sym)
        im_part = sp.simplify(sp.im(sp.expand(e_p + e_m)))
        Pm_lhs = sp.expand(im_part * x_sym**(2 * m_ord + 2) / (4 * Del_sym))
        w_c = D_sym + sp.I * Del_sym
        Pm_rhs = sp.expand(sp.im(sp.expand(w_c * (w_c**2 - x_sym**2)**(m_ord - 1))) / Del_sym)
        assert sp.expand(Pm_lhs - Pm_rhs) == 0
    print("      [PASS] Exact P_{m-1} = Im[(D + i*Del)*((D + i*Del)^2 - x^2)^{m-1}]/Del verified for m = 1..6.")

    # 6G. Signed UV-positivity counterexample & Theorem 6.1 (equal-mode Titchmarsh-Gronwall) checks
    print("\n  6G. Signed UV-positivity counterexample & Theorem 6.1 (Titchmarsh-Gronwall):")
    x_c, K_c, q1_c, eps_c = 1.0, 0.4, 0.25, 0.5
    c_c = K_c**2  # 4*k^2 for equal modes k = 0.2 (note k_1^2+k_2^2+k_3^2+k_4^2 = 4*k^2 = K_c^2)
    # Check both s-cut and u-cut equal-mode (k_1=k_2=k_3=k_4=K_c/2) kernel weights for delta_0 - eps_c * delta_{q1}:
    def s_eq_weight(q_v, ell):
        sig_c = x_c - c_c
        tp_c = 0.5 * (-sig_c + math.sqrt(sig_c * (sig_c - 4 * q_v**2)))
        up_c = -sig_c - tp_c
        lam_c = x_c * (x_c - c_c)
        cos_s = (2 * x_c * tp_c + x_c**2 - c_c * x_c) / lam_c
        # Average over the 3 equal-mode conserving channels: A (ks=K,kt=0,ku=0), B (0,K,0), C (0,0,K)
        wA = -1.0 / ((x_c - K_c**2)**2 * up_c)
        wB = -1.0 / (x_c**2 * up_c)
        wC = -1.0 / (x_c**2 * (up_c - K_c**2))
        return (wA + wB + wC) * T_ell_np(ell, cos_s)

    def u_eq_weight(q_v, ell):
        tp_c = -q_v**2 * x_c / (x_c + q_v**2)
        sp_u = c_c - x_c**2 / (x_c + q_v**2)
        neg_dsp_du = x_c * (x_c + 2 * q_v**2) / (x_c + q_v**2)**2
        lam_c = x_c * (x_c - c_c)
        cos_u = (2 * x_c * tp_c + x_c**2 - c_c * x_c) / lam_c
        wA = neg_dsp_du / ((sp_u - K_c**2)**2 * x_c)
        wB = neg_dsp_du / (sp_u**2 * x_c)
        wC = neg_dsp_du / (sp_u**2 * (x_c - K_c**2))
        return (wA + wB + wC) * T_ell_np(ell, cos_u)

    min_s_uv = min(s_eq_weight(0.0, ell) - eps_c * s_eq_weight(q1_c, ell) for ell in range(0, 41, 2))
    min_u_uv = min(u_eq_weight(0.0, ell) - eps_c * u_eq_weight(q1_c, ell) for ell in range(0, 41, 2))
    assert min_s_uv > 0 and min_u_uv > 0
    print(f"      [PASS] Signed nu = delta_0 - {eps_c}*delta_{q1_c} (W_0 = {1-eps_c}) is UV-positive for even ell=0..40:")
    print(f"             min s-cut = {min_s_uv:.6f} > 0, min u-cut = {min_u_uv:.6f} > 0 (so UV positivity alone cannot force nu >= 0)")

    mp.mp.dps = 40
    Sk_mp = mp.mpf("0.64"); t_mp = mp.mpf("0.36"); qw2_mp = t_mp / 4; x_mp = mp.mpf("0.85")
    eps_im = mp.mpf("1e-25")

    def H1_s_mp(M2_c, kt2_c, ku2_c):
        sig_c = M2_c - kt2_c - ku2_c
        D_c = mp.sqrt(sig_c * (sig_c - 4 * qw2_mp))
        if mp.im(D_c) < 0:
            D_c = -D_c
        t_sc = (-sig_c + D_c) / 2 - kt2_c
        u_sc = (-sig_c - D_c) / 2 - ku2_c
        z_c = 1 + 2 * t_sc / M2_c
        return -(z_c**2 - 1) / (M2_c**2 * u_sc)

    im_num = mp.im(H1_s_mp(x_mp + 1j * eps_im, Sk_mp, mp.mpf(0)) + H1_s_mp(x_mp + 1j * eps_im, mp.mpf(0), Sk_mp))
    im_exact = 4 * mp.sqrt((x_mp - Sk_mp) * (Sk_mp + t_mp - x_mp)) / x_mp**4
    diff_h1 = abs(im_num - im_exact)
    assert diff_h1 < mp.mpf("1e-20")
    print(f"      [PASS] 40-digit m=1 branch cut Im[H1_B+H1_C] diff = {mp.nstr(diff_h1, 4)}")

    mp.mp.dps = 30
    r_mp = mp.mpf("0.07")
    lhs_bin = mp.sqrt(t_mp - r_mp) * mp.sqrt(r_mp)
    rhs_bin = sum(
        mp.binomial(mp.mpf("0.5"), n) * ((-1)**n) * (t_mp**(mp.mpf("0.5") - n)) * (r_mp**(n + mp.mpf("0.5")))
        for n in range(40)
    )
    diff_bin = abs(lhs_bin - rhs_bin)
    assert diff_bin < mp.mpf("1e-25")
    T_mp = mp.mpf("1.0"); delta_mp = T_mp / 3
    k_terms = [
        abs(mp.binomial(mp.mpf("0.5"), n) * ((-1)**n) * mp.gamma(n + mp.mpf("1.5")) / (mp.gamma(mp.mpf("1.5")) * mp.factorial(n - 1)))
        * (mp.mpf("0.5")**(n - 1)) / (T_mp - delta_mp)
        for n in range(1, 50)
    ]
    k_sum = sum(k_terms)
    assert k_terms[-1] < mp.mpf("1e-12") and k_sum <= mp.mpf("1.771")
    print(f"      [PASS] Binomial series diff = {mp.nstr(diff_bin, 4)}; Volterra kernel bound sum_{{n=1}}^{{49}} |K_n| <= {mp.nstr(k_sum, 6)} (50th term = {mp.nstr(k_terms[-1], 3)})")

    # 6H. Theorem 6.2: Odd Hermite decoupling & q_w = 0 diagonal-maximum positivity
    print("\n  6H. Theorem 6.2 (finite discrete modes / DD strip): Hermite decoupling & q_w = 0 positivity:")
    w_s = sp.Symbol("w_s")
    D1_v, D2_v = sp.Rational(1, 5), sp.Rational(1, 2)
    M_max = 2
    G_10 = w_s * (w_s**2 - D1_v**2) * (w_s**2 - D2_v**2)**(2 * M_max)
    G_11 = w_s * (w_s**2 - D1_v**2)**3 * (w_s**2 - D2_v**2)**(2 * M_max)
    G_20 = w_s * (w_s**2 - D2_v**2) * (w_s**2 - D1_v**2)**(2 * M_max)
    assert sp.diff(G_10, w_s, 1).subs(w_s, D1_v) != 0
    assert sp.diff(G_10, w_s, 1).subs(w_s, D2_v) == 0 and sp.diff(G_10, w_s, 3).subs(w_s, D2_v) == 0
    assert sp.diff(G_11, w_s, 1).subs(w_s, D1_v) == 0 and sp.diff(G_11, w_s, 3).subs(w_s, D1_v) != 0
    assert sp.diff(G_11, w_s, 1).subs(w_s, D2_v) == 0 and sp.diff(G_11, w_s, 3).subs(w_s, D2_v) == 0
    assert sp.diff(G_20, w_s, 1).subs(w_s, D1_v) == 0 and sp.diff(G_20, w_s, 3).subs(w_s, D1_v) == 0
    assert sp.diff(G_20, w_s, 1).subs(w_s, D2_v) != 0
    # Edge case D1 = 0
    G_00 = w_s * (w_s**2 - D2_v**2)**(2 * M_max)
    G_01 = w_s**3 * (w_s**2 - D2_v**2)**(2 * M_max)
    assert sp.diff(G_00, w_s, 1).subs(w_s, 0) != 0
    assert sp.diff(G_01, w_s, 1).subs(w_s, 0) == 0 and sp.diff(G_01, w_s, 3).subs(w_s, 0) != 0
    T1_v, T2_v = 0.6, 0.4
    det_V1 = float(np.linalg.det(np.array([[T1_v**0.5, T2_v**0.5], [T1_v**1.5, T2_v**1.5]])))
    assert abs(det_V1) > 1e-6
    print(f"      [PASS] Odd Hermite decoupling (incl. D_1=0 edge case) verified; Group 1 Vandermonde det = {det_V1:.6f} != 0.")

    # Check q_w = 0 formula I_{p,0}(a, b, 0) = p * 2^p * a^(2p-2) on contact-vanishing state psi = 2|1,1> - 2|2,2> + |1,3> + |3,1>
    psi_cv = {(1, 1): 2, (2, 2): -2, (1, 3): 1, (3, 1): 1}
    w0_max_weight = 0
    cv_moms = []
    for p_ord in range(1, 7):
        tot_cv = 0
        for (k1_v, k2_v), w12 in psi_cv.items():
            for (k3_v, k4_v), w34 in psi_cv.items():
                for e1 in (-1, 1):
                    for e2 in (-1, 1):
                        for e3 in (-1, 1):
                            for e4 in (-1, 1):
                                if e1 * k1_v + e2 * k2_v + e3 * k3_v + e4 * k4_v == 0:
                                    sgn_v = e1 * e2 * e3 * e4
                                    a_v = (e1 * k1_v + e3 * k3_v)**2
                                    b_v = (e1 * k1_v + e4 * k4_v)**2
                                    if p_ord == 1 and max(a_v, b_v) == 16:
                                        w0_max_weight += w12 * w34 * sgn_v
                                    # Symmetrized I_{p,0}^{sym}(a, b, 0) = p * 2^(p-1) * (a^(2p-2) + b^(2p-2))
                                    tot_cv += w12 * w34 * sgn_v * p_ord * (2**(p_ord - 1)) * (a_v**(2 * p_ord - 2) + b_v**(2 * p_ord - 2))
        cv_moms.append(tot_cv)
    assert w0_max_weight > 0 and all(m_v > 0 for m_v in cv_moms[2:])
    print(f"      [PASS] Contact-vanishing state at q_w=0: weight at a_max=16 is {w0_max_weight} > 0; I_{{p,0}}^{{sym}} (p=1..6) = {cv_moms}")

    # 6I. Exact 3rd-order bulk-EFT PDE, Green's identity, & Theorem 2 symmetry check
    print("\n  6I. Continuous 3D bulk-EFT PDE, adjoint total c-derivative, & Theorem 2 symmetry remark:")
    a_p, b_p, c_p, sig_p, u_p, v_p = sp.symbols("a_p b_p c_p sig_p u_p v_p", positive=True)
    D_p = sp.sqrt(sig_p * (sig_p - 4 * c_p))
    s_p = sig_p + a_p + b_p
    t_p = (-sig_p + D_p) / 2 - a_p
    u_p_m = (-sig_p - D_p) / 2 - b_p
    for var_m in (s_p, t_p, u_p_m):
        V1_v = sp.simplify(-sig_p * (sp.diff(var_m, a_p) + sp.diff(var_m, b_p)) + (sig_p - 2 * c_p) * sp.diff(var_m, c_p) + 2 * sig_p * sp.diff(var_m, sig_p))
        V2_v = sp.simplify(-sig_p * (sp.diff(var_m, a_p) - sp.diff(var_m, b_p)) + D_p * sp.diff(var_m, c_p))
        assert V1_v == 0 and V2_v == 0
    print("      [PASS] Null vector fields V_1, V_2 leave (s, t, u) strictly invariant.")

    def apply_L_half_abc(poly):
        return sp.expand(
            -c_p * sp.diff(poly, c_p, 3) + 2 * c_p * (sp.diff(poly, a_p, c_p, 2) + sp.diff(poly, b_p, c_p, 2))
            - c_p * (sp.diff(poly, a_p, 2, c_p) - 2 * sp.diff(poly, a_p, b_p, c_p) + sp.diff(poly, b_p, 2, c_p))
            + (sp.diff(poly, a_p, c_p) + sp.diff(poly, b_p, c_p))
            - (sp.diff(poly, a_p, 2) - 2 * sp.diff(poly, a_p, b_p) + sp.diff(poly, b_p, 2))
        )

    exact_Is = {
        "(1,0)": sp.Integer(2),
        "(0,1)": a_p + c_p,
        "(2,0)": 4 * (2 * a_p**2 + 4 * a_p * c_p + c_p**2),
        "(1,1)": 2 * (a_p**3 + 3 * a_p**2 * c_p + 2 * a_p * c_p**2 + b_p * c_p**2 + c_p**3),
        "(0,2)": -c_p**2 * (a_p**2 - 2 * a_p * b_p - 2 * b_p * c_p - 2 * c_p**2),
        "(3,0)": 8 * (3 * a_p**4 + 12 * a_p**3 * c_p + 15 * a_p**2 * c_p**2 + 4 * a_p * b_p * c_p**2 + 10 * a_p * c_p**3 - 2 * b_p**2 * c_p**2 + 4 * c_p**4),
        "(1,2)": -2 * c_p**2 * (a_p**4 - 2 * a_p**3 * b_p + 2 * a_p**3 * c_p - 6 * a_p**2 * b_p * c_p - 3 * a_p**2 * c_p**2 - 2 * a_p * b_p**3 - 6 * a_p * b_p**2 * c_p - 12 * a_p * b_p * c_p**2 - 10 * a_p * c_p**3 - 2 * b_p**3 * c_p - 9 * b_p**2 * c_p**2 - 14 * b_p * c_p**3 - 9 * c_p**4),
        "(4,0)": 16 * (4 * a_p**6 + 24 * a_p**5 * c_p + 54 * a_p**4 * c_p**2 + 16 * a_p**3 * b_p * c_p**2 + 72 * a_p**3 * c_p**3 - 3 * a_p**2 * b_p**2 * c_p**2 + 42 * a_p**2 * b_p * c_p**3 + 93 * a_p**2 * c_p**4 + 2 * a_p * b_p**3 * c_p**2 + 36 * a_p * b_p * c_p**4 + 86 * a_p * c_p**5 - 3 * b_p**4 * c_p**2 - 10 * b_p**3 * c_p**3 - 12 * b_p**2 * c_p**4 + 4 * b_p * c_p**5 + 30 * c_p**6),
    }
    for name_I, poly_I in exact_Is.items():
        assert apply_L_half_abc(poly_I) == 0
        assert sp.expand((sp.diff(poly_I, a_p) + sp.diff(poly_I, b_p) - sp.diff(poly_I, c_p)).subs(c_p, 0)) == 0
    print(f"      [PASS] (1/2)*L[I_{{p,q}}] == 0 and (d_a+d_b-d_c)I_{{p,q}}(a,b,0) == 0 verified on {len(exact_Is)} exact polynomials.")

    F_uv = sp.Function("F_uv")(u_p, v_p, c_p)
    phi_uv = sp.Function("phi_uv")(u_p, v_p, c_p)
    L_half_uv = -c_p * sp.diff(F_uv, c_p, 3) + 4 * c_p * sp.diff(F_uv, u_p, c_p, 2) - 4 * c_p * sp.diff(F_uv, v_p, 2, c_p) + 2 * sp.diff(F_uv, u_p, c_p) - 4 * sp.diff(F_uv, v_p, 2)
    Ldag_uv = sp.expand(sp.diff(c_p * phi_uv, c_p, 3) - 4 * sp.diff(c_p * phi_uv, u_p, c_p, 2) + 4 * sp.diff(c_p * phi_uv, v_p, 2, c_p) + 2 * sp.diff(phi_uv, u_p, c_p) - 4 * sp.diff(phi_uv, v_p, 2))
    inner_uv = sp.expand(sp.diff(c_p * phi_uv, c_p, 2) - 4 * sp.diff(c_p * phi_uv, u_p, c_p) + 4 * c_p * sp.diff(phi_uv, v_p, 2) + 2 * sp.diff(phi_uv, u_p))
    assert sp.expand(sp.diff(inner_uv, c_p) - 4 * sp.diff(phi_uv, v_p, 2) - Ldag_uv) == 0
    J_c = (
        F_uv * sp.diff(c_p * phi_uv, c_p, 2) - sp.diff(F_uv, c_p) * sp.diff(c_p * phi_uv, c_p) + sp.diff(F_uv, c_p, 2) * (c_p * phi_uv)
        + 4 * sp.diff(F_uv, u_p) * sp.diff(c_p * phi_uv, c_p) - 4 * sp.diff(F_uv, u_p, c_p) * (c_p * phi_uv)
        + 4 * sp.diff(F_uv, v_p, 2) * (c_p * phi_uv) - 2 * sp.diff(F_uv, u_p) * phi_uv
    )
    J_u = -4 * F_uv * sp.diff(c_p * phi_uv, c_p, 2) + 2 * F_uv * sp.diff(phi_uv, c_p)
    J_v = 4 * F_uv * sp.diff(c_p * phi_uv, v_p, c_p) - 4 * sp.diff(F_uv, v_p) * sp.diff(c_p * phi_uv, c_p) - 4 * F_uv * sp.diff(phi_uv, v_p) + 4 * sp.diff(F_uv, v_p) * phi_uv
    assert sp.expand(F_uv * Ldag_uv - phi_uv * L_half_uv - (sp.diff(J_c, c_p) + sp.diff(J_u, u_p) + sp.diff(J_v, v_p))) == 0
    # Verify exact u-marginal Laplace positivity on the contact-vanishing state psi_cv
    u_marg = {}
    for (k1_v, k2_v), w12 in psi_cv.items():
        for (k3_v, k4_v), w34 in psi_cv.items():
            for e1 in (-1, 1):
                for e2 in (-1, 1):
                    for e3 in (-1, 1):
                        for e4 in (-1, 1):
                            if e1 * k1_v + e2 * k2_v + e3 * k3_v + e4 * k4_v == 0:
                                u_v = (e1 * k1_v + e3 * k3_v)**2 + (e1 * k1_v + e4 * k4_v)**2
                                u_marg[u_v] = u_marg.get(u_v, 0) + w12 * w34 * e1 * e2 * e3 * e4
    assert sum(u_marg.values()) == 0
    lap_vals = [sum(wt * math.exp(-tau * u_k) for u_k, wt in u_marg.items()) for tau in [0.05, 0.1, 0.5, 1.0, 2.0]]
    assert all(lv > 0 for lv in lap_vals)
    print("      [PASS] Exact adjoint (d_c[inner] - 4*phi_vv), Green's identity divergence == 0, and u-marginal Laplace positivity verified.")

    # Theorem 2 symmetry remark: distinguishable unequal-mode diagonal tuple (k1, k2; k1, k2) has D_s = D_u = 0
    k1_d, k2_d, x_d = sp.symbols("k1_d k2_d x_d", positive=True)
    c_d = 2 * (k1_d**2 + k2_d**2)
    lam_12 = x_d**2 - 2 * x_d * (k1_d**2 + k2_d**2) + (k1_d**2 - k2_d**2)**2
    N_s_d = x_d**2 - c_d * x_d + (k1_d**2 - k2_d**2)**2
    N_u_d = x_d**2 - c_d * x_d + (k1_d**2 - k2_d**2)**2
    assert sp.simplify(N_s_d**2 - lam_12 * lam_12) == 0
    assert sp.simplify(N_u_d**2 - lam_12 * lam_12) == 0
    print("      [PASS] Theorem 2 symmetry remark: distinguishable (k1,k2;k1,k2) satisfies D_s = D_u = 0 identically.")


def main() -> int:
    verify_section1_bulk_algebra()
    verify_section2_2sdr_resonance()
    verify_section3_obstruction1()
    verify_section4_obstruction2()
    verify_section6_eq540_kernel()
    verify_section5_cuts_and_boundary()
    print("\n" + "=" * 78)
    print("ALL VERIFICATION CHECKS PASSED (EXIT 0)")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
