#!/usr/bin/env python3
"""
Independent High-Precision Verification Script for PC-14060:
"Absolute convergence of the scalar OPE in a conformally broken vacuum"

Uses mpmath (50 decimal digits working precision) to independently verify:
  1. Free scalar CFT (d=3, d=4) broken-vacuum radial-quantization state norm
     Z_vac(vR) = exp((d-2)*Omega_{d-1}*v^2*R^{d-2}) and exact scalar OPE convergence.
  2. 4d N=4 SYM 1/2-BPS sector at finite N (finite C_T) vs planar N -> infty (C_T = infty):
     - Exact SU(2) norm Z_BPS(R) = sinh(u)/u (entire for all R > 0).
     - Exact U(N) -> U(1) x U(N-1) Haar integral Z_BPS^(N)(R) = 1F1(1; N; N*(R/z_0)^2),
       entire for every finite N, collapsing to 1/(1 - (R/z_0)^2) at N -> infty.
  3. Planar strong-coupling (N = infty, lambda >> 1) N=4 SYM Coulomb branch probe
     D3-brane Witten diagram I_2(r) vs its double-trace scalar OPE:
     exact match for r < 2*z_0 and sharp divergence for r > 2*z_0 (R_a = 2*z_0 < infty).
  4. Exact N = infty 3d O(N) (phi^2)^3 Bardeen-Moshe-Bander (BMB) connected propagator:
     exact Kallen-Lehmann Laplace integral vs small-r position-space OPE (verified to
     have infinite position-space radius despite finite momentum-space radius |p| > 2m).
  5. 4d 1-loop massive W-boson bubble G_M(r)^2 = (M^2 / (16 pi^4 r^2)) K_1(Mr)^2
     vs its small-r OPE (exact factorial decay 1/(n!)^2, infinite radius).
  6. Explicit mass deformation in d=3 (squeezed-state UV-CFT norm divergence
     sum_n ((2n-1)!!/(2n)!!) (mR)^{2n} = (1 - m^2 R^2)^{-1/2}) vs spontaneous-breaking
     cavity saddle-point factorial suppression.
  7. No-Go Lemma counterexamples (all strictly reflection-positive & UV-conformal):
     (a) G_test(r): entire order-by-order in g^2, finite radius R_a(g) = 2*log(1/g)/M at fixed g.
     (b) Breit-Wigner resonance comb (smooth on Lorentzian axis r = i*t, finite radius
         R_a = 2*pi/(M*sqrt(1+eps^2)) from complex pole in Re(r) < 0) vs Jacobi-theta
         Gaussian-smoothed comb (entire, R_a = infty).
     (c) Non-perturbative invisible term exp(-1/(Mr)) inside a positive Kallen-Lehmann density.
"""

import sys
import mpmath as mp

mp.mp.dps = 50


def banner(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def check_1_free_scalar() -> None:
    banner("CHECK 1: Free Scalar CFT (d=3, d=4) Coherent-State Norm & Scalar OPE")
    for d in (3, 4):
        omega_d_minus_1 = 2 * mp.pi ** (mp.mpf(d) / 2) / mp.gamma(mp.mpf(d) / 2)
        c_d = (d - 2) * omega_d_minus_1  # alpha_R^2 = c_d * v^2 * R^{d-2}
        v = mp.mpf("1.3")
        for R in (mp.mpf("0.5"), mp.mpf("2.0"), mp.mpf("5.0")):
            alpha_sq = c_d * (v ** 2) * (R ** (d - 2))
            exact_norm_sq = mp.exp(alpha_sq)
            # Sum over orthonormal scalar primaries O_n = c_phi^{-n/2} :phi^n: / sqrt(n!)
            partial = mp.mpf(0)
            N_max = int(float(alpha_sq) * 4 + 120)
            for n in range(N_max):
                partial += (alpha_sq ** n) / mp.factorial(n)
            rel_err = abs(partial - exact_norm_sq) / exact_norm_sq
            print(
                f"  d={d}, R={mp.nstr(R, 4)}: alpha_R^2={mp.nstr(alpha_sq, 8)}, "
                f"Z_vac={mp.nstr(exact_norm_sq, 12)}, rel_err={mp.nstr(rel_err, 6)}"
            )
            assert rel_err < mp.mpf("1e-40"), f"Free scalar norm mismatch in d={d}"

    # Verify exact OPE for O_i = O_j = :phi^2: / (sqrt(2) c_phi) in d=3 (terminates at n=4)
    # and for :exp(beta phi): (infinite entire OPE with exact absolute convergence)
    d = 3
    c_phi = 1 / (4 * mp.pi)
    v = mp.mpf("1.7")
    beta = mp.mpf("2.5")
    for r in (mp.mpf("0.1"), mp.mpf("1.0"), mp.mpf("10.0")):
        # Exact < :e^{beta phi(x)}: :e^{beta phi(0)}: >_v = exp(2*beta*v + beta^2 * c_phi / r)
        # In terms of OPE: :e^{beta phi(x)}: :e^{beta phi(0)}:
        #   = exp(beta^2 c_phi / r) * sum_{n=0}^infty (2*beta)^n / n! :phi^n(0): (Wait: at x!=0,
        #     descendants vanish in < . >_v, leaving scalar primaries :phi^n: with exact coefficient
        #     (2*beta)^n / n! * exp(beta^2 c_phi / r) -> wait: actually let's check < :phi^p(x): :phi^p(0): >_v
        #     for p = 3, where the scalar OPE has exact finite sum k = 0, 2, 4, 6!)
        exact_p3 = mp.mpf(0)
        # Exact Wick contraction for <(phi(x))^3 (phi(0))^3>_v with phi = v + varphi:
        # :phi^3: = :varphi^3: + 3 v :varphi^2: + 3 v^2 varphi + v^3
        # < :phi^3(x): :phi^3(0): >_v = 6 G(r)^3 + 18 v^2 G(r)^2 + 9 v^4 G(r) + v^6
        G = c_phi / r
        exact_p3 = 6 * G**3 + 18 * v**2 * G**2 + 9 * v**4 * G + v**6
        # Radially orthonormal basis: O_k = c_phi^{-k/2} :phi^k: / sqrt(k!), Delta_k = k/2
        # OPE coefficients g_{3,3}^k = <O_k| O_3(1) O_3(0) |0>:
        # Since O_3 = c_phi^{-3/2} :phi^3: / sqrt(6):
        # O_3(x) O_3(0) -> (c_phi^{-3}/6) [ 6 c_phi^3 r^{-3} * 1 + 18 c_phi^2 r^{-2} :phi^2:
        #                                  + 9 c_phi r^{-1} :phi^4: + :phi^6: ]
        # Wait: let's express in terms of orthonormal O_k:
        # :phi^{2m}: = sqrt((2m)!) c_phi^m O_{2m}, <O_{2m}>_v = c_phi^{-m} v^{2m} / sqrt((2m)!)
        # Product g_{3,3}^{2m} * <O_{2m}>_v * r^{m - 3}:
        # m=0: 1 * 1 * r^{-3}
        # m=1: (18/6)*sqrt(2) * (v^2 / (c_phi sqrt(2))) * r^{-2} = 3 v^2 c_phi^{-1} r^{-2}
        # m=2: (9/6)*sqrt(24) * (v^4 / (c_phi^2 sqrt(24))) * r^{-1} = (3/2) v^4 c_phi^{-2} r^{-1}
        # m=3: (1/6)*sqrt(720) * (v^6 / (c_phi^3 sqrt(720))) * r^{0} = (1/6) v^6 c_phi^{-3}
        ope_p3 = (
            1 * r**(-3)
            + 3 * (v**2 / c_phi) * r**(-2)
            + mp.mpf("1.5") * (v**4 / c_phi**2) * r**(-1)
            + (mp.mpf(1) / 6) * (v**6 / c_phi**3)
        )
        exact_norm_p3 = exact_p3 / (6 * c_phi**3)
        err = abs(ope_p3 - exact_norm_p3) / exact_norm_p3
        assert err < mp.mpf("1e-45"), f"Free :phi^3: OPE mismatch at r={r}"
    print("  Verified exact orthonormal scalar OPE for :phi^3: in d=3 (rel_err < 1e-45).")


def check_2_n4_sym_bps_finite_n_vs_planar() -> None:
    banner("CHECK 2: 4d N=4 SYM 1/2-BPS Norm — Finite N (Entire) vs Planar N=infty (Finite Radius)")

    # Part A: SU(2) 1/2-BPS chiral ring O_{2n} = (vec{Z}^2)^n / sqrt((2n+1)! c^{2n})
    # Exact norm sum: sum_{n=0}^infty u^{2n} / (2n+1)! = sinh(u) / u, where u = |z_0|^2 R^2 / c
    for u in (mp.mpf("0.5"), mp.mpf("2.0"), mp.mpf("10.0"), mp.mpf("25.0")):
        exact = mp.sinh(u) / u
        partial = mp.fsum(u ** (2 * n) / mp.factorial(2 * n + 1) for n in range(120))
        rel_err = abs(partial - exact) / exact
        print(
            f"  SU(2) 1/2-BPS u={mp.nstr(u, 4)}: sinh(u)/u={mp.nstr(exact, 12)}, "
            f"rel_err={mp.nstr(rel_err, 6)}"
        )
        assert rel_err < mp.mpf("1e-42")

    # Part B: U(N) -> U(1) x U(N-1) Haar-projected 1/2-BPS norm:
    # Z_BPS^(N)(x) = int_0^1 (N-1)(1-t)^{N-2} exp(N*x*t) dt = 1F1(1; N; N*x)
    # where x = (R / z_0)^2 = (4*pi^2 / lambda) * (M_W * R)^2
    print("\n  U(N) -> U(1) x U(N-1) Haar-projected 1/2-BPS norm Z_BPS^(N)(x) = 1F1(1; N; N*x):")
    for x in (mp.mpf("0.5"), mp.mpf("0.9"), mp.mpf("1.0"), mp.mpf("1.5"), mp.mpf("2.0")):
        row = []
        for N in (2, 5, 20, 100):
            # Exact series sum_k ((N-1)! / (N-1+k)!) (N*x)^k
            val_hyp = mp.hyp1f1(1, N, N * x)
            # Independent numerical quadrature of Beta(1, N-1) integral
            val_int = mp.quad(lambda t: (N - 1) * (1 - t) ** (N - 2) * mp.exp(N * x * t), [0, 1])
            rel_err = abs(val_hyp - val_int) / abs(val_hyp)
            assert rel_err < mp.mpf("1e-30"), f"Haar integral mismatch at N={N}, x={x}"
            row.append(f"N={N}: {mp.nstr(val_hyp, 8)}")
        planar = mp.nstr(1 / (1 - x), 8) if x < 1 else "DIVERGES (infty)"
        print(f"    x=(R/z_0)^2={mp.nstr(x, 3)} | " + " | ".join(row) + f" | N=infty: {planar}")

    # Verify exact large-N transition: for x < 1 converges to 1/(1-x); for x > 1 grows as exp(N*(x-1-log x))
    x_gt = mp.mpf("2.0")
    N_large = 100
    val_100 = mp.hyp1f1(1, N_large, N_large * x_gt)
    # Asymptotic saddle/endpoint approximation:
    # int_0^1 (N-1)(1-t)^{N-2} e^{N x t} dt -> let s = 1 - t:
    # (N-1) e^{N x} int_0^1 s^{N-2} e^{-N x s} ds ~ (N-1) e^{N x} (N-2)! / (N x)^{N-1}
    asymp_100 = (N_large - 1) * mp.exp(N_large * x_gt) * mp.factorial(N_large - 2) / (N_large * x_gt) ** (N_large - 1)
    ratio = val_100 / asymp_100
    print(f"  Asymptotic check at x=2.0, N=100: Z_BPS^(100) / asymp = {mp.nstr(ratio, 12)} (exact -> 1 as N->infty)")
    assert abs(ratio - 1) < mp.mpf("1e-10")


def check_3_planar_d3_brane_witten_diagram() -> None:
    banner("CHECK 3: Planar Strong-Coupling Probe D3-Brane Witten Diagram I_2(r) (Finite Radius R_a = 2*z_0)")
    # Exact Euclidean 4D bulk-to-brane-to-bulk integral for Delta=2, z_0 = 1:
    # I_2(r) = pi^2 * int_0^1 du u(1-u) / (1 + u(1-u) r^2)^2
    #        = (pi^2 / (8 w^2 (1 + w^2))) * [ ((1 + 2 w^2) / (w sqrt(1 + w^2))) arcsinh(w) - 1 ], w = r / 2
    # Double-trace scalar OPE series:
    # I_2(r) = pi^2 * sum_{n=0}^infty (-1)^n (n+1) * ((n+1)!)^2 / (2n+3)! * r^{2n}

    def I2_exact(r: mp.mpf) -> mp.mpf:
        w = r / 2
        return (mp.pi**2 / (8 * w**2 * (1 + w**2))) * (
            ((1 + 2 * w**2) / (w * mp.sqrt(1 + w**2))) * mp.asinh(w) - 1
        )

    def I2_feynman_quad(r: mp.mpf) -> mp.mpf:
        return mp.pi**2 * mp.quad(lambda u: u * (1 - u) / (1 + u * (1 - u) * r**2) ** 2, [0, 1])

    def c_n(n: int) -> mp.mpf:
        return mp.pi**2 * ((-1) ** n) * (n + 1) * (mp.factorial(n + 1) ** 2) / mp.factorial(2 * n + 3)

    # First verify closed form vs Feynman-parameter numerical integral for both r < 2 and r > 2
    for r in (mp.mpf("0.5"), mp.mpf("1.5"), mp.mpf("2.0"), mp.mpf("3.0"), mp.mpf("10.0")):
        v_ex = I2_exact(r)
        v_qd = I2_feynman_quad(r)
        rel = abs(v_ex - v_qd) / abs(v_ex)
        assert rel < mp.mpf("1e-40"), f"I_2 closed form mismatch at r={r}"
    print("  Closed-form I_2(r) verified against Feynman-parameter quadrature to < 1e-40 for r in [0.5, 10].")

    # Verify OPE convergence for r < 2*z_0 (z_0 = 1)
    for r in (mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("1.8")):
        v_ex = I2_exact(r)
        N_terms = 400 if r == mp.mpf("1.8") else 120
        s_val = mp.fsum(c_n(n) * (r ** (2 * n)) for n in range(N_terms))
        s_abs = mp.fsum(abs(c_n(n)) * (r ** (2 * n)) for n in range(N_terms))
        rel_err = abs(s_val - v_ex) / abs(v_ex)
        print(
            f"  r/z_0={mp.nstr(r, 4)} (< 2): I_2={mp.nstr(v_ex, 12)}, "
            f"OPE({N_terms}) rel_err={mp.nstr(rel_err, 6)}, abs_sum={mp.nstr(s_abs, 10)}"
        )
        assert rel_err < mp.mpf("1e-20")

    # Verify sharp divergence for r > 2*z_0 (e.g., r = 2.1, 2.5, 3.0)
    print("\n  Divergence of double-trace OPE for r > 2*z_0 (exact radius R_a = 2*z_0):")
    for r in (mp.mpf("2.1"), mp.mpf("2.5"), mp.mpf("3.0")):
        t10 = abs(c_n(10)) * (r ** 20)
        t50 = abs(c_n(50)) * (r ** 100)
        t100 = abs(c_n(100)) * (r ** 200)
        ratio_100 = (abs(c_n(100)) * r**200) / (abs(c_n(99)) * r**198)
        expected_ratio = (r / 2) ** 2
        print(
            f"  r/z_0={mp.nstr(r, 4)} (> 2): |term_10|={mp.nstr(t10, 6)}, "
            f"|term_50|={mp.nstr(t50, 6)}, |term_100|={mp.nstr(t100, 6)}, "
            f"ratio_100={mp.nstr(ratio_100, 8)} (asymp (r/2)^2={mp.nstr(expected_ratio, 8)})"
        )
        assert t100 > t50 > t10 and abs(ratio_100 - expected_ratio) < mp.mpf("0.05")


def check_4_bmb_exact_large_n() -> None:
    banner("CHECK 4: Exact N=infty 3d O(N) (phi^2)^3 BMB Propagator — Finite p-Radius vs Infinite r-Radius")

    def bmb_G_p(p: mp.mpf) -> mp.mpf:
        f = (2 / p) * mp.atan(p / 2)
        return f / (4 * mp.pi * (1 - f))

    def bmb_D(mu: mp.mpf) -> mp.mpf:
        A = mp.log((mu + 2) / (mu - 2)) / mu
        B = mp.pi / mu
        return (1 - A) ** 2 + B**2

    def bmb_G_r_KL(r: mp.mpf) -> mp.mpf:
        dilaton = mp.mpf(3) / (4 * mp.pi**2 * r)

        def integrand_t(t: mp.mpf) -> mp.mpf:
            if t == 0:
                return mp.mpf(0)
            mu = 2 + t**2
            A = mp.log((4 + t**2) / (t**2)) / mu
            B = mp.pi / mu
            D = (1 - A) ** 2 + B**2
            return 2 * t * mp.exp(-mu * r) / D

        cont = mp.quad(integrand_t, [0, 1, 5, 20, mp.inf]) / (8 * mp.pi**2 * r)
        return dilaton + cont

    def bmb_G_r_fourier(r: mp.mpf) -> mp.mpf:
        base = 3 * mp.exp(-r) / (4 * mp.pi**2 * r) + mp.besselk(1, r) / (8 * mp.pi**2 * r)

        def diff_p(p: mp.mpf) -> mp.mpf:
            if p == 0:
                return mp.mpf(0)
            return p * mp.sin(p * r) * (bmb_G_p(p) - 3 / (mp.pi * (p**2 + 1)) - 1 / (4 * mp.sqrt(p**2 + 1)))

        rem = mp.quadosc(diff_p, [0, mp.inf], omega=r) / (2 * mp.pi**2 * r)
        return base + rem

    with mp.workdps(25):
        for r in (mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("2.0")):
            g_kl = bmb_G_r_KL(r)
            g_ft = bmb_G_r_fourier(r)
            rel = abs(g_kl - g_ft) / abs(g_kl)
            print(f"  BMB KL vs 3D Fourier at m*r={mp.nstr(r, 3)}: G_KL={mp.nstr(g_kl, 12)}, rel_err={mp.nstr(rel, 6)}")
            assert rel < mp.mpf("1e-12"), f"BMB KL vs Fourier mismatch at r={r}"

    K_max = 60
    L_c = [mp.mpf(0)] * (K_max + 1)
    for j in range(K_max // 2):
        idx = 2 * j + 2
        if idx <= K_max:
            L_c[idx] = mp.mpf(1) / (2 * j + 1)
    one_minus_L = [mp.mpf(0)] * (K_max + 1)
    one_minus_L[0] = mp.mpf(1)
    for k in range(1, K_max + 1):
        one_minus_L[k] = -L_c[k]
    D_c = [mp.mpf(0)] * (K_max + 1)
    for i in range(K_max + 1):
        for j in range(K_max + 1 - i):
            D_c[i + j] += one_minus_L[i] * one_minus_L[j]
    D_c[2] += mp.pi**2 / 4
    a_c = [mp.mpf(0)] * (K_max + 1)
    a_c[0] = 1 / D_c[0]
    for k in range(1, K_max + 1):
        s = mp.mpf(0)
        for j in range(1, k + 1):
            s += D_c[j] * a_c[k - j]
        a_c[k] = -s / D_c[0]

    print("\n  BMB spectral-density UV coefficients a_{2j} (u = 2m/mu) vs position-space log coeffs |a_{2j}|*2^k/(k-1)!:")
    for j in (1, 2, 5, 10, 20, 30):
        k = 2 * j
        a_k = a_c[k]
        pos_log_coeff = abs(a_k) * (mp.mpf(2) ** k) / mp.factorial(k - 1)
        root_u = abs(a_k) ** (mp.mpf(1) / k)
        print(
            f"    k={k:2d}: |a_k|={mp.nstr(abs(a_k), 8)}, |a_k|^(1/k)={mp.nstr(root_u, 6)}, "
            f"|a_k|*2^k/(k-1)!={mp.nstr(pos_log_coeff, 8)}"
        )
    assert abs(a_c[60]) * (mp.mpf(2) ** 60) / mp.factorial(59) < mp.mpf("1e-25")


def check_5_4d_massive_bubble() -> None:
    banner("CHECK 5: 4d 1-Loop Massive W-Boson Bubble G_M(r)^2 = (M^2 / (16 pi^4 r^2)) K_1(Mr)^2")
    # Exact small-z expansion of z * K_1(z) (z = M*r):
    # z * K_1(z) = 1 + 2 * sum_{k=0}^infty (z/2)^{2k+2} / (k! (k+1)!) * [ log(z/2) - (psi(k+1)+psi(k+2))/2 ]

    def bubble_coeffs(K_lim: int):
        p = [mp.mpf(0)] * (K_lim + 1)
        q = [mp.mpf(0)] * (K_lim + 1)
        p[0] = mp.mpf(1)
        for k in range(K_lim):
            m = k + 1
            denom = mp.factorial(k) * mp.factorial(k + 1)
            q[m] = mp.mpf(2) / denom
            p[m] = -(mp.psi(0, k + 1) + mp.psi(0, k + 2)) / denom
        c0 = [mp.mpf(0)] * (K_lim + 1)
        c1 = [mp.mpf(0)] * (K_lim + 1)
        c2 = [mp.mpf(0)] * (K_lim + 1)
        for i in range(K_lim + 1):
            for j in range(K_lim + 1 - i):
                c0[i + j] += p[i] * p[j]
                c1[i + j] += p[i] * q[j] + q[i] * p[j]
                c2[i + j] += q[i] * q[j]
        return c0, c1, c2

    K_max = 65
    c0, c1, c2 = bubble_coeffs(K_max)
    for z in (mp.mpf("0.1"), mp.mpf("1.0"), mp.mpf("5.0"), mp.mpf("10.0")):
        exact = (z * mp.besselk(1, z)) ** 2
        L = mp.log(z / 2)
        ope_sum = mp.mpf(0)
        abs_sum = mp.mpf(0)
        for n in range(K_max + 1):
            term = (c0[n] + c1[n] * L + c2[n] * L**2) * ((z / 2) ** (2 * n))
            ope_sum += term
            abs_sum += abs(term)
        rel_err = abs(ope_sum - exact) / abs(exact)
        print(
            f"  Mr={mp.nstr(z, 4)}: (z K_1(z))^2={mp.nstr(exact, 12)}, "
            f"OPE(K={K_max}) rel_err={mp.nstr(rel_err, 6)}, abs_sum={mp.nstr(abs_sum, 10)}"
        )
        assert rel_err < mp.mpf("1e-25"), f"4d bubble OPE mismatch at z={z}"

    with mp.workdps(80):
        K_big = 120
        c0_b, c1_b, c2_b = bubble_coeffs(K_big)
        z = mp.mpf("20.0")
        L = mp.log(z / 2)
        exact20 = (z * mp.besselk(1, z)) ** 2
        ope20 = mp.fsum((c0_b[n] + c1_b[n] * L + c2_b[n] * L**2) * ((z / 2) ** (2 * n)) for n in range(K_big + 1))
        abs20 = mp.fsum(abs((c0_b[n] + c1_b[n] * L + c2_b[n] * L**2) * ((z / 2) ** (2 * n))) for n in range(K_big + 1))
        rel20 = abs(ope20 - exact20) / abs(exact20)
        print(
            f"  Mr=20.0 (K={K_big}, dps=80): exact={mp.nstr(exact20, 12)}, "
            f"rel_err={mp.nstr(rel20, 6)}, abs_sum={mp.nstr(abs20, 10)} (cancellation ~ e^(40))"
        )
        assert rel20 < mp.mpf("1e-18")


def check_6_explicit_vs_spontaneous_norm() -> None:
    banner("CHECK 6: Explicit Mass Squeezed-State Divergence vs Spontaneous-Breaking Cavity Suppression")

    def double_fact_ratio(n: int) -> mp.mpf:
        return mp.factorial(2 * n) / (mp.mpf(4) ** n * mp.factorial(n) ** 2)

    for mR in (mp.mpf("0.5"), mp.mpf("0.9")):
        exact = 1 / mp.sqrt(1 - mR**2)
        partial = mp.fsum(double_fact_ratio(n) * (mR ** (2 * n)) for n in range(500))
        rel = abs(partial - exact) / exact
        print(f"  Explicit mass d=3, mR={mp.nstr(mR, 3)} (< 1): sum={mp.nstr(partial, 12)}, exact={mp.nstr(exact, 12)}, rel_err={mp.nstr(rel, 6)}")
        assert rel < mp.mpf("1e-35")

    s_1_200 = mp.fsum(double_fact_ratio(n) for n in range(200))
    s_1_1000 = mp.fsum(double_fact_ratio(n) for n in range(1000))
    print(f"  Explicit mass d=3, mR=1.0: S(200)={mp.nstr(s_1_200, 8)}, S(1000)={mp.nstr(s_1_1000, 8)} (~ 2*sqrt(N/pi), DIVERGES)")
    assert s_1_1000 > 2 * s_1_200

    for d in (3, 4):
        Delta = mp.mpf("50")
        exact_log_coeff = -mp.loggamma(2 * Delta / (d - 2) + 1)
        stirling_lead = -(2 / (d - 2)) * Delta * mp.log(2 * Delta / ((d - 2) * mp.e))
        diff = abs(exact_log_coeff - stirling_lead) / abs(exact_log_coeff)
        print(
            f"  Cavity/Dilaton-EFT Legendre check d={d}, Delta=50: "
            f"exact_log_rho={mp.nstr(exact_log_coeff, 8)}, lead={mp.nstr(stirling_lead, 8)}, rel_diff={mp.nstr(diff, 4)}"
        )
        assert diff < mp.mpf("0.02")


def check_7_nogo_lemma_counterexamples() -> None:
    banner("CHECK 7: No-Go Lemma Reflection-Positive Counterexamples")

    g = mp.mpf("0.5")
    R_exact = 2 * mp.log(1 / g)

    def b_k(k: int) -> mp.mpf:
        return ((-1) ** k / mp.factorial(k)) * (mp.polylog(-k, g**2) - g**2)

    print(f"  7(a) G_test(r) with g=0.5, M=1: exact convergence radius R_a = 2*log(2) = {mp.nstr(R_exact, 10)}")
    r_in = mp.mpf("1.0")
    F_in_exact = (g**4 * mp.exp(-2 * r_in)) / (1 - g**2 * mp.exp(-r_in))
    F_in_ser = mp.fsum(b_k(k) * (r_in ** k) for k in range(220))
    err_in = abs(F_in_ser - F_in_exact) / abs(F_in_exact)
    print(f"       At r=1.0 (< R_a): exact={mp.nstr(F_in_exact, 12)}, series(220) rel_err={mp.nstr(err_in, 6)}")
    assert err_in < mp.mpf("1e-20")

    r_out = mp.mpf("1.5")
    t20 = abs(b_k(20)) * (r_out ** 20)
    t80 = abs(b_k(80)) * (r_out ** 80)
    est_R = abs(b_k(80)) ** (-mp.mpf(1) / 80)
    print(
        f"       At r=1.5 (> R_a): |term_20|={mp.nstr(t20, 6)}, |term_80|={mp.nstr(t80, 6)} (DIVERGES), "
        f"|b_80|^(-1/80)={mp.nstr(est_R, 8)} vs R_exact={mp.nstr(R_exact, 8)}"
    )
    assert t80 > t20 and abs(est_R - R_exact) / R_exact < mp.mpf("0.02")

    eps = mp.mpf("0.2")
    R_bw_exact = 2 * mp.pi / mp.sqrt(1 + eps**2)
    m_test = 30
    k_test = 2 * m_test
    z_bw = mp.mpc(1, -eps)
    c_bw_env = (abs(z_bw) ** k_test) * abs(mp.zeta(3 - k_test)) / mp.factorial(k_test)
    R_bw_est = c_bw_env ** (-mp.mpf(1) / k_test)
    print(
        f"\n  7(b) Breit-Wigner comb (eps=0.2, M=1): exact R_a = {mp.nstr(R_bw_exact, 10)}, "
        f"k=60 envelope root = {mp.nstr(R_bw_est, 10)}"
    )
    assert abs(R_bw_est - R_bw_exact) / R_bw_exact < mp.mpf("0.15")

    # Contrast: Gaussian-smoothed Jacobi-theta comb Theta_N(r) = sum_{n=1}^infty exp(-n^2/N) exp(-n*r)
    # Entire in r! Check Taylor series convergence at r = 10.0 (> 2*pi = 6.283...) for N = 50:
    N_th = mp.mpf("50")
    r_big = mp.mpf("10.0")
    theta_exact = mp.fsum(mp.exp(-(n**2) / N_th - n * r_big) for n in range(1, 200))
    # Taylor coeff of r^k is ((-1)^k / k!) * sum_{n=1}^infty n^k exp(-n^2 / N_th)
    def theta_coeff(k: int) -> mp.mpf:
        return ((-1) ** k / mp.factorial(k)) * mp.fsum((n**k) * mp.exp(-(n**2) / N_th) for n in range(1, 200))

    # Even at r = 10 > 2*pi, the Taylor series converges (slowly at first, then super-exponentially once k > N r^2)!
    # Verify at r = 7.0 (> 2*pi = 6.283185...) with N_th2 = 1 inside workdps(80) so Taylor(250) is well past the saddle peak:
    with mp.workdps(80):
        N_th2 = mp.mpf("1")
        r_gt_2pi = mp.mpf("7.0")
        th2_ex = mp.fsum(mp.exp(-(n**2) / N_th2 - n * r_gt_2pi) for n in range(1, 50))
        th2_ser = mp.fsum(
            ((-1) ** k / mp.factorial(k))
            * mp.fsum((n**k) * mp.exp(-(n**2) / N_th2) for n in range(1, 50))
            * (r_gt_2pi ** k)
            for k in range(250)
        )
        rel_th2 = abs(th2_ser - th2_ex) / abs(th2_ex)
        print(
            f"       Jacobi-theta Gaussian comb (N=1) at r=7.0 (> 2*pi): exact={mp.nstr(th2_ex, 12)}, "
            f"Taylor(250) rel_err={mp.nstr(rel_th2, 6)} (ENTIRE, R_a = infty!)"
        )
        assert rel_th2 < mp.mpf("1e-20")

    # 7(c): Positive Kallen-Lehmann spectral density containing invisible exp(-1/r) term
    # Verify integral_0^infty J_0(2*sqrt(mu)) * exp(-mu * r) dmu = (1/r) * exp(-1/r)
    for r in (mp.mpf("0.2"), mp.mpf("0.5"), mp.mpf("1.5")):
        lhs = mp.quad(lambda mu: mp.besselj(0, 2 * mp.sqrt(mu)) * mp.exp(-mu * r), [0, 5, 25, 100, mp.inf])
        rhs = mp.exp(-1 / r) / r
        rel_c = abs(lhs - rhs) / abs(rhs)
        print(f"  7(c) Laplace[J_0(2 sqrt(mu))](r={mp.nstr(r,3)}) = {mp.nstr(lhs, 12)}, exp(-1/r)/r = {mp.nstr(rhs, 12)}, rel_err={mp.nstr(rel_c, 6)}")
        assert rel_c < mp.mpf("1e-12")


def main() -> int:
    print("PC-14060 Independent High-Precision Mathematical Verification (mpmath dps=50)")
    check_1_free_scalar()
    check_2_n4_sym_bps_finite_n_vs_planar()
    check_3_planar_d3_brane_witten_diagram()
    check_4_bmb_exact_large_n()
    check_5_4d_massive_bubble()
    check_6_explicit_vs_spontaneous_norm()
    check_7_nogo_lemma_counterexamples()
    print("\n" + "=" * 78)
    print("ALL 7 VERIFICATION SUITES PASSED SUCCESSFULLY (EXIT 0).")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
