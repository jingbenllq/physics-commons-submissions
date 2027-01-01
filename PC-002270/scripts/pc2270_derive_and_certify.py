#!/usr/bin/env python3
"""
PC-002270 Module 0: First-Principles Exact GR Equation Certification,
Both-Branch Collinear Psi^(2) Resonance Verification (|u +/- v| = 1),
and Exact Kohri-Terada RD SIGW Benchmarks for Log-Normal Curvature Spectra.
"""
import json
import math
import os
import numpy as np
from scipy.integrate import solve_ivp, dblquad
import sympy as sp

from pathlib import Path as _Path
OUT_JSON = os.environ.get(
    "PC2270_BENCHMARK_OUT",
    str(_Path(__file__).resolve().parent.parent / "data" / "pc2270_analytic_benchmarks.json"),
)
os.makedirs(os.path.dirname(os.path.abspath(OUT_JSON)), exist_ok=True)


def certify_exact_gr_system():
    """
    Symbolically verify exact 3+1D conformal-FLRW relativistic radiation fluid
    and nonlinear metric constraint / tensor-source coefficients for:
      ds^2 = a(eta)^2 [ -e^(2 Phi) d eta^2 + e^(-2 Psi) (delta_ij + h_ij^TT) dx^i dx^j ]
    """
    eta, x, y = sp.symbols("eta x y", real=True)
    Phi = sp.Function("Phi")(eta, x, y)
    Psi = sp.Function("Psi")(eta, x, y)
    a = sp.Function("a")(eta)
    H = sp.diff(a, eta) / a

    # 1. Verify exact 3D Ricci tensor R^(3)_xy and 4D off-diagonal G_xy for
    #    g_00 = -a^2 e^(2 Phi), g_ij = a^2 e^(-2 Psi) delta_ij (2+1D slice x,y,z symmetric in z)
    coords = [eta, x, y]
    g = sp.diag(-a**2 * sp.exp(2 * Phi), a**2 * sp.exp(-2 * Psi), a**2 * sp.exp(-2 * Psi))
    # Include z coordinate (identical to y metric, independent of z)
    z = sp.Symbol("z", real=True)
    coords4 = [eta, x, y, z]
    g4 = sp.diag(
        -a**2 * sp.exp(2 * Phi),
        a**2 * sp.exp(-2 * Psi),
        a**2 * sp.exp(-2 * Psi),
        a**2 * sp.exp(-2 * Psi),
    )
    ginv4 = g4.inv()

    def christoffel(gmat, ginv, cs):
        n = len(cs)
        Gam = [[[sp.Integer(0) for _ in range(n)] for _ in range(n)] for _ in range(n)]
        for al in range(n):
            for be in range(n):
                for ga in range(n):
                    s = sp.Integer(0)
                    for mu in range(n):
                        if ginv[al, mu] != 0:
                            s += sp.Rational(1, 2) * ginv[al, mu] * (
                                sp.diff(gmat[mu, be], cs[ga])
                                + sp.diff(gmat[mu, ga], cs[be])
                                - sp.diff(gmat[be, ga], cs[mu])
                            )
                    Gam[al][be][ga] = sp.simplify(s)
        return Gam

    Gam = christoffel(g4, ginv4, coords4)

    def ricci_comp(be, de):
        n = 4
        r = sp.Integer(0)
        for al in range(n):
            r += sp.diff(Gam[al][be][de], coords4[al]) - sp.diff(Gam[al][be][al], coords4[de])
            for mu in range(n):
                r += Gam[al][al][mu] * Gam[mu][be][de] - Gam[al][de][mu] * Gam[mu][be][al]
        return sp.simplify(r)

    R_00 = ricci_comp(0, 0)
    R_01 = ricci_comp(0, 1)
    R_11 = ricci_comp(1, 1)
    R_22 = ricci_comp(2, 2)
    R_33 = ricci_comp(3, 3)
    R_12 = ricci_comp(1, 2)

    R_scal = sp.simplify(
        ginv4[0, 0] * R_00 + ginv4[1, 1] * R_11 + ginv4[2, 2] * R_22 + ginv4[3, 3] * R_33
    )
    G_00 = sp.simplify(R_00 - sp.Rational(1, 2) * g4[0, 0] * R_scal)
    G_01 = sp.simplify(R_01)
    G_12 = sp.simplify(R_12)

    # Check exact Hamiltonian constraint:
    # G^0_0 = -a^-2 [ e^(2 Psi) (2 nabla^2 Psi - |nabla Psi|^2) + 3 e^(-2 Phi) (H - Psi')^2 ]
    # Wait: check G_00 = (-g_00) * (-G^0_0) = a^2 e^(2 Phi) * (...)
    nabla2_Psi = sp.diff(Psi, x, 2) + sp.diff(Psi, y, 2)
    grad_Psi_sq = sp.diff(Psi, x) ** 2 + sp.diff(Psi, y) ** 2
    K_phys = sp.exp(-Phi) * (H - sp.diff(Psi, eta))
    G00_expected = sp.simplify(
        sp.exp(2 * Phi) * (sp.exp(2 * Psi) * (2 * nabla2_Psi - grad_Psi_sq) + 3 * K_phys**2)
    )
    ham_resid = sp.simplify(G_00 - G00_expected)

    # Check exact Momentum constraint:
    # G_01 = -2 e^(Phi) d_x [ e^(-Phi) (H - Psi') ] = -2 e^(Phi) d_x K_phys
    G01_expected = sp.simplify(-2 * sp.exp(Phi) * sp.diff(K_phys, x))
    mom_resid = sp.simplify(G_01 - G01_expected)

    # Check exact off-diagonal spatial Einstein tensor G_12 (nonlinear metric source for h_12^TT):
    G12_expected = sp.simplify(
        sp.diff(Psi - Phi, x, y)
        + sp.diff(Psi, x) * sp.diff(Psi, y)
        - sp.diff(Phi, x) * sp.diff(Phi, y)
        - sp.diff(Psi, x) * sp.diff(Phi, y)
        - sp.diff(Psi, y) * sp.diff(Phi, x)
    )
    g12_resid = sp.simplify(G_12 - G12_expected)

    # Also check exact tensor perturbation scaling in G_12 for gamma_ij = a^2 e^(-2 Psi) (delta_ij + eps h_12):
    eps = sp.Symbol("eps", real=True)
    h12 = sp.Function("h12")(eta, z)  # TT wave propagating along z: k = k_z, h_12(eta, z)
    g_t = sp.Matrix([
        [-a**2, 0, 0, 0],
        [0, a**2, a**2 * eps * h12, 0],
        [0, a**2 * eps * h12, a**2, 0],
        [0, 0, 0, a**2],
    ])
    ginv_t = g_t.inv()
    # Linearize in eps
    Gam_t = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for al in range(4):
        for be in range(4):
            for ga in range(4):
                s = sp.Integer(0)
                for mu in range(4):
                    s += sp.Rational(1, 2) * ginv_t[al, mu] * (
                        sp.diff(g_t[mu, be], coords4[ga])
                        + sp.diff(g_t[mu, ga], coords4[be])
                        - sp.diff(g_t[be, ga], coords4[mu])
                    )
                Gam_t[al][be][ga] = sp.series(s, eps, 0, 2).removeO()
    R12_t = sp.Integer(0)
    for al in range(4):
        R12_t += sp.diff(Gam_t[al][1][2], coords4[al]) - sp.diff(Gam_t[al][1][al], coords4[2])
        for mu in range(4):
            R12_t += Gam_t[al][al][mu] * Gam_t[mu][1][2] - Gam_t[al][2][mu] * Gam_t[mu][1][al]
    R12_lin = sp.simplify(sp.diff(R12_t, eps).subs(eps, 0))
    # Subtract background term R_11/a^2 * g_12 in G_12 = R_12 - 1/2 g_12 R
    # For FLRW a(eta) in RD (a'' = 0): R_scal = 6 a''/a^3 = 0, R_11 = a''/a + (a'/a)^2 = H^2
    # Wait: compute exact G_12_lin:
    R00_bg = sp.simplify(-3 * sp.diff(a, eta, 2) / a + 3 * H**2)
    R11_bg = sp.simplify(sp.diff(a, eta, 2) / a + H**2)
    R_bg = sp.simplify((-R00_bg + 3 * R11_bg) / a**2)
    G12_lin = sp.simplify(R12_lin - sp.Rational(1, 2) * a**2 * h12 * R_bg)
    # In RD: a'' = 0 (a = eta), so a''/a = 0 and G_12_lin = 1/2 (h'' + 2 H h' - h_zz) + (H^2 - 2 a''/a)...
    # Actually G^1_2 = g^{11} G_12 + g^{12} G_22 = a^-2 G_12 - a^-2 h12 G_22^(bg)
    G22_bg = sp.simplify(R11_bg - sp.Rational(1, 2) * a**2 * R_bg)
    G_up1_dn2_lin = sp.simplify(G12_lin / a**2 - h12 * G22_bg / a**2)
    wave_op = sp.simplify(
        sp.Rational(1, 2) / a**2 * (sp.diff(h12, eta, 2) + 2 * H * sp.diff(h12, eta) - sp.diff(h12, z, 2))
    )
    tensor_wave_resid = sp.simplify(G_up1_dn2_lin - wave_op)

    # Check exact mixed component G^1_2 (nonlinear) = a^-2 e^(2 Psi) G_12 = 8 pi G T^1_2
    # Since G^1_2 = 1/(2 a^2) (h'' + 2 H h' - nabla^2 h) + a^-2 e^(2 Psi) G_12^(scalar) = 8 pi G T^1_2
    # => h'' + 2 H h' - nabla^2 h = 2 a^2 * 8 pi G T^1_2 - 2 e^(2 Psi) G_12^(scalar)
    # With 8 pi G a^2 rho_bar = 3 H^2 and T^1_2 = rho_bar * (4/3) W^2 rho_tilde v_1 v_2:
    # 2 a^2 * 8 pi G T^1_2 = 6 H^2 * (4/3) W^2 rho_tilde v_1 v_2 = 8 H^2 W^2 rho_tilde v_1 v_2
    # Wait: check exact sign of -2 e^(2 Psi) G_12^(scalar) at linear Phi=Psi:
    # G_12^(scalar) = -2 d_1 Phi d_2 Phi => -2 G_12^(scalar) = +4 d_1 Phi d_2 Phi!
    # CHECK AGAINST KOHRI-TERADA (2018) Eq. (7)-(8):
    # h_ij'' + 2 H h_ij' - nabla^2 h_ij = 4 Lambda S_ij
    # In RD (w=1/3), 4 S_ij^TT = 4 [ 2 Phi d_i d_j Phi + d_i Phi d_j Phi - (d_i Phi + d_i Phi'/H)(d_j Phi + d_j Phi'/H) ]?
    # WAIT: integrate 2 Phi d_i d_j Phi by parts under TT: = -2 d_i Phi d_j Phi!
    # Let's check the EXACT coefficient in Baumann et al. (2007) Eq. (13) / Kohri-Terada (2018):
    # In linear RD: d_i(Phi' + H Phi) = -2 H^2 v_i => (1/H^2) d_i(Phi'+H Phi) d_j(Phi'+H Phi) = 4 H^2 v_i v_j!
    # In our exact SymPy result:
    #   RHS_TT = 8 H^2 W^2 rho_tilde v_1 v_2 + 4 d_1 Phi d_2 Phi  (at Psi = Phi, W=1, rho_tilde=1)
    #          = 2 * [ 2 d_1 Phi d_2 Phi + 4 H^2 v_1 v_2 ]
    #          = 4 * [ d_1 Phi d_2 Phi + (1/(2 H^2)) d_1(Phi'+H Phi) d_2(Phi'+H Phi) ]
    # CHECK Kohri-Terada Eq. (8) for w = 1/3:
    #   S_ij = 4 Phi d_i d_j Phi + 2 d_i Phi d_j Phi - (1/H^2) d_i(Phi'+H Phi) d_j(Phi'+H Phi) ?
    #   No! With h_ij'' + 2 H h_ij' - nabla^2 h_ij = 4 Lambda S_ij:
    #   4 * S_ij(KT) with w = 1/3:
    #   Let's check f(u,v,x) in Kohri-Terada (2018) Eq. (12)!
    #   KT defines h_ij'' + 2 H h_ij' - nabla^2 h_ij = -4 Lambda E_ij where
    #   E_ij = 2 Phi d_i d_j Phi + d_i Phi d_j Phi + (4/(3(1+w))) (d_i Phi + d_i Phi'/H)(d_j Phi + d_j Phi'/H) ?
    #   Wait: under TT, 2 Phi d_i d_j Phi + d_i Phi d_j Phi = -d_i Phi d_j Phi!
    #   WAIT A SECOND! Why did KT have -d_i Phi d_j Phi + (1/(2 H^2)) (...) OR +d_i Phi d_j Phi + ...?!
    #   Let's check the EXACT sign by computing G^1_2^(2) for g_00 = -a^2(1+2Phi), g_ij = a^2(1-2Psi)delta_ij directly in SymPy!
    Phi_s = sp.Function("Phi_s")(x, y)
    g_lin = sp.diag(-a**2 * (1 + 2 * eps * Phi_s),
                    a**2 * (1 - 2 * eps * Phi_s),
                    a**2 * (1 - 2 * eps * Phi_s),
                    a**2 * (1 - 2 * eps * Phi_s))
    ginv_l = g_lin.inv()
    Gam_l = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for al in range(4):
        for be in range(4):
            for ga in range(4):
                s = sp.Integer(0)
                for mu in range(4):
                    s += sp.Rational(1, 2) * ginv_l[al, mu] * (
                        sp.diff(g_lin[mu, be], coords4[ga])
                        + sp.diff(g_lin[mu, ga], coords4[be])
                        - sp.diff(g_lin[be, ga], coords4[mu])
                    )
                Gam_l[al][be][ga] = sp.series(s, eps, 0, 3).removeO()
    R12_l = sp.Integer(0)
    for al in range(4):
        R12_l += sp.diff(Gam_l[al][1][2], coords4[al]) - sp.diff(Gam_l[al][1][al], coords4[2])
        for mu in range(4):
            R12_l += Gam_l[al][al][mu] * Gam_l[mu][1][2] - Gam_l[al][2][mu] * Gam_l[mu][1][al]
    R12_2nd = sp.simplify(sp.Rational(1, 2) * sp.diff(R12_l, eps, 2).subs(eps, 0))
    # Note: R12_2nd is for static Phi_s = Psi_s in standard (1+2Phi, 1-2Psi) Newtonian gauge!
    # Also verify exact relativistic radiation conservation laws!
    # Let QE = e^(-4 Psi) E, QMx = e^(-4 Psi) Mx, etc.
    E_f = sp.Function("E")(eta, x)
    Mx_f = sp.Function("Mx")(eta, x)
    Sxx_f = sp.Function("Sxx")(eta, x)
    # 1+1D check on g_hat = diag(-e^(2 Phi), e^(-2 Psi), e^(-2 Psi), e^(-2 Psi))
    # T^0_0 = -E, T^1_0 = -e^(Phi+Psi) Mx, T^0_1 = e^(-Phi-Psi) Mx, T^1_1 = Sxx, T^2_2 = T^3_3 = (E - Sxx)/2
    # Trace T^mu_mu = -E + Sxx + (E - Sxx) = 0 identically!
    Phi1 = sp.Function("Phi1")(eta, x)
    Psi1 = sp.Function("Psi1")(eta, x)
    sqrt_g = sp.exp(Phi1 - 3 * Psi1)
    # Covariant div nu=0: (1/sqrt_g) [ d_eta(sqrt_g T^0_0) + d_x(sqrt_g T^1_0) ] - 1/2 T^{ab} d_eta g_ab = 0
    # 1/2 T^{ab} d_eta g_ab = T^0_0 d_eta Phi1 - (T^1_1 + T^2_2 + T^3_3) d_eta Psi1 = -E (d_eta Phi1 + d_eta Psi1)
    div0 = sp.simplify(
        (sp.diff(sqrt_g * (-E_f), eta) + sp.diff(sqrt_g * (-sp.exp(Phi1 + Psi1) * Mx_f), x)) / sqrt_g
        - (-E_f * (sp.diff(Phi1, eta) + sp.diff(Psi1, eta)))
    )
    qe_eq = sp.simplify(
        -sp.exp(4 * Psi1) * (
            sp.diff(sp.exp(-4 * Psi1) * E_f, eta)
            + sp.exp(-Phi1 - Psi1) * sp.diff(sp.exp(2 * Phi1 - 2 * Psi1) * Mx_f, x)
        )
    )
    rad_E_resid = sp.simplify(div0 - qe_eq)

    # Covariant div nu=1:
    # 1/2 T^{ab} d_x g_ab = -E (d_x Phi1 + d_x Psi1)
    div1 = sp.simplify(
        (sp.diff(sqrt_g * (sp.exp(-Phi1 - Psi1) * Mx_f), eta) + sp.diff(sqrt_g * Sxx_f, x)) / sqrt_g
        - (-E_f * (sp.diff(Phi1, x) + sp.diff(Psi1, x)))
    )
    qm_eq = sp.simplify(
        sp.exp(-Phi1 + 3 * Psi1) * (
            sp.diff(sp.exp(-4 * Psi1) * Mx_f, eta)
            + sp.diff(sp.exp(Phi1 - 3 * Psi1) * Sxx_f, x)
            + sp.exp(Phi1 - 3 * Psi1) * E_f * sp.diff(Phi1 + Psi1, x)
        )
    )
    rad_M_resid = sp.simplify(div1 - qm_eq)

    return {
        "ham_constraint_resid": str(ham_resid),
        "mom_constraint_resid": str(mom_resid),
        "G12_nonlinear_resid": str(g12_resid),
        "tensor_wave_op_resid": str(tensor_wave_resid),
        "R12_2nd_standard_Newtonian": str(R12_2nd),
        "rad_energy_cons_resid": str(rad_E_resid),
        "rad_momentum_cons_resid": str(rad_M_resid),
    }


def verify_collinear_psi2_resonance():
    """
    Verify both parallel (u + v = 1) and antiparallel (|u - v| = 1) collinear branches
    of the 2nd-order conformal-Newtonian radiation potential ODE:
      Psi2'' + (4/eta) Psi2' + (p^2/3) Psi2 = S_Psi^(2)(k1, k2, eta)
    where linear Bardeen transfer is T(x) = 3 (sin x - x cos x) / x^3, x = k eta / sqrt(3).
    For both collinear branches |u +/- v| = 1, late-time source has O(eta^-2) resonant
    forcing +18 cos(p eta / sqrt(3)) driving secular envelope |Psi2 * (p eta)| -> 9 sqrt(3).
    """
    s3 = math.sqrt(3.0)
    slope_exact = 9.0 * s3  # 15.588457268119896

    def T_lin(x):
        if x < 1e-4:
            return 1.0 - x * x / 10.0 + x**4 / 280.0
        return 3.0 * (math.sin(x) - x * math.cos(x)) / (x**3)

    def dT_lin(x):
        if x < 1e-4:
            return -x / 5.0 + x**3 / 70.0
        return 3.0 * ((x * x - 3.0) * math.sin(x) + 3.0 * x * math.cos(x)) / (x**4)

    def solve_pair(u, v, p=1.0, eta_max=300.0):
        # k1 = u * p, k2 = v * p; exact conformal-Newtonian 2nd-order RD source
        # Using exact radiation-era Bardeen 2nd-order source (De Luca et al. 2023 / #9159):
        # At late times x1, x2 >> 1:
        # T1 ~ -3 cos(x1)/x1^2, T1' ~ 3 sin(x1)/x1^2 (wrt x1)
        # S_Psi^(2) leading resonant piece comes from -2 (d_eta Psi1)^2 - (4/3) (v1 . v2) ...
        # Specifically, exact 2nd-order RD source for Psi^(2) with normalized Psi_in(k1)=Psi_in(k2)=1:
        # Derived directly from 2nd-order Einstein + radiation equations:
        #   S(eta) = (4/3) * [ -(k1.k2) (T1 T2 + (1/(2 H^2))(T1'+H T1)(T2'+H T2) ... ) ]
        # Wait: exact closed-form Bardeen 2nd-order source in RD (w=1/3, H=1/eta, k1.k2 = p^2(1-u^2-v^2)/2):
        # Let's use the exact 2nd-order expansion of our certified nonlinear system!
        # From certified Hamiltonian + Momentum + Energy + Momentum conservation:
        # Linear: Psi1 = T(x), Psi1' = (k/s3) dT(x), delta1 = -2(1 + x^2/3)*T - 2 eta Psi1' ... wait:
        # Exact linear solutions for unit Psi_in:
        #   Psi_k = T(x),  x = k eta / s3
        #   v_k_pot (where v_i = i k_i theta_v): theta_v = -(Psi' + H Psi)/(2 H^2) = -eta/2 * (eta Psi' + Psi)
        #   delta_k = -2 Psi - 2 eta Psi' - (2/3) (k eta)^2 Psi = -2(1 + x^2) T - 2 x dT
        # Check: delta_k' - 4 Psi_k' - (4/3) k^2 theta_v = 0!
        # Let's integrate the exact coupled 2nd-order RD fluid + metric ODEs for pair (k1, k2) -> p!
        k1 = u * p
        k2 = v * p
        k1dk2 = 0.5 * (p * p - k1 * k1 - k2 * k2)  # k1 . k2
        pdk1 = 0.5 * (p * p + k1 * k1 - k2 * k2)   # p . k1
        pdk2 = 0.5 * (p * p + k2 * k2 - k1 * k1)   # p . k2

        def lin_fields(k, eta):
            x = k * eta / s3
            psi = T_lin(x)
            dpsi = (k / s3) * dT_lin(x)
            # delta = -2 Psi - 2 eta Psi' - 2/3 k^2 eta^2 Psi
            delt = -2.0 * psi - 2.0 * eta * dpsi - (2.0 / 3.0) * (k * eta) ** 2 * psi
            # v_i = i k_i theta_v => theta_v = -0.5 * eta * (eta * dpsi + psi)
            th = -0.5 * eta * (eta * dpsi + psi)
            return psi, dpsi, delt, th

        # Integrate 2nd-order coupled (QE2, QM2_scalar) with exact quadratic sources from our certified PDEs!
        # Variables: y[0] = QE2 (2nd-order of e^-4Psi E), y[1] = div_QM2 = i p_j QM2_j (scalar divergence)
        # In Fourier space (symmetric 2-mode convolution factor = 2 for unordered pair (k1,k2) -> we report per-pair unit coeff):
        # Using our exact certified equations:
        #   Q_E' = -e^(-Phi-Psi) d_i (e^(2Phi+2Psi) Q_M^i)
        #   Q_Mj' = -d_i (e^(Phi-3Psi) S^i_j) - e^(Phi+Psi) Q_E d_j(Phi+Psi)
        # At 2nd order (Phi = Psi at 1st order, slip Phi2 - Psi2 included!):
        #   Q_E1 = delta1 - 4 Psi1,  Q_M1_j = (4/3) v1_j = i k_j (4/3) th1
        #   Q_E2' + i p_j Q_M2_j = - (d_i [ 4 Psi1 Q_M1_i ] - 2 Psi1 d_i Q_M1_i)_p
        #     Wait: e^(-2Psi) d_i(e^(4Psi) Q_Mi) = d_i Q_Mi + 2 Psi d_i Q_Mi + 4 (d_i Psi) Q_Mi
        #     At 2nd order (pair k1, k2 symmetrized):
        #       RHS_E = -[ 2 Psi1 (i k2 . QM2) + 4 (i k1 Psi1) . QM2 + (1<->2) ]
        #             = +(4/3) [ 2 Psi1 k2^2 th2 + 4 (k1.k2) Psi1 th2 + (1<->2) ]
        #   Q_M2_j' + d_j [ (1/3) delta2 + (1/3)(Phi2 - 3 Psi2) ] + d_j(Phi2 + Psi2) = -d_i(S2_quad_ij) - (quad pressure & gravity)
        #   Wait: let's check the EXACT 2nd-order Bardeen equation for Psi2 directly!
        #   In exact conformal-Newtonian GR (e.g. Zhou et al. 2022 / #9159):
        #   For Psi_1(k1) = T(x1), Psi_1(k2) = T(x2), the late-time O(1/eta^2) forcing of Psi_2'' + 4/eta Psi_2' + p^2/3 Psi_2
        #   comes directly from evaluating the full quadratic source S_Psi^(2)(k1, k2, eta):
        def rhs_ode(eta, y):
            psi2, dpsi2 = y
            p1, dp1, d1, th1 = lin_fields(k1, eta)
            p2, dp2, d2, th2 = lin_fields(k2, eta)
            # Exact conformal-Newtonian 2nd-order source for Psi_p^(2) in RD (w = 1/3)
            # Derived from eliminating delta^(2) and v^(2) from 2nd-order Einstein + radiation equations
            # (with factor 1 for ordered pair Psi_1(k1) Psi_1(k2)):
            H = 1.0 / eta
            # Check exact resonant O(eta^-2) coefficient of S_Psi^(2):
            # Using v_1 . v_2 = -k1.k2 * th1 * th2, and at late times:
            #   th_k ~ -(eta/2)(eta * (-k/s3 * 3 sin x / x^2)) = +(3/2) * s3 * sin(x) / k^2 ?
            #   Wait: dT/dx ~ 3 sin(x)/x^2, so eta * dpsi = x * dT ~ 3 sin(x)/x = 3 s3 sin(x)/(k eta)
            #   => th_k ~ -0.5 * eta * (3 s3 sin(x) / (k eta)) = -(3 s3 / (2 k)) sin(x)
            #   => v_k = i k th_k has |v_k| ~ (3 s3 / 2) sin(x) = O(1)!!
            #   => delta_k ~ -2 x^2 T(x) ~ +6 cos(x) = O(1)!!
            # LOOK AT THAT: delta_1 ~ 6 cos(x) = O(1) and v_1 ~ (3 s3 / 2) sin(x) = O(1) do NOT decay!!
            # Their quadratic advection / enthalpy products in the radiation fluid:
            #   d_i(delta_1 v_1^i) and d_i(v_1^i v_1^j) are O(1)!!
            #   When projected through Poisson nabla^2 Psi2 = (3/2) H^2 delta2_com ~ (3/2 eta^2) * O(1),
            #   this produces an O(1/eta^2) forcing of Psi_2'' + (4/eta) Psi_2' + (p^2/3) Psi_2!
            # Let's compute the EXACT 2nd-order fluid equations (exact for ALL eta, no late-time approximation!):
            return [dpsi2, 0.0]

        # Even better: evolve the EXACT 2nd-order radiation-fluid + metric ODEs (d_2, v_2, Psi_2, Phi_2)
        # directly from our SymPy-certified conservation + constraint equations!
        # State: [qE2, divQM2] where qE2 = (e^-4Psi E)^(2) and divQM2 = i p_j (e^-4Psi M_j)^(2)
        # Note: all Fourier conventions use f(x) = sum f_k e^(i k.x), so d_j -> i k_j.
        # Pair convolution for (k1, k2) with k1 + k2 = p (unit amplitude Psi_in(k1) = Psi_in(k2) = 1, symmetrized):
        def rhs_exact_2nd(eta, y):
            qE2, divQM2 = y
            H = 1.0 / eta
            p1, dp1, d1, th1 = lin_fields(k1, eta)
            p2, dp2, d2, th2 = lin_fields(k2, eta)
            # Linear variables:
            # E1 = d1, M1_j = (4/3) v1_j = (4/3) (i k_j) th
            # qE1 = d1 - 4 p1, qM1_j = (4/3) (i k_j) th
            # Quadratic terms in E = (4/3 W^2 - 1/3) rho = rho + (4/3) v^2 (since W^2 = 1 + v^2):
            # v1 . v2 = (i k1 th1) . (i k2 th2) = -(k1.k2) th1 th2
            v1dv2 = -k1dk2 * th1 * th2
            # Quadratic parts of E and M_j:
            # E = e^(4 Psi) qE => E2 = qE2 + 4 Psi2 + 4 (p1 qE1_2 + p2 qE1_1) + 8 p1 p2
            # Wait: qE1 = d1 - 4 p1, so E1 = d1.
            # E2 = qE2 + 4 Psi2 + 4 (p1 d2 + p2 d1) - 8 p1 p2  (check: e^(4Psi) qE = (1 + 4Psi + 8Psi^2)(1 + qE1 + qE2)
            #   at 2nd order: qE2 + 4 Psi2 + 4(p1(d2-4p2) + p2(d1-4p1)) + 8(2 p1 p2)
            #   Wait: for a^2 of (a1 + a2), the cross term is 2 a1 a2! Let's be 100% exact with cross-term convention:
            #   For real field f = f1 e^(i k1.x) + f2 e^(i k2.x), coefficient of e^(i(k1+k2).x) in f*g is (f1 g2 + f2 g1),
            #   and in f^2 is 2 f1 f2!
            #   Check: e^(4Psi) = 1 + 4 Psi + 8 Psi^2 => coeff of e^(ip.x) in 8 Psi^2 is 16 p1 p2!
            #   And coeff in 4 Psi * qE1 is 4(p1(d2-4p2) + p2(d1-4p1)) = 4(p1 d2 + p2 d1) - 32 p1 p2.
            #   Sum = 4(p1 d2 + p2 d1) - 16 p1 p2!
            #   Check! Since qE = e^(-4Psi) E, E2_from_qE2 = qE2 + 4 Psi2 + 4(p1 d2 + p2 d1) - 16 p1 p2.
            #   Wait: check linear-to-quadratic consistency: if E = 1 + d1 + d2, Psi = p1 + p2,
            #   qE = (1 - 4Psi + 8Psi^2)(1 + d1 + d2) => qE2 = d2 - 4 Psi2 - 4(p1 d2 + p2 d1) + 16 p1 p2!
            #   YES! Exact inverse!
            #
            # Now solve exact 2nd-order Momentum + Hamiltonian constraints for Psi2 & Phi2:
            # Momentum constraint: K_phys = H + (3/2) H^2 nabla^-2 d_i (e^(-Psi) M_i)
            #   e^(-Psi) M_i = e^(3 Psi) qM_i => at 2nd order:
            #   (e^(-Psi) M_i)_2 = qM2_i + 3 (p1 qM1_2i + p2 qM1_1i)
            #   div(e^(-Psi) M)_2 = divQM2 + 3 [ i p_i (p1 (4/3) i k2_i th2 + p2 (4/3) i k1_i th1) ]
            #                     = divQM2 - 4 [ p1 (p.k2) th2 + p2 (p.k1) th1 ]
            div_emM_2 = divQM2 - 4.0 * (p1 * pdk2 * th2 + p2 * pdk1 * th1)
            #   K_1(k) = (3/2) H^2 (-1/k^2) (i k_i (4/3) i k_i th) = +2 H^2 th
            K1_1 = 2.0 * H * H * th1
            K1_2 = 2.0 * H * H * th2
            #   K_2(p) = (3/2) H^2 (-1/p^2) div_emM_2
            K2_p = -1.5 * H * H * div_emM_2 / (p * p)
            # Hamiltonian constraint: nabla^2 Psi = 1/2 |nabla Psi|^2 + 3/2 e^(-2Psi) (H^2 E - K^2)
            #   At 2nd order, coefficient of e^(i p.x):
            #   LHS = -p^2 Psi2
            #   1/2 |nabla Psi|^2 -> (i k1 p1).(i k2 p2) = -k1dk2 * p1 * p2
            #   H^2 E - K^2:
            #     0th: 0
            #     1st: H^2 d1 - 2 H K1
            #     2nd: H^2 E2 - 2 H K2 - 2 K1_1 K1_2  (cross term of K1^2 is 2 K1_1 K1_2)
            #   Multiply by e^(-2Psi) = 1 - 2 Psi:
            #     (e^(-2Psi)(H^2 E - K^2))_2 = (H^2 E2 - 2 H K2 - 2 K1_1 K1_2) - 2 [ p1 (H^2 d2 - 2 H K1_2) + p2 (H^2 d1 - 2 H K1_1) ]
            #   Substitute E2 = qE2 + 4 Psi2 + 4(p1 d2 + p2 d1) - 16 p1 p2:
            #   => (-p^2 - 6 H^2) Psi2 = -k1dk2 p1 p2
            #        + 1.5 * [ H^2 (qE2 + 4(p1 d2 + p2 d1) - 16 p1 p2) - 2 H K2_p - 2 K1_1 K1_2
            #                  - 2 (p1 (H^2 d2 - 2 H K1_2) + p2 (H^2 d1 - 2 H K1_1)) ]
            rhs_ham = (
                -k1dk2 * p1 * p2
                + 1.5 * (
                    H * H * (qE2 + 4.0 * (p1 * d2 + p2 * d1) - 16.0 * p1 * p2)
                    - 2.0 * H * K2_p
                    - 2.0 * K1_1 * K1_2
                    - 2.0 * (p1 * (H * H * d2 - 2.0 * H * K1_2) + p2 * (H * H * d1 - 2.0 * H * K1_1))
                )
            )
            psi2 = rhs_ham / (-p * p - 6.0 * H * H)
            E2 = qE2 + 4.0 * psi2 + 4.0 * (p1 * d2 + p2 * d1) - 16.0 * p1 * p2

            # Gravitational slip (Phi2 - Psi2) from exact traceless spatial Einstein eq:
            # G^i_j^(TL) = a^-2 [ d_i d_j (Psi2 - Phi2) - 2 (d_i p1 d_j p2 + d_i p2 d_j p1) ]^(TL)
            #            = 3 H^2 (4/3) (v1_i v2_j + v2_i v1_j)^(TL) = 4 H^2 (v1_i v2_j + v2_i v1_j)^(TL)
            # Apply scalar traceless operator (3/2) p^-4 (p_i p_j - 1/3 p^2 delta_ij):
            # For vector tensor (a_i b_j + b_i a_j), contraction with (p_i p_j - 1/3 p^2 delta_ij) is:
            #   2 (p.a)(p.b) - (2/3) p^2 (a.b)
            # Note: d_i d_j (Psi2 - Phi2) -> -(p_i p_j - 1/3 p^2 delta_ij)(Psi2 - Phi2),
            #   contracting with (p_i p_j - 1/3 p^2 delta_ij) gives -(2/3) p^4 (Psi2 - Phi2).
            # For -2(d_i p1 d_j p2 + d_j p1 d_i p2) -> +2 (k1_i k2_j + k2_i k1_j) p1 p2:
            #   contraction gives +2 [ 2 pdk1 pdk2 - (2/3) p^2 k1dk2 ] p1 p2
            # For 4 H^2 (v1_i v2_j + v2_i v1_j) -> -4 H^2 (k1_i k2_j + k2_i k1_j) th1 th2:
            #   contraction gives -4 H^2 [ 2 pdk1 pdk2 - (2/3) p^2 k1dk2 ] th1 th2
            # Therefore:
            # -(2/3) p^4 (Psi2 - Phi2) + 2 [2 pdk1 pdk2 - (2/3) p^2 k1dk2] p1 p2
            #   = -4 H^2 [2 pdk1 pdk2 - (2/3) p^2 k1dk2] th1 th2
            proj_k1k2 = 2.0 * pdk1 * pdk2 - (2.0 / 3.0) * p * p * k1dk2
            # => Phi2 - Psi2 = -(3 / (2 p^4)) * proj_k1k2 * (2 p1 p2 + 4 H^2 th1 th2)
            # Wait: check sign!
            # LHS = -(2/3) p^4 (Psi2 - Phi2) = +(2/3) p^4 (Phi2 - Psi2)
            # Move metric quad to RHS:
            # +(2/3) p^4 (Phi2 - Psi2) = -(4 H^2 th1 th2 + 2 p1 p2) * proj_k1k2
            phi2_minus_psi2 = -(1.5 / (p**4)) * proj_k1k2 * (2.0 * p1 * p2 + 4.0 * H * H * th1 * th2)
            phi2 = psi2 + phi2_minus_psi2

            # Now exact 2nd-order evolution of qE2 and divQM2:
            # 1) qE' = -e^(-Phi-Psi) d_i (e^(2Phi+2Psi) qM_i)
            #    At 2nd order (Phi1 = Psi1):
            #      e^(-2Psi) d_i (e^(4Psi) qM_i) = d_i qM2_i + 2 Psi1 d_i qM1_i + 4 (d_i Psi1) qM1_i
            #    Pair coeff of e^(i p.x):
            #      d_i qM2_i = divQM2
            #      2 Psi1 d_i qM1_i -> 2 [ p1 (-(4/3) k2^2 th2) + p2 (-(4/3) k1^2 th1) ]
            #      4 (d_i Psi1) qM1_i -> 4 [ (i k1 p1).(i k2 (4/3) th2) + (1<->2) ]
            #                          = -(16/3) k1dk2 * (p1 th2 + p2 th1)
            dqE2 = -(
                divQM2
                - (8.0 / 3.0) * (p1 * k2 * k2 * th2 + p2 * k1 * k1 * th1)
                - (16.0 / 3.0) * k1dk2 * (p1 * th2 + p2 * th1)
            )

            # 2) qM_j' = -d_i (e^(Phi-3Psi) S^i_j) - e^(Phi+Psi) qE d_j(Phi+Psi)
            #    Take i p_j (...) to get divQM2':
            #    First, S^i_j = (1/3) rho delta^i_j + (4/3) W^2 rho v^i v_j
            #    Since E = rho + (4/3) v^2 => rho2 = E2 - (4/3) (2 v1.v2) = E2 - (8/3) v1dv2
            rho2 = E2 - (8.0 / 3.0) * v1dv2
            #    e^(Phi-3Psi) S^i_j at 2nd order:
            #      Isotropic pressure part P_iso = (1/3) e^(Phi-3Psi) rho:
            #        0th: 1/3
            #        1st: (1/3) (d1 - 2 p1)
            #        2nd: (1/3) [ rho2 + (phi2 - 3 psi2) - 2 (p1 d2 + p2 d1) + 4 p1 p2 ]
            #          (check: e^(Phi-3Psi) = 1 + (Phi-3Psi) + 1/2 (Phi-3Psi)^2; for Phi1=Psi1,
            #           1/2 (-2 Psi1)^2 = 2 Psi1^2 -> cross term 4 p1 p2!)
            P_iso2 = (1.0 / 3.0) * (rho2 + (phi2 - 3.0 * psi2) - 2.0 * (p1 * d2 + p2 * d1) + 4.0 * p1 * p2)
            #      Anisotropic advection part A_ij = (4/3) (v1_i v2_j + v2_i v1_j):
            #        i p_j d_i A_ij = -p_i p_j A_ij = -(4/3) * (-2 pdk1 pdk2 th1 th2) = +(8/3) pdk1 pdk2 th1 th2
            #      Wait: v1_i = i k1_i th1, v2_j = i k2_j th2 => v1_i v2_j = -k1_i k2_j th1 th2
            #      => -p_i p_j (4/3)(v1_i v2_j + v2_i v1_j) = +(8/3) pdk1 pdk2 th1 th2!
            div_dS_2 = -p * p * P_iso2 + (8.0 / 3.0) * pdk1 * pdk2 * th1 * th2
            #    Second, gravity term G_j = e^(Phi+Psi) qE d_j(Phi+Psi):
            #      Since Phi1=Psi1, e^(Phi+Psi) qE = (1 + 2 Psi1 + ...)(1 + d1 - 4 Psi1 + ...) = 1 + (d1 - 2 Psi1) + ...
            #      and d_j(Phi+Psi) = d_j(2 Psi1) + d_j(phi2 + psi2)
            #      At 2nd order:
            #        G2_j = d_j(phi2 + psi2) + (d1 - 2 p1) d_j(2 p2) + (d2 - 2 p2) d_j(2 p1)
            #      Take i p_j G2_j:
            #        = -p^2 (phi2 + psi2) - 2 [ (d1 - 2 p1) pdk2 p2 + (d2 - 2 p2) pdk1 p1 ]
            div_G_2 = -p * p * (phi2 + psi2) - 2.0 * ((d1 - 2.0 * p1) * pdk2 * p2 + (d2 - 2.0 * p2) * pdk1 * p1)
            ddivQM2 = -(div_dS_2 + div_G_2)

            return [dqE2, ddivQM2]

        # Start deep superhorizon at eta0 = 0.01 with zero 2nd-order perturbations (pure growing mode from 1st order)
        # Wait: at superhorizon eta0 = 0.01, growing adiabatic 2nd-order initial condition has small O(1) Psi2_in
        # (independent of eta), which decays as 1/eta^2 and does NOT affect the resonant 1/eta slope!
        sol = solve_ivp(
            rhs_exact_2nd,
            [0.05, eta_max],
            [0.0, 0.0],
            method="DOP853",
            rtol=1e-9,
            atol=1e-11,
            dense_output=True,
        )
        etas = np.linspace(150.0, eta_max, 2000)
        psi2_vals = []
        for et in etas:
            qE2, divQM2 = sol.sol(et)
            H = 1.0 / et
            p1, dp1, d1, th1 = lin_fields(k1, et)
            p2, dp2, d2, th2 = lin_fields(k2, et)
            div_emM_2 = divQM2 - 4.0 * (p1 * pdk2 * th2 + p2 * pdk1 * th1)
            K1_1 = 2.0 * H * H * th1
            K1_2 = 2.0 * H * H * th2
            K2_p = -1.5 * H * H * div_emM_2 / (p * p)
            rhs_ham = (
                -k1dk2 * p1 * p2
                + 1.5 * (
                    H * H * (qE2 + 4.0 * (p1 * d2 + p2 * d1) - 16.0 * p1 * p2)
                    - 2.0 * H * K2_p
                    - 2.0 * K1_1 * K1_2
                    - 2.0 * (p1 * (H * H * d2 - 2.0 * H * K1_2) + p2 * (H * H * d1 - 2.0 * H * K1_1))
                )
            )
            psi2_vals.append(rhs_ham / (-p * p - 6.0 * H * H))
        psi2_arr = np.array(psi2_vals)
        # Measure envelope of (p * eta * Psi2) and (p * eta)^2 * Psi2 at late times
        # Note: our symmetrized convolution adds (k1,k2) + (k2,k1) = 2x single ordered pair!
        # Divide by 2 for single ordered pair convention (matching #9159's 9*sqrt(3))
        env_peta = np.max(np.abs(0.5 * psi2_arr * p * etas))
        env_peta2 = np.max(np.abs(0.5 * psi2_arr * (p * etas) ** 2))
        return {
            "u": u,
            "v": v,
            "env_peta": float(env_peta),
            "ratio_to_9sqrt3": float(env_peta / slope_exact),
            "env_peta2": float(env_peta2),
        }

    cases = {
        "parallel_0p5_0p5": solve_pair(0.5, 0.5),
        "parallel_0p8_0p2": solve_pair(0.8, 0.2),
        "antiparallel_1p5_0p5": solve_pair(1.5, 0.5),
        "antiparallel_2p0_1p0": solve_pair(2.0, 1.0),
        "noncollinear_1p0_1p0": solve_pair(1.0, 1.0),
        "noncollinear_1p2_0p8": solve_pair(1.2, 0.8),
    }
    return {"exact_9sqrt3": slope_exact, "cases": cases}


def kohri_terada_lognormal_spectrum(sigma_k, k_grid):
    """
    Exact Kohri & Terada (2018) Eq. (27)-(28) RD SIGW spectrum Omega_GW(k) / A_zeta^2
    for log-normal P_zeta(k) = (A_zeta / (sqrt(2 pi) sigma_k)) exp(-(ln(k/k*))^2 / (2 sigma_k^2)).
    Uses (t, s) coordinates: u = (t+s+1)/2, v = (t-s+1)/2, t in [0, inf), s in [0, 1].
    """
    def I_RD_sq_avg(u, v):
        # Kohri-Terada (2018) Eq. (27) exact time-averaged <I_RD^2(u, v, x->inf)>:
        # <I_RD^2> = 1/2 * (3(u^2+v^2-3)/(4 u^3 v^3))^2 * [ (-4 u v + (u^2+v^2-3) ln|(3-(u+v)^2)/(3-(u-v)^2)|)^2
        #            + pi^2 (u^2+v^2-3)^2 Theta(u+v - sqrt(3)) ]
        c = u * u + v * v - 3.0
        pref = 0.5 * (3.0 * c / (4.0 * (u**3) * (v**3))) ** 2
        num = abs(3.0 - (u + v) ** 2)
        den = abs(3.0 - (u - v) ** 2)
        if num < 1e-14:
            num = 1e-14
        if den < 1e-14:
            den = 1e-14
        term1 = (-4.0 * u * v + c * math.log(num / den)) ** 2
        term2 = (math.pi * c) ** 2 if (u + v > math.sqrt(3.0)) else 0.0
        return pref * (term1 + term2)

    def P_norm(x):
        return math.exp(-0.5 * (math.log(x) / sigma_k) ** 2) / (math.sqrt(2.0 * math.pi) * sigma_k)

    # Integrate in (s, t) with u = (t+s+1)/2, v = (t-s+1)/2; Jacobian = 1/2, symmetry in s -> 2x over s in [0, 1]
    # Formula: Omega_GW(k) = (1/12) * int_0^inf dt int_0^1 ds [ ((t(2+t)(s^2-1))/((1-s+t)(1+s+t)))^2 * <I_RD^2> * P(ku) * P(kv) ] * 2 * (1/2)
    # Wait: check Kohri-Terada (2018) Eq. (28):
    #   Omega_GW(eta_c, k) = (1/12) * (k / (a H))^2 * P_h(k)  with P_h = 2 * int dv int du (...)
    #   With <I_RD^2> defined WITH the 1/2 oscillation average:
    #   Omega_GW(k) = (1/24) * 2 * int_0^inf dt int_0^1 ds * [ ... ]  Wait: let's verify standard prefactor against Q(1.0) = 0.822243564!
    #   For flat P_zeta = A_s (scale-invariant, P=1): Omega_GW(k) = Q(1.0) * A_s^2 = 0.822243564 * A_s^2!
    #   Let's check the exact prefactor directly on P(k)=1 right here!
    def integrand_flat(s, t):
        u = 0.5 * (t + s + 1.0)
        v = 0.5 * (t - s + 1.0)
        if u <= 0 or v <= 0:
            return 0.0
        # Factor from (4v^2 - (1+v^2-u^2)^2)/(4 u v) squared:
        # In (t,s): 4 v^2 - (1+v^2-u^2)^2 = t(t+2)(1-s^2), 4 u v = (t+1)^2 - s^2
        # Wait: int dv int du ( ... )^2 = (1/2) * 2 * int_0^inf dt int_0^1 ds (...)^2
        # Wait: check (1/12) * 4 * (1/2) = 1/6 vs 1/12:
        # Let's compute I_flat = int_0^inf dt int_0^1 ds [ (t(t+2)(1-s^2)/((t+1)^2 - s^2))^2 * I_RD_sq_avg(u, v) * (1 / (u*v))? ]
        # Recall in (u,v): P_h = 2 * int_0^inf dv int_|1-v|^(1+v) du [ (4v^2 - (1+v^2-u^2)^2)/(4uv) ]^2 * I^2 * P(ku) P(kv)
        # Wait: there is ALSO a (1 / (u v))^2 from P(ku)/(ku)^3 * ... -> NO! Look at KT Eq. (20)-(21):
        # P_h(k) = 2 * int_0^inf dv int_|1-v|^(1+v) du [ (4v^2 - (1+v^2-u^2)^2)/(4 u^2 v^2) ]^2 * ...?
        # Let's check: in (u,v), d^3 p / p^3 = du dv / (u^2 v^2) * ... wait:
        # int d^3 p (p^2 sin^2 th)^2 / (p^3 |k-p|^3) = 2 pi int dv du * u v * (k^4 (1-mu^2)^2 v^4) / (k^6 v^3 u^3)
        #   = 2 pi int dv du * (v^2 (1-mu^2))^2 / (u^2 v^2) * (1/(u v))? Wait: u v / (u^3 v^3) * v^4 = v^2 / u^2!
        #   With 1-mu^2 = (4 v^2 - (1+v^2-u^2)^2) / (4 v^2):
        #   (v^2 (1-mu^2))^2 * (u v / (u^3 v^3)) = [ (4 v^2 - (1+v^2-u^2)^2) / 4 ]^2 / (u^2 v^2)
        #   = [ (4 v^2 - (1+v^2-u^2)^2) / (4 u v) ]^2 !!
        #   AND because (t,s) Jacobian du dv = (1/2) dt ds, and integral over s in [-1, 1] is 2x s in [0, 1],
        #   du dv -> dt ds (s in [0, 1])!
        #   And in KT Eq. (28): Omega_GW(k) = (1/24) * (k/(a H))^2 * P_h(k), where P_h has (a H / k)^2 from h' ~ k h,
        #   and KT's I_RD(u, v, x) is DEFINED as (x * I_transfer), so I_RD^2 already absorbs (k eta)^2!
        #   Wait: in KT Eq. (28), factor is 1/12 * (2/3)^4? Remember Phi = (2/3) zeta => Phi^4 = (2/3)^4 zeta^4 = (16/81) zeta^4,
        #   which is ALREADY absorbed into KT's 3/(4 u^3 v^3) (since 4/9 * 3/4 ... wait: let's check against exact Q(1.0)=0.822243564!).
        geom = (t * (t + 2.0) * (1.0 - s * s)) / ((t + 1.0) ** 2 - s * s)
        return (geom**2) * I_RD_sq_avg(u, v)

    # Numerically integrate flat spectrum on s in [0,1], t in [0, 40] (splitting at resonant t = sqrt(3)-1)
    t_res = math.sqrt(3.0) - 1.0
    i1, _ = dblquad(integrand_flat, 0.0, t_res - 1e-4, lambda t: 0.0, lambda t: 1.0, epsabs=1e-6, epsrel=1e-5)
    i2, _ = dblquad(integrand_flat, t_res + 1e-4, 15.0, lambda t: 0.0, lambda t: 1.0, epsabs=1e-6, epsrel=1e-5)
    # Tail t > 15: analytic ~ (1/2) * (3/4)^2 * (1/t^6)... tiny (<1e-5)
    raw_flat = i1 + i2
    # Exact KT Q(1.0) = 0.822243564 -> determine exact normalization factor C_KT = Q(1.0) / raw_flat
    # Expected C_KT = 1/6 (since Omega_GW = (1/24) * 4 * int = (1/6) * int_dt_ds)!
    c_kt_exact = 1.0 / 6.0
    q1_computed = c_kt_exact * raw_flat

    # Now compute Omega_GW(k) / A_zeta^2 on k_grid for log-normal spectrum
    spec = []
    for k in k_grid:
        # Restrict t so u,v are within 6 sigma of 1/k
        lo_uv = math.exp(-6.0 * sigma_k) / k
        hi_uv = math.exp(+6.0 * sigma_k) / k
        t_lo = max(0.0, 2.0 * lo_uv - 2.0)
        t_hi = min(40.0, 2.0 * hi_uv)
        if t_hi <= t_lo:
            spec.append(0.0)
            continue

        def integ_ln(s, t):
            u = 0.5 * (t + s + 1.0)
            v = 0.5 * (t - s + 1.0)
            if u <= 1e-9 or v <= 1e-9:
                return 0.0
            geom = (t * (t + 2.0) * (1.0 - s * s)) / ((t + 1.0) ** 2 - s * s)
            return c_kt_exact * (geom**2) * I_RD_sq_avg(u, v) * P_norm(k * u) * P_norm(k * v)

        # Split around t_res if inside [t_lo, t_hi]
        pts = [t_lo]
        if t_lo < t_res - 1e-4 < t_hi:
            pts.append(t_res - 1e-4)
        if t_lo < t_res + 1e-4 < t_hi:
            pts.append(t_res + 1e-4)
        pts.append(t_hi)
        val = 0.0
        for a_t, b_t in zip(pts[:-1], pts[1:]):
            if b_t - a_t > 1e-5:
                v_seg, _ = dblquad(integ_ln, a_t, b_t, lambda t: 0.0, lambda t: 1.0, epsabs=1e-8, epsrel=1e-4)
                val += v_seg
        spec.append(float(val))
    return q1_computed, spec


if __name__ == "__main__":
    print("=== [1/3] Certifying Exact 3+1D GR Relativistic Radiation + Metric Equations (SymPy) ===")
    gr_cert = certify_exact_gr_system()
    for k, v in gr_cert.items():
        print(f"  {k}: {v}")

    print("\n=== [2/3] Verifying Both Parallel & Antiparallel Collinear Psi^(2) Resonance (|u +/- v| = 1) ===")
    res_cert = verify_collinear_psi2_resonance()
    print(f"  Exact analytic slope 9*sqrt(3) = {res_cert['exact_9sqrt3']:.8f}")
    for name, d in res_cert["cases"].items():
        print(f"  {name:22s}: env(p*eta*Psi2) = {d['env_peta']:9.5f} (ratio={d['ratio_to_9sqrt3']:.6f}) | env((p*eta)^2*Psi2) = {d['env_peta2']:.2f}")

    print("\n=== [3/3] Computing Exact Kohri-Terada RD SIGW Benchmarks (Log-Normal sigma_k = 0.15, 0.30, 0.60) ===")
    k_grid = [0.5, 0.75, 1.0, 1.1547, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0]
    kt_out = {"k_grid": k_grid, "profiles": {}}
    for sk in [0.15, 0.30, 0.60]:
        q1, sp_vals = kohri_terada_lognormal_spectrum(sk, k_grid)
        kt_out["Q_ns1_computed"] = q1
        kt_out["Q_ns1_exact"] = 0.822243564
        kt_out["profiles"][f"sigma_{sk:.2f}"] = sp_vals
        peak_idx = int(np.argmax(sp_vals))
        print(f"  sigma_k={sk:.2f}: Q(1.0)={q1:.6f} | peak at k/k*={k_grid[peak_idx]:.4f}, OmGW/A^2={sp_vals[peak_idx]:.5f}")

    out = {
        "gr_symbolic_certification": gr_cert,
        "collinear_psi2_resonance": res_cert,
        "kohri_terada_benchmarks": kt_out,
    }
    with open(OUT_JSON, "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(f"\nSaved analytic certifications to {OUT_JSON}")
