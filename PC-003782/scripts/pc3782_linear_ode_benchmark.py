#!/usr/bin/env python3
"""
Exact linear-perturbation coupled PBH + radiation + metric ODE benchmark for PC-003782.
Uses smooth change-of-variable quadrature for log-normal mass functions (zero discrete
evaporation spikes!) and analytical-Jacobian Radau integration.
Computes S_Phi^lin(k; sigma_M) for monochromatic (sigma_M = 0) and log-normal
PBH mass functions (sigma_M = 0.05, 0.10, 0.20, 0.50).
"""
import json
import math
import os
import numpy as np
from scipy.integrate import solve_ivp

OUT_DIR = os.environ.get(
    "PC3782_DATA_DIR",
    os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data"),
)
os.makedirs(OUT_DIR, exist_ok=True)


def build_mass_loss_arrays(sigma_M, t_max=20.0):
    """
    Smooth integral for log-normal PBH mass function f(M) = exp(-ln(M/M0)^2/(2 sigma^2))/(sqrt(2 pi) sigma M).
    Mass-weighted distribution: w(m) dm = (m / <m>) f(m) dm = exp(-(ln m - sigma^2)^2 / (2 sigma^2)) / (sqrt(2 pi) sigma) d(ln m),
    where m = M / M_0.
    For fixed x = t / t_eva(M_0), surviving PBHs satisfy m > m_min = x^(1/3).
    Substitute u = ln(m / m_min) in [0, u_max], so 1 - x/m^3 = 1 - exp(-3 u), which is C^infty smooth!
    And near u = 0, substitute u = s^3 (du = 3 s^2 ds) so (1 - exp(-3 s^3))^(1/3) ~ (3^(1/3) s) is smooth,
    and in df/dx, (1 - exp(-3 s^3))^(-2/3) * 3 s^2 ~ 3^(1/3) is FINITE and SMOOTH at s = 0!
    """
    if sigma_M <= 1e-6:
        return None, None, None

    # Gauss-Legendre on s in [0, s_max] where u = s^3 covers 10 sigma above peak
    s_nodes, s_weights = np.polynomial.legendre.leggauss(120)
    # Map [-1, 1] -> [0, s_max]
    u_max = max(6.0, 12.0 * sigma_M + sigma_M * sigma_M)
    s_max = u_max ** (1.0 / 3.0)
    s = 0.5 * s_max * (s_nodes + 1.0)
    ws = 0.5 * s_max * s_weights
    u = s ** 3
    du_ds = 3.0 * s * s
    # Factor (1 - exp(-3 u))
    e3u = np.exp(-3.0 * u)
    one_m_e = -np.expm1(-3.0 * u)  # accurate near u = 0
    # Regularized integrands for f(x) and -df/dx
    # f(x) = int_0^inf P_mass(ln m_min + u) * (1 - exp(-3 u))^(1/3) du
    # -df/dx = (1/(3 x)) int_0^inf P_mass(ln m_min + u) * exp(-3 u) * (1 - exp(-3 u))^(-2/3) du
    # Note: du * (1 - exp(-3u))^(-2/3) = 3 s^2 ds / (3 s^3 * (1 - ...))^(2/3) = 3^(1/3) * ((3u)/one_m_e)^(2/3) ds -> finite at s=0!
    fac_f = np.cbrt(one_m_e) * du_ds * ws
    ratio_reg = np.where(u > 1e-12, (3.0 * u) / one_m_e, 1.0)
    fac_df = (3.0 ** (1.0 / 3.0)) * (ratio_reg ** (2.0 / 3.0)) * e3u * ws

    x_grid = np.unique(np.concatenate([
        np.array([0.0]),
        np.geomspace(1e-5, 0.2, 120),
        np.linspace(0.2, 2.5, 400),
        np.geomspace(2.5, t_max, 300),
    ]))
    f_vals = np.zeros_like(x_grid)
    g_vals = np.zeros_like(x_grid)
    norm_c = 1.0 / (math.sqrt(2.0 * math.pi) * sigma_M)
    mu_mass = sigma_M * sigma_M  # mean of ln(m) under mass-weighted log-normal

    for idx, x in enumerate(x_grid):
        if x <= 0.0:
            f_vals[idx] = 1.0
            # Exact Gamma(0) = (1/3) <m^{-3}>_mass = (1/3) exp(-3 mu + 4.5 sigma^2) = (1/3) exp(1.5 sigma^2)?
            # Wait: <m^{-3}>_mass = int m^{-3} P_mass(ln m) d(ln m) = exp(-3*sigma^2 + 4.5*sigma^2) = exp(1.5*sigma^2)
            g_vals[idx] = (1.0 / 3.0) * math.exp(1.5 * sigma_M * sigma_M)
            continue
        ln_mmin = (1.0 / 3.0) * math.log(x)
        ln_m = ln_mmin + u
        pm = norm_c * np.exp(-0.5 * ((ln_m - mu_mass) / sigma_M) ** 2)
        fv = float(np.sum(pm * fac_f))
        dfv_pos = float(np.sum(pm * fac_df)) / (3.0 * x)
        f_vals[idx] = max(0.0, fv)
        g_vals[idx] = (dfv_pos / fv) if fv > 1e-14 else 0.0

    return x_grid, f_vals, g_vals


def solve_background(sigma_M):
    t_max = 45.0 if sigma_M >= 0.4 else (15.0 if sigma_M >= 0.15 else 6.0)
    x_grid, f_vals, g_vals = build_mass_loss_arrays(sigma_M, t_max=t_max)

    def fg(t):
        if sigma_M <= 1e-6:
            if t >= 1.0 - 1e-10:
                return 0.0, 0.0
            rem = 1.0 - t
            return rem ** (1.0 / 3.0), 1.0 / (3.0 * rem)
        fv = float(np.interp(t, x_grid, f_vals))
        gv = float(np.interp(t, x_grid, g_vals))
        return fv, gv

    t_i = 1e-4
    a_i = t_i ** (2.0 / 3.0)
    H_i = 2.0 / (3.0 * t_i)
    rho_m_i = 3.0 * H_i * H_i
    eta_i = 3.0 * (t_i ** (1.0 / 3.0))
    f_i, _ = fg(t_i)
    M_com_0 = rho_m_i * (a_i ** 3) / max(f_i, 1e-12)
    R_com_i = 1e-10 * rho_m_i * (a_i ** 4)

    def rhs_bg(t, y):
        a, R_com, eta = y
        fv, gv = fg(t)
        M_com = M_com_0 * fv
        rho_m = M_com / (a ** 3)
        rho_r = max(R_com, 0.0) / (a ** 4)
        H = math.sqrt(max((rho_m + rho_r) / 3.0, 1e-30))
        return [a * H, a * gv * M_com if fv > 1e-14 else 0.0, 1.0 / a]

    if sigma_M <= 1e-6:
        t_eval_1 = np.unique(np.concatenate([
            np.geomspace(t_i, 0.5, 250),
            np.linspace(0.5, 0.99, 400),
            1.0 - np.geomspace(1e-2, 1e-7, 350),
        ]))
        sol1 = solve_ivp(rhs_bg, [t_i, 1.0 - 1e-7], [a_i, R_com_i, eta_i],
                         method="Radau", t_eval=t_eval_1, rtol=1e-10, atol=1e-13)
        a_ev, R_ev, eta_ev = sol1.y[:, -1]
        fv_end, _ = fg(1.0 - 1e-7)
        R_ev += a_ev * M_com_0 * fv_end
        c_rd = math.sqrt(R_ev / 3.0)
        eta_post = np.linspace(eta_ev, eta_ev + 3.0 * a_ev / c_rd, 250)[1:]
        a_post = a_ev + c_rd * (eta_post - eta_ev)
        t_post = 1.0 + (a_post ** 2 - a_ev ** 2) / (2.0 * c_rd)
        t_arr = np.concatenate([sol1.t, t_post])
        a_arr = np.concatenate([sol1.y[0], a_post])
        R_arr = np.concatenate([sol1.y[1], np.full_like(eta_post, R_ev)])
        eta_arr = np.concatenate([sol1.y[2], eta_post])
    else:
        t_eval = np.unique(np.concatenate([
            np.geomspace(t_i, 0.3, 200),
            np.linspace(0.3, min(3.0, t_max), 500),
            np.geomspace(min(3.0, t_max), t_max, 300),
        ]))
        sol = solve_ivp(rhs_bg, [t_i, t_max], [a_i, R_com_i, eta_i],
                        method="Radau", t_eval=t_eval, rtol=1e-10, atol=1e-13)
        t_arr, a_arr, R_arr, eta_arr = sol.t, sol.y[0], sol.y[1], sol.y[2]

    f_arr = np.array([fg(t)[0] for t in t_arr])
    g_arr = np.array([fg(t)[1] for t in t_arr])
    rho_m_arr = M_com_0 * f_arr / (a_arr ** 3)
    rho_r_arr = R_arr / (a_arr ** 4)
    Hc_arr = a_arr * np.sqrt((rho_m_arr + rho_r_arr) / 3.0)

    if sigma_M <= 1e-6:
        idx_ev = int(np.argmin(np.abs(t_arr - 1.0)))
    else:
        idx_ev = int(np.argmin(np.abs(rho_r_arr - rho_m_arr)))

    return {
        "t": t_arr, "a": a_arr, "eta": eta_arr,
        "rho_m": rho_m_arr, "rho_r": rho_r_arr,
        "Hc": Hc_arr, "Gamma": g_arr, "f_rem": f_arr,
        "eta_eva": float(eta_arr[idx_ev]),
        "k_eva": float(Hc_arr[idx_ev]),
        "t_eva": float(t_arr[idx_ev]),
    }


def solve_linear_mode(bg, k_over_keva, sigma_M):
    k = k_over_keva * bg["k_eva"]
    k2 = k * k
    eta_arr = bg["eta"]
    a_arr = bg["a"]
    rm_arr = bg["rho_m"]
    rr_arr = bg["rho_r"]
    Hc_arr = bg["Hc"]
    g_arr = bg["Gamma"]

    eta_start = float(eta_arr[int(np.argmin(np.abs(bg["t"] - 1e-2)))])
    eta_eva = bg["eta_eva"]
    if sigma_M <= 1e-6:
        eta_stop_ev = eta_eva
    else:
        idx_low = np.where(bg["rho_m"] < 1e-3 * bg["rho_r"])[0]
        eta_stop_ev = float(eta_arr[idx_low[0]]) if len(idx_low) > 0 else float(eta_arr[-1])
    eta_end = min(float(eta_arr[-1]), eta_stop_ev + 6.0 * math.pi / (k / math.sqrt(3.0)))

    Hc0 = float(np.interp(eta_start, eta_arr, Hc_arr))
    Phi0 = -1.0
    delta_m0 = -(2.0 / 3.0) * (k / Hc0) ** 2 * Phi0 - 2.0 * Phi0
    theta_m0 = (2.0 / 3.0) * (k2 / Hc0) * Phi0
    y0 = np.array([delta_m0, theta_m0, 0.0, theta_m0, Phi0], dtype=float)

    def rhs_and_jac(eta, y):
        dm, tm, dr, tr, Phi = y
        a = float(np.interp(eta, eta_arr, a_arr))
        rm = max(float(np.interp(eta, eta_arr, rm_arr)), 0.0)
        rr = max(float(np.interp(eta, eta_arr, rr_arr)), 1e-30)
        Hc = max(float(np.interp(eta, eta_arr, Hc_arr)), 1e-30)
        G = float(np.interp(eta, eta_arr, g_arr))
        aG = a * G

        c_p = -Hc - k2 / (3.0 * Hc)
        c_m = -(a * a * rm) / (6.0 * Hc)
        c_r = -(a * a * rr) / (6.0 * Hc)
        dPhi = c_p * Phi + c_m * dm + c_r * dr

        J = np.zeros((5, 5), dtype=float)
        J[4, 0] = c_m
        J[4, 2] = c_r
        J[4, 4] = c_p

        if rm > 1e-10 * rr and aG < 1e7:
            aGr = aG * (rm / rr)
            ddm = -tm + 3.0 * dPhi - aG * Phi
            dtm = -Hc * tm + k2 * Phi
            ddr = -(4.0 / 3.0) * tr + 4.0 * dPhi + aGr * (dm - dr + Phi)
            dtr = 0.25 * k2 * dr + k2 * Phi + aGr * (0.75 * tm - tr)

            J[0, 0] = 3.0 * c_m; J[0, 1] = -1.0; J[0, 2] = 3.0 * c_r; J[0, 4] = 3.0 * c_p - aG
            J[1, 1] = -Hc; J[1, 4] = k2
            J[2, 0] = 4.0 * c_m + aGr; J[2, 2] = 4.0 * c_r - aGr; J[2, 3] = -4.0 / 3.0; J[2, 4] = 4.0 * c_p + aGr
            J[3, 1] = 0.75 * aGr; J[3, 2] = 0.25 * k2; J[3, 3] = -aGr; J[3, 4] = k2
        else:
            ddm = 0.0; dtm = 0.0
            ddr = -(4.0 / 3.0) * tr + 4.0 * dPhi
            dtr = 0.25 * k2 * dr + k2 * Phi
            J[2, 0] = 4.0 * c_m; J[2, 2] = 4.0 * c_r; J[2, 3] = -4.0 / 3.0; J[2, 4] = 4.0 * c_p
            J[3, 2] = 0.25 * k2; J[3, 4] = k2
        return np.array([ddm, dtm, ddr, dtr, dPhi], dtype=float), J

    sol = solve_ivp(lambda e, y: rhs_and_jac(e, y)[0], [eta_start, eta_stop_ev], y0,
                    method="Radau", jac=lambda e, y: rhs_and_jac(e, y)[1],
                    rtol=1e-6, atol=1e-8)
    if not sol.success:
        return None
    y_ev = sol.y[:, -1]

    # Exact subhorizon acoustic invariant right after evaporation
    dr_ev, tr_ev = float(y_ev[2]), float(y_ev[3])
    A_dr = math.sqrt(dr_ev ** 2 + ((4.0 / 3.0) * tr_ev / (k / math.sqrt(3.0))) ** 2)
    delta_m_inst = (2.0 / 3.0) * (k_over_keva ** 2) * abs(Phi0)
    S_Phi = A_dr / delta_m_inst
    return {
        "k_over_keva": float(k_over_keva),
        "A_dr": A_dr,
        "delta_m_inst": delta_m_inst,
        "S_Phi_lin": float(S_Phi),
        "Phi_at_stop": float(y_ev[4]),
    }


def main():
    sigmas = [0.0, 0.05, 0.10, 0.20, 0.50]
    k_grid = [5.0, 10.0, 20.0, 40.0, 80.0, 160.0, 320.0]
    results = {}

    for sig in sigmas:
        bg = solve_background(sig)
        rows = []
        for kk in k_grid:
            res = solve_linear_mode(bg, kk, sig)
            if res is not None:
                rows.append(res)
        hi = [r for r in rows if r["k_over_keva"] >= 40.0 and r["S_Phi_lin"] > 1e-12]
        if len(hi) >= 3:
            lk = np.log([r["k_over_keva"] for r in hi])
            ls = np.log([r["S_Phi_lin"] for r in hi])
            slope, intercept = np.polyfit(lk, ls, 1)
            b_fit = -float(slope)
            C_fit = float(math.exp(intercept))
        else:
            b_fit, C_fit = float("nan"), float("nan")
        results[f"sigma_{sig:.2f}"] = {
            "sigma_M": sig,
            "k_eva": bg["k_eva"],
            "eta_eva": bg["eta_eva"],
            "t_eva": bg["t_eva"],
            "b_lin_fit": b_fit,
            "C_lin_fit": C_fit,
            "modes": rows,
        }
        print(f"sigma_M = {sig:.2f} | t_eva = {bg['t_eva']:.4f} | b_lin (k>=40) = {b_fit:.4f} | C_lin = {C_fit:.4f}")
        for r in rows:
            print(f"   k/k_eva = {r['k_over_keva']:6.1f} | S_Phi_lin = {r['S_Phi_lin']:.6e}")

    out_path = os.path.join(OUT_DIR, "linear_evap_suppression.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
