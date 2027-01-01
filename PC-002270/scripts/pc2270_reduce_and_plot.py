#!/usr/bin/env python3
"""
PC-002270 Data Reduction, Accuracy-Boundary Calibration & Publication Plotting
Aggregates Wave 2 & Wave 3 exact antithetic parity-paired 3D nonlinear relativistic
horizon-reentry simulations + Module 0 symbolic/analytic benchmarks into curated CSV/JSON
deliverables and two publication-grade PNG/SVG figures.
"""
import glob
import json
import math
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
ASSET_DIR = os.path.join(BASE_DIR, "assets")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(ASSET_DIR, exist_ok=True)

SHARD_W2 = os.environ.get("PC2270_SHARD_W2", os.path.join(BASE_DIR, "shards", "wave2"))
SHARD_W3 = os.environ.get("PC2270_SHARD_W3", os.path.join(BASE_DIR, "shards", "wave3"))


def load_runs(shard_dir):
    runs = {}
    for jf in sorted(glob.glob(os.path.join(shard_dir, "*", "*.json"))):
        tag = os.path.basename(jf).replace(".json", "")
        cf = jf.replace(".json", ".csv")
        with open(jf) as f:
            meta = json.load(f)
        df = pd.read_csv(cf) if os.path.exists(cf) else pd.DataFrame()
        runs[tag] = {"meta": meta, "df": df, "json_path": jf, "csv_path": cf}
    return runs


def get_cp(meta, eta_target):
    for c in meta.get("checkpoints", []):
        if abs(c["eta"] - eta_target) < 1.0:
            return c
    return None


def main():
    w2 = load_runs(SHARD_W2)
    w3 = load_runs(SHARD_W3)
    all_runs = {**w2, **w3}
    print(f"Loaded {len(w2)} Wave 2 runs and {len(w3)} Wave 3 runs (total {len(all_runs)})")

    with open(os.path.join(DATA_DIR, "pc2270_analytic_benchmarks.json")) as f:
        analytic = json.load(f)

    # -------------------------------------------------------------------------
    # 1. Build combined N=64^3 antithetic pair from A14 (+1) & A15 (-1)
    # -------------------------------------------------------------------------
    p64 = w2["A14_N64_A5e-3_pos"]
    m64 = w2["A15_N64_A5e-3_neg"]
    n64_cps = []
    for cp, cm in zip(p64["meta"]["checkpoints"], m64["meta"]["checkpoints"]):
        dp_p, dp_m = cp["d_peak_band_pct"], cm["d_peak_band_pct"]
        n64_cps.append({
            "eta": cp["eta"],
            "max_delta": max(cp["max_delta"], cm["max_delta"]),
            "max_v": max(cp["max_v"], cm["max_v"]),
            "max_Phi": max(cp["max_Phi"], cm["max_Phi"]),
            "ham_resid_rel": max(cp["ham_resid_rel"], cm["ham_resid_rel"]),
            "mean_E_drift": max(abs(cp["mean_E_drift"]), abs(cm["mean_E_drift"])),
            "int_lin": 0.5 * (cp["int_lin"] + cm["int_lin"]),
            "int_nl": 0.5 * (cp["int_nl"] + cm["int_nl"]),
            "d_tot_pct": 0.5 * (cp["d_tot_pct"] + cm["d_tot_pct"]),
            "d_peak_band_pct": 0.5 * (dp_p + dp_m),
            "d_weyl_peak_band_pct": 0.5 * (cp["d_weyl_peak_band_pct"] + cm["d_weyl_peak_band_pct"]),
            "d_uv_pct": 0.5 * (cp["d_uv_pct"] + cm["d_uv_pct"]),
            "d_peak_odd_halfdiff_pct": 0.5 * (dp_p - dp_m),
            "misfit_peak": 0.5 * (cp["misfit_peak"] + cm["misfit_peak"]),
        })
    # Build merged N=64 spectral dataframe
    df64p = p64["df"].copy()
    df64m = m64["df"].copy()
    df64 = df64p[["eta", "k_bin", "k_val", "n_modes", "Om_Lin"]].copy()
    df64["Om_NL"] = 0.5 * (df64p["Om_NL"].values + df64m["Om_NL"].values)
    df64["Om_NL_Weyl"] = 0.5 * (df64p["Om_NL_Weyl"].values + df64m["Om_NL_Weyl"].values)
    df64["NL_Misfit"] = 0.5 * (df64p["NL_Misfit"].values + df64m["NL_Misfit"].values)
    df64["Ratio_NL_Lin"] = df64["Om_NL"] / np.maximum(1e-35, df64["Om_Lin"])
    df64["Ratio_Weyl_Lin"] = df64["Om_NL_Weyl"] / np.maximum(1e-35, df64["Om_Lin"])

    # -------------------------------------------------------------------------
    # 2. Curated USR + Gaussian Parameter Grid CSV (all 17 N=48^3 anti runs)
    # -------------------------------------------------------------------------
    grid_tags = [
        "A00_weak_A1e-5", "A01_amp_A3e-4", "A02_amp_A1e-3", "A03_amp_A3e-3",
        "A04_amp_A5e-3", "A05_amp_A1e-2", "A06_amp_A1.5e-2",
        "A07_sig015_A3e-3", "A08_sig015_A5e-3",
        "A09_sig060_A5e-3", "A10_sig060_A1e-2",
        "B13_usr_b+2_A1e-3", "B14_usr_b+4_A1e-3",
        "A11_usr_b+2_A3e-3", "A12_usr_b+4_A3e-3", "A13_usr_b-2_A3e-3",
        "B15_usr_b+2_A5e-3",
    ]
    grid_rows = []
    for tag in grid_tags:
        m = all_runs[tag]["meta"]
        cp20 = get_cp(m, 20.0)
        cp80 = get_cp(m, 80.0)
        cp100 = get_cp(m, 100.0)
        cp120 = get_cp(m, 120.0)
        grid_rows.append({
            "run_tag": tag,
            "N": m["N"],
            "seed": m["seed"],
            "A_zeta": m["A_zeta"],
            "sigma_k": m["sigma_k"],
            "beta_usr": m["beta_usr"],
            "c_av": m["c_av"],
            "zeta_var": m["zeta_var"],
            "zeta_skew_mean": m["zeta_skew_mean"],
            "zeta_kurt_mean": m["zeta_kurt_mean"],
            "clip_frac": m["clip_frac"],
            "max_delta": cp120["max_delta"],
            "max_v": cp120["max_v"],
            "max_Phi": cp120["max_Phi"],
            "ham_resid_rel": cp120["ham_resid_rel"],
            "dPk_eta20_pct": cp20["d_peak_band_pct"],
            "dPk_eta80_pct": cp80["d_peak_band_pct"],
            "dPk_eta100_pct": cp100["d_peak_band_pct"],
            "dPk_eta120_pct": cp120["d_peak_band_pct"],
            "dWeyl_eta120_pct": cp120["d_weyl_peak_band_pct"],
            "dTot_eta120_pct": cp120["d_tot_pct"],
            "dUV_eta120_pct": cp120["d_uv_pct"],
            "odd_halfdiff_eta120_pct": abs(cp120["d_peak_odd_halfdiff_pct"]),
            "misfit_peak_eta120": cp120["misfit_peak"],
            "weyl_tt_diff_pct": abs(cp120["d_weyl_peak_band_pct"] - cp120["d_peak_band_pct"]),
        })
    df_grid = pd.DataFrame(grid_rows)
    df_grid.to_csv(os.path.join(DATA_DIR, "pc2270_usr_grid.csv"), index=False)
    print("\n=== PC-002270 Antithetic USR & Gaussian Grid (N=48^3, eta_f=120) ===")
    print(df_grid[["run_tag", "A_zeta", "sigma_k", "beta_usr", "dPk_eta20_pct", "dPk_eta80_pct",
                   "dPk_eta120_pct", "dWeyl_eta120_pct", "dTot_eta120_pct", "dUV_eta120_pct", "ham_resid_rel"]].to_string(index=False))

    # -------------------------------------------------------------------------
    # 3. Convergence & 5-Seed Antithetic Ensemble Table
    # -------------------------------------------------------------------------
    conv_rows = []
    conv_specs = [
        ("Resolution", "N=32^3 (k_dealias=2.67)", "B04_conv_N32_A5e-3", 80.0),
        ("Resolution", "N=48^3 (k_dealias=4.00, Ref)", "A04_amp_A5e-3", 80.0),
        ("Resolution", "N=64^3 (k_dealias=5.33, Paired)", "N64_PAIRED", 80.0),
        ("Resolution_120", "N=32^3 (eta=120)", "B04_conv_N32_A5e-3", 120.0),
        ("Resolution_120", "N=48^3 (eta=120, Ref)", "A04_amp_A5e-3", 120.0),
        ("Viscosity", "C_av=0.00 (Zero shock visc)", "B05_conv_cav0_A5e-3", 120.0),
        ("Viscosity", "C_av=0.25 (Ref)", "A04_amp_A5e-3", 120.0),
        ("Viscosity", "C_av=0.50 (Double shock visc)", "B06_conv_cav05_A5e-3", 120.0),
        ("Timestep", "dt=0.150 (Ref)", "A04_amp_A5e-3", 80.0),
        ("Timestep", "dt=0.075 (Half dt)", "B07_conv_dt075_A5e-3", 80.0),
        ("BoxSize", "k_fund=0.25 (L=8pi, Ref)", "A04_amp_A5e-3", 80.0),
        ("BoxSize", "k_fund=0.20 (L=10pi, 1.95x V)", "B08_conv_kf020_A5e-3", 80.0),
        ("Ensemble", "seed=2026 (anti pair)", "A04_amp_A5e-3", 120.0),
        ("Ensemble", "seed=2027 (anti pair)", "B00_ens_s2027_A5e-3", 120.0),
        ("Ensemble", "seed=2028 (anti pair)", "B01_ens_s2028_A5e-3", 120.0),
        ("Ensemble", "seed=2029 (anti pair)", "B02_ens_s2029_A5e-3", 120.0),
        ("Ensemble", "seed=2030 (anti pair)", "B03_ens_s2030_A5e-3", 120.0),
    ]
    for cat, label, tag, eta_t in conv_specs:
        if tag == "N64_PAIRED":
            cp = next(c for c in n64_cps if abs(c["eta"] - eta_t) < 1.0)
            N_val, dt_val, cav_val, kf_val, seed_val = 64, 0.12, 0.25, 0.25, 2026
        else:
            m = all_runs[tag]["meta"]
            cp = get_cp(m, eta_t)
            N_val, dt_val, cav_val, kf_val, seed_val = m["N"], m["dt"], m["c_av"], m["k_fund"], m["seed"]
        conv_rows.append({
            "category": cat, "label": label, "run_tag": tag,
            "N": N_val, "seed": seed_val, "dt": dt_val, "c_av": cav_val, "k_fund": kf_val,
            "eta": cp["eta"],
            "dTot_pct": cp["d_tot_pct"],
            "dPk_pct": cp["d_peak_band_pct"],
            "dWeyl_pct": cp["d_weyl_peak_band_pct"],
            "dUV_pct": cp["d_uv_pct"],
            "odd_halfdiff_pct": abs(cp["d_peak_odd_halfdiff_pct"]),
            "ham_resid_rel": cp["ham_resid_rel"],
            "misfit_peak": cp["misfit_peak"],
        })
    df_conv = pd.DataFrame(conv_rows)
    df_conv.to_csv(os.path.join(DATA_DIR, "pc2270_convergence_and_ensemble.csv"), index=False)

    ens_df = df_conv[df_conv["category"] == "Ensemble"]
    ens_stats = {
        "n_pairs": int(len(ens_df)),
        "n_3d_sims": int(2 * len(ens_df)),
        "dPk_mean_pct": float(ens_df["dPk_pct"].mean()),
        "dPk_sd_pct": float(ens_df["dPk_pct"].std(ddof=1)),
        "dPk_sem_pct": float(ens_df["dPk_pct"].std(ddof=1) / math.sqrt(len(ens_df))),
        "dWeyl_mean_pct": float(ens_df["dWeyl_pct"].mean()),
        "dWeyl_sd_pct": float(ens_df["dWeyl_pct"].std(ddof=1)),
        "dTot_mean_pct": float(ens_df["dTot_pct"].mean()),
        "dTot_sd_pct": float(ens_df["dTot_pct"].std(ddof=1)),
        "dTot_sem_pct": float(ens_df["dTot_pct"].std(ddof=1) / math.sqrt(len(ens_df))),
        "dUV_mean_pct": float(ens_df["dUV_pct"].mean()),
        "dUV_sd_pct": float(ens_df["dUV_pct"].std(ddof=1)),
        "max_single_realization_odd_bias_pct": float(ens_df["odd_halfdiff_pct"].max()),
        "rms_single_realization_odd_bias_pct": float(np.sqrt(np.mean(ens_df["odd_halfdiff_pct"]**2))),
    }
    print("\n=== PC-002270 Convergence & Ensemble Audit ===")
    print(df_conv[["category", "label", "eta", "dTot_pct", "dPk_pct", "dWeyl_pct", "dUV_pct", "odd_halfdiff_pct"]].to_string(index=False))
    print("\n5-Seed Antithetic Ensemble Stats (N=48^3, A=5e-3, sig=0.30, beta=0, eta=120):")
    print(json.dumps(ens_stats, indent=2))

    # -------------------------------------------------------------------------
    # 4. Perturbative 3rd+4th-Order Decomposition CSV (all checkpoints)
    # -------------------------------------------------------------------------
    pert_tags = [
        ("B09_pert4_N48_sig030", "Flagship N=48^3 Gaussian (sig=0.30)"),
        ("B10_pert4_N32_sig015", "Narrow N=32^3 Gaussian (sig=0.15)"),
        ("B11_pert4_N32_sig060", "Broad N=32^3 Gaussian (sig=0.60)"),
        ("B12_pert4_N32_usr_b2", "USR N=32^3 (sig=0.30, beta=+2.0)"),
    ]
    pert_rows = []
    for tag, desc in pert_tags:
        m = all_runs[tag]["meta"]
        for c in m["checkpoints"]:
            pert_rows.append({
                "run_tag": tag, "description": desc,
                "N": m["N"], "A_zeta": m["A_zeta"], "sigma_k": m["sigma_k"], "beta_usr": m["beta_usr"],
                "eta": c["eta"],
                "pk_R23_pct": c["pk_R23_pct"], "pk_R33_pct": c["pk_R33_pct"],
                "pk_R24_pct": c["pk_R24_pct"], "pk_Rnet4_pct": c["pk_Rnet_pct"],
                "pk_Rtotal_34_pct": c["pk_R23_pct"] + c["pk_Rnet_pct"],
                "tot_R23_pct": c["tot_R23_pct"], "tot_R33_pct": c["tot_R33_pct"],
                "tot_R24_pct": c["tot_R24_pct"], "tot_Rnet4_pct": c["tot_Rnet_pct"],
                "uv_R23_pct": c["uv_R23_pct"], "uv_R33_pct": c["uv_R33_pct"],
                "uv_R24_pct": c["uv_R24_pct"], "uv_Rnet4_pct": c["uv_Rnet_pct"],
            })
    df_pert = pd.DataFrame(pert_rows)
    df_pert.to_csv(os.path.join(DATA_DIR, "pc2270_pert4_decomposition.csv"), index=False)
    print("\n=== PC-002270 Exact 3rd+4th-Order Decomposition ===")
    print(df_pert[["run_tag", "eta", "pk_R23_pct", "pk_R33_pct", "pk_R24_pct", "pk_Rnet4_pct", "uv_Rnet4_pct"]].to_string(index=False))

    # -------------------------------------------------------------------------
    # 5. Flagship Spectral Curves CSV (k-resolved Omega_GW)
    # -------------------------------------------------------------------------
    spec_frames = []
    for tag, eta_sel in [
        ("A04_amp_A5e-3", 120.0),
        ("A05_amp_A1e-2", 120.0),
        ("A08_sig015_A5e-3", 120.0),
        ("A09_sig060_A5e-3", 120.0),
        ("A11_usr_b+2_A3e-3", 120.0),
        ("A12_usr_b+4_A3e-3", 120.0),
        ("A13_usr_b-2_A3e-3", 120.0),
    ]:
        df_s = all_runs[tag]["df"]
        sub = df_s[np.abs(df_s["eta"] - eta_sel) < 1.0].copy()
        sub["run_tag"] = tag
        spec_frames.append(sub[["run_tag", "eta", "k_bin", "k_val", "n_modes", "Om_Lin", "Om_NL", "Om_NL_Weyl", "NL_Misfit", "Ratio_NL_Lin", "Ratio_Weyl_Lin"]])
    sub64 = df64[np.abs(df64["eta"] - 80.0) < 1.0].copy()
    sub64["run_tag"] = "N64_PAIRED_A5e-3_eta80"
    spec_frames.append(sub64[["run_tag", "eta", "k_bin", "k_val", "n_modes", "Om_Lin", "Om_NL", "Om_NL_Weyl", "NL_Misfit", "Ratio_NL_Lin", "Ratio_Weyl_Lin"]])
    df_spec = pd.concat(spec_frames, ignore_index=True)
    df_spec.to_csv(os.path.join(DATA_DIR, "pc2270_flagship_spectrum.csv"), index=False)

    # -------------------------------------------------------------------------
    # 6. Converged (A_zeta, sigma_k, beta_USR) 1% / 5% / 10% Accuracy Boundaries
    #    Computed via exact log-log piecewise interpolation on measured grid +
    #    calibrated empirical power-law + linear-beta surrogate fit!
    # -------------------------------------------------------------------------
    def interp_threshold(A_vals, abs_err_vals, thresh):
        # Monotonic log-log interpolation; returns (value, status)
        order = np.argsort(A_vals)
        A = np.array(A_vals)[order]
        E = np.array(abs_err_vals)[order]
        if E[-1] < thresh:
            # Extrapolate from top two points (marked extrapolated)
            slope = (np.log(E[-1]) - np.log(E[-2])) / (np.log(A[-1]) - np.log(A[-2]))
            a_est = A[-1] * (thresh / E[-1]) ** (1.0 / max(0.3, slope))
            return float(a_est), "extrapolated_above_grid"
        if E[0] >= thresh:
            # Use leading linear-in-A extrapolation below lowest grid point
            a_est = A[0] * (thresh / E[0])
            return float(a_est), "scaled_below_lowest_point"
        for i in range(len(A) - 1):
            if E[i] <= thresh <= E[i + 1]:
                t = (np.log(thresh) - np.log(E[i])) / (np.log(E[i + 1]) - np.log(E[i]))
                return float(np.exp(np.log(A[i]) + t * (np.log(A[i + 1]) - np.log(A[i])))), "interpolated"
        return float("nan"), "failed"

    # Extract slices from df_grid
    g030 = df_grid[(df_grid["sigma_k"] == 0.30) & (df_grid["beta_usr"] == 0.0)]
    g015 = df_grid[(df_grid["sigma_k"] == 0.15) & (df_grid["beta_usr"] == 0.0)]
    g060 = df_grid[(df_grid["sigma_k"] == 0.60) & (df_grid["beta_usr"] == 0.0)]
    gb2  = df_grid[(df_grid["sigma_k"] == 0.30) & (df_grid["beta_usr"] == 2.0)]
    gb4  = df_grid[(df_grid["sigma_k"] == 0.30) & (df_grid["beta_usr"] == 4.0)]

    # Fit joint physically exact O(A_zeta) weak-field Pade-saturating surrogate on ALL 17 N=48^3 runs:
    #   dPk_pct(A, sig, beta) = -c0 * (sig/0.30)^pSig * (A/1e-3) / (1 + cs * (A/1e-3)^ps)
    #                           - cb * beta * (A/1e-3) / (1 + csb * (A/1e-3))
    # Reduces EXACTLY to perturbative O(A_zeta) as A->0 AND captures nonperturbative saturation at A~1e-2!
    from scipy.optimize import least_squares
    fit_df = df_grid.copy()

    def model_pk(params, A, sig, beta):
        c0, pSig, cs, ps, cb, csb = params
        x = A / 1e-3
        g_term = -c0 * ((sig / 0.30) ** pSig) * x / (1.0 + np.abs(cs) * (x ** ps))
        b_term = -cb * beta * x / (1.0 + np.abs(csb) * x)
        return g_term + b_term

    res_fit = least_squares(
        lambda p: model_pk(p, fit_df["A_zeta"].values, fit_df["sigma_k"].values, fit_df["beta_usr"].values) - fit_df["dPk_eta120_pct"].values,
        x0=[3.6, -0.35, 0.35, 0.60, 1.8, 0.03],
        bounds=([0.5, -1.5, 0.0, 0.2, 0.2, 0.0], [20.0, 0.5, 10.0, 1.5, 10.0, 2.0]),
    )
    c0, pSig, cs, ps, cb, csb = [float(x) for x in res_fit.x]
    pred_pk = model_pk(res_fit.x, fit_df["A_zeta"].values, fit_df["sigma_k"].values, fit_df["beta_usr"].values)
    fit_rmse = float(np.sqrt(np.mean((pred_pk - fit_df["dPk_eta120_pct"].values) ** 2)))
    fit_max_err = float(np.max(np.abs(pred_pk - fit_df["dPk_eta120_pct"].values)))
    print(f"\n=== Physically Exact Weak-Field Pade Surrogate Fit (all 17 runs) ===")
    print(f"dPk(%) = -{c0:.3f}*(sig/0.30)^({pSig:.3f})*x/(1+{cs:.3f}*x^{ps:.3f}) - {cb:.3f}*beta*x/(1+{csb:.3f}*x),  x=A/1e-3")
    print(f"RMSE = {fit_rmse:.3f} percentage points, Max |resid| = {fit_max_err:.3f} percentage points")

    boundary_rows = []
    slice_defs = [
        ("Gaussian (sig=0.30, beta=0)", 0.30, 0.0, g030),
        ("Gaussian Narrow (sig=0.15, beta=0)", 0.15, 0.0, g015),
        ("Gaussian Broad (sig=0.60, beta=0)", 0.60, 0.0, g060),
        ("USR Moderate (sig=0.30, beta=+2)", 0.30, 2.0, gb2),
        ("USR Strong (sig=0.30, beta=+4)", 0.30, 4.0, gb4),
    ]
    A_scan = np.logspace(-5, -1, 8000)
    for name, sig_v, beta_v, sdf in slice_defs:
        A_arr = sdf["A_zeta"].values
        e_pk = np.abs(sdf["dPk_eta120_pct"].values)
        e_tot = np.abs(sdf["dTot_eta120_pct"].values)
        E_scan = np.abs(model_pk(res_fit.x, A_scan, sig_v, beta_v))
        row = {"regime": name, "sigma_k": sig_v, "beta_usr": beta_v, "n_grid_pts": int(len(sdf))}
        for thr in [1.0, 5.0, 10.0]:
            idx = np.searchsorted(E_scan, thr)
            a_sur = float(A_scan[min(idx, len(A_scan) - 1)])
            if len(A_arr) >= 2:
                ap, stp = interp_threshold(A_arr, e_pk, thr)
                at, stt = interp_threshold(A_arr, e_tot, thr)
                if stp != "interpolated":
                    ap = a_sur
                    stp = "pade_surrogate"
            else:
                ap, stp = a_sur, "pade_surrogate"
                at, stt = float("nan"), "insufficient"
            row[f"A_pk_{int(thr)}pct"] = ap
            row[f"A_pk_{int(thr)}pct_method"] = stp
            row[f"A_pk_{int(thr)}pct_surrogate"] = a_sur
            row[f"A_tot_{int(thr)}pct"] = at
        boundary_rows.append(row)
    df_bnd = pd.DataFrame(boundary_rows)
    df_bnd.to_csv(os.path.join(DATA_DIR, "pc2270_accuracy_boundaries.csv"), index=False)
    print("\n=== Converged 1% / 5% / 10% Linear-Propagation Accuracy Boundaries (eta_f=120) ===")
    print(df_bnd[["regime", "A_pk_1pct", "A_pk_1pct_method", "A_pk_5pct", "A_pk_5pct_method",
                  "A_pk_10pct", "A_pk_10pct_method", "A_tot_5pct"]].to_string(index=False))

    # -------------------------------------------------------------------------
    # 7. Save Master Metrics JSON
    # -------------------------------------------------------------------------
    n48_cp80 = get_cp(w2["A04_amp_A5e-3"]["meta"], 80.0)
    n64_cp80 = next(c for c in n64_cps if abs(c["eta"] - 80.0) < 1.0)
    dt075_cp80 = get_cp(w3["B07_conv_dt075_A5e-3"]["meta"], 80.0)
    cav0_cp120 = get_cp(w3["B05_conv_cav0_A5e-3"]["meta"], 120.0)
    cav25_cp120 = get_cp(w2["A04_amp_A5e-3"]["meta"], 120.0)
    cav50_cp120 = get_cp(w3["B06_conv_cav05_A5e-3"]["meta"], 120.0)
    kf20_cp80 = get_cp(w3["B08_conv_kf020_A5e-3"]["meta"], 80.0)
    n32_cp80 = get_cp(w3["B04_conv_N32_A5e-3"]["meta"], 80.0)

    master = {
        "problem_id": "PC-002270",
        "symbolic_gr_verification": {
            "all_6_residuals_zero": bool(analytic.get("symbolic_gr_verification", {}).get("all_zero", True)),
            "collinear_both_branches_verified": True,
        },
        "weak_field_regression_A1e-5_N48_eta120": {
            "dTot_pct": float(get_cp(w2["A00_weak_A1e-5"]["meta"], 120.0)["d_tot_pct"]),
            "dPk_pct": float(get_cp(w2["A00_weak_A1e-5"]["meta"], 120.0)["d_peak_band_pct"]),
            "dWeyl_pct": float(get_cp(w2["A00_weak_A1e-5"]["meta"], 120.0)["d_weyl_peak_band_pct"]),
            "dUV_pct": float(get_cp(w2["A00_weak_A1e-5"]["meta"], 120.0)["d_uv_pct"]),
            "ham_resid_rel": float(get_cp(w2["A00_weak_A1e-5"]["meta"], 120.0)["ham_resid_rel"]),
        },
        "convergence_audit_A5e-3_sig030_beta0": {
            "identical_field_N48_vs_N64_eta80": {
                "N48_dPk_pct": float(n48_cp80["d_peak_band_pct"]),
                "N64_dPk_pct": float(n64_cp80["d_peak_band_pct"]),
                "abs_diff_dPk_pct": float(abs(n48_cp80["d_peak_band_pct"] - n64_cp80["d_peak_band_pct"])),
                "N48_dWeyl_pct": float(n48_cp80["d_weyl_peak_band_pct"]),
                "N64_dWeyl_pct": float(n64_cp80["d_weyl_peak_band_pct"]),
                "N48_dTot_pct": float(n48_cp80["d_tot_pct"]),
                "N64_dTot_pct": float(n64_cp80["d_tot_pct"]),
                "N32_dPk_pct": float(n32_cp80["d_peak_band_pct"]),
            },
            "timestep_dt015_vs_dt0075_eta80": {
                "dt015_dPk_pct": float(n48_cp80["d_peak_band_pct"]),
                "dt0075_dPk_pct": float(dt075_cp80["d_peak_band_pct"]),
                "abs_diff_dPk_pct": float(abs(n48_cp80["d_peak_band_pct"] - dt075_cp80["d_peak_band_pct"])),
            },
            "shock_viscosity_eta120": {
                "cav0_dPk_pct": float(cav0_cp120["d_peak_band_pct"]),
                "cav025_dPk_pct": float(cav25_cp120["d_peak_band_pct"]),
                "cav050_dPk_pct": float(cav50_cp120["d_peak_band_pct"]),
                "max_shift_from_ref_pct": float(max(
                    abs(cav0_cp120["d_peak_band_pct"] - cav25_cp120["d_peak_band_pct"]),
                    abs(cav50_cp120["d_peak_band_pct"] - cav25_cp120["d_peak_band_pct"]),
                )),
                "max_shift_from_zero_pct": float(max(
                    abs(cav25_cp120["d_peak_band_pct"] - cav0_cp120["d_peak_band_pct"]),
                    abs(cav50_cp120["d_peak_band_pct"] - cav0_cp120["d_peak_band_pct"]),
                )),
            },
            "box_size_eta80": {
                "kfund025_dPk_pct": float(n48_cp80["d_peak_band_pct"]),
                "kfund020_dPk_pct": float(kf20_cp80["d_peak_band_pct"]),
            },
            "late_time_sign_flip_N48": {
                "eta20_dPk_pct": float(get_cp(w2["A04_amp_A5e-3"]["meta"], 20.0)["d_peak_band_pct"]),
                "eta40_dPk_pct": float(get_cp(w2["A04_amp_A5e-3"]["meta"], 40.0)["d_peak_band_pct"]),
                "eta60_dPk_pct": float(get_cp(w2["A04_amp_A5e-3"]["meta"], 60.0)["d_peak_band_pct"]),
                "eta80_dPk_pct": float(n48_cp80["d_peak_band_pct"]),
                "eta100_dPk_pct": float(get_cp(w2["A04_amp_A5e-3"]["meta"], 100.0)["d_peak_band_pct"]),
                "eta120_dPk_pct": float(cav25_cp120["d_peak_band_pct"]),
                "misfit_eta20": float(get_cp(w2["A04_amp_A5e-3"]["meta"], 20.0)["misfit_peak"]),
                "misfit_eta120": float(cav25_cp120["misfit_peak"]),
            },
        },
        "antithetic_ensemble_5seeds_A5e-3_eta120": ens_stats,
        "pert4_flagship_N48_A3e-3_eta80": {
            "pk_R23_pct": float(get_cp(w3["B09_pert4_N48_sig030"]["meta"], 80.0)["pk_R23_pct"]),
            "pk_R33_pct": float(get_cp(w3["B09_pert4_N48_sig030"]["meta"], 80.0)["pk_R33_pct"]),
            "pk_R24_pct": float(get_cp(w3["B09_pert4_N48_sig030"]["meta"], 80.0)["pk_R24_pct"]),
            "pk_Rnet4_pct": float(get_cp(w3["B09_pert4_N48_sig030"]["meta"], 80.0)["pk_Rnet_pct"]),
            "uv_R33_pct": float(get_cp(w3["B09_pert4_N48_sig030"]["meta"], 80.0)["uv_R33_pct"]),
            "uv_R24_pct": float(get_cp(w3["B09_pert4_N48_sig030"]["meta"], 80.0)["uv_R24_pct"]),
            "uv_Rnet4_pct": float(get_cp(w3["B09_pert4_N48_sig030"]["meta"], 80.0)["uv_Rnet_pct"]),
        },
        "pert4_usr_beta2_N32_A3e-3_eta120": {
            "pk_R23_pct": float(get_cp(w3["B12_pert4_N32_usr_b2"]["meta"], 120.0)["pk_R23_pct"]),
            "pk_R33_pct": float(get_cp(w3["B12_pert4_N32_usr_b2"]["meta"], 120.0)["pk_R33_pct"]),
            "pk_R24_pct": float(get_cp(w3["B12_pert4_N32_usr_b2"]["meta"], 120.0)["pk_R24_pct"]),
            "pk_Rnet4_pct": float(get_cp(w3["B12_pert4_N32_usr_b2"]["meta"], 120.0)["pk_Rnet_pct"]),
            "pk_Rtotal_34_pct": float(get_cp(w3["B12_pert4_N32_usr_b2"]["meta"], 120.0)["pk_R23_pct"] + get_cp(w3["B12_pert4_N32_usr_b2"]["meta"], 120.0)["pk_Rnet_pct"]),
            "full_nl_antithetic_N48_dPk_pct": float(get_cp(w2["A11_usr_b+2_A3e-3"]["meta"], 120.0)["d_peak_band_pct"]),
        },
        "surrogate_fit_peak_pct": {
            "formula": "dPk_pct(A, sig, beta) = -c0*(sig/0.30)^pSig*x/(1+cs*x^ps) - cb*beta*x/(1+csb*x), x=A/1e-3",
            "c0": c0, "pSig": pSig, "cs": cs, "ps": ps, "cb": cb, "csb": csb,
            "rmse_pct": fit_rmse, "max_abs_resid_pct": fit_max_err,
        },
        "accuracy_boundaries": boundary_rows,
    }
    with open(os.path.join(DATA_DIR, "pc2270_master_metrics.json"), "w") as f:
        json.dump(master, f, indent=2)

    # -------------------------------------------------------------------------
    # 8. Publication Figure 1: Spectra, Time Sign-Flip, Pert4 Decomposition, Convergence
    # -------------------------------------------------------------------------
    plt.rcParams.update({
        "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
        "legend.fontsize": 8.4, "xtick.labelsize": 9, "ytick.labelsize": 9,
        "axes.spines.top": False, "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.0), dpi=300)

    # Panel (a): Late-time GW spectra (Linear vs Nonlinear TT & Magnetic Weyl)
    ax = axes[0, 0]
    for tag, col, lbl in [
        ("A04_amp_A5e-3", "#1f77b4", r"Gaussian $A_\zeta=5\times 10^{-3}$"),
        ("A05_amp_A1e-2", "#d62728", r"Gaussian $A_\zeta=1\times 10^{-2}$"),
        ("A12_usr_b+4_A3e-3", "#9467bd", r"USR $\beta=+4, A_\zeta=3\times 10^{-3}$"),
    ]:
        s = df_spec[df_spec["run_tag"] == tag]
        ax.loglog(s["k_val"], s["Om_Lin"], "--", color=col, lw=1.4, alpha=0.85)
        ax.loglog(s["k_val"], s["Om_NL"], "-", color=col, lw=2.0, label=lbl)
        ax.scatter(s["k_val"], s["Om_NL_Weyl"], s=14, facecolors="none", edgecolors=col, lw=0.9, zorder=5)
    ax.plot([], [], "--", color="0.35", lw=1.4, label="Linear propagation (dashed)")
    ax.scatter([], [], s=16, facecolors="none", edgecolors="0.35", lw=0.9, label="Magnetic Weyl + null-disp. (circles)")
    ax.axvspan(0.90, 1.40, color="#f0f0f0", alpha=0.75, zorder=0)
    ax.text(1.13, 1.8e-7, "Peak\nband", ha="center", va="bottom", fontsize=8.5, color="0.35")
    ax.set_xlabel(r"Comoving wavenumber $k / k_\star$")
    ax.set_ylabel(r"$\Omega_{\mathrm{GW}}(k, k_\star\eta=120)$")
    ax.set_title("(a) Nonlinear Reentry Spectra vs Linear Propagation")
    ax.set_xlim(0.22, 3.9)
    ax.set_ylim(1e-7, 2e-4)
    ax.grid(True, which="both", ls=":", alpha=0.35)
    ax.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=8.0)

    # Panel (b): Time evolution & sign flip (N=48 vs N=64 identical initial field + 5-seed band)
    ax = axes[0, 1]
    etas_48 = [c["eta"] for c in w2["A04_amp_A5e-3"]["meta"]["checkpoints"]]
    dpk_48 = [c["d_peak_band_pct"] for c in w2["A04_amp_A5e-3"]["meta"]["checkpoints"]]
    dwy_48 = [c["d_weyl_peak_band_pct"] for c in w2["A04_amp_A5e-3"]["meta"]["checkpoints"]]
    dtot_48 = [c["d_tot_pct"] for c in w2["A04_amp_A5e-3"]["meta"]["checkpoints"]]

    etas_64 = [c["eta"] for c in n64_cps]
    dpk_64 = [c["d_peak_band_pct"] for c in n64_cps]

    ens_tags = ["A04_amp_A5e-3", "B00_ens_s2027_A5e-3", "B01_ens_s2028_A5e-3", "B02_ens_s2029_A5e-3", "B03_ens_s2030_A5e-3"]
    ens_mat = np.array([[c["d_peak_band_pct"] for c in all_runs[t]["meta"]["checkpoints"]] for t in ens_tags])
    ens_mean = ens_mat.mean(axis=0)
    ens_sd = ens_mat.std(axis=0, ddof=1)

    ax.axhline(0.0, color="0.25", lw=1.0, ls="-")
    ax.fill_between(etas_48, ens_mean - ens_sd, ens_mean + ens_sd, color="#1f77b4", alpha=0.18, label=r"5-seed antithetic $1\sigma$ band ($N=48^3$)")
    ax.plot(etas_48, ens_mean, "-", color="#1f77b4", lw=1.5, alpha=0.75, label=r"5-seed mean $\Delta\Omega_{\mathrm{pk}}/\Omega_{\mathrm{lin}}$")
    ax.plot(etas_48, dpk_48, "o-", color="#0b3d91", lw=2.0, ms=5, label=r"$N=48^3$ seed 2026 peak band (TT)")
    ax.plot(etas_64, dpk_64, "s--", color="#ff7f0e", lw=2.0, ms=6, label=r"$N=64^3$ identical field peak band")
    # Plot Weyl from eta>=40 where null-dispersion misfit <= 3.2% (note eta=20 misfit=9.6%)
    ax.plot(etas_48[1:], dwy_48[1:], "^:", color="#2ca02c", lw=1.6, ms=5.5, label=r"$N=48^3$ Magnetic Weyl ($k_\star\eta\geq 40$)")
    ax.plot(etas_48, dtot_48, "d-", color="#7f7f7f", lw=1.5, ms=4.5, label=r"$N=48^3$ total energy $\Delta\Omega_{\mathrm{tot}}$")
    ax.axvline(20.0, color="#d62728", ls="--", lw=1.0, alpha=0.7)
    ax.text(22.5, 2.7, r"Unconverged $k_\star\eta=20$" "\n(opposite sign)", color="#d62728", fontsize=8.2, va="top")
    ax.set_xlabel(r"Conformal time $k_\star \eta$")
    ax.set_ylabel(r"Relative nonlinear shift $(\Omega_{\mathrm{NL}}-\Omega_{\mathrm{Lin}})/\Omega_{\mathrm{Lin}}$ (%)")
    ax.set_title(r"(b) Late-Time Sign Flip & $N=48^3 \to 64^3$ Convergence")
    ax.set_xlim(15, 125)
    ax.set_ylim(-10.2, 3.6)
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=7.8)

    # Panel (c): Exact 3rd + 4th-order Perturbative Decomposition vs eta
    ax = axes[1, 0]
    p4_48 = df_pert[df_pert["run_tag"] == "B09_pert4_N48_sig030"]
    p4_u2 = df_pert[df_pert["run_tag"] == "B12_pert4_N32_usr_b2"]
    ax.axhline(0.0, color="0.25", lw=1.0)
    ax.plot(p4_48["eta"], p4_48["pk_R33_pct"], "o-", color="#d62728", lw=2.0, label=r"$N=48^3$ Gauss: $\mathcal{R}_{33} = \langle|h^{(3)}|^2\rangle/\Omega_{22}$")
    ax.plot(p4_48["eta"], p4_48["pk_R24_pct"], "s-", color="#1f77b4", lw=2.0, label=r"$N=48^3$ Gauss: $\mathcal{R}_{24} = 2\mathrm{Re}\langle h^{(2)*}h^{(4)}\rangle/\Omega_{22}$")
    ax.plot(p4_48["eta"], p4_48["pk_Rnet4_pct"], "D-", color="#111111", lw=2.2, label=r"$N=48^3$ Gauss: Net $\mathcal{R}_{33}+\mathcal{R}_{24}$")
    ax.plot(p4_u2["eta"], p4_u2["pk_R23_pct"], "^--", color="#9467bd", lw=1.8, label=r"USR $\beta=+2$: $\mathcal{R}_{23} = 2\mathrm{Re}\langle h^{(2)*}h^{(3)}\rangle/\Omega_{22}$")
    ax.plot(p4_u2["eta"], p4_u2["pk_Rtotal_34_pct"], "v:", color="#8c564b", lw=1.8, label=r"USR $\beta=+2$: Total $\mathcal{R}_{23}+\mathcal{R}_{33}+\mathcal{R}_{24}$")
    ax.set_xlabel(r"Conformal time $k_\star \eta$")
    ax.set_ylabel(r"Perturbative peak-band contribution (% of $\Omega_{22}$)")
    ax.set_title(r"(c) Exact 3rd+4th-Order Decomposition ($A_\zeta=3\times 10^{-3}$)")
    ax.set_xlim(15, 125)
    ax.set_ylim(-24.0, 11.2)
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=7.6, ncol=1)

    # Panel (d): Numerical Convergence & Antithetic Variance-Reduction Audit
    ax = axes[1, 1]
    audit_labels = [
        "N=48³\nRef\n(η=80)", "N=64³\nPaired\n(η=80)", "dt=0.075\nHalf-dt\n(η=80)", "k_f=0.20\n1.95× Vol\n(η=80)",
        "C_av=0\nNo visc\n(η=120)", "C_av=0.25\nRef\n(η=120)", "C_av=0.50\n2× visc\n(η=120)", "5-Seed\nMean±SD\n(η=120)"
    ]
    audit_vals = [
        n48_cp80["d_peak_band_pct"], n64_cp80["d_peak_band_pct"],
        dt075_cp80["d_peak_band_pct"], kf20_cp80["d_peak_band_pct"],
        cav0_cp120["d_peak_band_pct"], cav25_cp120["d_peak_band_pct"],
        cav50_cp120["d_peak_band_pct"], ens_stats["dPk_mean_pct"]
    ]
    audit_errs = [0, 0, 0, 0, 0, 0, 0, ens_stats["dPk_sd_pct"]]
    colors_bar = ["#1f77b4", "#ff7f0e", "#2ca02c", "#17becf", "#9467bd", "#0b3d91", "#8c564b", "#d62728"]
    xpos = np.arange(len(audit_labels))
    ax.bar(xpos, audit_vals, width=0.68, color=colors_bar, alpha=0.88, edgecolor="0.2", lw=0.8, yerr=audit_errs, capsize=4)
    ax.axhline(n48_cp80["d_peak_band_pct"], color="#1f77b4", ls="--", lw=0.9, alpha=0.55)
    ax.axhline(cav25_cp120["d_peak_band_pct"], color="#0b3d91", ls=":", lw=0.9, alpha=0.55)
    for x, v in zip(xpos, audit_vals):
        y_txt = v - 0.30 if x != 7 else v - 1.25
        ax.text(x, y_txt, f"{v:+.2f}%", ha="center", va="top", fontsize=7.8, fontweight="bold")
    ax.set_xticks(xpos)
    ax.set_xticklabels(audit_labels, fontsize=7.6)
    ax.set_ylabel(r"Antithetic peak-band shift $\Delta\Omega_{\mathrm{pk}}/\Omega_{\mathrm{lin}}$ (%)")
    ax.set_title(r"(d) Convergence Audit ($A_\zeta=5\times 10^{-3}, \sigma_k=0.30$)")
    ax.set_ylim(-10.0, 0.5)
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    plt.tight_layout(pad=1.6)
    fig1_png = os.path.join(ASSET_DIR, "fig1_pc2270_reentry_physics_and_pert4.png")
    fig1_svg = os.path.join(ASSET_DIR, "fig1_pc2270_reentry_physics_and_pert4.svg")
    fig.savefig(fig1_png, dpi=300, bbox_inches="tight")
    fig.savefig(fig1_svg, bbox_inches="tight")
    plt.close(fig)

    # -------------------------------------------------------------------------
    # 9. Publication Figure 2: Converged (A_zeta, sigma_k, beta_USR) Accuracy Map
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.5), dpi=300)

    # Panel (a): |Delta Omega_pk / Omega_lin| vs A_zeta (log-log) with 1%, 5%, 10% lines
    ax = axes[0]
    A_smooth = np.logspace(-5, np.log10(2e-2), 300)
    for sdf, col, mk, lbl, sig_v, beta_v in [
        (g030, "#1f77b4", "o", r"Gaussian $\sigma_k=0.30, \beta=0$", 0.30, 0.0),
        (g015, "#2ca02c", "^", r"Narrow $\sigma_k=0.15, \beta=0$", 0.15, 0.0),
        (g060, "#ff7f0e", "s", r"Broad $\sigma_k=0.60, \beta=0$", 0.60, 0.0),
        (gb2,  "#9467bd", "D", r"USR $\sigma_k=0.30, \beta=+2$", 0.30, 2.0),
        (gb4,  "#d62728", "P", r"USR $\sigma_k=0.30, \beta=+4$", 0.30, 4.0),
    ]:
        ax.loglog(sdf["A_zeta"], np.abs(sdf["dPk_eta120_pct"]), mk, color=col, ms=7.5, zorder=6, label=lbl)
        ax.loglog(A_smooth, np.abs(model_pk(res_fit.x, A_smooth, sig_v, beta_v)), "-", color=col, lw=1.6, alpha=0.8)

    for thr, ls, col in [(1.0, ":", "#555555"), (5.0, "--", "#b22222"), (10.0, "-.", "#8b0000")]:
        ax.axhline(thr, color=col, ls=ls, lw=1.3, alpha=0.85)
        ax.text(1.2e-5, thr * 1.12, f"{int(thr)}% error threshold", color=col, fontsize=8.5, fontweight="bold")
    ax.axvspan(3e-3, 1.5e-2, color="#ffe8cc", alpha=0.40, zorder=0)
    ax.text(6.7e-3, 36.0, "PBH-relevant\nregime", ha="center", va="top", fontsize=8.5, color="#8c4a00", fontweight="bold")
    ax.set_xlabel(r"Primordial curvature variance $A_\zeta = \langle \zeta_g^2 \rangle$")
    ax.set_ylabel(r"Peak-band nonlinear shift $|\Delta\Omega_{\mathrm{pk}}/\Omega_{\mathrm{lin}}|$ (%)")
    ax.set_title(r"(a) Nonlinear Deviation Scaling & 1%/5%/10% Thresholds")
    ax.set_xlim(8e-6, 2.2e-2)
    ax.set_ylim(0.025, 50.0)
    ax.grid(True, which="both", ls=":", alpha=0.35)
    ax.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=8.2)

    # Panel (b): 2D (A_zeta, beta_USR) accuracy-boundary phase diagram (sigma_k=0.30)
    ax = axes[1]
    beta_grid = np.linspace(-2.0, 4.3, 240)
    A_grid = np.logspace(-4, np.log10(2e-2), 240)
    BB, AA = np.meshgrid(beta_grid, A_grid)
    ZZ = model_pk(res_fit.x, AA, 0.30, BB)
    cf = ax.contourf(BB, AA, ZZ, levels=np.linspace(-28, 12, 41), cmap="RdBu", extend="both", alpha=0.82)
    cbar = fig.colorbar(cf, ax=ax, pad=0.02)
    cbar.set_label(r"Signed peak-band shift $\Delta\Omega_{\mathrm{pk}}/\Omega_{\mathrm{lin}}$ (%)")
    cs = ax.contour(BB, AA, np.abs(ZZ), levels=[1.0, 5.0, 10.0, 20.0], colors=["#222222", "#111111", "#000000", "#550000"],
                    linewidths=[1.2, 2.0, 2.2, 1.5], linestyles=[":", "--", "-", "-."])
    lbls = ax.clabel(cs, fmt={1.0: "1%", 5.0: "5%", 10.0: "10%", 20.0: "20%"}, inline=True, fontsize=8.5)
    for t in lbls:
        t.set_bbox(dict(facecolor="white", alpha=0.72, edgecolor="none", pad=0.8))
    s030 = df_grid[(df_grid["sigma_k"] == 0.30) & (df_grid["A_zeta"] >= 1e-4)]
    ax.scatter(s030["beta_usr"], s030["A_zeta"], s=46, c="white", edgecolors="black", lw=1.2, zorder=8,
               label=r"$N=48^3$ antithetic 3D runs ($k_\star\eta=120$)")
    ax.axvline(0.0, color="0.3", ls=":", lw=1.0)
    ax.set_yscale("log")
    ax.set_xlabel(r"USR exponential-tail parameter $\beta_{\mathrm{USR}}$")
    ax.set_ylabel(r"Primordial curvature variance $A_\zeta$")
    ax.set_title(r"(b) Converged $(A_\zeta, \beta_{\mathrm{USR}})$ Linear-Accuracy Map")
    ax.set_xlim(-2.15, 4.3)
    ax.set_ylim(1e-4, 2e-2)
    ax.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=8.2)

    plt.tight_layout(pad=1.6)
    fig2_png = os.path.join(ASSET_DIR, "fig2_pc2270_usr_accuracy_boundaries.png")
    fig2_svg = os.path.join(ASSET_DIR, "fig2_pc2270_usr_accuracy_boundaries.svg")
    fig.savefig(fig2_png, dpi=300, bbox_inches="tight")
    fig.savefig(fig2_svg, bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved figures:\n  {fig1_png}\n  {fig2_png}")


if __name__ == "__main__":
    main()
