#!/usr/bin/env python3
"""
PC-003782 Revision-3 Portable Reduction & Publication Plotting Pipeline.
Reads all 23 clean post-snap 3D cosmological PM+evaporation+GW runs from
data/rev3/ (early-eMD deta_gw + static-mode subtraction), retained flagship
monochromatic runs from data/rev1/, 4 3D relativistic rad-hydro + TT GW
shock-damping runs from data/rev1/, plus analytic expanding-halo Duhamel
transfer, 63 N-body cluster evaporation runs, linear ODE benchmarks, and
1D slab rad-hydro runs from data/.

Produces curated CSV/JSON summaries in data/ and 3 publication-grade PNG+SVG
figures in assets/ with zero external or scratch path dependencies.
"""
import csv
import glob
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.dirname(SCRIPT_DIR)
DATA_DIR = os.path.join(BASE_DIR, "data")
REV1_DIR = os.path.join(DATA_DIR, "rev1")
REV3_DIR = os.path.join(DATA_DIR, "rev3")
ASSET_DIR = os.path.join(BASE_DIR, "assets")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(ASSET_DIR, exist_ok=True)


def load_pm_csv(path):
    meta = {}
    rows = []
    with open(path) as f:
        header = None
        for ln in f:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith("#"):
                for tok in ln[1:].split():
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        try:
                            meta[k] = float(v)
                        except ValueError:
                            meta[k] = v
            elif header is None:
                header = ln.split(",")
            else:
                vals = [float(x) for x in ln.split(",")]
                rows.append(dict(zip(header, vals)))
    arr = {col: np.array([r[col] for r in rows]) for col in header}
    return meta, arr


def fit_power_law(x, y, xmin, xmax):
    m = (x >= xmin) & (x <= xmax) & (y > 0)
    if np.sum(m) < 3:
        return float("nan"), float("nan"), int(np.sum(m))
    slope, intercept = np.polyfit(np.log(x[m]), np.log(y[m]), 1)
    return float(slope), float(math.exp(intercept)), int(np.sum(m))


def interp_log(kt, x, y):
    m = (x > 0) & (y > 0)
    if np.sum(m) < 2 or kt < np.min(x[m]) or kt > np.max(x[m]):
        return float("nan")
    return float(math.exp(np.interp(math.log(kt), np.log(x[m]), np.log(y[m]))))


def main():
    pm_files = sorted(glob.glob(os.path.join(REV1_DIR, "pm_*.csv")))
    pm_runs = {}
    for p in pm_files:
        name = os.path.splitext(os.path.basename(p))[0]
        pm_runs[name] = load_pm_csv(p)
    print(f"Loaded {len(pm_runs)} retained Revision-1/2 3D cosmological PM+GW runs from {REV1_DIR}.")

    rev3_files = sorted(glob.glob(os.path.join(REV3_DIR, "pm_*.csv")))
    rev3_runs = {}
    for p in rev3_files:
        name = os.path.splitext(os.path.basename(p))[0]
        rev3_runs[name] = load_pm_csv(p)
    print(f"Loaded {len(rev3_runs)} clean post-snap Revision-3 3D cosmological PM+GW runs from {REV3_DIR}.")

    # -------------------------------------------------------------------------
    # 1. Summary Table across all 45 PM-GW runs
    # -------------------------------------------------------------------------
    summary_rows = []
    print("\n=== ALL 45 REVISION-1 3D COSMOLOGICAL PM+GW RUNS ===")
    print(f"{'Run':<44} | {'kUV/kNL':>7} | {'maxD2':>6} | {'gamNL':>6} | {'n_UV':>6} | {'k_pk':>5} | {'Om(4kNL)':>10} | {'Om(8kNL)':>10} | {'Om(10kNL)':>10} | {'early/tot@4':>11}")
    for name, (meta, arr) in sorted(pm_runs.items()):
        x = arr["k_over_kNL"]
        k_ratio = meta["kUV_over_kNL"]
        x_hi_d = min(8.0, 0.75 * k_ratio)
        gamma_nl, A_nl, _ = fit_power_law(x, arr["Delta2_dm_evap"], 1.5, max(3.0, x_hi_d))
        x_hi_g = min(10.0, 0.85 * k_ratio)
        n_uv_tot, _, _ = fit_power_law(x, arr["Omega_GW_tot"], 1.5, max(3.0, x_hi_g))
        # High-k UV slope above peak (6 to 14 k_NL for N=128)
        n_uv_hi, _, _ = fit_power_law(x, arr["Omega_GW_tot"], 8.0, min(15.0, 0.98 * k_ratio)) if k_ratio >= 12.0 else (float("nan"), float("nan"), 0)
        # Peak location inside resolved window k <= k_UV
        m_res = x <= k_ratio * 1.05
        idx_pk = int(np.argmax(arr["Omega_GW_tot"][m_res]))
        k_pk = float(x[m_res][idx_pk])
        om_pk = float(arr["Omega_GW_tot"][m_res][idx_pk])

        om_15 = interp_log(1.5, x, arr["Omega_GW_tot"])
        om_40 = interp_log(4.0, x, arr["Omega_GW_tot"])
        om_60 = interp_log(6.0, x, arr["Omega_GW_tot"])
        om_80 = interp_log(8.0, x, arr["Omega_GW_tot"])
        om_10 = interp_log(10.0, x, arr["Omega_GW_tot"])
        early_40 = interp_log(4.0, x, arr["Omega_GW_early_fin"])
        pre_40 = interp_log(4.0, x, arr["Omega_GW_pre_snap"])
        cross_40 = float(np.interp(4.0, x, arr["Omega_GW_cross_fin"]))
        early_15 = interp_log(1.5, x, arr["Omega_GW_early_fin"])
        cross_15 = float(np.interp(1.5, x, arr["Omega_GW_cross_fin"]))
        # Superposition identity check: max |early + late + cross - tot| / tot
        sup_err = float(np.max(np.abs(arr["Omega_GW_early_fin"] + arr["Omega_GW_late_fin"] + arr["Omega_GW_cross_fin"] - arr["Omega_GW_tot"]) / np.maximum(arr["Omega_GW_tot"], 1e-35)))
        max_d2 = float(np.max(arr["Delta2_dm_evap"]))

        row = {
            "name": name, "N": int(meta["N"]), "Npc": int(meta["Npc"]),
            "a_ratio": meta["a_ratio"], "sigma_M": meta["sigma_M"],
            "mode": int(meta["mode"]), "seed": int(meta["seed"]),
            "dt_scale": meta["dt_scale"], "steps": int(meta["steps"]),
            "kUV_over_kNL": k_ratio, "max_Delta2_evap": max_d2,
            "gamma_NL": gamma_nl, "n_UV_1p5_10": n_uv_tot, "n_UV_8_15": n_uv_hi,
            "k_peak_over_kNL": k_pk, "Om_peak": om_pk,
            "Om_tot_1p5kNL": om_15, "Om_tot_4kNL": om_40, "Om_tot_6kNL": om_60,
            "Om_tot_8kNL": om_80, "Om_tot_10kNL": om_10,
            "Om_early_fin_1p5kNL": early_15, "Om_early_fin_4kNL": early_40,
            "Om_pre_snap_4kNL": pre_40, "Om_cross_fin_4kNL": cross_40,
            "early_over_tot_1p5kNL": early_15 / max(om_15, 1e-35),
            "early_over_tot_4kNL": early_40 / max(om_40, 1e-35),
            "cross_over_tot_4kNL": cross_40 / max(om_40, 1e-35),
            "early_over_presnap_4kNL": early_40 / max(pre_40, 1e-35),
            "superposition_rel_err": sup_err,
        }
        summary_rows.append(row)
        print(f"{name:<44} | {k_ratio:7.2f} | {max_d2:6.1f} | {gamma_nl:6.3f} | {n_uv_tot:6.3f} | {k_pk:5.2f} | {om_40:10.3e} | {om_80:10.3e} | {om_10:10.3e} | {early_40/max(om_40,1e-35):11.3e}")

    with open(os.path.join(DATA_DIR, "cosmo_pm_gw_summary.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(summary_rows)

    # -------------------------------------------------------------------------
    # 2. Time-step & Resolution Convergence Audit (Revision-3: tot + early_fin)
    # -------------------------------------------------------------------------
    print("\n=== REVISION-3 TIME-STEP CONVERGENCE AUDIT (EARLY deta_gw + STATIC SUBTRACTION) ===")
    dt_conv_rows = []

    def add_dt_rows(suite, run_dict, k_list, fn1, fn2, fn4=None):
        _, a1 = run_dict[fn1]
        _, a2 = run_dict[fn2]
        a4 = run_dict[fn4][1] if fn4 else None
        print(f"-- {suite} --")
        for kt in k_list:
            v1 = interp_log(kt, a1["k_over_kNL"], a1["Omega_GW_tot"])
            v2 = interp_log(kt, a2["k_over_kNL"], a2["Omega_GW_tot"])
            e1 = interp_log(kt, a1["k_over_kNL"], a1["Omega_GW_early_fin"])
            e2 = interp_log(kt, a2["k_over_kNL"], a2["Omega_GW_early_fin"])
            d12 = 100.0 * (v1 - v2) / v2
            er12 = e1 / max(e2, 1e-35)
            if a4 is not None:
                v4 = interp_log(kt, a4["k_over_kNL"], a4["Omega_GW_tot"])
                e4 = interp_log(kt, a4["k_over_kNL"], a4["Omega_GW_early_fin"])
                d24 = 100.0 * (v2 - v4) / v4
                er24 = e2 / max(e4, 1e-35)
                print(f"  k={kt:4.2f} | tot={v1:.3e}->{v2:.3e}->{v4:.3e} (d12={d12:+5.2f}%, d24={d24:+5.2f}%) | e1/e2={er12:.4f}, e2/e4={er24:.4f}")
            else:
                v4 = float("nan"); e4 = float("nan"); d24 = float("nan"); er24 = float("nan")
                print(f"  k={kt:4.2f} | tot={v1:.3e}->{v2:.3e} (d12={d12:+5.2f}%) | e1/e2={er12:.4f}")
            dt_conv_rows.append({
                "suite": suite, "k_over_kNL": kt,
                "Om_dt100": v1, "Om_dt050": v2, "Om_dt025": v4,
                "diff_100_050_pct": d12, "diff_050_025_pct": d24,
                "early_dt100": e1, "early_dt050": e2, "early_dt025": e4,
                "early_ratio_100_050": er12, "early_ratio_050_025": er24,
            })

    # Clean Rev-3 3-level N=32^3 suites
    for sig_s in ["0.00", "0.05", "0.20"]:
        add_dt_rows(f"rev3_N32_a60_sig{sig_s}_m0", rev3_runs, [1.5, 2.5, 3.5, 4.5, 5.5],
                    f"pm_N32_a60_sig{sig_s}_m0_s1001_dt1.00",
                    f"pm_N32_a60_sig{sig_s}_m0_s1001_dt0.50",
                    f"pm_N32_a60_sig{sig_s}_m0_s1001_dt0.25")
    # Clean Rev-3 2-level N=64^3 suites
    for sig_s in ["0.00", "0.05", "0.20"]:
        add_dt_rows(f"rev3_N64_a120_sig{sig_s}_m0", rev3_runs, [1.5, 3.0, 4.5, 6.25, 8.0, 8.9],
                    f"pm_N64_a120_sig{sig_s}_m0_s1001_dt1.00",
                    f"pm_N64_a120_sig{sig_s}_m0_s1001_dt0.50")
    # Retained legacy Rev-1/2 monochromatic suites (for provenance comparison; early_fin omitted as pre-Rev3)
    add_dt_rows("legacy_N64_a120_m0", pm_runs, [1.5, 3.0, 4.0, 6.0, 8.0, 10.0],
                "pm_N64_a120_sig0.00_m0_s1001_dt1.00",
                "pm_N64_a120_sig0.00_m0_s1001_dt0.50",
                "pm_N64_a120_sig0.00_m0_s1001_dt0.25")
    add_dt_rows("legacy_N64_a120_m1", pm_runs, [1.5, 3.0, 6.0, 8.0, 10.0],
                "pm_N64_a120_sig0.00_m1_s1001_dt1.00",
                "pm_N64_a120_sig0.00_m1_s1001_dt0.50")
    add_dt_rows("legacy_N128_a260_m0", pm_runs, [1.5, 3.0, 4.0, 6.0, 8.0, 10.0, 12.0, 15.0],
                "pm_N128_a260_sig0.00_m0_s1001_dt1.00",
                "pm_N128_a260_sig0.00_m0_s1001_dt0.50")

    with open(os.path.join(DATA_DIR, "pc3782_timestep_convergence.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(dt_conv_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(dt_conv_rows)

    # Rev-3 summary table (all 23 clean post-snap runs)
    rev3_summary_rows = []
    rev3_max_sup = 0.0
    print("\n=== ALL 23 CLEAN POST-SNAP REVISION-3 3D PM+GW RUNS ===")
    for name, (meta, arr) in sorted(rev3_runs.items()):
        x = arr["k_over_kNL"]
        k_ratio = meta["kUV_over_kNL"]
        sup_err = float(np.max(np.abs(arr["Omega_GW_early_fin"] + arr["Omega_GW_late_fin"] + arr["Omega_GW_cross_fin"] - arr["Omega_GW_tot"]) / np.maximum(arr["Omega_GW_tot"], 1e-35)))
        rev3_max_sup = max(rev3_max_sup, sup_err)
        m_uv = (x >= 1.5) & (x <= k_ratio * 1.02)
        e_over_t_max = float(np.max(arr["Omega_GW_early_fin"][m_uv] / np.maximum(arr["Omega_GW_tot"][m_uv], 1e-35)))
        c_over_t_max = float(np.max(np.abs(arr["Omega_GW_cross_fin"][m_uv]) / np.maximum(arr["Omega_GW_tot"][m_uv], 1e-35)))
        rev3_summary_rows.append({
            "name": name, "N": int(meta["N"]), "Npc": int(meta["Npc"]),
            "a_ratio": meta["a_ratio"], "sigma_M": meta["sigma_M"],
            "mode": int(meta["mode"]), "seed": int(meta["seed"]),
            "dt_scale": meta["dt_scale"], "steps": int(meta["steps"]),
            "kUV_over_kNL": k_ratio, "max_Delta2_evap": float(np.max(arr["Delta2_dm_evap"])),
            "Om_tot_2p77kNL": interp_log(2.77, x, arr["Omega_GW_tot"]),
            "Om_tot_4p5kNL": interp_log(4.5, x, arr["Omega_GW_tot"]),
            "Om_tot_6p25kNL": interp_log(6.25, x, arr["Omega_GW_tot"]),
            "Om_tot_8kNL": interp_log(8.0, x, arr["Omega_GW_tot"]),
            "early_over_tot_max_uv": e_over_t_max,
            "abs_cross_over_tot_max_uv": c_over_t_max,
            "superposition_rel_err": sup_err,
        })
        print(f"  {name:<42} | maxD2={np.max(arr['Delta2_dm_evap']):6.1f} | max_e/t(UV)={e_over_t_max:.2e} | max|cr/t|(UV)={c_over_t_max:.2e} | sup_err={sup_err:.2e}")

    # Rev-3 paired N=64 extended-mass comparison (m0/m1/m2)
    rev3_paired_n64 = {}
    for sig_s in ["0.05", "0.20"]:
        _, r0 = rev3_runs[f"pm_N64_a120_sig{sig_s}_m0_s1001_dt1.00"]
        _, r1 = rev3_runs[f"pm_N64_a120_sig{sig_s}_m1_s1001_dt1.00"]
        _, r2 = rev3_runs[f"pm_N64_a120_sig{sig_s}_m2_s1001_dt1.00"]
        st = []
        print(f"\n-- Rev-3 N=64^3 paired extended-mass sigma_M={sig_s}, seed=1001, dt_scale=1.00 --")
        for kt in [1.13, 2.77, 4.51, 6.25, 8.00, 8.92]:
            v0 = interp_log(kt, r0["k_over_kNL"], r0["Omega_GW_tot"])
            v1 = interp_log(kt, r1["k_over_kNL"], r1["Omega_GW_tot"])
            v2 = interp_log(kt, r2["k_over_kNL"], r2["Omega_GW_tot"])
            e0 = interp_log(kt, r0["k_over_kNL"], r0["Omega_GW_early_fin"])
            c0 = float(np.interp(kt, r0["k_over_kNL"], r0["Omega_GW_cross_fin"]))
            e2 = interp_log(kt, r2["k_over_kNL"], r2["Omega_GW_early_fin"])
            c2 = float(np.interp(kt, r2["k_over_kNL"], r2["Omega_GW_cross_fin"]))
            d0 = interp_log(kt, r0["k_over_kNL"], r0["Delta2_dm_evap"])
            d1 = interp_log(kt, r1["k_over_kNL"], r1["Delta2_dm_evap"])
            print(f"  k={kt:4.2f} | dyn={v0:.3e} statM0={v1:.3e} lin={v2:.3e} | dyn/statM0={v0/v1:.3f} dyn/lin={v0/v2:.3f} | e0/t0={e0/v0:.2e} cr0/t0={c0/v0:+.2e} | lin e2/t2={e2/v2:.2e}")
            st.append({
                "k_over_kNL": kt, "Om_dyn": v0, "Om_staticM0": v1, "Om_lin": v2,
                "dyn_over_staticM0": v0 / v1, "dyn_over_lin": v0 / v2,
                "Om_early_fin": e0, "Om_cross_fin": c0,
                "early_over_tot": e0 / v0, "cross_over_tot": c0 / v0,
                "lin_early_over_tot": e2 / v2, "lin_cross_over_tot": c2 / v2,
                "D2_dyn": d0, "D2_staticM0": d1,
            })
        rev3_paired_n64[f"N64_sig{sig_s}"] = st

    # Spatial grid convergence N=64 vs N=128 at Np=64, a120 (retained legacy rev1)
    _, a64_100 = pm_runs["pm_N64_a120_sig0.00_m0_s1001_dt1.00"]
    _, a64_050 = pm_runs["pm_N64_a120_sig0.00_m0_s1001_dt0.50"]
    _, a64_025 = pm_runs["pm_N64_a120_sig0.00_m0_s1001_dt0.25"]
    _, a128_100 = pm_runs["pm_N128_a260_sig0.00_m0_s1001_dt1.00"]
    _, a128_050 = pm_runs["pm_N128_a260_sig0.00_m0_s1001_dt0.50"]
    _, a128_np64 = pm_runs["pm_N128_Np64_a120_sig0.00_m0_s1001_dt1.00"]
    print("\n=== SPATIAL GRID CONVERGENCE N=64^3 vs N=128^3 (Np=64^3, a120, sig=0, m0) ===")
    grid_conv = []
    for kt in [1.5, 3.0, 5.0, 8.0]:
        o64 = interp_log(kt, a64_100["k_over_kNL"], a64_100["Omega_GW_tot"])
        o128 = interp_log(kt, a128_np64["k_over_kNL"], a128_np64["Omega_GW_tot"])
        d64 = interp_log(kt, a64_100["k_over_kNL"], a64_100["Delta2_dm_evap"])
        d128 = interp_log(kt, a128_np64["k_over_kNL"], a128_np64["Delta2_dm_evap"])
        print(f"  k/k_NL={kt:4.1f} | D2: N64={d64:6.2f}, N128={d128:6.2f} (diff={100*(d128-d64)/d128:+.2f}%) | Om_GW: N64={o64:.4e}, N128={o128:.4e} (diff={100*(o128-o64)/o128:+.2f}%)")
        grid_conv.append({"k_over_kNL": kt, "D2_N64": d64, "D2_N128": d128, "Om_N64": o64, "Om_N128": o128, "Om_rel_diff_pct": 100.0*(o128-o64)/o128})

    # -------------------------------------------------------------------------
    # 3. Paired Flagship Monochromatic N=128^3 (extended-mass now in rev3_paired_n64)
    # -------------------------------------------------------------------------
    print("\n=== PAIRED FLAGSHIP MONOCHROMATIC N=128^3 (a_ratio=260, kUV/kNL=15.07, retained rev1) ===")
    paired_stats = {}
    for sig_s in ["0.00"]:
        k0 = f"pm_N128_a260_sig{sig_s}_m0_s1001_dt1.00"
        k1 = f"pm_N128_a260_sig{sig_s}_m1_s1001_dt1.00"
        k2 = f"pm_N128_a260_sig{sig_s}_m2_s1001_dt1.00"
        k3 = f"pm_N128_a260_sig{sig_s}_m3_s1001_dt1.00"
        _, a0 = pm_runs[k0]; _, a1 = pm_runs[k1]; _, a2 = pm_runs[k2]
        a3 = pm_runs[k3][1] if k3 in pm_runs else None
        print(f"\n-- Flagship N=128^3, sigma_M={sig_s}, seed=1001 --")
        st = []
        for kt in [1.5, 3.0, 4.0, 6.0, 8.0, 10.0, 12.0, 15.0]:
            v0 = interp_log(kt, a0["k_over_kNL"], a0["Omega_GW_tot"])
            v1 = interp_log(kt, a1["k_over_kNL"], a1["Omega_GW_tot"])
            v2 = interp_log(kt, a2["k_over_kNL"], a2["Omega_GW_tot"])
            v3 = interp_log(kt, a3["k_over_kNL"], a3["Omega_GW_tot"]) if a3 is not None else float("nan")
            e0 = interp_log(kt, a0["k_over_kNL"], a0["Omega_GW_early_fin"])
            l0 = interp_log(kt, a0["k_over_kNL"], a0["Omega_GW_late_fin"])
            c0 = float(np.interp(kt, a0["k_over_kNL"], a0["Omega_GW_cross_fin"]))
            d0 = interp_log(kt, a0["k_over_kNL"], a0["Delta2_dm_evap"])
            d1 = interp_log(kt, a1["k_over_kNL"], a1["Delta2_dm_evap"])
            print(f"  k/kNL={kt:4.1f} | dyn={v0:.3e} statM0={v1:.3e} lin={v2:.3e} | dyn/statM0={v0/v1:.3f} dyn/lin={v0/v2:.3e} | early/tot={e0/v0:.3e} cross/tot={c0/v0:+.3e} | D2_dyn={d0:5.1f} D2_stat={d1:5.1f}")
            st.append({
                "k_over_kNL": kt, "Om_dyn": v0, "Om_staticM0": v1, "Om_lin": v2, "Om_frozen_m3": v3,
                "dyn_over_staticM0": v0 / v1, "dyn_over_lin": v0 / v2,
                "dyn_over_frozen_m3": v0 / v3 if not math.isnan(v3) else float("nan"),
                "Om_early_fin": e0, "Om_late_fin": l0, "Om_cross_fin": c0,
                "early_over_tot": e0 / v0, "cross_over_tot": c0 / v0,
                "D2_dyn": d0, "D2_staticM0": d1,
            })
        paired_stats[f"N128_sig{sig_s}"] = st

    # Seed-2 check at N=128 sig=0.00
    print("\n-- Flagship N=128^3 2-Seed Check (sig=0.00, seeds 1001 & 1002) --")
    n128_2seed = []
    for kt in [1.5, 4.0, 6.0, 8.0, 10.0, 12.0, 15.0]:
        m0s = [interp_log(kt, pm_runs[f"pm_N128_a260_sig0.00_m0_s{s}_dt1.00"][1]["k_over_kNL"],
                          pm_runs[f"pm_N128_a260_sig0.00_m0_s{s}_dt1.00"][1]["Omega_GW_tot"]) for s in [1001, 1002]]
        m1s = [interp_log(kt, pm_runs[f"pm_N128_a260_sig0.00_m1_s{s}_dt1.00"][1]["k_over_kNL"],
                          pm_runs[f"pm_N128_a260_sig0.00_m1_s{s}_dt1.00"][1]["Omega_GW_tot"]) for s in [1001, 1002]]
        rats = [m0s[i] / m1s[i] for i in range(2)]
        print(f"  k/kNL={kt:4.1f} | dyn={np.mean(m0s):.3e} +/- {np.std(m0s, ddof=1):.2e} | statM0={np.mean(m1s):.3e} | dyn/statM0={np.mean(rats):.3f} +/- {np.std(rats, ddof=1):.3f}")
        n128_2seed.append({"k_over_kNL": kt, "Om_dyn_mean": float(np.mean(m0s)), "Om_dyn_sd": float(np.std(m0s, ddof=1)),
                           "Om_statM0_mean": float(np.mean(m1s)), "dyn_over_statM0_mean": float(np.mean(rats)), "dyn_over_statM0_sd": float(np.std(rats, ddof=1))})

    # 3-seed N=64 ensembles across sig=0.00, 0.05, 0.20
    print("\n=== 3-SEED N=64^3 ENSEMBLES (a_ratio=120, kUV/kNL=9.00, seeds 1001-1003) ===")
    ens64 = {}
    for sig_s in ["0.00", "0.05", "0.20"]:
        print(f"-- N=64^3, sigma_M={sig_s} --")
        rows_s = []
        for kt in [1.5, 3.0, 6.0, 8.0, 10.0]:
            v0s = [interp_log(kt, pm_runs[f"pm_N64_a120_sig{sig_s}_m0_s{s}_dt1.00"][1]["k_over_kNL"],
                              pm_runs[f"pm_N64_a120_sig{sig_s}_m0_s{s}_dt1.00"][1]["Omega_GW_tot"]) for s in [1001, 1002, 1003]]
            v1s = [interp_log(kt, pm_runs[f"pm_N64_a120_sig{sig_s}_m1_s{s}_dt1.00"][1]["k_over_kNL"],
                              pm_runs[f"pm_N64_a120_sig{sig_s}_m1_s{s}_dt1.00"][1]["Omega_GW_tot"]) for s in [1001, 1002, 1003]]
            v2s = [interp_log(kt, pm_runs[f"pm_N64_a120_sig{sig_s}_m2_s{s}_dt1.00"][1]["k_over_kNL"],
                              pm_runs[f"pm_N64_a120_sig{sig_s}_m2_s{s}_dt1.00"][1]["Omega_GW_tot"]) for s in [1001, 1002, 1003]]
            e0s = [interp_log(kt, pm_runs[f"pm_N64_a120_sig{sig_s}_m0_s{s}_dt1.00"][1]["k_over_kNL"],
                              pm_runs[f"pm_N64_a120_sig{sig_s}_m0_s{s}_dt1.00"][1]["Omega_GW_early_fin"]) for s in [1001, 1002, 1003]]
            r01 = [v0s[i] / v1s[i] for i in range(3)]
            r02 = [v0s[i] / v2s[i] for i in range(3)]
            re0 = [e0s[i] / v0s[i] for i in range(3)]
            print(f"  k/kNL={kt:4.1f} | dyn={np.mean(v0s):.3e}+/-{np.std(v0s,ddof=1):.2e} | dyn/statM0={np.mean(r01):.3f}+/-{np.std(r01,ddof=1):.3f} | dyn/lin={np.mean(r02):.3e} | early/tot={np.mean(re0):.3e}")
            rows_s.append({
                "k_over_kNL": kt, "Om_dyn_mean": float(np.mean(v0s)), "Om_dyn_sd": float(np.std(v0s, ddof=1)),
                "Om_statM0_mean": float(np.mean(v1s)), "Om_lin_mean": float(np.mean(v2s)),
                "dyn_over_statM0_mean": float(np.mean(r01)), "dyn_over_statM0_sd": float(np.std(r01, ddof=1)),
                "dyn_over_lin_mean": float(np.mean(r02)), "early_over_tot_mean": float(np.mean(re0)),
            })
        ens64[f"sig_{sig_s}"] = rows_s

    # -------------------------------------------------------------------------
    # 4. 3D Relativistic Rad-Hydro + Direct 3D TT GW Shock Damping (Point #3)
    # -------------------------------------------------------------------------
    print("\n=== 3D RELATIVISTIC RAD-HYDRO + DIRECT 3D TT GW SHOCK DAMPING (Point #3) ===")
    rh3d_all = []
    for fn in ["radhydro3d_N24_k10.csv", "radhydro3d_N32_k10.csv", "radhydro3d_N24_k40.csv", "radhydro3d_N32_k40.csv"]:
        with open(os.path.join(REV1_DIR, fn)) as f:
            rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
        base_om_ratio = rows[0]["OmGW_3d_nl_over_lin"]
        base_a1_ratio = rows[0]["ratio_A1_3d"]
        print(f"-- {fn} (linear calibration at delta=0.01: A1_nl/lin={base_a1_ratio:.4f}, OmGW_nl/lin={base_om_ratio:.4f}) --")
        for r in rows:
            r["OmGW_3d_cal_nl_over_lin"] = r["OmGW_3d_nl_over_lin"] / base_om_ratio
            r["ratio_A1_3d_cal"] = r["ratio_A1_3d"] / base_a1_ratio
            r["A1_4th_power_cal"] = r["ratio_A1_3d_cal"] ** 4
            rh3d_all.append(r)
            print(f"  delta={r['delta_pbh']:5.2f} | max_dr={r['max_dr_nl']:6.2f} v_max={r['max_v_nl']:.3f} | A1_nl={r['A1_3d_nl']:.4f} (cal_rat={r['ratio_A1_3d_cal']:.3f}) | vort_KE={100*r['vort_ke_frac']:.2f}% | OmGW_raw={r['OmGW_3d_nl_over_lin']:.4e} OmGW_cal={r['OmGW_3d_cal_nl_over_lin']:.4e} (A1^4={r['A1_4th_power_cal']:.4e})")

    with open(os.path.join(DATA_DIR, "radhydro_3d_tt_shock_damping.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rh3d_all[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rh3d_all)

    # Load analytic expanding-halo transfer & 1D rad-hydro
    with open(os.path.join(DATA_DIR, "expanding_halo_transfer.json")) as f:
        eh_tr = json.load(f)
    with open(os.path.join(DATA_DIR, "cluster_evap_sweep.json")) as f:
        cl_runs = json.load(f)
    with open(os.path.join(DATA_DIR, "linear_evap_suppression.json")) as f:
        lin_data = json.load(f)
    rh1d = []
    with open(os.path.join(DATA_DIR, "radhydro_1d_monochromatic_damping.csv")) as f:
        for r in csv.DictReader(f):
            rh1d.append({k: float(v) for k, v in r.items()})

    # -------------------------------------------------------------------------
    # FIGURE 1: Direct 3D N-Body Virialized Cluster Evaporation + Duhamel Transfer
    # -------------------------------------------------------------------------
    plt.rcParams.update({"font.size": 10, "axes.linewidth": 1.0, "figure.dpi": 160})
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.5))

    ax = axes[0]
    m_line = np.linspace(0.05, 1.0, 200)
    ax.plot(m_line, m_line, "k--", lw=1.4, label=r"Static / impulsive ($\Phi \propto M$)")
    ax.plot(m_line, m_line**2, "k:", lw=1.6, label=r"Adiabatic invariant ($\Phi \propto M^2$)")
    colors_a = {0.015: "#1f77b4", 0.06: "#2ca02c", 0.20: "#ff7f0e", 1.50: "#d62728"}
    for A_sel, col in colors_a.items():
        r = [x for x in cl_runs if x["tag"] == "mono_dyn" and abs(x["A0"] - A_sel) < 1e-6 and x["seed"] == 101][0]
        tr = r["trajectory"]
        ax.plot([row["M_frac"] for row in tr], [row["Phi_rms_ratio"] for row in tr], color=col, lw=2.0, label=rf"$\mathcal{{A}}_0 = {A_sel:g}$")
    ax.set_xlabel(r"Remaining PBH mass fraction $M(t)/M_0$")
    ax.set_ylabel(r"Cluster potential ratio $\Phi_{\mathrm{rms}}(t)/\Phi_{\mathrm{rms}}(0)$")
    ax.set_xlim(1.02, 0.0)
    ax.set_ylim(0.0, 1.05)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.0, loc="lower left", frameon=True)
    ax.set_title("(a) Cluster Potential vs. Mass Loss", fontsize=10.5)

    ax = axes[1]
    A_vals = sorted(set(r["A0"] for r in cl_runs if r["tag"] == "mono_dyn"))
    A_arr = np.array(A_vals)
    phifr_mean = [np.mean([r["Phi_over_M_at_fr"] for r in cl_runs if r["tag"] == "mono_dyn" and r["A0"] == a]) for a in A_vals]
    wlate_mean = [np.mean([r["W_late_ratio"] for r in cl_runs if r["tag"] == "mono_dyn" and r["A0"] == a]) for a in A_vals]
    wpk2_mean = [np.mean([r["W_late_pk2_ratio"] for r in cl_runs if r["tag"] == "mono_dyn" and r["A0"] == a]) for a in A_vals]
    ax.semilogx(A_arr, phifr_mean, "o-", color="#1f77b4", lw=2.0, ms=5, label=r"N-body freeze-out $\Phi_{\mathrm{fr}}/M_{\mathrm{fr}}$")
    ax.semilogx(A_arr, wlate_mean, "s-", color="#ff7f0e", lw=2.0, ms=5, label=r"Late-burst $W_{\mathrm{late}}$ (real space)")
    ax.semilogx(A_arr, wpk2_mean, "^-", color="#d62728", lw=2.0, ms=5, label=r"Fourier mode $W_{\mathrm{late}}(k R_0 = 2)$")
    A_th = np.geomspace(0.015, 0.5, 60)
    ax.semilogx(A_th, np.minimum(1.0, 1.20 * (A_th / 3.0) ** 0.2), "k--", lw=1.4, label=r"Analytic $1.20\,(\mathcal{A}_0/3)^{1/5}$")
    ax.axhline(1.0, color="gray", ls=":", lw=1.0)
    ax.set_xlabel(r"Adiabaticity $\mathcal{A}_0 = t_{\mathrm{dyn},0} / t_{\mathrm{eva}}$")
    ax.set_ylabel(r"Dynamical / static-halo potential ratio")
    ax.set_ylim(0.15, 1.12)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.8, loc="lower right", frameon=True)
    ax.set_title("(b) Adiabatic-to-Impulsive Freeze-Out", fontsize=10.5)

    ax = axes[2]
    cols_s = {"0.00": "#1f77b4", "0.05": "#2ca02c", "0.10": "#9467bd", "0.20": "#ff7f0e", "0.50": "#d62728"}
    for sig_s, col in cols_s.items():
        rec = lin_data[f"sigma_{sig_s}"]
        ks = np.array([m["k_over_keva"] for m in rec["modes"]])
        ss = np.array([m["S_Phi_lin"] for m in rec["modes"]])
        ax.loglog(ks, ss, "o-", color=col, lw=1.8, ms=4.2, label=rf"$\sigma_M = {sig_s}$ ($b={rec['b_lin_fit']:.2f}$)")
    k_ref = np.geomspace(20.0, 320.0, 50)
    ax.loglog(k_ref, 1.25 * k_ref ** (-1.0 / 3.0), "k--", lw=1.2, label=r"$k^{-1/3}$ (mono)")
    ax.set_xlabel(r"Comoving wavenumber $k / k_{\mathrm{eva}}$")
    ax.set_ylabel(r"Linear evaporation suppression $\mathcal{S}_\Phi^{\mathrm{lin}}(k)$")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.6, loc="lower left", frameon=True)
    ax.set_title("(c) Linear Suppression vs. Mass Spread", fontsize=10.5)

    fig.tight_layout()
    fig.savefig(os.path.join(ASSET_DIR, "fig1_pc3782_cluster_adiabatic_evap.png"), dpi=200)
    fig.savefig(os.path.join(ASSET_DIR, "fig1_pc3782_cluster_adiabatic_evap.svg"))
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIGURE 2: Complete Flagship N=128^3 Spectra + Early/Late Superposition + 3D Shock
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.6))

    _, f128_0 = pm_runs["pm_N128_a260_sig0.00_m0_s1001_dt1.00"]
    _, f128_1 = pm_runs["pm_N128_a260_sig0.00_m1_s1001_dt1.00"]
    _, f128_2 = pm_runs["pm_N128_a260_sig0.00_m2_s1001_dt1.00"]
    _, r3_64_s05 = rev3_runs["pm_N64_a120_sig0.05_m0_s1001_dt0.50"]
    _, r3_64_s20 = rev3_runs["pm_N64_a120_sig0.20_m0_s1001_dt0.50"]
    x128 = f128_0["k_over_kNL"]
    m_v = (x128 >= 0.9) & (x128 <= 16.0)
    x64_r3 = r3_64_s05["k_over_kNL"]
    m_r3 = (x64_r3 >= 0.9) & (x64_r3 <= 9.2)

    # Panel A: Nonlinear Density Power Spectrum Delta_delta^2(k)
    ax = axes[0]
    ax.loglog(x128[m_v], f128_2["Delta2_dm_evap"][m_v], "k--", lw=1.6, label=r"Linear mono $(k/k_{\mathrm{NL}})^3$")
    ax.loglog(x128[m_v], f128_1["Delta2_dm_evap"][m_v], "-.", color="#009E73", lw=2.0, label=r"Static-halo $M_{\mathrm{grav}}=M_0$ ($N=128^3$)")
    ax.loglog(x128[m_v], f128_0["Delta2_dm_evap"][m_v], "-", color="#0072BD", lw=2.3, label=r"Full dyn. mono ($N=128^3, \sigma_M=0$)")
    ax.loglog(x64_r3[m_r3], r3_64_s05["Delta2_dm_evap"][m_r3], ":", color="#2ca02c", lw=2.0, label=r"Rev-3 dyn. ($N=64^3, \sigma_M=0.05$)")
    ax.loglog(x64_r3[m_r3], r3_64_s20["Delta2_dm_evap"][m_r3], ":", color="#D95319", lw=2.0, label=r"Rev-3 dyn. ($N=64^3, \sigma_M=0.20$)")
    ax.axvline(1.0, color="gray", ls=":", lw=1.0)
    ax.axvline(15.07, color="purple", ls=":", lw=1.0)
    ax.set_xlabel(r"Comoving wavenumber $k / k_{\mathrm{NL}}$")
    ax.set_ylabel(r"Dimensionless density power $\Delta_\delta^2(k)$")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.0, loc="upper left", frameon=True)
    ax.set_title(r"(a) Nonlinear Clustering ($N=128^3$ & Rev-3 $64^3$)", fontsize=10.0)

    # Panel B: Monochromatic N=128^3 + Converged Post-Snap Rev-3 N=64^3 Extended-Mass GW Spectra
    ax = axes[1]
    ax.loglog(x128[m_v], f128_2["Omega_GW_tot"][m_v], "k--", lw=1.5, label=r"Linear mono ($m_2, N=128^3$)")
    ax.loglog(x128[m_v], f128_1["Omega_GW_tot"][m_v], "-.", color="#009E73", lw=2.0, label=r"Static-halo mono ($m_1, N=128^3$)")
    ax.loglog(x128[m_v], f128_0["Omega_GW_tot"][m_v], "-", color="#0072BD", lw=2.4, label=r"Dyn. mono ($m_0, N=128^3, \sigma_M=0$)")
    ax.loglog(x64_r3[m_r3], r3_64_s05["Omega_GW_tot"][m_r3], "-", color="#2ca02c", lw=2.1, label=r"Rev-3 dyn. ($N=64^3, \sigma_M=0.05$)")
    ax.loglog(x64_r3[m_r3], r3_64_s20["Omega_GW_tot"][m_r3], "-", color="#D95319", lw=2.1, label=r"Rev-3 dyn. ($N=64^3, \sigma_M=0.20$)")
    ax.loglog(x64_r3[m_r3], r3_64_s05["Omega_GW_early_fin"][m_r3], ":", color="#9467bd", lw=1.9, label=r"Rev-3 early ($\sigma_M=0.05$, sub-dom.)")
    ax.axvline(1.0, color="gray", ls=":", lw=1.0)
    ax.set_xlabel(r"Comoving wavenumber $k / k_{\mathrm{NL}}$")
    ax.set_ylabel(r"GW energy density $\Omega_{\mathrm{GW}}(k)$ (sim. norm.)")
    ax.set_ylim(1e-14, 5e-1)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=6.7, loc="center left", bbox_to_anchor=(0.01, 0.36), frameon=True, framealpha=0.95)
    ax.set_title("(b) Monochromatic & Rev-3 Ext.-Mass GW", fontsize=10.0)

    # Panel C: 3D Relativistic Rad-Hydro + Exact 3D TT GW vs 1D Slab Shock Damping
    ax = axes[2]
    for kk, col, mk in [(10.0, "#1f77b4", "o"), (40.0, "#ff7f0e", "s")]:
        s32 = [r for r in rh3d_all if int(r["N"]) == 32 and abs(r["k_over_keva"] - kk) < 0.1]
        s24 = [r for r in rh3d_all if int(r["N"]) == 24 and abs(r["k_over_keva"] - kk) < 0.1]
        s1d = [r for r in rh1d if abs(r["k_over_keva"] - kk) < 0.1]
        ax.loglog([r["delta_pbh"] for r in s32], [r["OmGW_3d_cal_nl_over_lin"] for r in s32],
                  f"{mk}-", color=col, lw=2.2, ms=5.5, label=rf"3D TT GW $N=32^3$ ($k/k_{{\mathrm{{eva}}}}={int(kk)}$)")
        ax.loglog([r["delta_pbh"] for r in s24], [r["OmGW_3d_cal_nl_over_lin"] for r in s24],
                  f"{mk}:", color=col, lw=1.3, ms=3.8, alpha=0.7, label=rf"3D TT GW $N=24^3$ ($k/k_{{\mathrm{{eva}}}}={int(kk)}$)")
        ax.loglog([r["delta_pbh"] for r in s1d], [r["OmegaGW_nl_over_lin"] for r in s1d],
                  "--", color=col, lw=1.4, alpha=0.85, label=rf"1D slab $A_1^4$ ($k/k_{{\mathrm{{eva}}}}={int(kk)}$)")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_xlabel(r"Peak PBH overdensity contrast $\delta_{\mathrm{PBH}}$")
    ax.set_ylabel(r"Shock-damped $\Omega_{\mathrm{GW}}^{\mathrm{NL}} / \Omega_{\mathrm{GW}}^{\mathrm{lin}}$")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=6.8, loc="lower left", frameon=True)
    ax.set_title("(c) 3D TT GW vs. 1D Shock Damping", fontsize=10.5)

    fig.tight_layout()
    fig.savefig(os.path.join(ASSET_DIR, "fig2_pc3782_cosmo_gw_and_shock.png"), dpi=200)
    fig.savefig(os.path.join(ASSET_DIR, "fig2_pc3782_cosmo_gw_and_shock.svg"))
    plt.close(fig)

    # Print exact high-k post-turnover UV slopes on [10, 15] k_NL for flagship N=128 sig=0.00
    print("\n=== POST-TURNOVER HIGH-K SLOPES (N=128^3, sig=0.00, k/k_NL in [10, 15.5]) ===")
    for tag_s, label_s in [("pm_N128_a260_sig0.00_m0_s1001_dt1.00", "m0_dyn_s1001_dt1.00"),
                           ("pm_N128_a260_sig0.00_m0_s1001_dt0.50", "m0_dyn_s1001_dt0.50"),
                           ("pm_N128_a260_sig0.00_m0_s1002_dt1.00", "m0_dyn_s1002_dt1.00"),
                           ("pm_N128_a260_sig0.00_m1_s1001_dt1.00", "m1_statM0_s1001_dt1.00"),
                           ("pm_N128_a260_sig0.00_m1_s1002_dt1.00", "m1_statM0_s1002_dt1.00"),
                           ("pm_N128_a260_sig0.00_m2_s1001_dt1.00", "m2_lin_s1001_dt1.00")]:
        _, ar = pm_runs[tag_s]
        sl, _, npts = fit_power_law(ar["k_over_kNL"], ar["Omega_GW_tot"], 10.0, 15.5)
        print(f"  {label_s:<26}: n_UV[10,15.5] = {sl:+.4f} (n={npts} bins)")
    sl_r1, _, nr1 = fit_power_law(f128_0["k_over_kNL"], f128_0["Omega_GW_tot"] / f128_1["Omega_GW_tot"], 6.0, 15.5)
    sl_r2, _, nr2 = fit_power_law(f128_0["k_over_kNL"], f128_0["Omega_GW_tot"] / f128_1["Omega_GW_tot"], 10.0, 15.5)
    print(f"  ratio dyn/statM0 [6,15.5] : slope = {sl_r1:+.4f} (n={nr1} bins) | [10,15.5]: slope = {sl_r2:+.4f} (n={nr2} bins)")

    # -------------------------------------------------------------------------
    # FIGURE 3: Revision-1 Verification (Timestep Conv + Analytic Duhamel + 3D Diagnostics)
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.5))

    # Panel A: Time-step convergence ratio Omega(dt) / Omega(dt_ref) (Rev-3 + retained mono N=128)
    ax = axes[0]
    _, r3_32_05_050 = rev3_runs["pm_N32_a60_sig0.05_m0_s1001_dt0.50"]
    _, r3_32_05_025 = rev3_runs["pm_N32_a60_sig0.05_m0_s1001_dt0.25"]
    _, r3_64_00_100 = rev3_runs["pm_N64_a120_sig0.00_m0_s1001_dt1.00"]
    _, r3_64_00_050 = rev3_runs["pm_N64_a120_sig0.00_m0_s1001_dt0.50"]
    _, r3_64_05_100 = rev3_runs["pm_N64_a120_sig0.05_m0_s1001_dt1.00"]
    _, r3_64_05_050 = rev3_runs["pm_N64_a120_sig0.05_m0_s1001_dt0.50"]
    _, r3_64_20_100 = rev3_runs["pm_N64_a120_sig0.20_m0_s1001_dt1.00"]
    _, r3_64_20_050 = rev3_runs["pm_N64_a120_sig0.20_m0_s1001_dt0.50"]
    x32_r3 = r3_32_05_025["k_over_kNL"]
    m32_c = (x32_r3 >= 1.0) & (x32_r3 <= 5.8)
    m64_c = (x64_r3 >= 1.0) & (x64_r3 <= 9.2)
    m128_c = (x128 >= 1.0) & (x128 <= 15.5)
    ax.plot(x32_r3[m32_c], r3_32_05_050["Omega_GW_tot"][m32_c] / r3_32_05_025["Omega_GW_tot"][m32_c], "d-", color="#9467bd", lw=1.7, ms=4.2, label=r"Rev-3 $N=32^3, \sigma_M=0.05$: $0.50/0.25$")
    ax.plot(x64_r3[m64_c], r3_64_00_100["Omega_GW_tot"][m64_c] / r3_64_00_050["Omega_GW_tot"][m64_c], "o-", color="#0072BD", lw=1.9, ms=4.0, label=r"Rev-3 $N=64^3, \sigma_M=0.00$: $1.00/0.50$")
    ax.plot(x64_r3[m64_c], r3_64_05_100["Omega_GW_tot"][m64_c] / r3_64_05_050["Omega_GW_tot"][m64_c], "s-", color="#009E73", lw=1.9, ms=4.0, label=r"Rev-3 $N=64^3, \sigma_M=0.05$: $1.00/0.50$")
    ax.plot(x64_r3[m64_c], r3_64_20_100["Omega_GW_tot"][m64_c] / r3_64_20_050["Omega_GW_tot"][m64_c], "v-", color="#ff7f0e", lw=1.7, ms=3.8, label=r"Rev-3 $N=64^3, \sigma_M=0.20$: $1.00/0.50$")
    ax.plot(x128[m128_c], a128_100["Omega_GW_tot"][m128_c] / a128_050["Omega_GW_tot"][m128_c], "^--", color="#D95319", lw=1.6, ms=3.8, alpha=0.85, label=r"Legacy $N=128^3, \sigma_M=0$: $1.00/0.50$")
    ax.axhline(1.0, color="k", ls="--", lw=1.1)
    ax.axhspan(0.93, 1.07, color="gray", alpha=0.14, label=r"$\pm 7\%$ reference band")
    ax.set_xlabel(r"Comoving wavenumber $k / k_{\mathrm{NL}}$")
    ax.set_ylabel(r"Step-size ratio $\Omega_{\mathrm{GW}}(\Delta t) / \Omega_{\mathrm{GW}}(\Delta t_{\mathrm{ref}})$")
    ax.set_ylim(0.65, 1.08)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=6.7, loc="lower left", frameon=True, framealpha=0.95)
    ax.set_title("(a) Time-Step Convergence Audit", fontsize=10.5)

    # Panel B: Analytic Expanding-Halo Duhamel Transfer vs 3D PM Dynamical/Static Ratio
    ax = axes[1]
    k_tr = np.array([r["k_over_kNL"] for r in eh_tr["rows_core_q0_0"]])
    t_core = np.array([r["T_GW_ratio"] for r in eh_tr["rows_core_q0_0"]])
    t_svir = np.array([r["S_vir_GW_analytic"] for r in eh_tr["rows_core_q0_0"]])
    t_ff = np.array([r["T_GW_ratio"] for r in eh_tr["rows_formfactor_q0_1"]])
    ax.loglog(k_tr, t_svir, "k--", lw=1.5, label=r"Analytic $S_{\mathrm{vir}}^4(k) \propto k^{-9/5}$")
    ax.loglog(k_tr, t_core, "o-", color="#0072BD", lw=2.0, ms=4.5, label=r"Exact Duhamel core ($q_0=0$, $n=-1.64$)")
    ax.loglog(k_tr, t_ff, "s:", color="#9467bd", lw=1.5, ms=4.2, label=r"Duhamel $q_0=1$ (oscillatory, no fit)")
    ax.loglog(x128[m_v], f128_0["Omega_GW_tot"][m_v] / f128_1["Omega_GW_tot"][m_v], "^-", color="#D95319", lw=2.2, ms=4.2, label=r"3D PM $N=128^3$ $\Omega_{\mathrm{dyn}}/\Omega_{\mathrm{static}}$")
    k64_e = [r["k_over_kNL"] for r in ens64["sig_0.00"]]
    r64_e = [r["dyn_over_statM0_mean"] for r in ens64["sig_0.00"]]
    s64_e = [r["dyn_over_statM0_sd"] for r in ens64["sig_0.00"]]
    ax.errorbar(k64_e, r64_e, yerr=s64_e, fmt="D", color="#ff7f0e", ms=4.5, capsize=3, lw=1.4, label=r"3D PM $N=64^3$ 3-seed mean$\pm$SD")
    ax.axhline(1.0, color="gray", ls=":", lw=1.0)
    ax.set_xlabel(r"Comoving wavenumber $k / k_{\mathrm{NL}}$")
    ax.set_ylabel(r"Dynamical / static GW transfer ratio")
    ax.set_ylim(1e-4, 2.2)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=6.9, loc="lower left", frameon=True, framealpha=0.95)
    ax.set_title("(b) Expanding-Halo Transfer vs. 3D PM", fontsize=10.5)

    # Panel C: 3D Relativistic Rad-Hydro Fundamental Ceiling & Vortical KE Fraction
    ax = axes[2]
    ax2 = ax.twinx()
    s32_10 = [r for r in rh3d_all if int(r["N"]) == 32 and abs(r["k_over_keva"] - 10.0) < 0.1]
    s32_40 = [r for r in rh3d_all if int(r["N"]) == 32 and abs(r["k_over_keva"] - 40.0) < 0.1]
    l1, = ax.semilogx([r["delta_pbh"] for r in s32_10], [r["A1_3d_nl"] for r in s32_10], "o-", color="#1f77b4", lw=2.1, ms=5, label=r"$A_1^{\mathrm{3D,NL}}$ ($k/k_{\mathrm{eva}}=10$)")
    l2, = ax.semilogx([r["delta_pbh"] for r in s32_40], [r["A1_3d_nl"] for r in s32_40], "s-", color="#ff7f0e", lw=2.1, ms=5, label=r"$A_1^{\mathrm{3D,NL}}$ ($k/k_{\mathrm{eva}}=40$)")
    l3, = ax.semilogx([r["delta_pbh"] for r in s32_10], [r["A1_3d_lin"] for r in s32_10], "o--", color="#1f77b4", lw=1.3, alpha=0.65, label=r"$A_1^{\mathrm{3D,lin}}$ ($k/k_{\mathrm{eva}}=10$)")
    l4, = ax2.semilogx([r["delta_pbh"] for r in s32_10], [100.0 * r["vort_ke_frac"] for r in s32_10], "^:", color="#2ca02c", lw=1.8, ms=4.8, label=r"Vortical KE % ($k=10$)")
    l5, = ax2.semilogx([r["delta_pbh"] for r in s32_40], [100.0 * r["vort_ke_frac"] for r in s32_40], "v:", color="#d62728", lw=1.8, ms=4.8, label=r"Vortical KE % ($k=40$)")
    ax.set_xlabel(r"Peak PBH overdensity contrast $\delta_{\mathrm{PBH}}$")
    ax.set_ylabel(r"3D fundamental acoustic amplitude $A_1^{\mathrm{3D}}$")
    ax2.set_ylabel(r"Vortical kinetic energy fraction (%)", color="#2ca02c")
    ax.set_ylim(0.0, 0.78)
    ax2.set_ylim(0.0, 5.0)
    ax.grid(alpha=0.25)
    lines = [l1, l2, l3, l4, l5]
    ax.legend(lines, [l.get_label() for l in lines], fontsize=7.0, loc="upper left", frameon=True)
    ax.set_title("(c) 3D Shock Ceiling & Vorticity", fontsize=10.5)

    fig.tight_layout()
    fig.savefig(os.path.join(ASSET_DIR, "fig3_pc3782_rev1_convergence_and_transfer.png"), dpi=200)
    fig.savefig(os.path.join(ASSET_DIR, "fig3_pc3782_rev1_convergence_and_transfer.svg"))
    plt.close(fig)

    # Save master JSON
    master = {
        "pm_summary_count": len(summary_rows),
        "pm_summary": summary_rows,
        "rev3_summary_count": len(rev3_summary_rows),
        "rev3_max_superposition_rel_err": rev3_max_sup,
        "rev3_summary": rev3_summary_rows,
        "rev3_paired_N64": rev3_paired_n64,
        "timestep_convergence": dt_conv_rows,
        "grid_convergence": grid_conv,
        "paired_flagship_N128": paired_stats,
        "paired_flagship_note": "Monochromatic N=128^3 retained from rev1; legacy extended-mass N=128^3 runs removed in Rev-3 and replaced by time-converged rev3_paired_N64.",
        "flagship_N128_2seed": n128_2seed,
        "ensemble_N64_3seed": ens64,
        "radhydro_3d_tt": rh3d_all,
        "expanding_halo_transfer_summary": {
            "b_lin_static_fit": eh_tr["b_lin_static_fit"],
            "slope_T_GW_core_fit": eh_tr["slope_T_GW_core_fit"],
            "T_GW_formfactor_q0_1_min": eh_tr["T_GW_formfactor_q0_1_min"],
            "T_GW_formfactor_q0_1_max": eh_tr["T_GW_formfactor_q0_1_max"],
            "formfactor_q0_1_note": eh_tr["formfactor_q0_1_note"],
            "n_UV_static_predicted": eh_tr["n_UV_static_predicted"],
            "n_UV_dyn_core_predicted": eh_tr["n_UV_dyn_core_predicted"],
            "analytic_asymptotic_core_slope": eh_tr["analytic_asymptotic_core_slope"],
            "asymptotic_validity_condition": eh_tr["asymptotic_validity_condition"],
        },
    }
    with open(os.path.join(DATA_DIR, "pc3782_master_metrics.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(master, f, indent=2)
    print(f"\nSaved PC-003782 Revision-3 master JSON, CSVs, and 3 PNG+SVG figures to {DATA_DIR} and {ASSET_DIR}.")


if __name__ == "__main__":
    main()
