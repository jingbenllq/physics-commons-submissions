#!/usr/bin/env python3
"""
Reduce all PC-003782 datasets (linear ODE benchmark, 63 direct N-body cluster evaporation runs,
36 3D cosmological PM+evaporation+GW runs, and 30 1D relativistic radiation-hydrodynamics shock
damping runs), print complete quantitative tables, save curated CSV/JSON summaries, and generate
publication-grade PNG+SVG figures.
"""
import csv
import glob
import json
import math
import os
import shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
ASSET_DIR = os.path.join(BASE_DIR, "assets")
PM_SHARD_DIR = os.environ.get("PC3782_PM_SHARD_DIR", os.path.join(BASE_DIR, "shards", "pm_shards"))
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


def main():
    # 1. Load and archive all 36 3D cosmological PM runs
    pm_files = sorted(glob.glob(os.path.join(PM_SHARD_DIR, "*", "*.csv")))
    pm_runs = {}
    for p in pm_files:
        name = os.path.splitext(os.path.basename(p))[0]
        meta, arr = load_pm_csv(p)
        pm_runs[name] = (meta, arr)
    print(f"Loaded {len(pm_runs)} 3D cosmological PM+GW runs.")

    # Save flagship & ensemble reduced CSVs into DATA_DIR
    summary_rows = []
    print("\n=== 3D COSMOLOGICAL PM+EVAPORATION+GW SUMMARY ===")
    print(f"{'Run':<36} | {'kUV/kNL':>7} | {'maxD2_ev':>8} | {'gamma_NL':>8} | {'n_UV_tot':>8} | {'Om_tot(kNL)':>11} | {'Om_tot(4kNL)':>12} | {'Om_pre/tot@4kNL':>15}")
    for name, (meta, arr) in sorted(pm_runs.items()):
        x = arr["k_over_kNL"]
        # Fit nonlinear clustering index gamma on k/k_NL in [1.5, min(8, 0.8*kUV/kNL)]
        k_ratio = meta["kUV_over_kNL"]
        x_hi_d = min(8.0, 0.75 * k_ratio)
        gamma_nl, A_nl, n_d = fit_power_law(x, arr["Delta2_dm_evap"], 1.5, max(3.0, x_hi_d))
        # Fit GW UV slope on k/k_NL in [1.5, min(10, 0.85*kUV/kNL)]
        x_hi_g = min(10.0, 0.85 * k_ratio)
        n_uv_tot, _, n_g = fit_power_law(x, arr["Omega_GW_tot"], 1.5, max(3.0, x_hi_g))
        n_uv_pre, _, _ = fit_power_law(x, arr["Omega_GW_pre"], 1.5, max(3.0, x_hi_g))
        # Interpolate Omega_GW at k = 1.5 k_NL and k = 4.0 k_NL and k = 8.0 k_NL
        om_15 = float(np.interp(1.5, x, arr["Omega_GW_tot"]))
        om_40 = float(np.interp(4.0, x, arr["Omega_GW_tot"]))
        om_80 = float(np.interp(8.0, x, arr["Omega_GW_tot"])) if np.max(x) >= 8.0 else float("nan")
        pre_40 = float(np.interp(4.0, x, arr["Omega_GW_pre"]))
        pre_15 = float(np.interp(1.5, x, arr["Omega_GW_pre"]))
        max_d2 = float(np.max(arr["Delta2_dm_evap"]))
        row = {
            "name": name, "N": int(meta["N"]), "Npc": int(meta["Npc"]),
            "a_ratio": meta["a_ratio"], "sigma_M": meta["sigma_M"],
            "mode": int(meta["mode"]), "seed": int(meta["seed"]),
            "kUV_over_kNL": k_ratio, "max_Delta2_evap": max_d2,
            "gamma_NL": gamma_nl, "A_NL": A_nl,
            "n_UV_tot": n_uv_tot, "n_UV_pre": n_uv_pre,
            "Om_tot_1p5kNL": om_15, "Om_tot_4kNL": om_40, "Om_tot_8kNL": om_80,
            "Om_pre_1p5kNL": pre_15, "Om_pre_4kNL": pre_40,
            "pre_over_tot_4kNL": pre_40 / max(om_40, 1e-30),
        }
        summary_rows.append(row)
        print(f"{name:<36} | {k_ratio:7.2f} | {max_d2:8.1f} | {gamma_nl:8.3f} | {n_uv_tot:8.3f} | {om_15:11.3e} | {om_40:12.3e} | {pre_40/max(om_40,1e-30):15.4f}")

    # Save summary CSV
    sum_csv = os.path.join(DATA_DIR, "cosmo_pm_gw_summary.csv")
    with open(sum_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    # Save flagship N=128 spectrum tables to DATA_DIR
    for tag in ["flagship_N128_sig000_m0_s2026", "flagship_N128_sig000_m1_s2026",
                "flagship_N128_sig000_m2_s2026", "flagship_N128_sig005_m0_s2026"]:
        src = glob.glob(os.path.join(PM_SHARD_DIR, "*", f"{tag}.csv"))
        if src:
            shutil.copy2(src[0], os.path.join(DATA_DIR, f"{tag}.csv"))

    # Print key A/B/C paired ratios (Dynamical vs Frozen-Halo vs Linear!)
    print("\n=== PAIRED A/B/C COMPARISONS (DYNAMICAL mode=0 vs FROZEN-HALO mode=1 vs LINEAR mode=2) ===")
    pairs = [
        ("Flagship N=128 mono (kUV/kNL=15.1)", "flagship_N128_sig000_m0_s2026", "flagship_N128_sig000_m1_s2026", "flagship_N128_sig000_m2_s2026"),
        ("Ensemble N=64 mono s1001 (kUV/kNL=13.5)", "ens_N64_Npc96_sig000_m0_s1001", "ens_N64_Npc96_sig000_m1_s1001", "ens_N64_Npc96_sig000_m2_s1001"),
        ("Ensemble N=64 sig=0.05 s1001 (kUV/kNL=13.5)", "ext_N64_Npc96_sig005_m0_s1001", "ext_N64_Npc96_sig005_m1_s1001", "ext_N64_Npc96_sig005_m2_s1001"),
        ("Ensemble N=64 sig=0.20 s1001 (kUV/kNL=13.5)", "ext_N64_Npc96_sig020_m0_s1001", "ext_N64_Npc96_sig020_m1_s1001", "ext_N64_Npc96_sig020_m2_s1001"),
    ]
    paired_stats = {}
    for label, k0, k1, k2 in pairs:
        if k0 not in pm_runs or k1 not in pm_runs or k2 not in pm_runs:
            continue
        _, a0 = pm_runs[k0]; _, a1 = pm_runs[k1]; _, a2 = pm_runs[k2]
        x = a0["k_over_kNL"]
        print(f"\n-- {label} --")
        st = []
        for kt in [1.5, 3.0, 6.0, 10.0]:
            if kt > np.max(x):
                continue
            v0 = float(np.interp(kt, x, a0["Omega_GW_tot"]))
            v1 = float(np.interp(kt, x, a1["Omega_GW_tot"]))
            v2 = float(np.interp(kt, x, a2["Omega_GW_tot"]))
            p0 = float(np.interp(kt, x, a0["Omega_GW_pre"]))
            d0 = float(np.interp(kt, x, a0["Delta2_dm_evap"]))
            d1 = float(np.interp(kt, x, a1["Delta2_dm_evap"]))
            d2 = float(np.interp(kt, x, a2["Delta2_dm_evap"]))
            print(f"  k/k_NL={kt:4.1f} | Om_dyn={v0:.3e} Om_froz={v1:.3e} Om_lin={v2:.3e} | dyn/froz={v0/max(v1,1e-30):.3f} dyn/lin={v0/max(v2,1e-30):.3e} | pre/tot={p0/max(v0,1e-30):.3f} | D2_dyn={d0:.1f} D2_froz={d1:.1f} D2_lin={d2:.1f}")
            st.append({"k_over_kNL": kt, "Om_dyn": v0, "Om_froz": v1, "Om_lin": v2,
                       "dyn_over_froz": v0/max(v1,1e-30), "dyn_over_lin": v0/max(v2,1e-30),
                       "pre_over_tot": p0/max(v0,1e-30), "D2_dyn": d0, "D2_froz": d1, "D2_lin": d2})
        paired_stats[label] = st

    # Check N=64 vs N=128 resolution convergence at identical Npc=64, a_ratio=120
    if "dynrange_N64_ar120_m0_s1001" in pm_runs and "conv_N128_Npc64_ar120_m0_s1001" in pm_runs:
        print("\n=== RESOLUTION CONVERGENCE N=64^3 vs N=128^3 (Npc=64, a_ratio=120, kUV/kNL=9.0) ===")
        _, a64 = pm_runs["dynrange_N64_ar120_m0_s1001"]
        _, a128 = pm_runs["conv_N128_Npc64_ar120_m0_s1001"]
        for kt in [1.5, 3.0, 5.0, 8.0]:
            o64 = float(np.interp(kt, a64["k_over_kNL"], a64["Omega_GW_tot"]))
            o128 = float(np.interp(kt, a128["k_over_kNL"], a128["Omega_GW_tot"]))
            d64 = float(np.interp(kt, a64["k_over_kNL"], a64["Delta2_dm_evap"]))
            d128 = float(np.interp(kt, a128["k_over_kNL"], a128["Delta2_dm_evap"]))
            print(f"  k/k_NL={kt:4.1f} | D2: N64={d64:6.2f}, N128={d128:6.2f} (ratio={d128/d64:.3f}) | Om_GW: N64={o64:.3e}, N128={o128:.3e} (ratio={o128/o64:.3f})")

    # Ensemble scatter across 3 seeds at N=64, Npc=96, sig=0.0
    print("\n=== 3-SEED ENSEMBLE VARIANCE (N=64, Npc=96, a_ratio=220, kUV/kNL=13.5, mono) ===")
    for kt in [1.5, 3.0, 6.0, 10.0]:
        vals_m0 = [float(np.interp(kt, pm_runs[f"ens_N64_Npc96_sig000_m0_s{s}"][1]["k_over_kNL"],
                                   pm_runs[f"ens_N64_Npc96_sig000_m0_s{s}"][1]["Omega_GW_tot"])) for s in [1001, 1002, 1003]]
        vals_m1 = [float(np.interp(kt, pm_runs[f"ens_N64_Npc96_sig000_m1_s{s}"][1]["k_over_kNL"],
                                   pm_runs[f"ens_N64_Npc96_sig000_m1_s{s}"][1]["Omega_GW_tot"])) for s in [1001, 1002, 1003]]
        vals_m2 = [float(np.interp(kt, pm_runs[f"ens_N64_Npc96_sig000_m2_s{s}"][1]["k_over_kNL"],
                                   pm_runs[f"ens_N64_Npc96_sig000_m2_s{s}"][1]["Omega_GW_tot"])) for s in [1001, 1002, 1003]]
        print(f"  k/k_NL={kt:4.1f} | dyn={np.mean(vals_m0):.3e} +/- {np.std(vals_m0):.2e} ({100*np.std(vals_m0)/np.mean(vals_m0):.1f}%) | froz={np.mean(vals_m1):.3e} | lin={np.mean(vals_m2):.3e}")

    # =========================================================================
    # FIGURE 1: Direct 3D N-Body Virialized Cluster Evaporation (Adiabatic vs Impulsive)
    # =========================================================================
    with open(os.path.join(DATA_DIR, "cluster_evap_sweep.json")) as f:
        cl_runs = json.load(f)

    plt.rcParams.update({"font.size": 10, "axes.linewidth": 1.0, "figure.dpi": 160})
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))

    # Panel A: Trajectory Phi(t)/Phi_0 vs M(t)/M_0 across A_0
    ax = axes[0]
    m_line = np.linspace(0.05, 1.0, 200)
    ax.plot(m_line, m_line, "k--", lw=1.4, label=r"Impulsive / static ($\Phi \propto M$)")
    ax.plot(m_line, m_line**2, "k:", lw=1.6, label=r"Adiabatic invariant ($\Phi \propto M^2$)")
    colors_a = {0.015: "#1f77b4", 0.06: "#2ca02c", 0.20: "#ff7f0e", 1.50: "#d62728"}
    for A_sel, col in colors_a.items():
        r = [x for x in cl_runs if x["tag"] == "mono_dyn" and abs(x["A0"] - A_sel) < 1e-6 and x["seed"] == 101][0]
        tr = r["trajectory"]
        M_tr = np.array([row["M_frac"] for row in tr])
        P_tr = np.array([row["Phi_rms_ratio"] for row in tr])
        ax.plot(M_tr, P_tr, color=col, lw=2.0, label=rf"$\mathcal{{A}}_0 = {A_sel:g}$")
    ax.set_xlabel(r"Remaining PBH mass fraction $M(t)/M_0$")
    ax.set_ylabel(r"Cluster potential ratio $\Phi_{\mathrm{rms}}(t)/\Phi_{\mathrm{rms}}(0)$")
    ax.set_xlim(0.0, 1.02)
    ax.set_ylim(0.0, 1.05)
    ax.invert_xaxis()
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.2, loc="lower left", frameon=True)
    ax.set_title("(a) Cluster Potential vs. Mass Loss", fontsize=10.5)

    # Panel B: Effective exponent alpha (Phi ~ M^alpha) and freeze-out suppression vs A_0
    ax = axes[1]
    A_vals = sorted(set(r["A0"] for r in cl_runs if r["tag"] == "mono_dyn"))
    alpha_mean = [np.mean([r["alpha_phi_M"] for r in cl_runs if r["tag"] == "mono_dyn" and r["A0"] == a]) for a in A_vals]
    wlate_mean = [np.mean([r["W_late_ratio"] for r in cl_runs if r["tag"] == "mono_dyn" and r["A0"] == a]) for a in A_vals]
    wpk2_mean = [np.mean([r["W_late_pk2_ratio"] for r in cl_runs if r["tag"] == "mono_dyn" and r["A0"] == a]) for a in A_vals]
    phifr_mean = [np.mean([r["Phi_over_M_at_fr"] for r in cl_runs if r["tag"] == "mono_dyn" and r["A0"] == a]) for a in A_vals]
    A_arr = np.array(A_vals)
    ax.semilogx(A_arr, phifr_mean, "o-", color="#1f77b4", lw=2.0, ms=5, label=r"Freeze-out $\Phi_{\mathrm{fr}}/M_{\mathrm{fr}}$")
    ax.semilogx(A_arr, wlate_mean, "s-", color="#ff7f0e", lw=2.0, ms=5, label=r"Late-burst $W_{\mathrm{late}}$ (real space)")
    ax.semilogx(A_arr, wpk2_mean, "^-", color="#d62728", lw=2.0, ms=5, label=r"Fourier mode $W_{\mathrm{late}}(k R_0 = 2)$")
    # Analytic (A0/3)^(1/5) reference scaled to match freeze-out
    A_th = np.geomspace(0.015, 0.5, 60)
    ax.semilogx(A_th, np.minimum(1.0, 1.20 * (A_th / 3.0) ** 0.2), "k--", lw=1.4, label=r"Analytic $1.20\,(\mathcal{A}_0/3)^{1/5}$")
    ax.axhline(1.0, color="gray", ls=":", lw=1.0)
    ax.set_xlabel(r"Adiabaticity $\mathcal{A}_0 = t_{\mathrm{dyn},0} / t_{\mathrm{eva}}$")
    ax.set_ylabel(r"Dynamical / static-halo potential ratio")
    ax.set_ylim(0.15, 1.12)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=8.0, loc="lower right", frameon=True)
    ax.set_title("(b) Adiabatic-to-Impulsive Transition", fontsize=10.5)

    # Panel C: Extended mass function sigma_M impact on W_late & linear S_Phi^lin
    ax = axes[2]
    with open(os.path.join(DATA_DIR, "linear_evap_suppression.json")) as f:
        lin_data = json.load(f)
    cols_s = {"0.00": "#1f77b4", "0.05": "#2ca02c", "0.10": "#9467bd", "0.20": "#ff7f0e", "0.50": "#d62728"}
    for sig_s, col in cols_s.items():
        rec = lin_data[f"sigma_{sig_s}"]
        ks = np.array([m["k_over_keva"] for m in rec["modes"]])
        ss = np.array([m["S_Phi_lin"] for m in rec["modes"]])
        ax.loglog(ks, ss, "o-", color=col, lw=1.8, ms=4.5, label=rf"$\sigma_M = {sig_s}$ ($b={rec['b_lin_fit']:.2f}$)")
    k_ref = np.geomspace(20.0, 320.0, 50)
    ax.loglog(k_ref, 1.25 * k_ref ** (-1.0 / 3.0), "k--", lw=1.2, label=r"$k^{-1/3}$ (mono)")
    ax.set_xlabel(r"Comoving wavenumber $k / k_{\mathrm{eva}}$")
    ax.set_ylabel(r"Linear evaporation suppression $\mathcal{S}_\Phi^{\mathrm{lin}}(k)$")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.8, loc="lower left", frameon=True)
    ax.set_title("(c) Linear Suppression vs. Mass Spread", fontsize=10.5)

    fig.tight_layout()
    fig.savefig(os.path.join(ASSET_DIR, "fig1_pc3782_cluster_adiabatic_evap.png"), dpi=200)
    fig.savefig(os.path.join(ASSET_DIR, "fig1_pc3782_cluster_adiabatic_evap.svg"))
    plt.close(fig)

    # =========================================================================
    # FIGURE 2: 3D Cosmological PM+Evaporation+GW Results (N=128 Flagship & Convergence)
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.5))

    # Panel A: Nonlinear Density Power Spectrum Delta_delta^2(k) across dynamic range & resolution
    ax = axes[0]
    _, a128_0 = pm_runs["flagship_N128_sig000_m0_s2026"]
    _, a128_1 = pm_runs["flagship_N128_sig000_m1_s2026"]
    _, a128_2 = pm_runs["flagship_N128_sig000_m2_s2026"]
    _, a64_c  = pm_runs["dynrange_N64_ar120_m0_s1001"]
    _, a128_c = pm_runs["conv_N128_Npc64_ar120_m0_s1001"]
    x128 = a128_0["k_over_kNL"]
    m_v = x128 <= 15.5
    ax.loglog(x128[m_v], a128_2["Delta2_dm_evap"][m_v], "k--", lw=1.6, label=r"Linear $(k/k_{\mathrm{NL}})^3$ ($N=128^3$)")
    ax.loglog(x128[m_v], a128_0["Delta2_dm_evap"][m_v], "-", color="#1f77b4", lw=2.2, label=r"Nonlinear dyn. ($N=128^3$, $k_{\mathrm{UV}}/k_{\mathrm{NL}}=15.1$)")
    ax.loglog(x128[m_v], a128_1["Delta2_dm_evap"][m_v], "-.", color="#ff7f0e", lw=1.8, label=r"Frozen-halo control ($N=128^3$)")
    ax.loglog(a64_c["k_over_kNL"][a64_c["k_over_kNL"]<=9.5], a64_c["Delta2_dm_evap"][a64_c["k_over_kNL"]<=9.5],
              "o", color="#2ca02c", ms=3.5, alpha=0.8, label=r"Conv. $N=64^3$ ($k_{\mathrm{UV}}/k_{\mathrm{NL}}=9.0$)")
    ax.loglog(a128_c["k_over_kNL"][a128_c["k_over_kNL"]<=9.5], a128_c["Delta2_dm_evap"][a128_c["k_over_kNL"]<=9.5],
              ":", color="#d62728", lw=1.8, label=r"Conv. $N=128^3$ ($k_{\mathrm{UV}}/k_{\mathrm{NL}}=9.0$)")
    ax.axvline(1.0, color="gray", ls=":", lw=1.0)
    ax.axvline(15.07, color="purple", ls=":", lw=1.0)
    ax.set_xlabel(r"Comoving wavenumber $k / k_{\mathrm{NL}}$")
    ax.set_ylabel(r"Dimensionless density power $\Delta_\delta^2(k)$")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.3, loc="upper left", frameon=True)
    ax.set_title("(a) Nonlinear Clustering Spectrum", fontsize=10.5)

    # Panel B: Flagship N=128 Omega_GW(k): Dynamical vs Frozen-Halo vs Linear & Pre-Evap Matched-Freq
    ax = axes[1]
    ax.loglog(x128[m_v], a128_2["Omega_GW_tot"][m_v], "k--", lw=1.6, label=r"Linear theory ($\sigma_M=0$)")
    ax.loglog(x128[m_v], a128_1["Omega_GW_tot"][m_v], "-.", color="#ff7f0e", lw=2.0, label=r"Frozen-halo control ($\sigma_M=0$)")
    ax.loglog(x128[m_v], a128_0["Omega_GW_tot"][m_v], "-", color="#1f77b4", lw=2.4, label=r"Full dynamical evap. ($\sigma_M=0$)")
    ax.loglog(x128[m_v], a128_0["Omega_GW_pre"][m_v], ":", color="#2ca02c", lw=2.0, label=r"Pre-evap. halo clustering (matched $k$)")
    if "flagship_N128_sig005_m0_s2026" in pm_runs:
        _, a128_s05 = pm_runs["flagship_N128_sig005_m0_s2026"]
        ax.loglog(x128[m_v], a128_s05["Omega_GW_tot"][m_v], "-", color="#d62728", lw=2.0, label=r"Full dynamical ($\sigma_M=0.05$)")
    ax.axvline(1.0, color="gray", ls=":", lw=1.0)
    ax.set_xlabel(r"Comoving wavenumber $k / k_{\mathrm{NL}}$")
    ax.set_ylabel(r"Induced GW spectrum $\Omega_{\mathrm{GW}}(k)$ (sim. norm.)")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.3, loc="lower left", frameon=True)
    ax.set_title("(b) 3D Nonlinear GW Spectrum ($N=128^3$)", fontsize=10.5)

    # Panel C: Monochromatic Relativistic Radiation-Hydrodynamics Shock Damping Audit
    ax = axes[2]
    rh_rows = []
    with open(os.path.join(DATA_DIR, "radhydro_1d_monochromatic_damping.csv")) as f:
        for r in csv.DictReader(f):
            rh_rows.append({k: float(v) for k, v in r.items()})
    for kk, col, mk in [(10.0, "#1f77b4", "o"), (40.0, "#ff7f0e", "s"), (160.0, "#d62728", "^")]:
        sub = [r for r in rh_rows if abs(r["k_over_keva"] - kk) < 0.1]
        dps = [r["delta_pbh"] for r in sub]
        rats = [r["OmegaGW_nl_over_lin"] for r in sub]
        ax.loglog(dps, rats, f"{mk}-", color=col, lw=2.0, ms=5, label=rf"$k / k_{{\mathrm{{eva}}}} = {int(kk)}$")
    ax.axhline(1.0, color="k", ls="--", lw=1.0)
    ax.set_xlabel(r"Peak PBH overdensity contrast $\delta_{\mathrm{PBH}}$")
    ax.set_ylabel(r"Shock-damped ratio $\Omega_{\mathrm{GW}}^{\mathrm{NL}} / \Omega_{\mathrm{GW}}^{\mathrm{lin}}$")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=8.2, loc="lower left", frameon=True)
    ax.set_title("(c) Relativistic Shock Damping (Mono.)", fontsize=10.5)

    fig.tight_layout()
    fig.savefig(os.path.join(ASSET_DIR, "fig2_pc3782_cosmo_gw_and_shock.png"), dpi=200)
    fig.savefig(os.path.join(ASSET_DIR, "fig2_pc3782_cosmo_gw_and_shock.svg"))
    plt.close(fig)

    # Save structured JSON summary of key metrics
    with open(os.path.join(DATA_DIR, "pc3782_master_metrics.json"), "w") as f:
        json.dump({"pm_summary": summary_rows, "paired_comparisons": paired_stats}, f, indent=2)
    print(f"\nSaved figures and master metrics to {ASSET_DIR} and {DATA_DIR}")


if __name__ == "__main__":
    main()
