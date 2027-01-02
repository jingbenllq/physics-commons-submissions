#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PC_DIR="${SCRIPT_DIR}"
PYTHON="${PYTHON:-python3}"
TMP_BIN="/tmp/pc3782_verify_$$"
mkdir -p "${TMP_BIN}"
trap 'rm -rf "${TMP_BIN}"' EXIT

echo "================================================================"
echo "PC-003782 Revision-3 Deterministic Verification Suite"
echo "Root: ${PC_DIR}"
echo "================================================================"

echo "[1/5] Compiling all 4 C++17 solvers (N-body cluster, 3D cosmo PM+GW, 1D & 3D relativistic rad-hydro)..."
g++ -O3 -std=c++17 "${PC_DIR}/scripts/nbody_cluster_evap.cpp" -o "${TMP_BIN}/nbody_cluster_evap" -lm
g++ -O3 -fopenmp -std=c++17 "${PC_DIR}/scripts/pc3782_cosmo_pm_gw.cpp" -o "${TMP_BIN}/pc3782_cosmo_pm_gw" -lm
g++ -O3 -std=c++17 "${PC_DIR}/scripts/pc3782_radhydro_1d.cpp" -o "${TMP_BIN}/pc3782_radhydro_1d" -lm
g++ -O3 -std=c++17 -fopenmp "${PC_DIR}/scripts/pc3782_radhydro_3d.cpp" -o "${TMP_BIN}/pc3782_radhydro_3d" -lm

echo "[2/5] Running exact Kepler adiabatic freeze-out & analytic expanding-halo Duhamel transfer..."
"${TMP_BIN}/nbody_cluster_evap" --kepler
PC3782_TRANSFER_OUT="${TMP_BIN}/expanding_halo_transfer.json" "${PYTHON}" -u "${PC_DIR}/scripts/pc3782_expanding_halo_transfer.py" > "${TMP_BIN}/transfer.log"
tail -n 6 "${TMP_BIN}/transfer.log"

echo "[3/5] Running live 3D PM+GW (mono m0/m1, ext-mass sig=0.05 dt=1.0->0.5, linear m2 quench check) & 3D rad-hydro TT GW smoke tests..."
"${TMP_BIN}/pc3782_cosmo_pm_gw" 32 32 60.0 0.0 0 1001 "${TMP_BIN}/smoke_pm_m0.csv" 1.0
"${TMP_BIN}/pc3782_cosmo_pm_gw" 32 32 60.0 0.0 1 1001 "${TMP_BIN}/smoke_pm_m1.csv" 1.0
"${TMP_BIN}/pc3782_cosmo_pm_gw" 32 32 60.0 0.05 0 1001 "${TMP_BIN}/smoke_pm_s05_dt1.csv" 1.0
"${TMP_BIN}/pc3782_cosmo_pm_gw" 32 32 60.0 0.05 0 1001 "${TMP_BIN}/smoke_pm_s05_dt05.csv" 0.5
"${TMP_BIN}/pc3782_cosmo_pm_gw" 32 32 60.0 0.05 2 1001 "${TMP_BIN}/smoke_pm_s05_m2.csv" 1.0
"${TMP_BIN}/pc3782_radhydro_3d" 16 10.0 0.01 40.0 > "${TMP_BIN}/smoke_rad3d.csv"
cat "${TMP_BIN}/smoke_rad3d.csv"

echo "[4/5] Running quantitative Revision-3 assertions on live outputs & curated datasets..."
PC_DIR="${PC_DIR}" TMP_BIN="${TMP_BIN}" "${PYTHON}" - <<'PY'
import csv, json, math, os

pc = os.environ["PC_DIR"]
tmp = os.environ["TMP_BIN"]

def load_csv(path, skip_comments=False):
    rows = []
    with open(path, "r", encoding="utf-8", newline="") as f:
        lines = [ln for ln in f if not (skip_comments and ln.startswith("#"))]
    for r in csv.DictReader(lines):
        rows.append(r)
    return rows

def assert_json_close(a, b, tol=1e-6, prefix="root"):
    if isinstance(a, dict):
        assert isinstance(b, dict) and set(a.keys()) == set(b.keys()), f"Key mismatch at {prefix}"
        for k in a:
            assert_json_close(a[k], b[k], tol, f"{prefix}.{k}")
    elif isinstance(a, list):
        assert isinstance(b, list) and len(a) == len(b), f"Len mismatch at {prefix}"
        for i, (x, y) in enumerate(zip(a, b)):
            assert_json_close(x, y, tol, f"{prefix}[{i}]")
    elif isinstance(a, (int, float)) and not isinstance(a, bool):
        assert abs(a - b) <= tol * max(1.0, abs(a), abs(b)), f"Float mismatch at {prefix}: {a} vs {b}"
    else:
        assert a == b, f"Value mismatch at {prefix}: {a} vs {b}"

# 1. Live 3D PM smoke check: exact early+late+cross superposition & dyn < static-halo M0 at UV
d0 = load_csv(f"{tmp}/smoke_pm_m0.csv", skip_comments=True)
d1 = load_csv(f"{tmp}/smoke_pm_m1.csv", skip_comments=True)
err = max(
    abs((float(r["Omega_GW_early_fin"]) + float(r["Omega_GW_late_fin"]) + float(r["Omega_GW_cross_fin"])) - float(r["Omega_GW_tot"]))
    / max(float(r["Omega_GW_tot"]), 1e-35)
    for r in d0
)
assert err < 1e-6, f"Live PM superposition residual too large: {err}"
uv0_vals = [float(r["Omega_GW_tot"]) for r in d0 if float(r["k_over_kNL"]) >= 3.0]
uv1_vals = [float(r["Omega_GW_tot"]) for r in d1 if float(r["k_over_kNL"]) >= 3.0]
uv0 = sum(uv0_vals) / len(uv0_vals)
uv1 = sum(uv1_vals) / len(uv1_vals)
assert uv0 < uv1, f"Expected live Omega_dyn ({uv0}) < Omega_staticM0 ({uv1})"

# 1b. Live Revision-3 extended-mass (sigma_M=0.05) dt convergence & quench-free linear m=2 check
s05_1 = load_csv(f"{tmp}/smoke_pm_s05_dt1.csv", skip_comments=True)
s05_2 = load_csv(f"{tmp}/smoke_pm_s05_dt05.csv", skip_comments=True)
s05_m2 = load_csv(f"{tmp}/smoke_pm_s05_m2.csv", skip_comments=True)
max_dt_tot = max(
    abs(float(a["Omega_GW_tot"]) - float(b["Omega_GW_tot"])) / float(b["Omega_GW_tot"])
    for a, b in zip(s05_1, s05_2) if 1.0 <= float(a["k_over_kNL"]) <= 6.0
)
max_dt_early = max(
    abs(float(a["Omega_GW_early_fin"]) - float(b["Omega_GW_early_fin"])) / float(b["Omega_GW_early_fin"])
    for a, b in zip(s05_1, s05_2) if 1.0 <= float(a["k_over_kNL"]) <= 6.0
)
assert max_dt_tot < 0.08, f"Live N=32 sig=0.05 dt=1->0.5 tot drift too large: {max_dt_tot:.4f}"
assert max_dt_early < 0.02, f"Live N=32 sig=0.05 dt=1->0.5 early drift too large: {max_dt_early:.4f}"
max_m2_et = max(
    float(r["Omega_GW_early_fin"]) / max(float(r["Omega_GW_tot"]), 1e-35)
    for r in s05_m2 if 1.0 <= float(r["k_over_kNL"]) <= 6.0
)
assert max_m2_et < 0.01, f"Live linear m=2 sig=0.05 early/tot quench artifact detected: {max_m2_et:.4f}"

# 2. Live 3D rad-hydro TT GW smoke check: calibrated damping at delta=40 vs delta=0.01
r3 = load_csv(f"{tmp}/smoke_rad3d.csv")
r_lin = float(next(r for r in r3 if float(r["delta_pbh"]) < 0.05)["OmGW_3d_nl_over_lin"])
r_hi = float(next(r for r in r3 if float(r["delta_pbh"]) > 30.0)["OmGW_3d_nl_over_lin"])
cal_hi = r_hi / r_lin
assert cal_hi < 0.25, f"Expected strong 3D TT shock damping at delta=40, got cal={cal_hi}"

# 3. Fresh-vs-curated expanding-halo Duhamel transfer equivalence (read-only against data/)
with open(f"{tmp}/expanding_halo_transfer.json", "r", encoding="utf-8") as f:
    tr_fresh = json.load(f)
with open(f"{pc}/data/expanding_halo_transfer.json", "r", encoding="utf-8") as f:
    tr = json.load(f)
assert_json_close(tr_fresh, tr, tol=1e-6, prefix="transfer")
assert "slope_T_GW_formfactor_q0_1_fit" not in tr and "n_UV_dyn_formfactor_predicted" not in tr
assert tr["asymptotic_validity_condition"] == "omega_k * tau_fr >> 1"
assert tr["T_GW_formfactor_q0_1_min"] < 1e-6 and tr["T_GW_formfactor_q0_1_max"] > 5e-4

# 4. Curated Revision-3 master metrics & tables
with open(f"{pc}/data/pc3782_master_metrics.json", "r", encoding="utf-8") as f:
    m = json.load(f)

assert m["pm_summary_count"] == 45, f"Expected 45 retained PM summary rows, got {m['pm_summary_count']}"
assert m["rev3_summary_count"] == 23, f"Expected 23 Rev-3 clean post-snap runs, got {m['rev3_summary_count']}"
assert m["rev3_max_superposition_rel_err"] < 1e-7, f"Rev-3 superposition residual too large: {m['rev3_max_superposition_rel_err']}"
assert abs(tr["b_lin_static_fit"] - 1.0 / 3.0) < 0.01, f"Static Duhamel b_lin mismatch: {tr['b_lin_static_fit']}"
assert tr["slope_T_GW_core_fit"] < -1.50 and tr["n_UV_dyn_core_predicted"] < -0.30
assert "N128_sig0.05" not in m["paired_flagship_N128"] and "N128_sig0.20" not in m["paired_flagship_N128"]

# Time-step convergence checks (Rev-3 N=32 3-level & N=64 2-level + legacy mono N=64 3-level)
dt_rows = load_csv(f"{pc}/data/pc3782_timestep_convergence.csv")
r3_32 = [r for r in dt_rows if r["suite"].startswith("rev3_N32_")]
assert len(r3_32) == 15
assert all(abs(float(r["diff_050_025_pct"])) < 3.0 for r in r3_32), f"Rev-3 N=32 tot dt=0.5->0.25 exceeded 3%"
assert all(0.97 <= float(r["early_ratio_050_025"]) <= 1.01 for r in r3_32), f"Rev-3 N=32 early dt=0.5->0.25 drifted"
r3_64 = [r for r in dt_rows if r["suite"].startswith("rev3_N64_")]
assert len(r3_64) == 18
assert all(abs(float(r["diff_100_050_pct"])) < 15.0 for r in r3_64), f"Rev-3 N=64 tot dt=1->0.5 exceeded 15%"
assert all(0.92 <= float(r["early_ratio_100_050"]) <= 1.02 for r in r3_64), f"Rev-3 N=64 early dt=1->0.5 drifted"
n64_uv = [r for r in dt_rows if r["suite"] == "legacy_N64_a120_m0" and float(r["k_over_kNL"]) >= 4.0]
assert n64_uv and all(abs(float(r["diff_050_025_pct"])) < 7.5 for r in n64_uv), f"legacy dt=0.50->0.25 UV diff exceeded 7.5%: {n64_uv}"

# Flagship N=128 static-halo reconciliation: dyn/statM0 < 1 everywhere & < 0.15 at 15 k_NL
f128 = m["paired_flagship_N128"]["N128_sig0.00"]
for r in f128:
    assert r["dyn_over_staticM0"] < 1.0, f"Expected dyn/staticM0 < 1 at k={r['k_over_kNL']}"
r15 = next(r for r in f128 if abs(r["k_over_kNL"] - 15.0) < 0.1)
assert r15["dyn_over_staticM0"] < 0.15 and r15["dyn_over_lin"] < 2e-3

# Rev-3 N=64 extended-mass: early_fin subdominant (< 1%), static-halo dyn/statM0 < 1 everywhere
for sk in ["N64_sig0.05", "N64_sig0.20"]:
    for r in m["rev3_paired_N64"][sk]:
        assert r["dyn_over_staticM0"] < 1.0, f"Expected {sk} dyn/statM0 < 1 at k={r['k_over_kNL']}"
        assert r["early_over_tot"] < 0.01, f"Expected {sk} Rev-3 early/tot < 0.01 at k={r['k_over_kNL']}, got {r['early_over_tot']}"
        if r["k_over_kNL"] >= 2.5:
            assert r["lin_early_over_tot"] < 0.01, f"Expected {sk} linear early/tot < 0.01 at k={r['k_over_kNL']}"

# 3D TT GW shock damping curated table (N=32, k/k_eva=10, delta=40)
rh3 = load_csv(f"{pc}/data/radhydro_3d_tt_shock_damping.csv")
row32 = next(r for r in rh3 if int(float(r["N"])) == 32 and int(float(r["k_over_keva"])) == 10 and int(float(r["delta_pbh"])) == 40)
assert float(row32["OmGW_3d_cal_nl_over_lin"]) < 0.10 and float(row32["vort_ke_frac"]) > 0.02

# 5. Deliverables check
assert os.path.isfile(f"{pc}/report.md") and os.path.getsize(f"{pc}/report.md") > 0, "Missing report.md"
req = [
    f"{pc}/data/linear_evap_suppression.json",
    f"{pc}/data/cluster_evap_summary.csv",
    f"{pc}/data/expanding_halo_transfer.json",
    f"{pc}/data/cosmo_pm_gw_summary.csv",
    f"{pc}/data/pc3782_timestep_convergence.csv",
    f"{pc}/data/radhydro_1d_monochromatic_damping.csv",
    f"{pc}/data/radhydro_3d_tt_shock_damping.csv",
    f"{pc}/data/pc3782_master_metrics.json",
    f"{pc}/assets/fig1_pc3782_cluster_adiabatic_evap.png",
    f"{pc}/assets/fig1_pc3782_cluster_adiabatic_evap.svg",
    f"{pc}/assets/fig2_pc3782_cosmo_gw_and_shock.png",
    f"{pc}/assets/fig2_pc3782_cosmo_gw_and_shock.svg",
    f"{pc}/assets/fig3_pc3782_rev1_convergence_and_transfer.png",
    f"{pc}/assets/fig3_pc3782_rev1_convergence_and_transfer.svg",
]
for p in req:
    assert os.path.isfile(p) and os.path.getsize(p) > 0, f"Missing or empty deliverable: {p}"

print(f"PASS: Live 3D PM superposition err={err:.2e}, live dyn/statM0={uv0/uv1:.3f}, live 3D TT shock cal={cal_hi:.3f}")
print(f"PASS: Live Rev-3 N=32 sig=0.05 dt=1->0.5 tot_drift={100*max_dt_tot:.2f}%, early_drift={100*max_dt_early:.2f}%, linear m=2 max early/tot={max_m2_et:.4f}")
print(f"PASS: Analytic Duhamel transfer (fresh==curated <1e-6) b_lin={tr['b_lin_static_fit']:.4f}, slope={tr['slope_T_GW_core_fit']:.3f}, n_UV_dyn={tr['n_UV_dyn_core_predicted']:+.3f}, q0=1 range=[{tr['T_GW_formfactor_q0_1_min']:.2e}, {tr['T_GW_formfactor_q0_1_max']:.2e}]")
print(f"PASS: Curated 23 Rev-3 + 45 retained PM runs, max_sup_err={m['rev3_max_superposition_rel_err']:.2e}, N=128 dyn/statM0(15kNL)={r15['dyn_over_staticM0']:.4f}, 3D TT cal={float(row32['OmGW_3d_cal_nl_over_lin']):.4f}")
PY

echo "[5/5] PC-003782 Revision-3 VERIFICATION PASSED (EXIT 0)"
