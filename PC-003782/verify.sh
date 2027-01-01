#!/usr/bin/env bash
set -euo pipefail

BUNDLE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "${TMP_DIR}"' EXIT

echo "================================================================"
echo "PC-003782 Portable Deterministic Verification Suite"
echo "================================================================"

echo "[1/4] Compiling C++ solvers (N-body cluster, 3D cosmological PM+GW, 1D relativistic rad-hydro)..."
g++ -O3 -std=c++17 "${BUNDLE_DIR}/scripts/nbody_cluster_evap.cpp" -o "${TMP_DIR}/nbody_cluster_evap" -lm
g++ -O3 -std=c++17 "${BUNDLE_DIR}/scripts/pc3782_cosmo_pm_gw.cpp" -o "${TMP_DIR}/pc3782_cosmo_pm_gw" -lm
g++ -O3 -std=c++17 "${BUNDLE_DIR}/scripts/pc3782_radhydro_1d.cpp" -o "${TMP_DIR}/pc3782_radhydro_1d" -lm

echo "[2/4] Verifying exact Kepler adiabatic invariant M(t)r(t) = const & freeze-out law..."
"${TMP_DIR}/nbody_cluster_evap" --kepler

echo "[3/4] Running live smoke regressions (N=32 cosmological PM + N=256 cluster run)..."
"${TMP_DIR}/pc3782_cosmo_pm_gw" 32 32 60.0 0.0 0 1001 "${TMP_DIR}/verify_smoke_pm.csv"
"${TMP_DIR}/nbody_cluster_evap" 256 0.03 0.0 0 101 > "${TMP_DIR}/verify_smoke_cluster.csv"
head -n 6 "${TMP_DIR}/verify_smoke_cluster.csv"

echo "[4/4] Checking curated datasets, metrics, & publication figures..."
PYTHONDONTWRITEBYTECODE=1 BUNDLE_DIR="${BUNDLE_DIR}" TMP_DIR="${TMP_DIR}" python3 -B - <<'PY'
import json, os
pc = os.environ["BUNDLE_DIR"]
tmp = os.environ["TMP_DIR"]

assert os.path.getsize(f"{tmp}/verify_smoke_pm.csv") > 100, "Empty live PM smoke CSV"
assert os.path.getsize(f"{tmp}/verify_smoke_cluster.csv") > 100, "Empty live cluster smoke CSV"

with open(f"{pc}/data/pc3782_master_metrics.json") as f:
    m = json.load(f)
flag = m["paired_comparisons"]["Flagship N=128 mono (kUV/kNL=15.1)"]
row10 = [r for r in flag if abs(r["k_over_kNL"] - 10.0) < 1e-6][0]
assert row10["dyn_over_lin"] < 1e-3, f"Unexpected dyn_over_lin at 10 k_NL: {row10['dyn_over_lin']}"
assert row10["dyn_over_froz"] > 1.5, f"Unexpected dyn_over_froz at 10 k_NL: {row10['dyn_over_froz']}"

req = [
    "README.md",
    "report.md",
    "ISSUE_DRAFT_PC-003782.md",
    "submission/README.md",
    "submission/manifest.json",
    "data/linear_evap_suppression.json",
    "data/cluster_evap_summary.csv",
    "data/radhydro_1d_monochromatic_damping.csv",
    "data/cosmo_pm_gw_summary.csv",
    "data/flagship_N128_sig000_m0_s2026.csv",
    "data/pc3782_master_metrics.json",
    "assets/fig1_pc3782_cluster_adiabatic_evap.png",
    "assets/fig1_pc3782_cluster_adiabatic_evap.svg",
    "assets/fig2_pc3782_cosmo_gw_and_shock.png",
    "assets/fig2_pc3782_cosmo_gw_and_shock.svg",
]
for r in req:
    p = os.path.join(pc, r)
    assert os.path.isfile(p) and os.path.getsize(p) > 0, f"Missing or empty deliverable: {r}"

print(f"PASS: Flagship N=128^3 mono (10 k_NL) dyn/lin={row10['dyn_over_lin']:.4e}, dyn/froz={row10['dyn_over_froz']:.3f}x")
print(f"PASS: All {len(req)} required deliverables verified non-empty.")
PY

echo "================================================================"
echo "PC-003782 VERIFICATION PASSED (EXIT 0)"
echo "================================================================"
