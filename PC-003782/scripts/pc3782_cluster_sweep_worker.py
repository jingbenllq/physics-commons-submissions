#!/usr/bin/env python3
"""
Parallel worker script for PC-003782 Module 1A:
Direct 3D N-body virialized PBH cluster evaporation sweep across adiabaticity A_0
and mass spread sigma_M, comparing Full Dynamical vs Frozen-Position (Static-Halo) evolution.
"""
import csv
import json
import math
import os
import subprocess
import numpy as np

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN = os.environ.get("PC3782_NBODY_BIN", os.path.join(BASE_DIR, "build", "nbody_cluster_evap"))


def build_jobs():
    jobs = []
    # Main adiabaticity sweep for monochromatic PBHs (sigma_M = 0)
    A_grid = [0.015, 0.03, 0.06, 0.10, 0.20, 0.40, 0.80, 1.50, 3.0, 6.0, 15.0, 50.0]
    for A0 in A_grid:
        for seed in [101, 202]:
            jobs.append({"N": 512, "A0": A0, "sigma_M": 0.0, "frozen": 0, "seed": seed, "tag": "mono_dyn"})
        jobs.append({"N": 512, "A0": A0, "sigma_M": 0.0, "frozen": 1, "seed": 101, "tag": "mono_frozen"})

    # Extended mass spread sweep at representative A_0 = 0.05, 0.20, 1.0, 5.0
    for sig in [0.05, 0.20, 0.50]:
        for A0 in [0.05, 0.20, 1.0, 5.0]:
            jobs.append({"N": 512, "A0": A0, "sigma_M": sig, "frozen": 0, "seed": 101, "tag": f"ext_dyn_{sig:.2f}"})
            jobs.append({"N": 512, "A0": A0, "sigma_M": sig, "frozen": 1, "seed": 101, "tag": f"ext_froz_{sig:.2f}"})

    # Resolution convergence check at N = 1024 for A0 = 0.03, 0.20, 3.0 (mono)
    for A0 in [0.03, 0.20, 3.0]:
        jobs.append({"N": 1024, "A0": A0, "sigma_M": 0.0, "frozen": 0, "seed": 303, "tag": "conv_N1024"})
    return jobs


def parse_output(text):
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    meta = {}
    rows = []
    header = None
    for ln in lines:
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
    return meta, rows


def analyze_trajectory(job, meta, rows):
    t = np.array([r["t_over_teva"] for r in rows])
    M = np.array([r["M_frac"] for r in rows])
    R = np.array([r["R_half_ratio"] for r in rows])
    Phi = np.array([r["Phi_rms_ratio"] for r in rows])
    Phi_c = np.array([r["Phi_cen_ratio"] for r in rows])
    Pk1 = np.array([r["Pk1_ratio"] for r in rows])
    Pk2 = np.array([r["Pk2_ratio"] for r in rows])
    Pk4 = np.array([r["Pk4_ratio"] for r in rows])
    vir = np.array([r["virial_ratio"] for r in rows])

    # Fit effective scaling exponent alpha in Phi_rms ~ M^alpha over M in [0.35, 0.90]
    mask = (M >= 0.35) & (M <= 0.92) & (Phi > 1e-12)
    if np.sum(mask) >= 4:
        alpha_phi = float(np.polyfit(np.log(M[mask]), np.log(Phi[mask]), 1)[0])
        beta_R = float(np.polyfit(np.log(M[mask]), np.log(R[mask]), 1)[0])
    else:
        alpha_phi, beta_R = float("nan"), float("nan")

    # Values at M = 0.50 (half-mass remaining)
    idx_half = int(np.argmin(np.abs(M - 0.50)))
    # Values at theoretical freeze-out tau_fr = min(0.95, (A0/3)^(3/5)) for sigma_M == 0
    A0 = job["A0"]
    tau_fr = min(0.95, (A0 / 3.0) ** 0.6)
    t_fr = 1.0 - tau_fr
    idx_fr = int(np.argmin(np.abs(t - t_fr)))

    # Compute time-averaged / Poltergeist-relevant potential-squared integral:
    # In sudden/fast evaporation, radiated acoustic kick scales with Phi(t_fr) or integral of |dPhi/dt|^2
    # Also measure effective suppression ratio S_dyn_over_static = Phi_rms(t_fr) / M(t_fr)
    # (since static halo has Phi_static(t) = M(t) exactly!)
    M_fr = float(M[idx_fr])
    Phi_fr = float(Phi[idx_fr])
    R_fr = float(R[idx_fr])
    S_dyn_over_static_fr = Phi_fr / max(M_fr, 1e-12)

    # Also compute impulse-weighted potential squared: I_imp = int_0^end (dM/dt)^2 * (Phi/M)^2 dt / int (dM/dt)^2 dt
    # Actually better: Poltergeist radiation kick is proportional to int_0^end |d(delta_r_source)/dt| ~ int Gamma * Phi(t) dt
    # Specifically, the radiation energy injected at time t carries local potential Phi(t), so the
    # evaporation-weighted effective potential is <Phi>_evap = int (-dM/dt) * Phi(t) dt / int (-dM/dt) * Phi_static(t) dt!
    # Check: for static halo Phi_static(t) = M(t), int_0^1 (-dM/dt) M(t) dt = 1/2.
    # For pure adiabatic Phi(t) = M(t)^2, int_0^1 (-dM/dt) M(t)^2 dt = 1/3 (wait: that's total integral!).
    # Better: what enters high-k Poltergeist resonance at t -> t_eva (last e-fold of evaporation where
    # acoustic period 1/(c_s k) << t_eva) is Phi(t) evaluated near tau ~ tau_fr or weighted by the Hawking burst!
    # Let's record BOTH:
    #   (1) Phi_fr / M_fr (exact freeze-out suppression vs static halo),
    #   (2) Phi_rms at M = 0.50 and M = 0.25,
    #   (3) Fourier mode sqrt(Pk1), sqrt(Pk2), sqrt(Pk4) at M = 0.50 and at tau_fr (normalized by M),
    #   (4) Full radiation-injection-weighted potential ratio W_evap = int (-dM) Phi / int (-dM) M,
    #   (5) Late-burst weighted (M < 0.5) potential ratio W_late = int_{M<0.5} (-dM) Phi / int_{M<0.5} (-dM) M.
    dM = -np.diff(M)
    M_mid = 0.5 * (M[:-1] + M[1:])
    Phi_mid = 0.5 * (Phi[:-1] + Phi[1:])
    Pk1_mid = 0.5 * (np.sqrt(np.maximum(Pk1[:-1], 0.0)) + np.sqrt(np.maximum(Pk1[1:], 0.0)))
    Pk2_mid = 0.5 * (np.sqrt(np.maximum(Pk2[:-1], 0.0)) + np.sqrt(np.maximum(Pk2[1:], 0.0)))
    W_evap = float(np.sum(dM * Phi_mid) / max(np.sum(dM * M_mid), 1e-12))
    W_pk1 = float(np.sum(dM * Pk1_mid) / max(np.sum(dM * M_mid), 1e-12))
    W_pk2 = float(np.sum(dM * Pk2_mid) / max(np.sum(dM * M_mid), 1e-12))
    late = M_mid < 0.5
    if np.any(late) and np.sum(dM[late] * M_mid[late]) > 1e-12:
        W_late = float(np.sum(dM[late] * Phi_mid[late]) / np.sum(dM[late] * M_mid[late]))
        W_late_pk1 = float(np.sum(dM[late] * Pk1_mid[late]) / np.sum(dM[late] * M_mid[late]))
        W_late_pk2 = float(np.sum(dM[late] * Pk2_mid[late]) / np.sum(dM[late] * M_mid[late]))
    else:
        W_late = W_evap
        W_late_pk1 = W_pk1
        W_late_pk2 = W_pk2

    return {
        **job,
        "t_dyn0": meta.get("t_dyn0", float("nan")),
        "t_eva0": meta.get("t_eva0", float("nan")),
        "alpha_phi_M": alpha_phi,
        "beta_R_M": beta_R,
        "M_at_half": float(M[idx_half]),
        "R_at_half": float(R[idx_half]),
        "Phi_at_half": float(Phi[idx_half]),
        "Phi_c_at_half": float(Phi_c[idx_half]),
        "sqrtPk1_at_half": float(math.sqrt(max(Pk1[idx_half], 0.0))),
        "sqrtPk2_at_half": float(math.sqrt(max(Pk2[idx_half], 0.0))),
        "tau_fr_theory": float(tau_fr),
        "M_at_fr": M_fr,
        "R_at_fr": R_fr,
        "Phi_at_fr": Phi_fr,
        "Phi_over_M_at_fr": S_dyn_over_static_fr,
        "sqrtPk1_over_M_at_fr": float(math.sqrt(max(Pk1[idx_fr], 0.0)) / max(M_fr, 1e-12)),
        "sqrtPk2_over_M_at_fr": float(math.sqrt(max(Pk2[idx_fr], 0.0)) / max(M_fr, 1e-12)),
        "W_evap_ratio": W_evap,
        "W_late_ratio": W_late,
        "W_pk1_ratio": W_pk1,
        "W_pk2_ratio": W_pk2,
        "W_late_pk1_ratio": W_late_pk1,
        "W_late_pk2_ratio": W_late_pk2,
        "virial_at_half": float(vir[idx_half]),
        "trajectory": rows[::2],  # compact subsample for plotting
    }


def main():
    idx = int(os.environ.get("VMPARALLEL_INSTANCE_INDEX", "0"))
    tot = int(os.environ.get("VMPARALLEL_TOTAL_INSTANCES", "1"))
    out_dir = os.environ.get("VMPARALLEL_INSTANCE_DIR", os.path.join(BASE_DIR, "shards", "cluster_shards"))
    os.makedirs(out_dir, exist_ok=True)

    jobs = build_jobs()
    my_jobs = [j for i, j in enumerate(jobs) if i % tot == idx]
    results = []
    for j in my_jobs:
        cmd = [BIN, str(j["N"]), f"{j['A0']:.6g}", f"{j['sigma_M']:.4f}", str(j["frozen"]), str(j["seed"])]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
        meta, rows = parse_output(proc.stdout)
        results.append(analyze_trajectory(j, meta, rows))

    out_file = os.path.join(out_dir, f"cluster_shard_{idx:03d}.json")
    with open(out_file, "w") as f:
        json.dump(results, f)
    print(f"Worker {idx}/{tot}: completed {len(results)} cluster runs -> {out_file}")


if __name__ == "__main__":
    main()
