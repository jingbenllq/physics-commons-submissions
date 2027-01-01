#!/usr/bin/env python3
"""
Balanced 16-worker parallel driver for PC-003782 Module 1B + 1D:
3D Cosmological Poisson-Clustered PBH PM N-body + Coupled Radiation Fluid + Sourced Tensor GW Suite.
Workers 0..7 each get 1 flagship N=128 run; Workers 8..15 share the 30 N=64 multi-seed/mass-spread/dynamic-range runs.
"""
import os
import subprocess

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN = os.environ.get("PC3782_PM_BIN", os.path.join(BASE_DIR, "build", "pc3782_cosmo_pm_gw"))


def build_worker_plan():
    # 8 flagship N=128 runs (1 per worker 0..7)
    big_jobs = [
        # Flagship high-dynamic-range k_UV/k_NL = 15.1 (N=128, Npc=128, a_ratio=260) monochromatic A/B/C
        {"N": 128, "Npc": 128, "a_ratio": 260.0, "sigma_M": 0.00, "mode": 0, "seed": 2026, "name": "flagship_N128_sig000_m0_s2026"},
        {"N": 128, "Npc": 128, "a_ratio": 260.0, "sigma_M": 0.00, "mode": 1, "seed": 2026, "name": "flagship_N128_sig000_m1_s2026"},
        {"N": 128, "Npc": 128, "a_ratio": 260.0, "sigma_M": 0.00, "mode": 2, "seed": 2026, "name": "flagship_N128_sig000_m2_s2026"},
        # Flagship N=128 extended mass function sigma_M = 0.05 & 0.20 (dynamical vs frozen)
        {"N": 128, "Npc": 128, "a_ratio": 260.0, "sigma_M": 0.05, "mode": 0, "seed": 2026, "name": "flagship_N128_sig005_m0_s2026"},
        {"N": 128, "Npc": 128, "a_ratio": 260.0, "sigma_M": 0.05, "mode": 1, "seed": 2026, "name": "flagship_N128_sig005_m1_s2026"},
        {"N": 128, "Npc": 128, "a_ratio": 260.0, "sigma_M": 0.20, "mode": 0, "seed": 2026, "name": "flagship_N128_sig020_m0_s2026"},
        # Direct resolution convergence match vs N=64 at identical Npc=64, a_ratio=120
        {"N": 128, "Npc": 64,  "a_ratio": 120.0, "sigma_M": 0.00, "mode": 0, "seed": 1001, "name": "conv_N128_Npc64_ar120_m0_s1001"},
        {"N": 128, "Npc": 64,  "a_ratio": 120.0, "sigma_M": 0.00, "mode": 1, "seed": 1001, "name": "conv_N128_Npc64_ar120_m1_s1001"},
    ]

    # 30 N=64 runs (balanced across workers 8..15 -> 3-4 runs each)
    small_jobs = []
    # Multi-seed ensemble at k_UV/k_NL = 13.5 (N=64, Npc=96, a_ratio=220)
    for seed in [1001, 1002, 1003]:
        for mode in [0, 1, 2]:
            small_jobs.append({"N": 64, "Npc": 96, "a_ratio": 220.0, "sigma_M": 0.0, "mode": mode, "seed": seed,
                               "name": f"ens_N64_Npc96_sig000_m{mode}_s{seed}"})
    # Extended mass spread at k_UV/k_NL = 13.5 (sigma_M = 0.05, 0.20, 2 seeds x 3 modes)
    for sig in [0.05, 0.20]:
        for seed in [1001, 1002]:
            for mode in [0, 1, 2]:
                small_jobs.append({"N": 64, "Npc": 96, "a_ratio": 220.0, "sigma_M": sig, "mode": mode, "seed": seed,
                                   "name": f"ext_N64_Npc96_sig{int(sig*100):03d}_m{mode}_s{seed}"})
    # Dynamic-range sweep (a_ratio = 30, 60, 120 => k_UV/k_NL = 3.6, 5.7, 9.0)
    for ar in [30.0, 60.0, 120.0]:
        for mode in [0, 1, 2]:
            small_jobs.append({"N": 64, "Npc": 64, "a_ratio": ar, "sigma_M": 0.0, "mode": mode, "seed": 1001,
                               "name": f"dynrange_N64_ar{int(ar)}_m{mode}_s1001"})
    return big_jobs, small_jobs


def main():
    idx = int(os.environ.get("VMPARALLEL_INSTANCE_INDEX", "0"))
    tot = int(os.environ.get("VMPARALLEL_TOTAL_INSTANCES", "1"))
    out_dir = os.environ.get("VMPARALLEL_INSTANCE_DIR", os.path.join(BASE_DIR, "shards", "pm_shards"))
    os.makedirs(out_dir, exist_ok=True)

    big_jobs, small_jobs = build_worker_plan()
    if tot >= 16:
        if idx < len(big_jobs):
            my_jobs = [big_jobs[idx]]
        else:
            s_idx = idx - len(big_jobs)
            s_tot = tot - len(big_jobs)
            my_jobs = [j for i, j in enumerate(small_jobs) if i % s_tot == s_idx]
    else:
        all_jobs = big_jobs + small_jobs
        my_jobs = [j for i, j in enumerate(all_jobs) if i % tot == idx]

    for j in my_jobs:
        out_csv = os.path.join(out_dir, f"{j['name']}.csv")
        cmd = [
            BIN,
            str(j["N"]), str(j["Npc"]), f"{j['a_ratio']:.4f}",
            f"{j['sigma_M']:.4f}", str(j["mode"]), str(j["seed"]), out_csv
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
        print(f"[W{idx:02d}] {proc.stdout.strip()}", flush=True)


if __name__ == "__main__":
    main()
