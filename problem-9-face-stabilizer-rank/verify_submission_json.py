#!/usr/bin/env python3
"""
Build and independently verify the official Problem 9 (rep-face-stabilizer-rank)
submission/decompositions.json file in exact Z[zeta_12] arithmetic.

Schema matches accepted Physics Commons submission #822:
  - Top level: {"decompositions": [...]} for m in [1, 2, 4, 6, 8, 10, 12, 14, 18, 20].
  - m = 1: {"m": 1, "states": [{"shift": "0", "basis": []}, {"shift": "1", "basis": []}]}.
  - Even m = 2k <= 12: {"m": m, "states": [...]} (coefficients found by official checker).
  - Even m = 2k in (14, 18, 20): {"m": m, "states": [...], "coefficients": [[c0,c1,c2,c3], ...]}
    with exact stringified integer Z[zeta_12] coordinates reproducing |F_canon>^{otimes m},
    where |F_canon> = (1, -1 + zeta_12 + zeta_12^2 - zeta_12^3)^T.

Usage:
  py verify_submission_json.py --build   # Generate submission/decompositions.json and verify
  py verify_submission_json.py           # Verify existing submission/decompositions.json
"""

import argparse
import json
import math
import os
import sys
import time
from fractions import Fraction
from math import gcd

import numpy as np

# Reuse exact arithmetic and gluing helpers from verify_problem9.py
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from verify_problem9 import (
    I_U,
    ONE,
    QZ12,
    SQRT3,
    W,
    W2,
    ZERO,
    glue_exact,
    load_base_cubatures,
    zw_mul,
    zw_to_qz12,
)

# Canonical single-qubit unnormalized face state in Z[zeta_12]^2:
#   |F_canon> = (1, (sqrt(3)-1)(1+i)/2) = (1, -1 + z + z^2 - z^3)
# Note: (3 - sqrt(3)) * |F_unit>^{otimes 2} == |F_canon>^{otimes 2} up to phase?
# Verify explicitly in code below!
F_CANON_0 = QZ12(1, 0, 0, 0)
F_CANON_1 = QZ12(-1, 1, 1, -1)
F1_PHASE_UNIT = (QZ12(3) - SQRT3)  # exact scalar check verified in assert below

# Two-qubit stabilizer basis factors (from verify_problem9.py)
F1_COEFF = W2 * (QZ12(-1) + I_U) * Fraction(1, 2)  # for x=1
F2_COEFF = W * (QZ12(-1) - I_U) * Fraction(1, 2)   # for x=2


def _qz12_mul_int4(a, b):
    """Exact product of two length-4 integer tuples in Z[zeta_12] (z^4 - z^2 + 1 = 0)."""
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    p0 = a0 * b0
    p1 = a0 * b1 + a1 * b0
    p2 = a0 * b2 + a1 * b1 + a2 * b0
    p3 = a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0
    p4 = a1 * b3 + a2 * b2 + a3 * b1
    p5 = a2 * b3 + a3 * b2
    p6 = a3 * b3
    return (p0 - p4 - p6, p1 - p5, p2 + p4, p3 + p5)


def _qz12_to_int4(q):
    out = []
    for x in q.c:
        assert x.denominator == 1, f"Non-integer Z[zeta_12] component encountered: {q}"
        out.append(str(x.numerator))
    return out


def _tensor_cub(A, B):
    pts, ws = [], []
    for pa, wa in zip(A["points"], A["weights_zw"]):
        for pb, wb in zip(B["points"], B["weights_zw"]):
            pts.append(tuple(pa) + tuple(pb))
            ws.append(zw_mul(wa, wb))
    d = A["denom"] * B["denom"]
    g = d
    for a, b in ws:
        g = gcd(g, gcd(abs(a), abs(b)))
    return {
        "k": A["k"] + B["k"],
        "m": A["m"] + B["m"],
        "rank": len(pts),
        "denom": d // g,
        "points": pts,
        "weights_zw": [(a // g, b // g) for a, b in ws],
    }


def _check_canonical_scaling():
    """Verify exact identity (3 - sqrt(3)) * |F_unit>^{otimes 2} == |F_canon>^{otimes 2}."""
    inv_sqrt3 = SQRT3 * Fraction(1, 3)
    F2_unit = [
        (ONE + inv_sqrt3) * Fraction(1, 2),
        (ONE + I_U) * inv_sqrt3 * Fraction(1, 2),
        (ONE + I_U) * inv_sqrt3 * Fraction(1, 2),
        I_U * (ONE - inv_sqrt3) * Fraction(1, 2),
    ]
    F2_canon = [
        F_CANON_0 * F_CANON_0,
        F_CANON_0 * F_CANON_1,
        F_CANON_1 * F_CANON_0,
        F_CANON_1 * F_CANON_1,
    ]
    # Note: (3 - sqrt(3)) * (1 + 1/sqrt(3)) / 2 = (3 - sqrt(3) + sqrt(3) - 1) / 2 = 1!
    for u, c in zip(F2_unit, F2_canon):
        assert F1_PHASE_UNIT * u == c, f"Scaling mismatch: {F1_PHASE_UNIT * u} != {c}"


def cubature_to_entry(m, pts, ws, denom, include_coeffs):
    k = m // 2
    assert m == 2 * k
    states = []
    coeffs = []
    scale_k = ONE
    for _ in range(k):
        scale_k = scale_k * F1_PHASE_UNIT

    for pt, (a, b) in zip(pts, ws):
        basis = []
        d_list = []
        Q_list = []
        n1 = 0
        n2 = 0
        for j, digit in enumerate(pt):
            pos = 2 * j
            if digit == 0:
                chars = ["0"] * m
                chars[pos] = "1"
                chars[pos + 1] = "1"
                basis.append("".join(chars))
                d_list.append(1)
            elif digit == 1:
                idx = len(basis)
                c0 = ["0"] * m
                c0[pos] = "1"
                c1 = ["0"] * m
                c1[pos + 1] = "1"
                basis.append("".join(c0))
                basis.append("".join(c1))
                d_list.extend([0, 0])
                Q_list.append([idx, idx + 1])
                n1 += 1
            elif digit == 2:
                idx = len(basis)
                c0 = ["0"] * m
                c0[pos] = "1"
                c1 = ["0"] * m
                c1[pos + 1] = "1"
                basis.append("".join(c0))
                basis.append("".join(c1))
                d_list.extend([1, 1])
                Q_list.append([idx, idx + 1])
                n2 += 1
            else:
                raise ValueError(f"Invalid digit {digit}")

        st = {"shift": "0" * m, "basis": basis}
        if any(v != 0 for v in d_list):
            st["d"] = d_list
        if Q_list:
            st["Q"] = Q_list
        states.append(st)

        # Compute exact Z[zeta_12] coefficient always (for assertion on all even m)
        c_val = scale_k * zw_to_qz12(a, b, denom)
        for _ in range(n1):
            c_val = c_val * F1_COEFF
        for _ in range(n2):
            c_val = c_val * F2_COEFF
        c_int4 = _qz12_to_int4(c_val)  # asserts denominator == 1!
        coeffs.append(c_int4)

    entry = {"m": m, "states": states}
    if include_coeffs:
        entry["coefficients"] = coeffs
    return entry, coeffs


def build_submission_json(out_path):
    _check_canonical_scaling()
    base = load_base_cubatures()
    C1 = base["C1"]
    M5 = base["M5"]
    M2 = base["M2"]

    # m=14 (k=7, r=45): M5 x M2
    M7 = _tensor_cub(M5, M2)
    assert M7["rank"] == 45

    # m=18 (k=9, r=120): C1(leg 3) -- M5(leg 0), pi=(0,1,2)
    p18, w18, d18 = glue_exact(C1["points"], C1["weights_zw"], C1["denom"], 3,
                               M5["points"], M5["weights_zw"], M5["denom"], 0, (0, 1, 2))
    assert len(p18) == 120

    # m=20 (k=10, r=189): C1(leg 3) -- C1(leg 3), pi=(1,2,0)
    p20, w20, d20 = glue_exact(C1["points"], C1["weights_zw"], C1["denom"], 3,
                               C1["points"], C1["weights_zw"], C1["denom"], 3, (1, 2, 0))
    assert len(p20) == 189

    decomps = [
        {"m": 1, "states": [{"shift": "0", "basis": []}, {"shift": "1", "basis": []}]}
    ]
    all_coeffs = {}

    specs = [
        (2,  base["M1"]["points"], base["M1"]["weights_zw"], base["M1"]["denom"], False),
        (4,  base["M2"]["points"], base["M2"]["weights_zw"], base["M2"]["denom"], False),
        (6,  base["M3"]["points"], base["M3"]["weights_zw"], base["M3"]["denom"], False),
        (8,  base["M4"]["points"], base["M4"]["weights_zw"], base["M4"]["denom"], False),
        (10, base["M5"]["points"], base["M5"]["weights_zw"], base["M5"]["denom"], False),
        (12, base["C1"]["points"], base["C1"]["weights_zw"], base["C1"]["denom"], False),
        (14, M7["points"],         M7["weights_zw"],         M7["denom"],         True),
        (18, p18,                  w18,                      d18,                 True),
        (20, p20,                  w20,                      d20,                 True),
    ]
    for m, pts, ws, denom, inc in specs:
        entry, c_list = cubature_to_entry(m, pts, ws, denom, include_coeffs=inc)
        decomps.append(entry)
        all_coeffs[m] = c_list

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump({"decompositions": decomps}, f, separators=(",", ":"))
    return all_coeffs


def _verify_entry_exact_int64(entry, coeffs_str):
    """
    Reconstruct ALL 2^m computational-basis amplitudes of sum_i c_i |state_i>
    in exact int64 Z[zeta_12] arithmetic (with strict overflow guard) and check
    equality against |F_canon>^{otimes m}.
    """
    m = entry["m"]
    states = entry["states"]
    assert len(states) == len(coeffs_str)
    dim = 1 << m

    # Build exact target |F_canon>^{otimes m} as int64 (dim, 4) array
    f0 = (1, 0, 0, 0)
    f1 = (-1, 1, 1, -1)
    target = np.zeros((1, 4), dtype=np.int64)
    target[0] = f0
    for _ in range(m):
        new_t = np.empty((target.shape[0] * 2, 4), dtype=np.int64)
        # multiply each row by f0 = (1,0,0,0) and f1 = (-1,1,1,-1)
        new_t[0::2] = target
        a0, a1, a2, a3 = target[:, 0], target[:, 1], target[:, 2], target[:, 3]
        # f1 = (-1, 1, 1, -1)
        # p0 = -a0
        # p1 = a0 - a1
        # p2 = a0 + a1 - a2
        # p3 = -a0 + a1 + a2 - a3
        # p4 = -a1 + a2 + a3
        # p5 = -a2 + a3
        # p6 = -a3
        p0 = -a0
        p1 = a0 - a1
        p2 = a0 + a1 - a2
        p3 = -a0 + a1 + a2 - a3
        p4 = -a1 + a2 + a3
        p5 = -a2 + a3
        p6 = -a3
        new_t[1::2, 0] = p0 - p4 - p6
        new_t[1::2, 1] = p1 - p5
        new_t[1::2, 2] = p2 + p4
        new_t[1::2, 3] = p3 + p5
        target = new_t

    # Overflow guard for target and coefficients
    max_coeff = max(abs(int(v)) for cf in coeffs_str for v in cf)
    max_target = int(np.max(np.abs(target)))
    # Each term contributes at most 2 * max_coeff per component to any amplitude
    assert max_coeff * len(states) * 4 < (1 << 60), f"int64 coeff overflow risk at m={m}: {max_coeff}"
    assert max_target < (1 << 58), f"int64 target overflow risk at m={m}: {max_target}"

    acc = np.zeros((dim, 4), dtype=np.int64)
    # Precompute multiplication by i = z^3 on (a0, a1, a2, a3):
    # (-a1 - a3, -a2, a1, a0 + a2)
    for st, cf in zip(states, coeffs_str):
        shift = int(st["shift"], 2)
        basis = [int(b, 2) for b in st["basis"]]
        d = st.get("d", [0] * len(basis))
        Q = st.get("Q", [])
        k_st = len(basis)
        n_amp = 1 << k_st

        # Validate basis lengths and ranges
        assert len(st["shift"]) == m
        for b in st["basis"]:
            assert len(b) == m
        assert len(d) == k_st

        c0, c1, c2, c3 = (int(cf[0]), int(cf[1]), int(cf[2]), int(cf[3]))
        # Powers of i times c: 0->c, 1->i*c, 2->-c, 3->-i*c
        ci0 = (-c1 - c3, -c2, c1, c0 + c2)
        phases_lut = np.array([
            [c0, c1, c2, c3],
            [ci0[0], ci0[1], ci0[2], ci0[3]],
            [-c0, -c1, -c2, -c3],
            [-ci0[0], -ci0[1], -ci0[2], -ci0[3]],
        ], dtype=np.int64)

        # Build index & phase array across all 2^k_st basis combinations
        idx = np.full(n_amp, shift, dtype=np.int64)
        ph = np.zeros(n_amp, dtype=np.int64)
        if k_st > 0:
            u = np.arange(n_amp, dtype=np.int64)
            # Incrementally fold linear terms
            for j in range(k_st):
                bit_j = (u >> j) & 1
                idx ^= bit_j * basis[j]
                dj = d[j] % 4
                if dj:
                    ph += dj * bit_j
            for a, b in Q:
                ba = (u >> a) & 1
                bb = (u >> b) & 1
                ph += 2 * (ba & bb)
            ph &= 3
        acc[idx] += phases_lut[ph]

    bad = int(np.count_nonzero(np.any(acc != target, axis=1)))
    return bad, dim, max_coeff


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--build", action="store_true", help="Build submission/decompositions.json before verifying")
    args = parser.parse_args()

    t0 = time.time()
    out_path = os.path.join(HERE, "submission", "decompositions.json")
    print("=" * 78)
    print("PROBLEM 9 OFFICIAL SUBMISSION/DECOMPOSITIONS.JSON EXACT Z[zeta_12] VERIFIER")
    print("=" * 78)

    _check_canonical_scaling()
    print("[PASS] Canonical identity (3 - sqrt(3)) * |F_unit>^{otimes 2} == |F_canon>^{otimes 2} verified exactly.")

    derived_coeffs = None
    if args.build:
        derived_coeffs = build_submission_json(out_path)
        sz = os.path.getsize(out_path)
        print(f"[BUILT] Wrote {out_path} ({sz:,d} bytes).")

    with open(out_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    assert "decompositions" in data and isinstance(data["decompositions"], list)
    for entry in data["decompositions"]:
        m = entry["m"]
        r = len(entry["states"])
        if m == 1:
            assert r == 2
            print(f"  [PASS] m= 1: rank=  2 (|0> + (-1+z+z^2-z^3)|1>, checker supplies coefficients)")
            continue
        if "coefficients" in entry:
            coeffs_use = entry["coefficients"]
            tag = "submitted Z[z12] coeffs"
        else:
            assert derived_coeffs is not None and m in derived_coeffs, (
                f"m={m} omits coefficients; re-run with --build to cross-check implied coefficients."
            )
            coeffs_use = derived_coeffs[m]
            tag = "checker-auto (cross-checked Z[z12])"
        # Ensure strict JSON schema compliance: strings of integers, length 4
        for cf in coeffs_use:
            assert isinstance(cf, list) and len(cf) == 4 and all(isinstance(v, str) for v in cf)
            for v in cf:
                int(v)  # pure integer check

        bad, dim, max_c = _verify_entry_exact_int64(entry, coeffs_use)
        assert bad == 0, f"m={m} failed exact Z[zeta_12] check with {bad}/{dim} bad amplitudes!"
        exp_val = math.log2(r) / m
        print(f"  [PASS] m={m:2d}: rank={r:3d} | Z[z12] {bad}/{dim:7d} bad | max|c|={max_c:6d} | log2(r)/m={exp_val:.6f} | {tag}")

    print(f"\nALL SUBMISSION JSON EXACT CHECKS PASSED (0 errors) in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
