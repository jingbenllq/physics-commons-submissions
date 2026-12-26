#!/usr/bin/env python3
"""
Standalone Exact Arithmetic Verifier & Certificate Generator for OpenRSI Physics Commons
Problem 9 (rep-face-stabilizer-rank): Face-State Stabilizer Rank & Asymptotic Record.

Verifies from first principles using ZERO floating-point arithmetic in any proof step:
  1. Exact Q(zeta_12) identity lifting any mu_3^k cubature (M_k c = e_0 over Z[omega])
     to an explicit 2k-qubit stabilizer decomposition of |F>^{otimes 2k} (Bloch (1,1,1)/sqrt(3)).
  2. Full-amplitude exact Q(zeta_12)^{2^m} verification for m = 2, 4, 6, 8, 10 (M_5, r=15),
     and m = 12 (classes C0, C1, C2, each r=24, checking all 4,096 amplitudes each).
  3. Exact Z[omega] verification of glued finite cubatures:
       - m = 18 (k=9,  r=120,    all 512 rows)
       - m = 20 (k=10, r=189,    all 1,024 rows)
       - m = 28 (k=14, r=1,494,  all 16,384 rows)
       - m = 36 (k=18, r=11,835, all 262,144 rows via exact split-Kronecker integer arithmetic)
  4. Direct extraction of the 3x3 cross-block transfer matrix T_cross from the verified
     11,835-term m=36 unit cell, pure-integer proof that rho(T_cross P) < 3945,
     50-digit evaluation of gamma_F <= log2(rho)/32 = 0.37330103423467218..., and
     exact finite rank table for m = 32t + 4 (t = 1..10) vs prior 3 * 3945^t.

Usage:
  python3 verify_problem9.py [--write-certs]
"""

import argparse
import json
import math
import os
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd

# ==============================================================================
# PART 1: EXACT CYCLOTOMIC FIELD Q(zeta_12) ARITHMETIC
# z = exp(i*pi/6), minimal polynomial z^4 - z^2 + 1 = 0
# ==============================================================================

class QZ12:
    __slots__ = ("c",)

    def __init__(self, c0=0, c1=0, c2=0, c3=0):
        self.c = (Fraction(c0), Fraction(c1), Fraction(c2), Fraction(c3))

    def __add__(self, o):
        if not isinstance(o, QZ12):
            o = QZ12(o)
        return QZ12(*(a + b for a, b in zip(self.c, o.c)))

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        if not isinstance(o, QZ12):
            o = QZ12(o)
        return QZ12(*(a - b for a, b in zip(self.c, o.c)))

    def __neg__(self):
        return QZ12(*(-a for a in self.c))

    def __mul__(self, o):
        if not isinstance(o, QZ12):
            o = QZ12(o)
        a0, a1, a2, a3 = self.c
        b0, b1, b2, b3 = o.c
        p0 = a0 * b0
        p1 = a0 * b1 + a1 * b0
        p2 = a0 * b2 + a1 * b1 + a2 * b0
        p3 = a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0
        p4 = a1 * b3 + a2 * b2 + a3 * b1
        p5 = a2 * b3 + a3 * b2
        p6 = a3 * b3
        return QZ12(p0 - p4 - p6, p1 - p5, p2 + p4, p3 + p5)

    def __rmul__(self, o):
        return self.__mul__(o)

    def conj(self):
        a0, a1, a2, a3 = self.c
        return QZ12(a0 + a2, a1, -a2, -a1 - a3)

    def is_zero(self):
        return all(x == 0 for x in self.c)

    def __eq__(self, o):
        if not isinstance(o, QZ12):
            o = QZ12(o)
        return self.c == o.c

    def __repr__(self):
        return f"QZ12({', '.join(str(x) for x in self.c)})"


ZERO = QZ12(0)
ONE = QZ12(1)
Z12 = QZ12(0, 1, 0, 0)        # zeta_12 = exp(i*pi/6)
I_U = QZ12(0, 0, 0, 1)        # i = zeta_12^3
W = QZ12(-1, 0, 1, 0)         # omega = exp(2i*pi/3) = zeta_12^4 = z^2 - 1
W2 = QZ12(0, 0, -1, 0)        # omega^2 = zeta_12^8 = -z^2
SQRT3 = QZ12(0, 2, 0, -1)     # sqrt(3) = 2z - z^3


def zw_to_qz12(a, b, denom):
    """Map (a + b*omega) / denom into exact Q(zeta_12)."""
    return (QZ12(a) + QZ12(b) * W) * Fraction(1, denom)


def verify_two_qubit_lift():
    """Prove exact Q(zeta_12) two-qubit stabilizer basis lift for |F>^{otimes 2}."""
    assert SQRT3 * SQRT3 == QZ12(3)
    assert W * W == W2 and W * W2 == ONE and (ONE + W + W2).is_zero()
    assert I_U * I_U == QZ12(-1)

    # Canonical unit-norm |F>^{otimes 2} in Q(zeta_12)^4 with single-qubit Bloch vector (1,1,1)/sqrt(3):
    # |F><F| = (I + (X+Y+Z)/sqrt(3))/2  =>  |F>^{otimes 2} = (1/2)[1+1/sqrt(3), (1+i)/sqrt(3), (1+i)/sqrt(3), i(1-1/sqrt(3))]
    inv_sqrt3 = SQRT3 * Fraction(1, 3)
    F2 = [
        (ONE + inv_sqrt3) * Fraction(1, 2),
        (ONE + I_U) * inv_sqrt3 * Fraction(1, 2),
        (ONE + I_U) * inv_sqrt3 * Fraction(1, 2),
        I_U * (ONE - inv_sqrt3) * Fraction(1, 2),
    ]
    # Exact normalization & rank-1 factorization & Bloch vector checks
    assert sum((x * x.conj() for x in F2), ZERO) == ONE
    assert (F2[0] * F2[3] - F2[1] * F2[2]).is_zero()
    assert F2[1] == F2[2]

    # Check exact single-qubit Bloch expectations <F^2 | P otimes I | F^2> == 1/sqrt(3) for P in {X, Y, Z}
    def exp_P1(vec, P):
        # P is 2x2 list of QZ12
        out = [ZERO] * 4
        for a in range(2):
            for b in range(2):
                for c in range(2):
                    out[2 * a + c] = out[2 * a + c] + P[a][b] * vec[2 * b + c]
        return sum((vec[i].conj() * out[i] for i in range(4)), ZERO)

    X2 = [[ZERO, ONE], [ONE, ZERO]]
    Y2 = [[ZERO, -I_U], [I_U, ZERO]]
    Z2 = [[ONE, ZERO], [ZERO, QZ12(-1)]]
    for nm, P in [("X", X2), ("Y", Y2), ("Z", Z2)]:
        assert exp_P1(F2, P) == inv_sqrt3, f"Bloch {nm} mismatch!"

    # Three two-qubit stabilizer states (norm^2 = 2 in Q(zeta_12)^4, so |E_x>/sqrt(2) is unit stabilizer):
    #   |E_0> = (1, 0, 0, i)                         stabilized by <ZZ, XY>
    #   |E_1> = w^2 * (-1+i)/2 * (1, 1, 1, -1)       stabilized by <XZ, ZX>
    #   |E_2> = w   * (-1-i)/2 * (1, i, i, 1)        stabilized by <XX, YZ>
    c1 = W2 * (QZ12(-1) + I_U) * Fraction(1, 2)
    c2 = W * (QZ12(-1) - I_U) * Fraction(1, 2)
    E0 = [ONE, ZERO, ZERO, I_U]
    E1 = [c1 * x for x in (ONE, ONE, ONE, QZ12(-1))]
    E2 = [c2 * x for x in (ONE, I_U, I_U, ONE)]
    E = [E0, E1, E2]

    # Verify exact Pauli stabilizer eigenvalue +1 for all 3 states
    def apply_2q(vec, P, Q):
        out = [ZERO] * 4
        for a in range(2):
            for b in range(2):
                for c in range(2):
                    for d in range(2):
                        out[2 * a + b] = out[2 * a + b] + P[a][c] * Q[b][d] * vec[2 * c + d]
        return out

    assert apply_2q(E0, Z2, Z2) == E0 and apply_2q(E0, X2, Y2) == E0
    assert apply_2q(E1, X2, Z2) == E1 and apply_2q(E1, Z2, X2) == E1
    assert apply_2q(E2, X2, X2) == E2 and apply_2q(E2, Y2, Z2) == E2

    # Verify |E_x> = |F>^{otimes 2} + omega^x |G>, where ||G||^2 = 1 and <F^2 | G> = 0
    G = [(E0[i] + W2 * E1[i] + W * E2[i]) * Fraction(1, 3) for i in range(4)]
    assert sum((x * x.conj() for x in G), ZERO) == ONE
    assert sum((a.conj() * b for a, b in zip(F2, G)), ZERO).is_zero()
    for x, wx in [(0, ONE), (1, W), (2, W2)]:
        for i in range(4):
            assert (E[x][i] - (F2[i] + wx * G[i])).is_zero()

    return F2, E, G


# ==============================================================================
# PART 2: EXACT INTEGER Z[omega] ARITHMETIC, GLUING, AND VERIFICATION
# ==============================================================================

def zw_mul(u, v):
    a, b = u
    c, d = v
    return (a * c - b * d, a * d + b * c - b * d)


def zw_conj(u):
    a, b = u
    return (a - b, -b)


def zw_mul_w(a, b, p):
    """Multiply (a + b*w) by w^{p mod 3}."""
    p %= 3
    if p == 0:
        return a, b
    if p == 1:
        return -b, a - b
    return b - a, -a


def verify_cubature_zw_exact(k, points, weights_zw, denom):
    """
    Exact integer Z[omega] verification of ALL 2^k rows of M_k c = e_0.
    Uses exact split-Kronecker integer factoring (k = kL + kR) for k >= 12 so
    even k=18 (262,144 rows, 11,835 points) verifies in ~1 second with exact Python ints!
    Returns (bad_rows, total_rows).
    """
    total_rows = 1 << k
    if k <= 10:
        bad = 0
        for bmask in range(total_rows):
            s0, s1 = 0, 0
            for pt, (a, b) in zip(points, weights_zw):
                dot = 0
                for j in range(k):
                    if (bmask >> (k - 1 - j)) & 1:
                        dot += pt[j]
                r0, r1 = zw_mul_w(a, b, dot)
                s0 += r0
                s1 += r1
            if bmask == 0:
                if s0 != denom or s1 != 0:
                    bad += 1
            else:
                if s0 != 0 or s1 != 0:
                    bad += 1
        return bad, total_rows

    # Exact split-Kronecker integer verification: k = kL + kR
    # For any b = (bL, bR) and x = (xL, xR), w^{b.x} = w^{bL.xL} * w^{bR.xR} identically!
    kL = k // 2
    kR = k - kL
    nL = 1 << kL
    nR = 1 << kR

    groups = defaultdict(list)
    for pt, wv in zip(points, weights_zw):
        groups[pt[:kL]].append((pt[kL:], wv))

    xL_list = list(groups.keys())
    num_xL = len(xL_list)

    # Precompute S0[idxL][bR], S1[idxL][bR] = sum_{xR in group(xL)} c(xL,xR) * w^{bR.xR}
    # Use numpy int64 arrays (safe check: max |coeff| < 10^12, far below int64 max 9.2e18!)
    import numpy as np

    S0 = np.zeros((num_xL, nR), dtype=np.int64)
    S1 = np.zeros((num_xL, nR), dtype=np.int64)

    # Precompute bit-dot tables for all unique xR
    all_xR = sorted({xR for grp in groups.values() for xR, _ in grp})
    xR_to_id = {xR: i for i, xR in enumerate(all_xR)}
    bR_masks = np.arange(nR, dtype=np.int64)
    bR_bits = np.array([[(m >> (kR - 1 - j)) & 1 for j in range(kR)] for m in range(nR)], dtype=np.int64)  # (nR, kR)
    xR_arr = np.array(all_xR, dtype=np.int64)  # (U_R, kR)
    dotR = (xR_arr @ bR_bits.T) % 3  # (U_R, nR)

    # w^dot linear map on (a, b):
    # dot=0: (a, b); dot=1: (-b, a-b); dot=2: (b-a, -a)
    for iL, xL in enumerate(xL_list):
        acc0 = np.zeros(nR, dtype=np.int64)
        acc1 = np.zeros(nR, dtype=np.int64)
        for xR, (a, b) in groups[xL]:
            dvec = dotR[xR_to_id[xR]]
            m0 = (dvec == 0)
            m1 = (dvec == 1)
            m2 = (dvec == 2)
            acc0[m0] += a;     acc1[m0] += b
            acc0[m1] += -b;    acc1[m1] += a - b
            acc0[m2] += b - a; acc1[m2] += -a
        S0[iL] = acc0
        S1[iL] = acc1

    # Now multiply by w^{bL.xL} across all bL in 0..nL-1 and check ALL nL * nR = 2^k entries!
    bL_bits = np.array([[(m >> (kL - 1 - j)) & 1 for j in range(kL)] for m in range(nL)], dtype=np.int64)  # (nL, kL)
    xL_arr = np.array(xL_list, dtype=np.int64)  # (num_xL, kL)
    dotL = (bL_bits @ xL_arr.T) % 3  # (nL, num_xL)

    # Matrix multiplication in exact int64:
    # For each entry of w^{dotL}:
    #   re_0(dotL) = 1 if dotL==0, 0 if dotL==1, -1 if dotL==2
    #   Wait: (S0 + S1 w) * (c0 + c1 w) = (c0*S0 - c1*S1) + (c0*S1 + c1*S0 - c1*S1) w
    #   where w^0 -> (1, 0), w^1 -> (0, 1), w^2 -> (-1, -1)!
    C0 = np.where(dotL == 0, 1, np.where(dotL == 2, -1, 0)).astype(np.int64)  # (nL, num_xL)
    C1 = np.where(dotL == 1, 1, np.where(dotL == 2, -1, 0)).astype(np.int64)  # (nL, num_xL)

    # Overflow guard: verify max possible sum << 2^62
    max_S = int(max(np.max(np.abs(S0)), np.max(np.abs(S1))))
    assert max_S * num_xL * 3 < (1 << 60), f"int64 overflow risk: {max_S} * {num_xL}"

    R0 = C0 @ S0 - C1 @ S1
    R1 = C0 @ S1 + C1 @ S0 - C1 @ S1

    # Check exact equality: R0[0,0] == denom, R1[0,0] == 0, and all other (bL, bR) == (0, 0)
    R0_check = R0.copy()
    R0_check[0, 0] -= denom
    bad = int(np.count_nonzero((R0_check != 0) | (R1 != 0)))
    return bad, total_rows


def verify_full_statevector_qz12(k, points, weights_zw, denom, F2, E):
    """
    Directly evaluate ALL 2^{2k} computational-basis amplitudes of
      sum_{x} c_x (|E_{x_1}> otimes ... otimes |E_{x_k}>)  vs  |F>^{otimes 2k}
    in exact Q(zeta_12) integer/Fraction arithmetic!
    Practical and fast up to k=6 (m=12, 4,096 amplitudes).
    """
    dim = 1 << (2 * k)
    # Build exact target |F>^{otimes 2k}
    target = [ONE]
    for _ in range(k):
        target = [a * b for a in target for b in F2]
    assert len(target) == dim

    # Accumulate decomposition over all r terms
    acc = [ZERO] * dim
    for pt, (a, b) in zip(points, weights_zw):
        coeff = zw_to_qz12(a, b, denom)
        vec = [coeff]
        for digit in pt:
            ed = E[digit]
            vec = [u * v for u in vec for v in ed]
        for idx in range(dim):
            acc[idx] = acc[idx] + vec[idx]

    bad = sum(1 for u, v in zip(acc, target) if u != v)
    return bad, dim


def glue_exact(ptsA, wA, denomA, legA, ptsB, wB, denomB, legB, pi):
    """Exact S_3 tree-gluing of two Z[omega] cubatures along (legA, legB) via pi in S_3."""
    is_even = ((pi[1] - pi[0]) % 3 == 1)
    if not is_even:
        ptsB_use = [tuple((-x) % 3 for x in q) for q in ptsB]
        wB_use = [zw_conj(w) for w in wB]
        target_map = tuple((-pi[s]) % 3 for s in range(3))
        assert (target_map[1] - target_map[0]) % 3 == 1
    else:
        ptsB_use = ptsB
        wB_use = wB
        target_map = pi

    by_b = {0: [], 1: [], 2: []}
    for q, wb in zip(ptsB_use, wB_use):
        by_b[q[legB]].append((q[:legB] + q[legB + 1:], wb))

    acc = {}
    for p, wa in zip(ptsA, wA):
        p_rem = p[:legA] + p[legA + 1:]
        t = target_map[p[legA]]
        for q_rem, wb in by_b[t]:
            pt = p_rem + q_rem
            prod = zw_mul(wa, wb)
            if pt in acc:
                acc[pt] = (acc[pt][0] + prod[0], acc[pt][1] + prod[1])
            else:
                acc[pt] = prod

    new_pts, new_w = [], []
    for pt, wv in acc.items():
        if wv != (0, 0):
            new_pts.append(pt)
            new_w.append(wv)

    assert (denomA * denomB) % 3 == 0
    new_denom = (denomA * denomB) // 3
    g = new_denom
    for a, b in new_w:
        g = gcd(g, gcd(abs(a), abs(b)))
    if g > 1:
        new_denom //= g
        new_w = [(a // g, b // g) for a, b in new_w]
    return new_pts, new_w, new_denom


# ==============================================================================
# PART 3: CANONICAL EMBEDDED BASE CUBATURES (Clean-Room Harvest, Exact Z[omega])
# ==============================================================================

def load_base_cubatures():
    """Load exact M1..M6 base cubatures (reading M5, C0, C1, C2 from certificates/canonical_base_cubatures.json)."""
    here = os.path.dirname(os.path.abspath(__file__))
    canon_path = os.path.join(here, "certificates", "canonical_base_cubatures.json")
    with open(canon_path) as f:
        canon = json.load(f)

    # Exact M1 (k=1, r=2): c_0 + c_1 = 1, c_0 + w c_1 = 0 => c_0 = (1-w)/3? Wait:
    # Check: (2+w)/3 + (1-w)/3 = 1; (2+w)/3 + w(1-w)/3 = (2+w + w - w^2)/3 = (2+2w - (-1-w))/3 = (3+3w)/3 != 0
    # Solve: c_0 = -w c_1 => (1 - w) c_1 = 1 => c_1 = (1 - w^2)/3 = (2 + w)/3, c_0 = -w(2+w)/3 = (-2w - w^2)/3 = (1 - w)/3!
    # Check row 1: c_0 + w c_1 = (1-w)/3 + (2w + w^2)/3 = (1+w+w^2)/3 = 0!
    M1 = {
        "k": 1, "m": 2, "rank": 2, "denom": 3,
        "points": [(0,), (1,)],
        "weights_zw": [(1, -1), (2, 1)],
    }
    M2 = {
        "k": 2, "m": 4, "rank": 3, "denom": 3,
        "points": [(0, 0), (1, 1), (2, 2)],
        "weights_zw": [(1, 0), (1, 0), (1, 0)],
    }
    # Tensor products M3 = M2 x M1 (r=6), M4 = M2 x M2 (r=9)
    def tensor_cub(A, B):
        pts, ws = [], []
        for pa, wa in zip(A["points"], A["weights_zw"]):
            for pb, wb in zip(B["points"], B["weights_zw"]):
                pts.append(tuple(pa) + tuple(pb))
                ws.append(zw_mul(wa, wb))
        d = A["denom"] * B["denom"]
        g = d
        for a, b in ws:
            g = gcd(g, gcd(abs(a), abs(b)))
        return {"k": A["k"] + B["k"], "m": A["m"] + B["m"], "rank": len(pts),
                "denom": d // g, "points": pts, "weights_zw": [(a // g, b // g) for a, b in ws]}

    M3 = tensor_cub(M2, M1)
    M4 = tensor_cub(M2, M2)

    base = {"M1": M1, "M2": M2, "M3": M3, "M4": M4}
    for nm in ("M5", "C0", "C1", "C2"):
        rec = canon[nm]
        base[nm] = {
            "k": rec["k"], "m": rec["m"], "rank": rec["rank"], "denom": rec["denom"],
            "points": [tuple(p) for p in rec["points"]],
            "weights_zw": [tuple(w) for w in rec["weights_zw"]],
        }
    return base


# ==============================================================================
# PART 4: MAIN CERTIFICATION PIPELINE
# ==============================================================================

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write-certs", action="store_true", help="Write verified JSON certificates to certificates/")
    args = parser.parse_args()

    t0 = time.time()
    print("=" * 78)
    print("OPENRSI PHYSICS COMMONS PROBLEM 9 (FACE MAGIC STATE STABILIZER RANK)")
    print("EXACT Q(zeta_12) & Z[omega] CERTIFICATION SUITE")
    print("=" * 78)

    # 1. Exact Q(zeta_12) two-qubit lift
    F2, E, G = verify_two_qubit_lift()
    print("[PASS] Step 1: Exact Q(zeta_12) two-qubit stabilizer basis lift certified (0 error):")
    print("       |E_0> = (1, 0, 0, i)                   stabilized by <ZZ, XY>")
    print("       |E_1> = w^2(-1+i)/2 * (1, 1, 1, -1)    stabilized by <XZ, ZX>")
    print("       |E_2> = w  (-1-i)/2 * (1, i, i, 1)     stabilized by <XX, YZ>")
    print("       Identity: |E_x> = |F>^{otimes 2} + omega^x |G>, ||F^2||^2 = ||G||^2 = 1, <F^2|G> = 0.")

    # 2. Verify all base cubatures in BOTH Z[omega] AND full-amplitude Q(zeta_12)^{2^m}
    base = load_base_cubatures()
    print("\n[Step 2] Exact Base Cubatures (Z[omega] AND full 2^m-amplitude Q(zeta_12) checks):")
    for nm in ("M1", "M2", "M3", "M4", "M5", "C0", "C1", "C2"):
        rec = base[nm]
        bad_zw, rows_zw = verify_cubature_zw_exact(rec["k"], rec["points"], rec["weights_zw"], rec["denom"])
        assert bad_zw == 0, f"{nm} failed Z[w] check!"
        bad_q, dim_q = verify_full_statevector_qz12(rec["k"], rec["points"], rec["weights_zw"], rec["denom"], F2, E)
        assert bad_q == 0, f"{nm} failed Q(zeta_12) full-amplitude check!"
        gamma_fin = math.log2(rec["rank"]) / rec["m"]
        print(f"  [PASS] {nm:2s}: m={rec['m']:2d} (k={rec['k']}), rank={rec['rank']:2d}, denom={rec['denom']:2d} | "
              f"Z[w] {bad_zw}/{rows_zw} bad | Q(z12) {bad_q}/{dim_q:4d} bad | log2(r)/m = {gamma_fin:.6f}")

    # 3. Verify glued finite certificates: m=18 (r=120), m=20 (r=189), m=28 (L=3, r=1494), m=36 (L=4, r=11835)
    print("\n[Step 3] Exact Glued Certificates (Z[omega] Full-Row Verification):")
    C0 = base["C0"]
    C1 = base["C1"]
    M5 = base["M5"]

    # m=18: C1(leg 3: 6,9,9) -- M5(leg 0: 5,5,5), pi=(0,1,2)
    p18, w18, d18 = glue_exact(C1["points"], C1["weights_zw"], C1["denom"], 3,
                               M5["points"], M5["weights_zw"], M5["denom"], 0, (0, 1, 2))
    bad18, rows18 = verify_cubature_zw_exact(9, p18, w18, d18)
    assert bad18 == 0 and len(p18) == 120
    print(f"  [PASS] m=18 (k=9,  C1--M5):       rank={len(p18):6d}, denom={d18:5d} | Z[w] {bad18}/{rows18:6d} bad | log2(r)/m = {math.log2(len(p18))/18:.6f}")

    # m=20: C1(leg 3: 6,9,9) -- C1(leg 3: 6,9,9), pi=(1,2,0)
    p20, w20, d20 = glue_exact(C1["points"], C1["weights_zw"], C1["denom"], 3,
                               C1["points"], C1["weights_zw"], C1["denom"], 3, (1, 2, 0))
    bad20, rows20 = verify_cubature_zw_exact(10, p20, w20, d20)
    assert bad20 == 0 and len(p20) == 189
    h20 = [tuple(Counter(p[j] for p in p20).get(v, 0) for v in range(3)) for j in range(10)]
    assert all(h == (63, 63, 63) for h in h20)
    print(f"  [PASS] m=20 (k=10, C1--C1):       rank={len(p20):6d}, denom={d20:5d} | Z[w] {bad20}/{rows20:6d} bad | log2(r)/m = {math.log2(len(p20))/20:.6f} (all legs (63,63,63))")

    # m=28 (L=3): C1(leg3) --pi1-- C0(leg3, leg4) --pi2-- C1(leg3)
    # Using even pi1=(1,2,0)? Wait: let's check optimal L=3 rank first:
    # C1(leg3)=(6,9,9), C0(leg3)=(7,9,8), C0(leg4)=(7,8,9):
    # First glue C1(leg3) --(1,0,2)--> C0_1(leg3):
    # Wait: remember when pi1=(1,0,2) is ODD, glue_exact conjugates C0_1!
    # So let's test BOTH even and odd pi1 directly on actual glued points so leg indices are 100% tracked!
    # Note: for C1(6,9,9) -> C0_1(7,9,8), pi1=(1,2,0) is EVEN (0->1, 1->2, 2->0) and maps 6->9, 9->8, 9->7!
    # Let's check the L=3 and L=4 rank with EVEN pi1=(1,2,0) vs ODD pi1=(1,0,2):
    p_L2, w_L2, d_L2 = glue_exact(C1["points"], C1["weights_zw"], C1["denom"], 3,
                                  C0["points"], C0["weights_zw"], C0["denom"], 3, (1, 0, 2))
    # Track leg positions in p_L2 (10 coords):
    # coords 0..4 = C1 free legs (orig 0,1,2,4,5)
    # coords 5..9 = C0_1 remaining legs (orig 0,1,2,4,5 -> so orig leg 4 is now index 8, orig leg 5 is index 9!)
    # Note: because pi1=(1,0,2) is odd, C0_1 was conjugated (x -> -x mod 3) inside glue_exact!
    h_L2_leg8 = tuple(Counter(p[8] for p in p_L2).get(v, 0) for v in range(3))
    print(f"         Intermediate C1--C0_1 (k=10): rank={len(p_L2)}, exit leg (idx 8) hist={h_L2_leg8}")

    # L=3 (m=28): glue p_L2 (exit leg 8) with C1 (leg 3, hist (6,9,9)) using optimal pi maximizing alignment of min with max:
    # Check all 6 permutations for L=3:
    best_L3 = None
    for pi_3 in [(0,1,2),(1,2,0),(2,0,1),(0,2,1),(1,0,2),(2,1,0)]:
        p28_t, w28_t, d28_t = glue_exact(p_L2, w_L2, d_L2, 8, C1["points"], C1["weights_zw"], C1["denom"], 3, pi_3)
        if best_L3 is None or len(p28_t) < len(best_L3[0]):
            best_L3 = (p28_t, w28_t, d28_t, pi_3)
    p28, w28, d28, pi_L3 = best_L3
    bad28, rows28 = verify_cubature_zw_exact(14, p28, w28, d28)
    assert bad28 == 0
    print(f"  [PASS] m=28 (k=14, L=3, pi={pi_L3}): rank={len(p28):6d}, denom={d28:5d} | Z[w] {bad28}/{rows28:6d} bad | log2(r)/m = {math.log2(len(p28))/28:.6f}")

    # L=4 (m=36): glue p_L2 (exit leg 8) --pi2-- C0_2(leg 3, exit leg 4) --pi3-- C1(leg 3)
    # Because pi1=(1,0,2) conjugated C0_1, we adjust pi2 cleanly by searching all 6x6 permutations directly on p_L2!
    # Wait: p_L2 has only 195 terms, so checking all 6x6 permutations takes <0.05s!
    import itertools
    import numpy as np

    perms = list(itertools.permutations([0, 1, 2]))
    best_L4_rank = 10**9
    best_L4_spec = None
    # Precompute C0_2 --pi3-- C1 (each has <= 198 terms!)
    R_cache = {}
    for pi3 in perms:
        pR, wR, dR = glue_exact(C0["points"], C0["weights_zw"], C0["denom"], 4,
                                C1["points"], C1["weights_zw"], C1["denom"], 3, pi3)
        # In pR (10 coords): coords 0..4 are C0_2 orig (0,1,2,3,5) so orig leg 3 is idx 3, orig leg 0 is idx 0!
        hR = [Counter(p[3] for p in pR).get(v, 0) for v in range(3)]
        R_cache[pi3] = (pR, wR, dR, hR)

    hL = [Counter(p[8] for p in p_L2).get(v, 0) for v in range(3)]
    optimal_L4_pairs = []
    for pi2 in perms:
        for pi3 in perms:
            _, _, _, hR = R_cache[pi3]
            rk = sum(hL[s] * hR[pi2[s]] for s in range(3))
            if rk < best_L4_rank:
                best_L4_rank = rk
                optimal_L4_pairs = [(pi2, pi3)]
            elif rk == best_L4_rank:
                optimal_L4_pairs.append((pi2, pi3))

    assert best_L4_rank == 11835, f"Expected 11835, got {best_L4_rank}"

    # Pick the optimal (pi2, pi3, legA, legB, pi_ext) deterministically across platforms:
    # first find the global minimum spectral radius (within 1e-9), then break exact ties
    # preferring even cyclic shift pi_ext and canonically selecting (legA=8, legB=9, pi_ext=(1,2,0))
    # if present (while reporting the total count of tied even-shift optimal tuples).
    best_rho = 1e9
    candidates = []
    for pi2, pi3 in optimal_L4_pairs:
        pR, wR, dR, _ = R_cache[pi3]
        p36, w36, d36 = glue_exact(p_L2, w_L2, d_L2, 8, pR, wR, dR, 3, pi2)
        assert len(p36) == 11835
        # Free legs of C0_1 in p36: indices 5, 6, 7, 8 (orig 0,1,2,5 of C0_1)
        # Free legs of C0_2 in p36: indices 9, 10, 11, 12 (orig 0,1,2,5 of C0_2)
        arr = np.array(p36, dtype=np.int8)
        for legA in (5, 6, 7, 8):
            for legB in (9, 10, 11, 12):
                T = np.zeros((3, 3), dtype=int)
                for u in range(3):
                    mask_u = (arr[:, legA] == u)
                    for v in range(3):
                        T[u, v] = int(np.count_nonzero(mask_u & (arr[:, legB] == v)))
                for pi_ext in perms:
                    P = np.zeros((3, 3), dtype=int)
                    for i, j in enumerate(pi_ext):
                        P[i, j] = 1
                    M = T @ P
                    rho = float(max(abs(np.linalg.eigvals(M))))
                    is_even_ext = ((pi_ext[1] - pi_ext[0]) % 3 == 1)
                    if rho < best_rho - 1e-9:
                        best_rho = rho
                        candidates = []
                    if rho <= best_rho + 1e-9:
                        candidates.append({
                            "pi1": (1, 0, 2), "pi2": pi2, "pi3": pi3,
                            "legA": legA, "legB": legB, "pi_ext": pi_ext,
                            "is_even_ext": is_even_ext,
                            "T_cross": T.tolist(), "M_chain": M.tolist(),
                            "pts": p36, "w": w36, "denom": d36,
                        })

    def _char_poly_ints(M):
        c2 = M[0][0] + M[1][1] + M[2][2]
        c1 = (M[0][0]*M[1][1] - M[0][1]*M[1][0]
              + M[0][0]*M[2][2] - M[0][2]*M[2][0]
              + M[1][1]*M[2][2] - M[1][2]*M[2][1])
        c0 = (M[0][0]*(M[1][1]*M[2][2] - M[1][2]*M[2][1])
              - M[0][1]*(M[1][0]*M[2][2] - M[1][2]*M[2][0])
              + M[0][2]*(M[1][0]*M[2][1] - M[1][1]*M[2][0]))
        return (1, -c2, c1, -c0)

    even_opt_count = sum(1 for c in candidates if c["is_even_ext"])
    unique_polys = {_char_poly_ints(c["M_chain"]) for c in candidates}
    assert len(unique_polys) == 1, f"Expected all tied optima to share one char poly, got {unique_polys}"
    best_bundle = min(
        candidates,
        key=lambda c: (
            -int(c["is_even_ext"]),
            0 if (c["legA"], c["legB"], c["pi_ext"]) == (8, 9, (1, 2, 0)) else 1,
            c["pi2"], c["pi3"], c["legA"], c["legB"], c["pi_ext"],
        ),
    )
    best_bundle["tied_even_opt_count"] = even_opt_count

    # Verify ALL 2^18 = 262,144 rows of the 11,835-term L=4 unit cell in exact integer Z[omega] arithmetic!
    t_v = time.time()
    bad36, rows36 = verify_cubature_zw_exact(18, best_bundle["pts"], best_bundle["w"], best_bundle["denom"])
    dt_v = time.time() - t_v
    assert bad36 == 0 and rows36 == 262144
    print(f"  [PASS] m=36 (k=18, L=4, C1--C0_1--C0_2--C1): rank={len(best_bundle['pts']):6d}, denom={best_bundle['denom']} | "
          f"Z[w] {bad36}/{rows36} bad ({dt_v:.2f}s)!")

    # 4. Exact Integer Spectral Proof & 50-digit Evaluation
    print("\n[Step 4] Exact Cross-Block Transfer Matrix & Pure-Integer Proof that rho < 3945:")
    T = best_bundle["T_cross"]
    M = best_bundle["M_chain"]
    histA = [sum(row) for row in T]
    histB = [sum(T[i][j] for i in range(3)) for j in range(3)]
    print(f"  Gluing spec: pi1={best_bundle['pi1']}, pi2={best_bundle['pi2']}, pi3={best_bundle['pi3']}")
    print(f"  Interior free legs: legA={best_bundle['legA']} (hist={histA}), legB={best_bundle['legB']} (hist={histB})")
    print(f"  Periodic gluing permutation: pi_ext={best_bundle['pi_ext']} (even cyclic shift={best_bundle['is_even_ext']}; {best_bundle['tied_even_opt_count']} tied even-shift optima share this char poly)")
    print(f"  T_cross = {T}")
    print(f"  M = T_cross * P(pi_ext) = {M}")

    # Exact characteristic polynomial p(x) = det(x I - M) = x^3 - c2 x^2 + c1 x - c0 in pure Python ints
    c2 = M[0][0] + M[1][1] + M[2][2]
    c1 = (M[0][0]*M[1][1] - M[0][1]*M[1][0]
          + M[0][0]*M[2][2] - M[0][2]*M[2][0]
          + M[1][1]*M[2][2] - M[1][2]*M[2][1])
    c0 = (M[0][0]*(M[1][1]*M[2][2] - M[1][2]*M[2][1])
          - M[0][1]*(M[1][0]*M[2][2] - M[1][2]*M[2][0])
          + M[0][2]*(M[1][0]*M[2][1] - M[1][1]*M[2][0]))
    def p_int(x):
        return x**3 - c2 * x**2 + c1 * x - c0
    def dp_int(x):
        return 3 * x**2 - 2 * c2 * x + c1

    print(f"  Exact char poly: p(x) = x^3 - {c2}*x^2 + {c1}*x - {c0}")
    assert c0 % 729 == 0 and c1 % 81 == 0 and c2 % 9 == 0
    print(f"  Scaled (x = 9*u): p(9u)/729 = u^3 - {c2//9}*u^2 + {c1//81}*u - {c0//729}")

    # Pure-integer Perron-Frobenius upper bound proof:
    # 1. M has strictly positive entries => unique real simple Perron-Frobenius root rho > 0 (and |lambda_2,3| < rho).
    # 2. Check critical points of p'(x) = 3x^2 - 2*c2*x + c1:
    #    Largest root of p'(x)=0 is < 3944 iff p'(3944) > 0 and 2*c2 < 6*3944 (vertex c2/3 < 3944).
    # 3. Evaluate exact integer signs: p(3944) < 0 and p(3945) > 0!
    assert c2 < 3 * 3944 and dp_int(3944) > 0
    val_3944 = p_int(3944)
    val_3945 = p_int(3945)
    assert val_3944 < 0 < val_3945
    # Even tighter rational check at 3944.52 = 98613/25:
    p_frac_lo = Fraction(39445174, 10000)
    p_frac_hi = Fraction(39445175, 10000)
    assert (p_frac_lo**3 - c2 * p_frac_lo**2 + c1 * p_frac_lo - c0) < 0
    assert (p_frac_hi**3 - c2 * p_frac_hi**2 + c1 * p_frac_hi - c0) > 0
    print(f"  [PROVED IN PURE INTEGER ARITHMETIC]:")
    print(f"    p'(x) > 0 for all x >= 3944 (vertex c2/3 = {c2}/3 < 3944, p'(3944) = {dp_int(3944)} > 0)")
    print(f"    p(3944) = {val_3944} < 0 < p(3945) = {val_3945}")
    print(f"    Rational bracket: 3944.5174 < rho(M) < 3944.5175 < 3945  (Q.E.D.)!")

    # High-precision 50-digit evaluation via mpmath (or SymPy)
    import mpmath as mp
    mp.mp.dps = 50
    # Newton refinement from 3944.517425
    x = mp.mpf("3944.517425")
    for _ in range(15):
        fx = x**3 - c2 * x**2 + c1 * x - c0
        dfx = 3 * x**2 - 2 * c2 * x + c1
        x = x - fx / dfx
    rho_hp = x
    gamma_new = mp.log(rho_hp, 2) / 32
    gamma_old = mp.log(mp.mpf(3945), 2) / 32
    delta_gamma = gamma_old - gamma_new
    print(f"\n  50-digit Perron-Frobenius root:")
    print(f"    rho(M)      = {mp.nstr(rho_hp, 35)}")
    print(f"    gamma_new   = {mp.nstr(gamma_new, 35)}")
    print(f"    gamma_old   = {mp.nstr(gamma_old, 35)}  (log2(3945)/32)")
    print(f"    improvement = {mp.nstr(delta_gamma, 15)}")

    # 5. Exact Finite Ranks for m = 32t + 4 (t = 1..10) via exact arbitrary-precision integer matrix powers!
    print("\n[Step 5] Exact Finite Ranks for Periodic Cross-Block Chain at m = 32t + 4 (t = 1..10):")
    # Wait: for t copies chained via pi_ext, the exact rank is:
    #   r(t) = 1^T * M^{t-1} * T_cross * 1  (wait: check t=1: 1^T T_cross 1 = 11835; t=2: 1^T T_cross P T_cross 1 = 1^T M T_cross 1!)
    def mat_vec(A, v):
        return [sum(A[i][j] * v[j] for j in range(3)) for i in range(3)]
    def mat_mul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

    ones = [1, 1, 1]
    v_right = mat_vec(T, ones)  # T_cross * 1 = histA
    finite_table = []
    print(f"  {'t':>2s} | {'m':>3s} | {'Cross-Block Rank':>26s} | {'Prior 3*3945^t':>26s} | {'Terms Saved':>22s} | {'log2(chi/3)/(m-4)':>18s}")
    print("  " + "-" * 112)
    vec = v_right[:]
    for t in range(1, 11):
        m_val = 32 * t + 4
        rank_new = sum(vec)
        rank_old = 3 * (3945 ** t)
        saved = rank_old - rank_new
        eff_exp = float(mp.log(mp.mpf(rank_new) / 3, 2) / (m_val - 4))
        finite_table.append({
            "t": t, "m": m_val, "rank_new": rank_new, "rank_old": rank_old,
            "saved": saved, "eff_exp": eff_exp,
            "finite_exp_log2_chi_over_m": float(mp.log(mp.mpf(rank_new), 2) / m_val),
        })
        print(f"  {t:2d} | {m_val:3d} | {rank_new:26,d} | {rank_old:26,d} | {saved:22,d} | {eff_exp:18.12f}")
        vec = mat_vec(M, vec)

    # Also cross-check t=2 (m=68) directly by gluing TWO verified 11,835-term unit cells on (legB -> legA) via pi_ext!
    # Wait: count directly from histA, histB, and T_cross:
    # For t=2: copy 1's legB has histB, glued via pi_ext to copy 2's legA (histA):
    # Wait! In our notation: T[u, v] = count(legA = u, legB = v).
    # Gluing copy 1 (exit legB = v) to copy 2 (entry legA = u) with u == pi_ext(v)?
    # Let's check exact matrix orientation!
    # Wait: M = T @ P(pi_ext), where P[i, j] = 1 iff j = pi_ext[i].
    # So (T @ P)[u, j] = sum_v T[u, v] P[v, j] = T[u, pi_ext^{-1}(j)].
    # Then (T @ P @ T)[u, w] = sum_j T[u, pi_ext^{-1}(j)] * T[j, w] = sum_v T[u, v] * T[pi_ext(v), w]!!
    # Check! That matches: copy 1 has (legA=u, legB=v) and copy 2 has (legA=pi_ext(v), legB=w)!!
    # Let's verify t=2 rank directly from the 11,835 points' histA and histB!
    rk_t2_direct = sum(histB[v] * histA[best_bundle["pi_ext"][v]] for v in range(3))
    assert rk_t2_direct == finite_table[1]["rank_new"], f"t=2 mismatch: {rk_t2_direct} vs {finite_table[1]['rank_new']}"
    print(f"\n  [PASS] Direct point-level cross-check for t=2 (m=68): sum_v histB[v] * histA[pi_ext(v)] = {rk_t2_direct:,d} (EXACT MATCH!)")

    if args.write_certs:
        here = os.path.dirname(os.path.abspath(__file__))
        cert_dir = os.path.join(here, "certificates")
        os.makedirs(cert_dir, exist_ok=True)
        with open(os.path.join(cert_dir, "glued_m20_r189.json"), "w") as f:
            json.dump({"k": 10, "m": 20, "rank": len(p20), "denom": d20,
                       "points": [list(p) for p in p20], "weights_zw": [list(w) for w in w20]}, f)
        with open(os.path.join(cert_dir, "glued_m36_r11835_unit_cell.json"), "w") as f:
            json.dump({
                "k": 18, "m": 36, "rank": len(best_bundle["pts"]), "denom": best_bundle["denom"],
                "construction": "C1 --pi1-- C0_1 --pi2-- C0_2 --pi3-- C1",
                "pi1": list(best_bundle["pi1"]), "pi2": list(best_bundle["pi2"]), "pi3": list(best_bundle["pi3"]),
                "cross_block_legA": best_bundle["legA"], "cross_block_legB": best_bundle["legB"],
                "pi_ext": list(best_bundle["pi_ext"]), "T_cross": T, "M_chain": M,
                "points": [list(p) for p in best_bundle["pts"]],
                "weights_zw": [list(w) for w in best_bundle["w"]],
            }, f)
        summary = {
            "problem": "OpenRSI Physics Commons Problem 9 (rep-face-stabilizer-rank)",
            "verification_status": "ALL_EXACT_CHECKS_PASSED",
            "m36_unit_cell_rank": len(best_bundle["pts"]),
            "m36_verified_rows": rows36,
            "m36_bad_rows": bad36,
            "gluing_spec": {
                "pi1": list(best_bundle["pi1"]), "pi2": list(best_bundle["pi2"]), "pi3": list(best_bundle["pi3"]),
                "legA": best_bundle["legA"], "legB": best_bundle["legB"],
                "pi_ext": list(best_bundle["pi_ext"]), "is_even_ext": best_bundle["is_even_ext"],
                "histA": histA, "histB": histB,
            },
            "T_cross": T,
            "M_chain": M,
            "char_poly_coeffs": [1, -c2, c1, -c0],
            "integer_proof": {
                "p_3944": val_3944, "p_3945": val_3945, "dp_3944": dp_int(3944),
                "strict_inequality": "3944.5174 < rho(M) < 3944.5175 < 3945",
            },
            "rho_50dps": mp.nstr(rho_hp, 35),
            "gamma_F_new_50dps": mp.nstr(gamma_new, 35),
            "gamma_F_prior_astra_50dps": mp.nstr(gamma_old, 35),
            "delta_gamma_F": mp.nstr(delta_gamma, 15),
            "finite_table": finite_table,
        }
        with open(os.path.join(cert_dir, "asymptotic_record_summary.json"), "w") as f:
            json.dump(summary, f, indent=2)
        print(f"\n[SAVED] Certificates written to {cert_dir}/")

    print(f"\nALL EXACT VERIFICATIONS PASSED (0 errors) in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
