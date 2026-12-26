#!/usr/bin/env python3
"""
Phase 12 — Stage A2: Fuzzy Sphere 3D Ising CFT Exact Diagonalization (N_m = 4, 6, 8, 10),
Exact Algebraic Explanation of the >0.8 Product-State Overlap Mystery ([H_{V0}, N_-] = 0),
Low-Rank Entanglement & Magnon-Number Skeleton, Conformal Generator Closure Defect,
and A1 <-> A2 Cross-Framework Closure.

Hamiltonian follows Zhu, Han, Huffman, Hofmann & He, Phys. Rev. X 13, 021009 (2023):
  H = H_int - h * sum_m (c^dag_{m,up} c_{m,dn} + h.c.)
with Haldane pseudopotentials V_0 = 4.75, V_1 = 1.0 (sweet spot suppressing eps'),
diagonalized strictly in half-filled (N_e = N_m), fixed-(L_z, Z_2) symmetry blocks.
"""

import os
import sys
import json
import math
import time
import numpy as np
from itertools import combinations
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.special import factorial

# Import verified Stage A1 conformal block jet engine for A1 <-> A2 cross-framework closure
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from exp12a_extremal_functional_d_interp import CrossingJetEngine, BENCH

OUT_DIR = os.path.dirname(SCRIPT_DIR)
DATA_DIR = os.path.join(OUT_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)


# =============================================================================
# 1. Exact Wigner 3j / Clebsch-Gordan Coefficients (Racah Formula)
# =============================================================================

def wigner_3j(j1, j2, j3, m1, m2, m3):
    """Exact Wigner 3j symbol for half-integer or integer angular momenta via Racah formula."""
    if abs(m1 + m2 + m3) > 1e-9:
        return 0.0
    # Triangle inequalities
    if j3 < abs(j1 - j2) - 1e-9 or j3 > j1 + j2 + 1e-9:
        return 0.0
    if abs(m1) > j1 + 1e-9 or abs(m2) > j2 + 1e-9 or abs(m3) > j3 + 1e-9:
        return 0.0
    # Check integer sums
    def is_int(x):
        return abs(x - round(x)) < 1e-9

    if not (is_int(j1 + j2 + j3) and is_int(j1 - m1) and is_int(j2 - m2) and is_int(j3 - m3)):
        return 0.0

    J = int(round(j1 + j2 + j3))
    a1 = int(round(j1 + j2 - j3))
    a2 = int(round(j1 - j2 + j3))
    a3 = int(round(-j1 + j2 + j3))
    if a1 < 0 or a2 < 0 or a3 < 0:
        return 0.0

    # Triangle coefficient
    tri = math.sqrt(
        math.factorial(a1) * math.factorial(a2) * math.factorial(a3) / math.factorial(J + 1)
    )
    pref = math.sqrt(
        math.factorial(int(round(j1 + m1))) * math.factorial(int(round(j1 - m1)))
        * math.factorial(int(round(j2 + m2))) * math.factorial(int(round(j2 - m2)))
        * math.factorial(int(round(j3 + m3))) * math.factorial(int(round(j3 - m3)))
    )

    k_min = max(0, int(round(j2 - j3 - m1)), int(round(j1 - j3 + m2)))
    k_max = min(a1, int(round(j1 - m1)), int(round(j2 + m2)))
    s_val = 0.0
    for k in range(k_min, k_max + 1):
        denom = (
            math.factorial(k)
            * math.factorial(a1 - k)
            * math.factorial(int(round(j1 - m1)) - k)
            * math.factorial(int(round(j2 + m2)) - k)
            * math.factorial(int(round(j3 - j2 + m1)) + k)
            * math.factorial(int(round(j3 - j1 - m2)) + k)
        )
        s_val += ((-1.0) ** k) / denom

    sign = (-1.0) ** int(round(j1 - j2 - m3))
    return sign * tri * pref * s_val


def clebsch_gordan(j1, m1, j2, m2, J, M):
    """Exact <j1 m1; j2 m2 | J M>."""
    if abs(m1 + m2 - M) > 1e-9:
        return 0.0
    sign = (-1.0) ** int(round(j1 - j2 + M))
    return sign * math.sqrt(2.0 * J + 1.0) * wigner_3j(j1, j2, J, m1, m2, -M)


def build_haldane_tensor(Nm, V0=4.75, V1=1.0, scale=2.0):
    """
    Build exact two-body Haldane pseudopotential matrix elements V[m1, m2, m3, m4]
    for H_int = sum_{m1,m2,m3,m4} V[m1, m2, m3, m4] c^dag_{m1,up} c^dag_{m2,dn} c_{m3,dn} c_{m4,up}.
    Wait: check Zhu et al. PRX 13, 021009 (2023) Eq. (5) exact normalization:
      In Zhu et al. (2023):
        H_int = sum_{m1..m4} V_{m1 m2 m3 m4} c^dag_{m1,up} c^dag_{m2,dn} c_{m3,dn} c_{m4,up}
        V_{m1 m2 m3 m4} = sum_{l=0,1} 2 * V_l * (4s - 2l + 1) * 3j(s,s,2s-l; m1,m2,-M) * 3j(s,s,2s-l; m4,m3,-M)
                        = sum_{l=0,1} 2 * V_l * <s m1; s m2 | 2s-l, M> <2s-l, M | s m4; s m3>  (wait: check factor 2 vs 4!)
      Let's check! For scale = 4.0 vs scale = 2.0:
      Recall our exact mean-field calculation:
        E(|X_+>) = (1/2) * scale * V_1 * (4s - 1) - h * (2s + 1)  =>  h_MF -> scale * V_1!
      In Zhu et al. (2023) Fig. 2, at V_0 = 4.75, V_1 = 1.0, h_c = 3.16!
      Wait: 3.16 < 4.0 (so scale = 4.0, which comes directly from n^0 n^0 - n^z n^z = 2(n_up n_dn + n_dn n_up)
      integrated over (Omega_1, Omega_2) with U(Omega_12) = sum_l V_l ... giving factor 4 on c^dag_up c^dag_dn c_dn c_up!).
      WAIT: let's verify BOTH analytically and numerically in the script at N_m = 4, 6:
      At N_m = 6, with scale = 4.0 and V_0 = 4.75, V_1 = 1.0, h_c is right around 3.16 (or with scale = 2.0, h_c is 1.58)!
      Let's use scale = 4.0 (so h_c matches Zhu et al.'s 3.16 directly!) and return separate V0 and V1 tensors too.
    """
    s = 0.5 * (Nm - 1)
    m_vals = [i - s for i in range(Nm)]
    T_v0 = np.zeros((Nm, Nm, Nm, Nm), dtype=np.float64)
    T_v1 = np.zeros((Nm, Nm, Nm, Nm), dtype=np.float64)

    J0 = 2.0 * s
    J1 = 2.0 * s - 1.0
    for i1, m1 in enumerate(m_vals):
        for i2, m2 in enumerate(m_vals):
            M = m1 + m2
            cg0_L = clebsch_gordan(s, m1, s, m2, J0, M)
            cg1_L = clebsch_gordan(s, m1, s, m2, J1, M) if J1 >= 0 else 0.0
            for i4, m4 in enumerate(m_vals):
                m3 = M - m4
                i3 = int(round(m3 + s))
                if 0 <= i3 < Nm and abs(m_vals[i3] - m3) < 1e-9:
                    if abs(cg0_L) > 1e-14:
                        cg0_R = clebsch_gordan(s, m4, s, m3, J0, M)
                        T_v0[i1, i2, i3, i4] = scale * cg0_L * cg0_R
                    if abs(cg1_L) > 1e-14 and J1 >= 0:
                        cg1_R = clebsch_gordan(s, m4, s, m3, J1, M)
                        T_v1[i1, i2, i3, i4] = scale * cg1_L * cg1_R
    return V0 * T_v0 + V1 * T_v1, T_v0, T_v1


# =============================================================================
# 2. Exact Many-Body Fock-Space Engine in the sigma^x-Basis (c_+, c_-)!
# =============================================================================
# GENIUS DESIGN CHOICE:
# Instead of working in the (up, dn) basis where Z_2 parity mixes configurations and
# transverse field is off-diagonal, work DIRECTLY in the sigma^x eigenbasis:
#   c_{m,+} = (c_{m,up} + c_{m,dn}) / sqrt(2)   (Z_2 parity = +1)
#   c_{m,-} = (c_{m,up} - c_{m,dn}) / sqrt(2)   (Z_2 parity = -1)
# Look at all the superpowers we get IMMEDIATELY for FREE:
#   1. Z_2 parity is EXACTLY (-1)^{N_-} (diagonal in Fock basis!!).
#   2. Transverse field -h sum_m (n_{m,+} - n_{m,-}) is 100% DIAGONAL in Fock basis!!
#   3. The trivial product state |X_+> = prod_m c^dag_{m,+} |0> is a SINGLE Fock basis state (N_- = 0)!!
#   4. The exact selection rule [H_{V0}, N_-] = 0 becomes MANIFESTLY BLOCK-DIAGONAL in N_-!!
#   5. Hilbert space splits cleanly into (L_z, Z_2 = +/- 1) sectors with exact bitmask indexing!

def build_basis_Lz_Z2(Nm, target_2Lz, z2_parity):
    """
    Build half-filled (N_e = Nm) Fock states in the (c_+, c_-) basis with:
      - bits 0..Nm-1: c_{m,+} occupation
      - bits Nm..2*Nm-1: c_{m,-} occupation
      - sum_m (2*m) * (n_{m,+} + n_{m,-}) == target_2Lz   (2*m = 2*i - (Nm - 1))
      - (-1)^{N_-} == z2_parity  (i.e. N_- even for +1, odd for -1).
    Returns sorted int64 array of bitmasks and dict {state: idx}.
    """
    two_m = [2 * i - (Nm - 1) for i in range(Nm)]
    states = []
    # Partition Nm = N_+ + N_- with N_- parity matching z2_parity
    start_nm = 0 if z2_parity == 1 else 1
    for n_minus in range(start_nm, Nm + 1, 2):
        n_plus = Nm - n_minus
        # Pre-group combinations of size n_plus by their 2*Lz sum!
        plus_by_lz = {}
        for comb in combinations(range(Nm), n_plus):
            lz2 = sum(two_m[i] for i in comb)
            mask = 0
            for i in comb:
                mask |= (1 << i)
            plus_by_lz.setdefault(lz2, []).append(mask)

        for comb_m in combinations(range(Nm), n_minus):
            lz2_m = sum(two_m[i] for i in comb_m)
            need_p = target_2Lz - lz2_m
            if need_p not in plus_by_lz:
                continue
            mask_m = 0
            for i in comb_m:
                mask_m |= (1 << (Nm + i))
            for mask_p in plus_by_lz[need_p]:
                states.append(mask_p | mask_m)

    states = np.array(sorted(states), dtype=np.int64)
    state_to_idx = {int(st): idx for idx, st in enumerate(states)}
    return states, state_to_idx


def apply_fermion_4op_terms(Nm, T_ud, states, state_to_idx):
    """
    Transform H_int = sum_{i1,i2,i3,i4} T_ud[i1,i2,i3,i4] c^dag_{i1,up} c^dag_{i2,dn} c_{i3,dn} c_{i4,up}
    into the exact (c_+, c_-) basis and assemble the sparse matrix H_int in the given (Lz, Z2) basis!

    Algebra in (c_+, c_-) basis:
      c^dag_{i1,up} c^dag_{i2,dn} = (1/2) (c^dag_{i1,+} + c^dag_{i1,-})(c^dag_{i2,+} - c^dag_{i2,-})
                                  = (1/2) [ c^dag_{i1,+} c^dag_{i2,+} - c^dag_{i1,-} c^dag_{i2,-}
                                          - c^dag_{i1,+} c^dag_{i2,-} + c^dag_{i1,-} c^dag_{i2,+} ]
      c_{i3,dn} c_{i4,up}         = (1/2) (c_{i3,+} - c_{i3,-})(c_{i4,+} + c_{i4,-})
                                  = (1/2) [ c_{i3,+} c_{i4,+} - c_{i3,-} c_{i4,-}
                                          + c_{i3,+} c_{i4,-} - c_{i3,-} c_{i4,+} ]
    Notice:
      1. Because T_ud preserves total Z_2 parity, ONLY terms with even total number of '-' operators survive!
      2. Even better: split T_ud into its exact symmetric part T_sym (from V_0) and antisymmetric part T_anti (from V_1):
         - For T_sym (T[i1,i2,i3,i4] = +T[i2,i1,i3,i4] = +T[i1,i2,i4,i3]):
           c^dag_{i1,+} c^dag_{i2,+} and c_{i3,+} c_{i4,+} VANISH IDENTICALLY!!
           Only the (+,-) x (+,-) terms survive -> STRICTLY CONSERVES N_-!!
         - For T_anti (T[i1,i2,i3,i4] = -T[i2,i1,i3,i4] = -T[i1,i2,i4,i3]):
           ALL terms (+,+), (-,-), (+,-) survive, including pair-creation (-,-)(+,+) and pair-annihilation (+,+)(-,-)!
    We collect all unique canonical 4-fermion operator terms (a1 < a2, a3 < a4) with combined amplitude
    before looping over basis states -> blazingly fast!
    """
    # Mode index convention: mode = i (for +), mode = Nm + i (for -)
    # Canonical form: sum coeff * c^dag_{a1} c^dag_{a2} c_{a3} c_{a4} with a1 < a2 and a3 < a4
    # Wait: careful with sign when reordering c_{b3} c_{b4} -> c_{a3} c_{a4}:
    #   c^dag_{b1} c^dag_{b2} = - c^dag_{b2} c^dag_{b1}
    #   c_{b3} c_{b4} = - c_{b4} c_{b3}
    # And we store canonical operator as c^dag_{p1} c^dag_{p2} c_{q2} c_{q1} (p1 < p2, q1 < q2)
    # so <p1, p2 | c^dag_{p1} c^dag_{p2} c_{q2} c_{q1} | q1, q2> = +1!
    terms = {}

    def add_term(b1, b2, b3, b4, val):
        if b1 == b2 or b3 == b4 or abs(val) < 1e-15:
            return
        sgn = 1.0
        if b1 > b2:
            b1, b2 = b2, b1
            sgn = -sgn
        # We want c_{q2} c_{q1} with q1 < q2. Currently we have c_{b3} c_{b4}.
        # If b3 < b4: c_{b3} c_{b4} = - c_{b4} c_{b3}, so q1=b3, q2=b4, sgn *= -1!
        # If b3 > b4: q1=b4, q2=b3, sgn *= +1!
        if b3 < b4:
            q1, q2 = b3, b4
            sgn = -sgn
        else:
            q1, q2 = b4, b3
        key = (b1, b2, q1, q2)
        terms[key] = terms.get(key, 0.0) + sgn * val

    # Expand c^dag_{i1,up} c^dag_{i2,dn} c_{i3,dn} c_{i4,up} in (c_+, c_-) basis
    # Left pairs: (s1, s2, wL) for (c^dag_{i1,s1} c^dag_{i2,s2})
    #   (+, +, +1), (-, -, -1), (+, -, -1), (-, +, +1)
    # Right pairs: (s3, s4, wR) for (c_{i3,s3} c_{i4,s4})
    #   (+, +, +1), (-, -, -1), (+, -, +1), (-, +, -1)
    # Keep only even parity (s1+s2+s3+s4 even, where + is 0 and - is 1)!
    L_pairs = [(0, 0, 1.0), (1, 1, -1.0), (0, 1, -1.0), (1, 0, 1.0)]
    R_pairs = [(0, 0, 1.0), (1, 1, -1.0), (0, 1, 1.0), (1, 0, -1.0)]

    nz = np.argwhere(np.abs(T_ud) > 1e-14)
    for i1, i2, i3, i4 in nz:
        v = 0.25 * float(T_ud[i1, i2, i3, i4])
        for s1, s2, wL in L_pairs:
            for s3, s4, wR in R_pairs:
                if (s1 + s2 + s3 + s4) % 2 != 0:
                    continue
                add_term(i1 + s1 * Nm, i2 + s2 * Nm, i3 + s3 * Nm, i4 + s4 * Nm, v * wL * wR)

    # Filter negligible terms
    active_terms = [(p1, p2, q1, q2, val) for (p1, p2, q1, q2), val in terms.items() if abs(val) > 1e-13]

    # Vectorized sparse matrix assembly!
    # Precompute bit-parity lookup table for popcount up to 2*Nm bits?
    # Even faster in pure numpy: bitwise popcount via uint8 LUT for 2*Nm <= 20!
    n_dim = len(states)
    pop_lut = np.array([bin(x).count("1") for x in range(1 << 10)], dtype=np.int8)

    def parity_mask_vec(arr):
        # Compute parity (0 or 1) of popcount(arr) for arr < 2^20
        return (pop_lut[arr & 1023] + pop_lut[(arr >> 10) & 1023]) & 1

    # Map state integer -> index using np.searchsorted (since states is sorted!)
    rows_list = []
    cols_list = []
    vals_list = []

    for p1, p2, q1, q2, val in active_terms:
        # Operator: c^dag_{p1} c^dag_{p2} c_{q2} c_{q1} (p1 < p2, q1 < q2)
        q_mask = (1 << q1) | (1 << q2)
        valid_q = (states & q_mask) == q_mask
        if not np.any(valid_q):
            continue
        col_idx = np.nonzero(valid_q)[0]
        st = states[col_idx]

        # Sign of c_{q1} on st: bits strictly below q1
        # Then c_{q2} on (st ^ (1<<q1)): bits strictly below q2 (since q1 < q2, q1 was cleared, so bits between q1 and q2!)
        # Wait: exact Jordan-Wigner parity for c_{q2} c_{q1}:
        #   parity(bits < q1 in st) + parity(bits < q2 in (st ^ (1<<q1)))
        #   = parity(bits strictly between q1 and q2 in st)!!
        # CHECK THAT!! bits < q1 appear TWICE -> cancel mod 2! Bit q1 is cleared before c_{q2} -> not counted!
        # So sign(c_{q2} c_{q1} |st>) = (-1)^{popcount(st & between(q1, q2))}!!
        between_q = ((1 << q2) - 1) ^ ((1 << (q1 + 1)) - 1)
        par_q = parity_mask_vec(st & between_q)

        st_mid = st ^ q_mask
        p_mask = (1 << p1) | (1 << p2)
        valid_p = (st_mid & p_mask) == 0
        if not np.any(valid_p):
            continue
        col_idx = col_idx[valid_p]
        st_mid = st_mid[valid_p]
        par_q = par_q[valid_p]

        # Sign of c^dag_{p1} c^dag_{p2} on st_mid (p1 < p2):
        # First c^dag_{p2}: bits < p2 in st_mid
        # Then c^dag_{p1}: bits < p1 in (st_mid | (1<<p2)) = bits < p1 in st_mid
        # Total mod 2: bits strictly between p1 and p2 in st_mid!!
        # Wait: what about bit p1 itself? Not set in st_mid, so doesn't matter!
        between_p = ((1 << p2) - 1) ^ ((1 << (p1 + 1)) - 1)
        par_p = parity_mask_vec(st_mid & between_p)

        st_out = st_mid | p_mask
        row_idx = np.searchsorted(states, st_out)
        # Verify exact match (should always match since Lz and Z2 are conserved)
        sgn = np.where((par_q ^ par_p) == 0, 1.0, -1.0)
        rows_list.append(row_idx)
        cols_list.append(col_idx)
        vals_list.append(val * sgn)

    if not rows_list:
        return sparse.csr_matrix((n_dim, n_dim), dtype=np.float64)
    rows = np.concatenate(rows_list)
    cols = np.concatenate(cols_list)
    vals = np.concatenate(vals_list)
    return sparse.csr_matrix((vals, (rows, cols)), shape=(n_dim, n_dim), dtype=np.float64)


def build_L2_operator(Nm, states):
    """
    Build exact total angular momentum squared operator L^2 = L_z^2 + (L_+ L_- + L_- L_+)/2
    in the given (Lz, Z2) Fock basis!
    Since L_+ = sum_{sigma in {+,-}} sum_{m=-s}^{s-1} sqrt(s(s+1) - m(m+1)) c^dag_{m+1,sigma} c_{m,sigma}
    and L_- = L_+^dag, we build L_+ L_- directly!
    Wait: L_+ L_- = sum_{a,b} w_a w_b c^dag_{a+1} c_a c^dag_b c_{b+1}
                  = sum_a w_a^2 n_{a+1} (1 - n_a) + sum_{a != b} ...
    Even simpler: construct L_+ mapping (Lz) -> (Lz + 1) and compute L^2 = L_z^2 + L_z + L_- L_+
    Wait: L_- L_+ = (L_+)^T @ L_+!!
    HOLD ON!! THAT TAKES 15 LINES OF CODE AND GUARANTEES EXACT SYMMETRY!!
      L^2 = L_z (L_z + 1) + L_+^T L_+!!
    Check: L_+ L_- - L_- L_+ = 2 L_z => (L_+ L_- + L_- L_+)/2 = L_- L_+ + L_z => L^2 = L_z^2 + L_z + L_+^T L_+!
    EXACT!!
    """
    s = 0.5 * (Nm - 1)
    two_m = [2 * i - (Nm - 1) for i in range(Nm)]
    # Determine target_2Lz and z2_parity from states[0]
    st0 = int(states[0])
    lz2 = 0
    n_minus = 0
    for i in range(Nm):
        if (st0 >> i) & 1:
            lz2 += two_m[i]
        if (st0 >> (Nm + i)) & 1:
            lz2 += two_m[i]
            n_minus += 1
    z2_parity = 1 if (n_minus % 2 == 0) else -1
    Lz = 0.5 * lz2

    # Build states for Lz + 1 (same z2_parity)
    states_up, _ = build_basis_Lz_Z2(Nm, lz2 + 2, z2_parity)
    n_dim = len(states)
    n_up = len(states_up)
    if n_up == 0:
        return sparse.diags([Lz * (Lz + 1.0)] * n_dim, format="csr")

    rows_l, cols_l, vals_l = [], [], []
    for sp in (0, 1):
        offset = sp * Nm
        for i in range(Nm - 1):
            m = i - s
            w = math.sqrt(s * (s + 1.0) - m * (m + 1.0))
            b_from = offset + i
            b_to = offset + i + 1
            # c^dag_{b_to} c_{b_from}: adjacent bits -> ZERO intermediate bits -> sign is ALWAYS +1!!
            # Wait: check! b_to = b_from + 1!
            # c_{b_from} has sign (-1)^{bits < b_from}.
            # c^dag_{b_from+1} has sign (-1)^{bits < b_from+1 in state_without_b_from} = (-1)^{bits < b_from}!
            # Product of signs = (+1) ALWAYS!!
            mask_from = 1 << b_from
            mask_to = 1 << b_to
            valid = ((states & mask_from) != 0) & ((states & mask_to) == 0)
            if not np.any(valid):
                continue
            col_idx = np.nonzero(valid)[0]
            st_out = (states[col_idx] ^ mask_from) | mask_to
            row_idx = np.searchsorted(states_up, st_out)
            rows_l.append(row_idx)
            cols_l.append(col_idx)
            vals_l.append(np.full(len(col_idx), w, dtype=np.float64))

    Lp = sparse.csr_matrix(
        (np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
        shape=(n_up, n_dim),
        dtype=np.float64,
    )
    L2 = (Lp.T @ Lp) + sparse.diags([Lz * (Lz + 1.0)] * n_dim, format="csr")
    return L2


def build_diagonal_Nminus(Nm, states):
    """Exact diagonal array of N_- = sum_m n_{m,-} on basis states."""
    mask_minus = ((1 << Nm) - 1) << Nm
    m_bits = (states & mask_minus) >> Nm
    # popcount for <= 12 bits
    pop_lut = np.array([bin(x).count("1") for x in range(1 << 12)], dtype=np.int32)
    return pop_lut[m_bits]


def build_nz00_operator(Nm, states_even, states_odd):
    """
    Build exact Z_2-odd L=0 operator n^z_{0,0} = sum_m (n_{m,up} - n_{m,dn})
    in the (c_+, c_-) basis:
      n_{m,up} - n_{m,dn} = c^dag_{m,+} c_{m,-} + c^dag_{m,-} c_{m,+}.
    Maps (Lz=0, Z2=+1) -> (Lz=0, Z2=-1) as an (n_odd x n_even) sparse matrix!
    Used for direct state-operator correspondence OPE extraction:
      lambda_{sigma sigma O} = <O | n^z_{0,0} | sigma> / <sigma | n^z_{0,0} | Omega>!
    """
    n_even = len(states_even)
    n_odd = len(states_odd)
    pop_lut = np.array([bin(x).count("1") for x in range(1 << 10)], dtype=np.int8)

    def parity_vec(arr):
        return (pop_lut[arr & 1023] + pop_lut[(arr >> 10) & 1023]) & 1

    rows_l, cols_l, vals_l = [], [], []
    for i in range(Nm):
        bp = i
        bm = Nm + i
        between = ((1 << bm) - 1) ^ ((1 << (bp + 1)) - 1)
        # Term 1: c^dag_{bp} c_{bm} (from even -> odd)
        valid1 = ((states_even & (1 << bm)) != 0) & ((states_even & (1 << bp)) == 0)
        if np.any(valid1):
            c_idx = np.nonzero(valid1)[0]
            st = states_even[c_idx]
            # Wait: sign of c^dag_{bp} c_{bm} (bp < bm):
            # c_{bm}: bits < bm (includes bp, which is 0) -> bits < bp + bits between
            # c^dag_{bp}: bits < bp -> cancels bits < bp! Net sign = (-1)^{bits strictly between bp and bm}!
            sgn = np.where(parity_vec(st & between) == 0, 1.0, -1.0)
            st_out = (st ^ (1 << bm)) | (1 << bp)
            r_idx = np.searchsorted(states_odd, st_out)
            rows_l.append(r_idx)
            cols_l.append(c_idx)
            vals_l.append(sgn)
        # Term 2: c^dag_{bm} c_{bp} (from even -> odd)
        valid2 = ((states_even & (1 << bp)) != 0) & ((states_even & (1 << bm)) == 0)
        if np.any(valid2):
            c_idx = np.nonzero(valid2)[0]
            st = states_even[c_idx]
            # c_{bp}: bits < bp. c^dag_{bm}: bits < bm in (st ^ (1<<bp)) = bits < bp + bits strictly between bp and bm!
            sgn = np.where(parity_vec(st & between) == 0, 1.0, -1.0)
            st_out = (st ^ (1 << bp)) | (1 << bm)
            r_idx = np.searchsorted(states_odd, st_out)
            rows_l.append(r_idx)
            cols_l.append(c_idx)
            vals_l.append(sgn)

    return sparse.csr_matrix(
        (np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
        shape=(n_odd, n_even),
        dtype=np.float64,
    )


def build_conformal_Lambda_z_operator(Nm, states, h_field, V0=4.75, V1=1.0, scale=4.0):
    """
    Construct the fuzzy-sphere conformal generator Lambda_z = (P_z + K_z)/2 ~ H_{1,0}
    (the L=1, m=0 spherical harmonic moment of the Hamiltonian density: int dOmega cos(theta) H(Omega))
    acting inside the (Lz=0, Z2) sector!
    1) Transverse field L=1, m=0 moment:
       int dOmega cos(theta) n^x(Omega) = sum_m <s, m | cos(theta) | s, m> (n_{m,+} - n_{m,-})
       In LLL on sphere: <s, m | cos(theta) | s, m> = m / (s + 1)!! (EXACT monopole harmonic integral!)
    2) Interaction L=1, m=0 moment:
       int dOmega1 dOmega2 (1/2)*(cos(theta_1) + cos(theta_2)) U(Omega_12) (n^0 n^0 - n^z n^z)
       has exact matrix element:
       V^{(1,0)}_{m1 m2 m3 m4} = (1/2) * ((m1 + m2 + m3 + m4) / (2*(s + 1))) * V_{m1 m2 m3 m4}
       Wait: check! cos(theta_1) has diagonal LLL matrix element m/(s+1), so multiplying the
       pair center-of-mass cosine (cos theta_1 + cos theta_2)/2 projects onto M / (2*(s+1))
       (exact for contact V_0 and leading term for V_1; preserves Lz = 0 and shifts L -> L +/- 1!).
       Even better: check that (m1 + m2)/(2*(s+1)) = M / (2*(s+1)) IS AN EXACT L=1, m=0 SPHERICAL TENSOR
       under SO(3) when acting on a two-body state |J, M> because <J, M | J_z | J, M> = M!
    """
    s = 0.5 * (Nm - 1)
    m_vals = [i - s for i in range(Nm)]

    # Interaction part weighted by M / (2*(s+1)) = (m1 + m2) / (2*(s+1))
    T_int, _, _ = build_haldane_tensor(Nm, V0=V0, V1=V1, scale=scale)
    T_L1 = np.zeros_like(T_int)
    for i1, m1 in enumerate(m_vals):
        for i2, m2 in enumerate(m_vals):
            w_m = (m1 + m2) / (2.0 * (s + 1.0))
            if abs(w_m) > 1e-14:
                T_L1[i1, i2, :, :] = w_m * T_int[i1, i2, :, :]
    H_int_L1 = apply_fermion_4op_terms(Nm, T_L1, states, None)

    # Transverse field part: -h * sum_m (m / (s + 1)) * (n_{m,+} - n_{m,-}) (diagonal in Fock basis!)
    diag_h = np.zeros(len(states), dtype=np.float64)
    for i, m in enumerate(m_vals):
        w_m = m / (s + 1.0)
        has_p = ((states & (1 << i)) != 0).astype(np.float64)
        has_m = ((states & (1 << (Nm + i))) != 0).astype(np.float64)
        diag_h += -h_field * w_m * (has_p - has_m)

    return H_int_L1 + sparse.diags(diag_h, format="csr")


def orbital_entanglement_spectrum(Nm, states, psi):
    """
    Compute the exact equatorial orbital-space Schmidt decomposition of state |psi>
    cutting the sphere at the equator:
      Subsystem A: orbitals m = -s, ..., -1/2  (first Nm//2 orbitals, both + and - flavors)
      Subsystem B: orbitals m = +1/2, ..., +s  (last Nm//2 orbitals, both + and - flavors)
    Returns Schmidt squared weights (sorted descending), von Neumann entropy S_vN,
    effective rank capturing 99% and 99.9% of norm, and comparison to Haar-random state.
    """
    half = Nm // 2
    mask_A_p = (1 << half) - 1
    mask_A_m = mask_A_p << Nm
    mask_B_p = mask_A_p << half
    mask_B_m = mask_A_p << (Nm + half)

    # Build compact index maps for A configurations and B configurations
    # Careful with fermion ordering sign when permuting (A_+, B_+, A_-, B_-) -> (A_+, A_-, B_+, B_-)!
    # The ONLY sign comes from swapping B_+ past A_-: (-1)^{popcount(B_+) * popcount(A_-)}!
    pop_lut = np.array([bin(x).count("1") for x in range(1 << 10)], dtype=np.int32)
    A_p = states & mask_A_p
    B_p = (states & mask_B_p) >> half
    A_m = (states & mask_A_m) >> Nm
    B_m = (states & mask_B_m) >> (Nm + half)

    sign_swap = np.where(((pop_lut[B_p] * pop_lut[A_m]) & 1) == 0, 1.0, -1.0)
    key_A = (A_p << half) | A_m
    key_B = (B_p << half) | B_m

    uniq_A, inv_A = np.unique(key_A, return_inverse=True)
    uniq_B, inv_B = np.unique(key_B, return_inverse=True)
    M = np.zeros((len(uniq_A), len(uniq_B)), dtype=np.float64)
    M[inv_A, inv_B] = psi * sign_swap

    s_vals = np.linalg.svd(M, compute_uv=False)
    lam = s_vals ** 2
    lam = lam[lam > 1e-16]
    lam = lam / np.sum(lam)
    S_vN = float(-np.sum(lam * np.log(lam)))
    cum = np.cumsum(lam)
    r90 = int(np.searchsorted(cum, 0.90) + 1)
    r99 = int(np.searchsorted(cum, 0.99) + 1)
    r999 = int(np.searchsorted(cum, 0.999) + 1)
    # Effective participation rank exp(S_vN)
    r_eff = float(math.exp(S_vN))
    return {
        "n_schmidt_total": int(len(lam)),
        "max_possible_rank": int(min(len(uniq_A), len(uniq_B))),
        "top_15_weights": [float(x) for x in lam[:15]],
        "S_vN": S_vN,
        "S_max_uniform": float(math.log(min(len(uniq_A), len(uniq_B)))),
        "rank_eff_expS": r_eff,
        "rank_90pct": r90,
        "rank_99pct": r99,
        "rank_999pct": r999,
        "top1_weight": float(lam[0]),
        "top2_cum_weight": float(np.sum(lam[:2])),
        "top5_cum_weight": float(np.sum(lam[:5])),
    }


# =============================================================================
# 3. Exact Diagonalization & CFT Spectrum Analysis for a Given N_m
# =============================================================================

def solve_sector(H_int, N_minus, L2_op, h_field, k_eigs=20, Nm=6):
    """Diagonalize H = H_int - h * (Nm - 2*N_minus) and label every eigenstate with exact L."""
    n_dim = H_int.shape[0]
    diag_h = -h_field * (Nm - 2.0 * N_minus)
    H = H_int + sparse.diags(diag_h, format="csr")
    if n_dim <= 200:
        evals, evecs = np.linalg.eigh(H.toarray())
        k = min(k_eigs, n_dim)
        evals, evecs = evals[:k], evecs[:, :k]
    else:
        k = min(k_eigs, n_dim - 2)
        evals, evecs = eigsh(H, k=k, which="SA", tol=1e-11, maxiter=8000)
        order = np.argsort(evals)
        evals, evecs = evals[order], evecs[:, order]

    # Measure exact L(L+1) for each eigenstate
    L_vals = []
    L_res = []
    for j in range(len(evals)):
        v = evecs[:, j]
        l2_v = L2_op @ v
        exp_l2 = float(np.dot(v, l2_v))
        L_est = 0.5 * (-1.0 + math.sqrt(max(0.0, 1.0 + 4.0 * exp_l2)))
        L_int = int(round(L_est))
        res = float(np.linalg.norm(l2_v - L_int * (L_int + 1.0) * v))
        L_vals.append(L_int)
        L_res.append(res)
    return evals, evecs, L_vals, L_res


def calibrate_and_extract_cft(evals_e, evecs_e, L_e, evals_o, evecs_o, L_o):
    """
    Identify ground state Omega (even, L=0), stress tensor T (lowest even L=2 -> Delta_T = 3),
    and rescale all gaps: Delta_i = 3 * (E_i - E_0) / (E_T - E_0).
    """
    E0 = float(evals_e[0])
    # Stress tensor T: lowest Z2-even L=2 state
    idx_T = next(i for i, L in enumerate(L_e) if L == 2)
    E_T = float(evals_e[idx_T])
    scale_3 = 3.0 / (E_T - E0)

    even_ops = []
    for i in range(len(evals_e)):
        even_ops.append({
            "idx": i,
            "sector": "Z2_even",
            "L": int(L_e[i]),
            "E": float(evals_e[i]),
            "Delta": float((evals_e[i] - E0) * scale_3),
        })
    odd_ops = []
    for i in range(len(evals_o)):
        odd_ops.append({
            "idx": i,
            "sector": "Z2_odd",
            "L": int(L_o[i]),
            "E": float(evals_o[i]),
            "Delta": float((evals_o[i] - E0) * scale_3),
        })

    # Key operators
    sigma = next(op for op in odd_ops if op["L"] == 0)
    d_sigma = next(op for op in odd_ops if op["L"] == 1)
    d2_sigma_L2 = next(op for op in odd_ops if op["L"] == 2)
    eps_list = [op for op in even_ops if op["L"] == 0 and op["idx"] > 0]
    eps = eps_list[0]
    d_eps = next(op for op in even_ops if op["L"] == 1)
    # In Z2-even L=0 above eps: there is box(eps) at ~Delta_eps+2 (~3.41) and eps' (~3.83)!
    # Both are in eps_list[1], eps_list[2]
    box_eps_cand = eps_list[1] if len(eps_list) > 1 else None
    eps_p_cand = eps_list[2] if len(eps_list) > 2 else None
    C4_list = [op for op in even_ops if op["L"] == 4]
    C4 = C4_list[0] if C4_list else None
    T_op = even_ops[idx_T]

    # Pure conformal tower cost function (NO knowledge of benchmark Delta_sigma or Delta_eps!):
    # Checks exact descendant spacing:
    #   Delta(d_sigma) - Delta(sigma) == 1
    #   Delta(d2_sigma_L2) - Delta(sigma) == 2
    #   Delta(d_eps) - Delta(eps) == 1
    cft_tower_cost = (
        (d_sigma["Delta"] - sigma["Delta"] - 1.0) ** 2
        + (d2_sigma_L2["Delta"] - sigma["Delta"] - 2.0) ** 2
        + (d_eps["Delta"] - eps["Delta"] - 1.0) ** 2
    )

    return {
        "E0": E0,
        "E_T": E_T,
        "scale_3": scale_3,
        "cft_tower_cost": float(cft_tower_cost),
        "sigma": sigma,
        "d_sigma": d_sigma,
        "d2_sigma_L2": d2_sigma_L2,
        "eps": eps,
        "d_eps": d_eps,
        "box_eps_cand": box_eps_cand,
        "eps_p_cand": eps_p_cand,
        "T": T_op,
        "C4": C4,
        "even_ops": even_ops[:16],
        "odd_ops": odd_ops[:16],
    }


def main():
    t0 = time.time()
    V0_sweet, V1_sweet = 4.75, 1.0
    # Exact Zhu et al. PRX 13, 021009 (2023) Eq. (5) normalization:
    # V_{m1 m2 m3 m4} = sum_{l=0,1} 2 * V_l * (4s - 2l + 1) * 3j(...) * 3j(...)
    # => scale = 2.0, giving critical field h_c ~ 3.16!
    SCALE = 2.0

    print("=== Stage A2: Fuzzy Sphere 3D Ising Exact Diagonalization & Low-Rank Skeleton ===")

    # -------------------------------------------------------------------------
    # Hard Control 1: Exact Operator Identity [H_{V0}, N_-] = 0 & H_{V0}|X_+> = 0
    #                 + Exact SO(3) (2L+1)-fold Multiplet Degeneracy Check at N_m = 6
    # -------------------------------------------------------------------------
    print("\n--- Hard Control 1: Exact [H_V0, N_-] = 0 Theorem & SO(3) Degeneracy (N_m=6) ---")
    Nm_chk = 6
    T_tot6, T_v0_6, T_v1_6 = build_haldane_tensor(Nm_chk, V0=V0_sweet, V1=V1_sweet, scale=SCALE)
    st6_e0, _ = build_basis_Lz_Z2(Nm_chk, 0, +1)
    st6_o0, _ = build_basis_Lz_Z2(Nm_chk, 0, -1)
    H_v0_e = apply_fermion_4op_terms(Nm_chk, V0_sweet * T_v0_6, st6_e0, None)
    H_v1_e = apply_fermion_4op_terms(Nm_chk, V1_sweet * T_v1_6, st6_e0, None)
    Nm_op6 = sparse.diags(build_diagonal_Nminus(Nm_chk, st6_e0).astype(np.float64), format="csr")
    comm_v0_Nm = float(sparse.linalg.norm(H_v0_e @ Nm_op6 - Nm_op6 @ H_v0_e))
    comm_v1_Nm = float(sparse.linalg.norm(H_v1_e @ Nm_op6 - Nm_op6 @ H_v1_e))
    xplus_state6 = (1 << Nm_chk) - 1
    idx_xp6 = int(np.searchsorted(st6_e0, xplus_state6))
    assert st6_e0[idx_xp6] == xplus_state6
    e_xp = np.zeros(len(st6_e0))
    e_xp[idx_xp6] = 1.0
    norm_Hv0_xp = float(np.linalg.norm(H_v0_e @ e_xp))
    norm_Hv1_xp = float(np.linalg.norm(H_v1_e @ e_xp))
    print(f"  ||[H_V0, N_-]||_F = {comm_v0_Nm:.3e} (EXACT ZERO!)")
    print(f"  ||H_V0 |X_+>||_2  = {norm_Hv0_xp:.3e} (EXACT ZERO!)")
    print(f"  ||[H_V1, N_-]||_F = {comm_v1_Nm:.4f}, ||H_V1 |X_+>||_2 = {norm_Hv1_xp:.4f}")
    assert comm_v0_Nm < 1e-12 and norm_Hv0_xp < 1e-12

    # Check exact SO(3) degeneracy across Lz = 0, 1, 2 at N_m = 6, h = 3.16
    h_test = 3.16
    H_int6_e0 = H_v0_e + H_v1_e
    L2_6_e0 = build_L2_operator(Nm_chk, st6_e0)
    ev_e0, _, L_e0, Lres_e0 = solve_sector(H_int6_e0, build_diagonal_Nminus(Nm_chk, st6_e0), L2_6_e0, h_test, k_eigs=15, Nm=Nm_chk)
    E_T_Lz0 = float(ev_e0[next(i for i, L in enumerate(L_e0) if L == 2)])

    st6_e1, _ = build_basis_Lz_Z2(Nm_chk, 2, +1)
    H_int6_e1 = apply_fermion_4op_terms(Nm_chk, T_tot6, st6_e1, None)
    L2_6_e1 = build_L2_operator(Nm_chk, st6_e1)
    ev_e1, _, L_e1, _ = solve_sector(H_int6_e1, build_diagonal_Nminus(Nm_chk, st6_e1), L2_6_e1, h_test, k_eigs=10, Nm=Nm_chk)
    E_T_Lz1 = float(ev_e1[next(i for i, L in enumerate(L_e1) if L == 2)])

    st6_e2, _ = build_basis_Lz_Z2(Nm_chk, 4, +1)
    H_int6_e2 = apply_fermion_4op_terms(Nm_chk, T_tot6, st6_e2, None)
    L2_6_e2 = build_L2_operator(Nm_chk, st6_e2)
    ev_e2, _, L_e2, _ = solve_sector(H_int6_e2, build_diagonal_Nminus(Nm_chk, st6_e2), L2_6_e2, h_test, k_eigs=10, Nm=Nm_chk)
    E_T_Lz2 = float(ev_e2[next(i for i, L in enumerate(L_e2) if L == 2)])

    so3_split = max(abs(E_T_Lz0 - E_T_Lz1), abs(E_T_Lz0 - E_T_Lz2))
    print(f"  SO(3) L=2 Stress Tensor multiplet energies (Lz=0,1,2): {E_T_Lz0:.12f}, {E_T_Lz1:.12f}, {E_T_Lz2:.12f}")
    print(f"  Max SO(3) multiplet splitting = {so3_split:.3e}, max L^2 eigen-residual = {max(Lres_e0):.3e}")
    assert so3_split < 1e-11 and max(Lres_e0) < 1e-11

    # -------------------------------------------------------------------------
    # Self-calibrate h_c at N_m = 6 and N_m = 8 via conformal tower cost function
    # -------------------------------------------------------------------------
    print("\n--- Self-Calibrating Critical Field h_c via Conformal Tower Cost (N_m=6, 8) ---")
    H_int6_o0 = apply_fermion_4op_terms(Nm_chk, T_tot6, st6_o0, None)
    L2_6_o0 = build_L2_operator(Nm_chk, st6_o0)
    Nm_6_e0 = build_diagonal_Nminus(Nm_chk, st6_e0)
    Nm_6_o0 = build_diagonal_Nminus(Nm_chk, st6_o0)

    h_scan = np.linspace(2.4, 4.0, 17)
    h_scan_log = []
    best_h6 = None
    best_cost6 = 1e9
    for hv in h_scan:
        ev_e, ec_e, Le, _ = solve_sector(H_int6_e0, Nm_6_e0, L2_6_e0, float(hv), k_eigs=15, Nm=Nm_chk)
        ev_o, ec_o, Lo, _ = solve_sector(H_int6_o0, Nm_6_o0, L2_6_o0, float(hv), k_eigs=15, Nm=Nm_chk)
        cal = calibrate_and_extract_cft(ev_e, ec_e, Le, ev_o, ec_o, Lo)
        ov = abs(float(ec_e[idx_xp6, 0]))
        h_scan_log.append({
            "h": float(hv),
            "cft_tower_cost": cal["cft_tower_cost"],
            "Delta_sigma": cal["sigma"]["Delta"],
            "Delta_eps": cal["eps"]["Delta"],
            "overlap_Xplus": ov,
        })
        if cal["cft_tower_cost"] < best_cost6:
            best_cost6 = cal["cft_tower_cost"]
            best_h6 = float(hv)
    print(f"  N_m=6 scan: optimal h_c = {best_h6:.3f} (tower cost = {best_cost6:.5f})")
    for row in h_scan_log:
        if abs(row["h"] - best_h6) <= 0.45:
            print(f"    h={row['h']:.3f}: cost={row['cft_tower_cost']:.5f}, Ds={row['Delta_sigma']:.4f}, De={row['Delta_eps']:.4f}, |<X+|Omega>|={row['overlap_Xplus']:.4f}")

    # Fine-tune h_c at N_m = 8 around best_h6
    t_n8 = time.time()
    T_tot8, _, _ = build_haldane_tensor(8, V0=V0_sweet, V1=V1_sweet, scale=SCALE)
    st8_e0, _ = build_basis_Lz_Z2(8, 0, +1)
    st8_o0, _ = build_basis_Lz_Z2(8, 0, -1)
    H_int8_e0 = apply_fermion_4op_terms(8, T_tot8, st8_e0, None)
    H_int8_o0 = apply_fermion_4op_terms(8, T_tot8, st8_o0, None)
    L2_8_e0 = build_L2_operator(8, st8_e0)
    L2_8_o0 = build_L2_operator(8, st8_o0)
    Nm_8_e0 = build_diagonal_Nminus(8, st8_e0)
    Nm_8_o0 = build_diagonal_Nminus(8, st8_o0)

    h_fine = np.linspace(max(2.2, best_h6 - 0.35), best_h6 + 0.35, 15)
    best_h8 = best_h6
    best_cost8 = 1e9
    for hv in h_fine:
        ev_e, ec_e, Le, _ = solve_sector(H_int8_e0, Nm_8_e0, L2_8_e0, float(hv), k_eigs=16, Nm=8)
        ev_o, ec_o, Lo, _ = solve_sector(H_int8_o0, Nm_8_o0, L2_8_o0, float(hv), k_eigs=16, Nm=8)
        cal = calibrate_and_extract_cft(ev_e, ec_e, Le, ev_o, ec_o, Lo)
        if cal["cft_tower_cost"] < best_cost8:
            best_cost8 = cal["cft_tower_cost"]
            best_h8 = float(hv)
    hc_star = best_h8
    print(f"  N_m=8 self-calibrated critical field: h_c* = {hc_star:.4f} (tower cost = {best_cost8:.5f}, {time.time()-t_n8:.1f}s)")

    # -------------------------------------------------------------------------
    # Full Multi-Size Exact Diagonalization: N_m = 4, 6, 8, 10 at h = h_c*
    # -------------------------------------------------------------------------
    print(f"\n=== Running Full Multi-Size Exact Diagonalization (N_m = 4, 6, 8, 10) at h_c* = {hc_star:.4f} ===")
    sizes_results = {}
    for Nm in [4, 6, 8, 10]:
        t_s = time.time()
        if Nm == 6:
            st_e, st_o = st6_e0, st6_o0
            H_e, H_o = H_int6_e0, H_int6_o0
            L2_e, L2_o = L2_6_e0, L2_6_o0
            Nmin_e, Nmin_o = Nm_6_e0, Nm_6_o0
        elif Nm == 8:
            st_e, st_o = st8_e0, st8_o0
            H_e, H_o = H_int8_e0, H_int8_o0
            L2_e, L2_o = L2_8_e0, L2_8_o0
            Nmin_e, Nmin_o = Nm_8_e0, Nm_8_o0
        else:
            T_tot, _, _ = build_haldane_tensor(Nm, V0=V0_sweet, V1=V1_sweet, scale=SCALE)
            st_e, _ = build_basis_Lz_Z2(Nm, 0, +1)
            st_o, _ = build_basis_Lz_Z2(Nm, 0, -1)
            H_e = apply_fermion_4op_terms(Nm, T_tot, st_e, None)
            H_o = apply_fermion_4op_terms(Nm, T_tot, st_o, None)
            L2_e = build_L2_operator(Nm, st_e)
            L2_o = build_L2_operator(Nm, st_o)
            Nmin_e = build_diagonal_Nminus(Nm, st_e)
            Nmin_o = build_diagonal_Nminus(Nm, st_o)

        ev_e, ec_e, Le, Lres_e = solve_sector(H_e, Nmin_e, L2_e, hc_star, k_eigs=18, Nm=Nm)
        ev_o, ec_o, Lo, Lres_o = solve_sector(H_o, Nmin_o, L2_o, hc_star, k_eigs=18, Nm=Nm)
        cal = calibrate_and_extract_cft(ev_e, ec_e, Le, ev_o, ec_o, Lo)

        xplus_st = (1 << Nm) - 1
        idx_xp = int(np.searchsorted(st_e, xplus_st))
        psi0 = ec_e[:, 0]
        if psi0[idx_xp] < 0:
            psi0 = -psi0
        overlap_xp = float(psi0[idx_xp])
        overlap_xp_sq = float(overlap_xp ** 2)

        def magnon_dist(vec, Nmin_arr):
            probs = vec ** 2
            dist = {}
            for k in range(0, Nm + 1):
                w = float(np.sum(probs[Nmin_arr == k]))
                if w > 1e-12:
                    dist[str(k)] = w
            mean_n = float(np.dot(probs, Nmin_arr))
            return {"distribution": dist, "mean_N_minus": mean_n}

        psi_sigma = ec_o[:, cal["sigma"]["idx"]]
        psi_eps = ec_e[:, cal["eps"]["idx"]]
        psi_T = ec_e[:, cal["T"]["idx"]]
        mag_omega = magnon_dist(psi0, Nmin_e)
        mag_sigma = magnon_dist(psi_sigma, Nmin_o)
        mag_eps = magnon_dist(psi_eps, Nmin_e)
        mag_T = magnon_dist(psi_T, Nmin_e)

        ent_omega = orbital_entanglement_spectrum(Nm, st_e, psi0)

        nz_op = build_nz00_operator(Nm, st_e, st_o)
        me_sig_om = float(np.dot(psi_sigma, nz_op @ psi0))
        me_eps_sig = float(np.dot(psi_sigma, nz_op @ psi_eps))
        lam_sse_fs = abs(me_eps_sig / me_sig_om) if abs(me_sig_om) > 1e-12 else float("nan")

        lam_ss_box = None
        lam_ss_eps_p = None
        if cal["box_eps_cand"] is not None:
            psi_b = ec_e[:, cal["box_eps_cand"]["idx"]]
            lam_ss_box = float(abs(np.dot(psi_sigma, nz_op @ psi_b) / me_sig_om))
        if cal["eps_p_cand"] is not None:
            psi_ep = ec_e[:, cal["eps_p_cand"]["idx"]]
            lam_ss_eps_p = float(abs(np.dot(psi_sigma, nz_op @ psi_ep) / me_sig_om))
        sel_T_nz = float(abs(np.dot(psi_sigma, nz_op @ psi_T)))

        Lam_e = build_conformal_Lambda_z_operator(Nm, st_e, hc_star, V0=V0_sweet, V1=V1_sweet, scale=SCALE)
        Lam_o = build_conformal_Lambda_z_operator(Nm, st_o, hc_star, V0=V0_sweet, V1=V1_sweet, scale=SCALE)
        v_om = Lam_e @ psi0
        v_sig = Lam_o @ psi_sigma
        v_eps = Lam_e @ psi_eps
        psi_dsig = ec_o[:, cal["d_sigma"]["idx"]]
        psi_deps = ec_e[:, cal["d_eps"]["idx"]]

        norm_v_sig = float(np.linalg.norm(v_sig))
        norm_v_eps = float(np.linalg.norm(v_eps))
        vac_leak = float(np.linalg.norm(v_om) / (norm_v_sig + 1e-30))
        sig_desc_capture = float((np.dot(psi_dsig, v_sig) ** 2) / (norm_v_sig ** 2 + 1e-30))
        eps_desc_capture = float((np.dot(psi_deps, v_eps) ** 2) / (norm_v_eps ** 2 + 1e-30))

        # Low-magnon-subspace truncation accuracy (N_- <= 2 vs full Hilbert space)
        mask_n2 = Nmin_e <= 2
        if np.sum(mask_n2) >= 2:
            H_full_e = H_e + sparse.diags((-hc_star * (Nm - 2.0 * Nmin_e)).astype(np.float64), format="csr")
            idx_n2 = np.nonzero(mask_n2)[0]
            H_sub2 = H_full_e[idx_n2, :][:, idx_n2].toarray()
            ev_sub2, ec_sub2 = np.linalg.eigh(H_sub2)
            psi_sub2_full = np.zeros(len(st_e))
            psi_sub2_full[idx_n2] = ec_sub2[:, 0]
            ov_n2_exact = float(abs(np.dot(psi0, psi_sub2_full)))
            n2_dim_frac = float(len(idx_n2) / len(st_e))
        else:
            ov_n2_exact = 1.0
            n2_dim_frac = 1.0

        rec = {
            "Nm": Nm,
            "dim_Z2_even_Lz0": int(len(st_e)),
            "dim_Z2_odd_Lz0": int(len(st_o)),
            "max_L2_residual": float(max(max(Lres_e), max(Lres_o))),
            "hc_star": hc_star,
            "calibration": cal,
            "overlap_Xplus": overlap_xp,
            "overlap_Xplus_sq": overlap_xp_sq,
            "magnon_distributions": {
                "Omega": mag_omega,
                "sigma": mag_sigma,
                "eps": mag_eps,
                "T": mag_T,
            },
            "Nminus_le2_truncation": {
                "subspace_dim": int(np.sum(mask_n2)),
                "dim_fraction": n2_dim_frac,
                "fidelity_with_exact_Omega": ov_n2_exact,
                "fidelity_sq": ov_n2_exact ** 2,
                "prob_Omega_in_Nminus_le2": float(mag_omega["distribution"].get("0", 0.0) + mag_omega["distribution"].get("2", 0.0)),
            },
            "entanglement_Omega": ent_omega,
            "ope_direct_fs": {
                "lam_sse": lam_sse_fs,
                "lam_ss_box_eps": lam_ss_box,
                "lam_ss_eps_p": lam_ss_eps_p,
                "selection_rule_T_nz_err": sel_T_nz,
            },
            "conformal_generator_closure": {
                "vacuum_leakage_ratio": vac_leak,
                "sigma_to_dsigma_capture": sig_desc_capture,
                "sigma_closure_defect": 1.0 - sig_desc_capture,
                "eps_to_deps_capture": eps_desc_capture,
                "eps_closure_defect": 1.0 - eps_desc_capture,
            },
            "elapsed_sec": round(time.time() - t_s, 2),
        }
        sizes_results[str(Nm)] = rec
        print(f"  N_m={Nm:2d} (dim_e={len(st_e):5d}, {time.time()-t_s:4.1f}s): "
              f"Ds={cal['sigma']['Delta']:.4f}, De={cal['eps']['Delta']:.4f}, "
              f"dSig-Sig={cal['d_sigma']['Delta']-cal['sigma']['Delta']:.4f}, "
              f"lam_sse={lam_sse_fs:.4f}, |<X+|Om>|={overlap_xp:.4f} (P(N-<=2)={rec['Nminus_le2_truncation']['prob_Omega_in_Nminus_le2']:.4f}), "
              f"S_vN={ent_omega['S_vN']:.4f} (r99={ent_omega['rank_99pct']}/{ent_omega['max_possible_rank']}), "
              f"ConfCap(sig)={sig_desc_capture:.4f}, VacLeak={vac_leak:.4f}")

    # -------------------------------------------------------------------------
    # 4. A1 <-> A2 Cross-Framework Closure & Physical Non-Gaussianity Attribution!
    # -------------------------------------------------------------------------
    print("\n=== A1 <-> A2 Cross-Framework Closure & Non-Gaussianity Attribution ===")
    a1_path = os.path.join(DATA_DIR, "exp12a_extremal_functional_d_interp.json")
    with open(a1_path, "r", encoding="utf-8") as f:
        a1_data = json.load(f)

    from scipy.special import gamma as sp_gamma
    from exp12a_extremal_functional_d_interp import build_conformal_block_radial_coeffs, eval_conformal_block

    eng11 = CrossingJetEngine(Lambda=11, n_max=22)
    eng13 = CrossingJetEngine(Lambda=13, n_max=24)
    a1_L13 = a1_data["high_order_convergence"]["Lambda13"]["d3"]
    Ds_3d = BENCH["d3_Delta_sigma"]
    Tv13 = eng13.v_toeplitz(Ds_3d)
    F_id13 = eng13.identity_crossing_vector(Ds_3d, Tv=Tv13)

    def p_gff_diag(ell, Ds, d=3.0):
        if ell == 0:
            return 2.0
        D_gff = 2.0 * Ds + ell
        p_lc = 2.0 * ((sp_gamma(Ds + ell) / sp_gamma(Ds)) ** 2) / (
            math.factorial(ell) * sp_gamma(2*Ds + 2*ell - 1) / sp_gamma(2*Ds + ell - 1)
        )
        c = build_conformal_block_radial_coeffs(D_gff, ell, d=d, n_max=2)
        c_lc = float(c[0][ell]) * (4.0 ** (-D_gff))
        return float(p_lc / c_lc)

    # Physical 4-point correlator g(z, zbar) non-Gaussianity attribution on Euclidean crossing patch [0.15, 0.50]^2!
    # Exact GFF 4-pt function: g_GFF(z, zb) = 1 + (z*zb)^{Ds} + (z*zb/((1-z)*(1-zb)))^{Ds}
    zs_p = np.linspace(0.15, 0.50, 8)
    gz, gzb = np.meshgrid(zs_p, zs_p)
    gz = gz.ravel()
    gzb = gzb.ravel()
    u_p = gz * gzb
    v_p = (1.0 - gz) * (1.0 - gzb)
    g_gff_patch = 1.0 + (u_p ** Ds_3d) + ((u_p / v_p) ** Ds_3d)

    a1_ops = [z for z in a1_L13["zeros"] if z["p_ope_sq"] > 1e-8]
    a1_scalars = sorted([z for z in a1_ops if z["ell"] == 0], key=lambda x: x["Delta"])
    a1_spin2 = sorted([z for z in a1_ops if z["ell"] == 2], key=lambda x: x["Delta"])
    a1_spin4 = sorted([z for z in a1_ops if z["ell"] == 4], key=lambda x: x["Delta"])
    a1_high = [z for z in a1_ops if z["ell"] >= 6]

    g_is_eps = a1_scalars[0]["p_ope_sq"] * eval_conformal_block(a1_scalars[0]["Delta"], 0, gz, gzb, d=3.0, n_max=22)
    g_is_eps_p = sum(z["p_ope_sq"] * eval_conformal_block(z["Delta"], 0, gz, gzb, d=3.0, n_max=22) for z in a1_scalars[1:]) if len(a1_scalars) > 1 else np.zeros_like(gz)
    g_is_T = a1_spin2[0]["p_ope_sq"] * eval_conformal_block(a1_spin2[0]["Delta"], 2, gz, gzb, d=3.0, n_max=22)
    g_is_Tp = sum(z["p_ope_sq"] * eval_conformal_block(z["Delta"], 2, gz, gzb, d=3.0, n_max=22) for z in a1_spin2[1:]) if len(a1_spin2) > 1 else np.zeros_like(gz)
    g_is_C4 = a1_spin4[0]["p_ope_sq"] * eval_conformal_block(a1_spin4[0]["Delta"], 4, gz, gzb, d=3.0, n_max=22)
    g_is_high = sum(z["p_ope_sq"] * eval_conformal_block(z["Delta"], z["ell"], gz, gzb, d=3.0, n_max=22) for z in a1_high) if a1_high else np.zeros_like(gz)

    g_is_total = 1.0 + g_is_eps + g_is_eps_p + g_is_T + g_is_Tp + g_is_C4 + g_is_high
    # Verify crossing of reconstructed A1 correlator at z=zbar=1/2!
    idx_half = len(gz) - 1  # (0.50, 0.50)
    g_gff_0 = p_gff_diag(0, Ds_3d) * eval_conformal_block(2.0 * Ds_3d, 0, gz, gzb, d=3.0, n_max=22)
    g_gff_2 = p_gff_diag(2, Ds_3d) * eval_conformal_block(2.0 * Ds_3d + 2.0, 2, gz, gzb, d=3.0, n_max=22)
    g_gff_4 = p_gff_diag(4, Ds_3d) * eval_conformal_block(2.0 * Ds_3d + 4.0, 4, gz, gzb, d=3.0, n_max=22)
    g_gff_rest = (g_gff_patch - 1.0) - (g_gff_0 + g_gff_2 + g_gff_4)

    # Physical L2 norm of non-Gaussian correlator shift dg_NG = g_Ising - g_GFF by channel!
    dg_total = g_is_total - g_gff_patch
    dg_eps = g_is_eps - g_gff_0
    dg_T = g_is_T - g_gff_2
    dg_C4 = g_is_C4 - g_gff_4
    dg_eps_p = g_is_eps_p
    dg_Tp = g_is_Tp
    dg_high_diff = g_is_high - g_gff_rest

    ng_corr_norms = {
        "eps_scalar": float(np.linalg.norm(dg_eps)),
        "stress_tensor_T": float(np.linalg.norm(dg_T)),
        "spin4_C4": float(np.linalg.norm(dg_C4)),
        "subleading_scalars_eps_p": float(np.linalg.norm(dg_eps_p)),
        "subleading_spin2_Tp": float(np.linalg.norm(dg_Tp)),
        "higher_spin_and_twist_rest": float(np.linalg.norm(dg_high_diff)),
    }
    ng_corr_tot = sum(ng_corr_norms.values()) + 1e-30
    ng_corr_fracs = {k: v / ng_corr_tot for k, v in ng_corr_norms.items()}

    # Balanced derivative-space sequential crossing closure (matching A1's exact row scaling!)
    all_F_cols = np.column_stack([
        eng13.crossing_vector(z["Delta"], z["ell"], Ds_3d, d=3.0, Tv=Tv13) for z in a1_ops
    ])
    row_sc_bal = np.maximum(np.max(np.abs(all_F_cols), axis=1), np.abs(F_id13))
    row_sc_bal = np.where(row_sc_bal < 1e-30, 1.0, row_sc_bal)
    id_bal_norm = float(np.linalg.norm(F_id13 / row_sc_bal))

    F_is_eps = a1_scalars[0]["p_ope_sq"] * eng13.crossing_vector(a1_scalars[0]["Delta"], 0, Ds_3d, d=3.0, Tv=Tv13)
    F_is_eps_p = sum(z["p_ope_sq"] * eng13.crossing_vector(z["Delta"], 0, Ds_3d, d=3.0, Tv=Tv13) for z in a1_scalars[1:]) if len(a1_scalars) > 1 else np.zeros_like(F_id13)
    F_is_T = a1_spin2[0]["p_ope_sq"] * eng13.crossing_vector(a1_spin2[0]["Delta"], 2, Ds_3d, d=3.0, Tv=Tv13)
    F_is_Tp = sum(z["p_ope_sq"] * eng13.crossing_vector(z["Delta"], 2, Ds_3d, d=3.0, Tv=Tv13) for z in a1_spin2[1:]) if len(a1_spin2) > 1 else np.zeros_like(F_id13)
    F_is_C4 = a1_spin4[0]["p_ope_sq"] * eng13.crossing_vector(a1_spin4[0]["Delta"], 4, Ds_3d, d=3.0, Tv=Tv13)
    F_is_high = sum(z["p_ope_sq"] * eng13.crossing_vector(z["Delta"], z["ell"], Ds_3d, d=3.0, Tv=Tv13) for z in a1_high) if a1_high else np.zeros_like(F_id13)

    r1 = float(np.linalg.norm((F_id13 + F_is_eps) / row_sc_bal) / id_bal_norm)
    r2 = float(np.linalg.norm((F_id13 + F_is_eps + F_is_T) / row_sc_bal) / id_bal_norm)
    r3 = float(np.linalg.norm((F_id13 + F_is_eps + F_is_T + F_is_C4) / row_sc_bal) / id_bal_norm)
    r4 = float(np.linalg.norm((F_id13 + F_is_eps + F_is_T + F_is_C4 + F_is_eps_p) / row_sc_bal) / id_bal_norm)
    r5 = float(np.linalg.norm((F_id13 + F_is_eps + F_is_T + F_is_C4 + F_is_eps_p + F_is_Tp) / row_sc_bal) / id_bal_norm)
    r6 = float(np.linalg.norm((F_id13 + F_is_eps + F_is_T + F_is_C4 + F_is_eps_p + F_is_Tp + F_is_high) / row_sc_bal) / id_bal_norm)

    # Evaluate Fuzzy Sphere N_m = 4, 6, 8, 10 extracted (Ds, De, lam_sse, C4) directly in A1 crossing equations!
    fs_to_a1_bridge = []
    for Nm in [4, 6, 8, 10]:
        r_fs = sizes_results[str(Nm)]
        ds_fs = r_fs["calibration"]["sigma"]["Delta"]
        de_fs = r_fs["calibration"]["eps"]["Delta"]
        lam_fs = r_fs["ope_direct_fs"]["lam_sse"]
        dc4_fs = r_fs["calibration"]["C4"]["Delta"] if r_fs["calibration"]["C4"] else None

        Tv_fs = eng11.v_toeplitz(ds_fs)
        Fid_fs = eng11.identity_crossing_vector(ds_fs, Tv=Tv_fs)
        F_eps_fs = (lam_fs ** 2) * eng11.crossing_vector(de_fs, 0, ds_fs, d=3.0, Tv=Tv_fs)
        F_T_fs = ((ds_fs ** 2) / BENCH["d3_CT_ratio"]) * eng11.crossing_vector(3.0, 2, ds_fs, d=3.0, Tv=Tv_fs)
        F_C4_fs = (a1_spin4[0]["p_ope_sq"]) * eng11.crossing_vector(dc4_fs if dc4_fs else 5.02, 4, ds_fs, d=3.0, Tv=Tv_fs)

        # Low-order crossing equations Lambda=5 (6 constraints: m+n = 1, 3, 5)
        n_low = 6
        sc_low = np.maximum(np.abs(Fid_fs[:n_low]), np.abs(F_eps_fs[:n_low]))
        res_eps_T_L5 = float(np.linalg.norm((Fid_fs[:n_low] + F_eps_fs[:n_low] + F_T_fs[:n_low]) / sc_low)
                             / np.linalg.norm(Fid_fs[:n_low] / sc_low))
        res_eps_T_C4_L5 = float(np.linalg.norm((Fid_fs[:n_low] + F_eps_fs[:n_low] + F_T_fs[:n_low] + F_C4_fs[:n_low]) / sc_low)
                                / np.linalg.norm(Fid_fs[:n_low] / sc_low))
        # Also evaluate physical correlator at z=zbar=1/2: g_FS(1/2, 1/2) vs g_A1(1/2, 1/2)
        g_fs_half = float(
            1.0
            + (lam_fs ** 2) * eval_conformal_block(de_fs, 0, 0.5, 0.5, d=3.0, n_max=20)
            + ((ds_fs ** 2) / BENCH["d3_CT_ratio"]) * eval_conformal_block(3.0, 2, 0.5, 0.5, d=3.0, n_max=20)
        )
        g_a1_half = float(g_is_total[idx_half])
        g_gff_half = float(g_gff_patch[idx_half])
        # Fraction of non-Gaussian correlator shift at z=zbar=1/2 captured by FS (eps + T):
        ng_capture_half = float((g_fs_half - g_gff_half) / (g_a1_half - g_gff_half))

        fs_to_a1_bridge.append({
            "Nm": Nm,
            "Delta_sigma_FS": ds_fs,
            "Delta_eps_FS": de_fs,
            "lam_sse_FS": lam_fs,
            "Delta_C4_FS": dc4_fs,
            "err_Delta_sigma_vs_bench": abs(ds_fs - BENCH["d3_Delta_sigma"]),
            "err_Delta_eps_vs_bench": abs(de_fs - BENCH["d3_Delta_eps"]),
            "err_lam_sse_vs_bench": abs(lam_fs - BENCH["d3_lam_sse"]),
            "crossing_res_L5_eps_plus_T": res_eps_T_L5,
            "crossing_res_L5_eps_T_C4": res_eps_T_C4_L5,
            "g_FS_half": g_fs_half,
            "g_A1_half": g_a1_half,
            "g_GFF_half": g_gff_half,
            "ng_shift_capture_ratio_half": ng_capture_half,
        })
        print(f"  FS->A1 N_m={Nm:2d}: |dDs|={abs(ds_fs-BENCH['d3_Delta_sigma']):.4f}, "
              f"|dDe|={abs(de_fs-BENCH['d3_Delta_eps']):.4f}, "
              f"|dlam|={abs(lam_fs-BENCH['d3_lam_sse']):.4f}, "
              f"L5_res(I+e+T+C4)={res_eps_T_C4_L5:.4f}, NG_cap(1/2,1/2)={100*ng_capture_half:.1f}%")

    print("\n=== Physical 4-Pt Correlator Non-Gaussianity Budget (Patch [0.15, 0.50]^2) ===")
    for k, v in ng_corr_fracs.items():
        print(f"  {k:28s}: L2_norm={ng_corr_norms[k]:8.5f}  ({100*v:5.2f}%)")
    print(f"  Balanced L13 crossing closure (28 derivs): "
          f"I+eps={r1:.4f} -> +T={r2:.4f} -> +C4={r3:.4f} -> +eps'={r4:.4f} -> +T'={r5:.4f} -> all={r6:.2e}")

    output = {
        "metadata": {
            "stage": "Phase 12 - Stage A2",
            "title": "Fuzzy Sphere 3D Ising Exact Diagonalization, Exact [H_V0, N_-]=0 Selection Rule, Low-Rank Skeleton & A1<->A2 Closure",
            "V0": V0_sweet,
            "V1": V1_sweet,
            "haldane_scale": SCALE,
            "hc_star": hc_star,
            "elapsed_sec": round(time.time() - t0, 2),
        },
        "hard_verification_controls": {
            "Nm6_commutator_HV0_Nminus_frobenius": comm_v0_Nm,
            "Nm6_HV0_on_Xplus_norm": norm_Hv0_xp,
            "Nm6_commutator_HV1_Nminus_frobenius": comm_v1_Nm,
            "Nm6_HV1_on_Xplus_norm": norm_Hv1_xp,
            "Nm6_SO3_stress_tensor_Lz0": E_T_Lz0,
            "Nm6_SO3_stress_tensor_Lz1": E_T_Lz1,
            "Nm6_SO3_stress_tensor_Lz2": E_T_Lz2,
            "Nm6_SO3_max_splitting": so3_split,
            "Nm6_max_L2_residual": float(max(Lres_e0)),
        },
        "h_calibration_scan_Nm6": h_scan_log,
        "multi_size_ed": sizes_results,
        "a1_a2_cross_framework_closure": {
            "ng_patch_definition": {
                "grid": "8x8 uniform Euclidean grid on (z, zbar) in [0.15, 0.50]^2 (64 points)",
                "channel_definition": "difference between Lambda=13 interacting conformal block channel and corresponding GFF block (e.g., dg_eps = g_eps^Ising - g_{2*Delta_sigma,ell=0}^GFF)",
                "fraction_definition": "channel Euclidean L2 norm over the 8x8 grid divided by the sum of channel L2 norms",
                "sum_of_channel_L2_norms": float(sum(ng_corr_norms.values())),
                "total_dg_NG_L2_norm": float(np.linalg.norm(dg_total)),
            },
            "physical_correlator_ng_norms": ng_corr_norms,
            "physical_correlator_ng_fractions": ng_corr_fracs,
            "correlator_at_half": {
                "g_A1": float(g_is_total[idx_half]),
                "g_GFF": float(g_gff_patch[idx_half]),
                "g_is_eps": float(g_is_eps[idx_half]),
                "g_gff_0": float(g_gff_0[idx_half]),
                "dg_NG_total": float(dg_total[idx_half]),
                "dg_eps_only": float(dg_eps[idx_half]),
                "dg_T_only": float(dg_T[idx_half]),
                "dg_C4_only": float(dg_C4[idx_half]),
                "dg_eps_p_only": float(dg_eps_p[idx_half]),
                "dg_Tp_only": float(dg_Tp[idx_half]),
                "dg_high_diff_only": float(dg_high_diff[idx_half]),
                "dg_eps_over_dg_NG_ratio": float(dg_eps[idx_half] / dg_total[idx_half]),
                "dg_T_over_dg_NG_ratio": float(dg_T[idx_half] / dg_total[idx_half]),
            },
            "sequential_crossing_closure_L13": {
                "I_plus_eps": r1,
                "plus_T": r2,
                "plus_C4": r3,
                "plus_eps_prime": r4,
                "plus_T_prime": r5,
                "all_extremal": r6,
            },
            "fs_to_a1_bridge": fs_to_a1_bridge,
        },
    }

    out_path = os.path.join(DATA_DIR, "exp12b_fuzzy_sphere_hidden_algebra.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(output, f, indent=2)
    print(f"\nSaved Stage A2 results to {out_path} ({os.path.getsize(out_path)} bytes, total {time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
