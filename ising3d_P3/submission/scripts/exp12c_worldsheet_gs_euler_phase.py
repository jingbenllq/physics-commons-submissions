#!/usr/bin/env python3
"""
Stage A3: 3D Ising Worldsheet Local Euler-Character Deformation (g_s = e^phi)
=============================================================================
Exact mathematical & numerical study of the Iqbal-McGreevy (2020) local
Euler-character deformation of the 3D simple-cubic Ising model:
    H(sigma) = 2 * beta * A(sigma) + phi * chi(sigma),   g_s = exp(phi),
    Z(beta, phi) = sum_{sigma} exp(-2 * beta * A) * g_s^{-chi}.

Implements and cross-compares three rigorous vertex-resolution protocols:
  1. BP (Iqbal-McGreevy Z2-invariant Branch-Point protocol):
     - Local cube vertex weight V_max(v*) = max(V_+, V_-)
     - Edge base weight E_base(e*) = n_f(e*)/2 in {0, 1, 2}
     - Branch-point mismatch Delta chi_branch = -1 on any checkerboard face
       (n_f = 4) shared by two cubes with opposite majority signs
       m(v1*) * m(v2*) = -1, where m(v*) = sgn(n_+(v*) - 4) in {-1, 0, +1}.
     - Recovers standard 3D Ising identically at phi = 0 (g_s = 1).
     - Allows odd chi via branch points (so Distler's g_s = -1 is nontrivial).
  2. NT-smooth+ (Globally consistent smooth embedded 2-manifold resolution Sigma_+):
     - Always pairs '+' corners across checkerboard faces -> zero branch points,
       chi_+ in 2Z strictly even for EVERY spin configuration!
     - Recovers standard 3D Ising identically at phi = 0 (g_s = 1).
  3. NT-sym (Z2-symmetrized no-branch-point resolution chi_sym = (chi_+ + chi_-)/2)
     and NT-hard (hard no-touching constraint forbidding f_4 > 0 checkerboard faces).

Components:
  Part 1: Exact 256-state 2x2x2 cube theorem & 6 embedded topological controls
          (vacuum chi=0, sphere chi=2, double sphere chi=4, smooth torus chi=0,
          genus-2 surface chi=-2, branch-point mismatch odd-chi witness).
  Part 2: Exact 3x3xLz transfer-matrix engine (BP exact augmented reachable basis,
          NT-smooth+/NT-sym exact 512x512, NT-hard exact 230x230):
          - Hard verification at phi=0 vs independent standard 3D Ising (<1e-14)
          - Exact bivariate / phase observables, domain-wall tension sigma_DW
          - Exact Distler sign point (g_s = -1) & genus-parity point (g_s = i)
          - Exact complex Fisher zeros (beta-plane) & dilaton zeros (g_s-plane)
          - Exact <chi> = 0 ("toroidal neutral manifold") contour in (beta, phi)
  Part 3: Thermodynamic large-volume Monte Carlo (L = 4, 6, 8 periodic cubes,
          C-accelerated via gcc -O3 with exact incremental Delta-H verified to
          zero error against full-lattice evaluation):
          - <chi(beta)>/L^3 zero-crossing test across L = 4, 6, 8 at phi = 0
          - 2D (beta, phi) phase diagram mapping FM / PM / Spherical-Packed (Neel)
          - Weak-coupling termination threshold g_s^{min} & first-order hysteresis
"""

import os
import sys
import json
import math
import time
import ctypes
import subprocess
import tempfile
from collections import Counter, defaultdict
from itertools import product

import numpy as np
from scipy.linalg import eigvals
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigs
from scipy.optimize import root, brentq

# ==============================================================================
# PART 1: EXACT 256-STATE 2x2x2 CUBE CLASSIFICATION & TOPOLOGICAL CONTROLS
# ==============================================================================

CORNERS = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
C_IDX = {c: 4 * c[0] + 2 * c[1] + c[2] for c in CORNERS}

# 6 faces of 2x2x2 cube in cyclic corner order:
# 0:x=0, 1:x=1, 2:y=0, 3:y=1, 4:z=0, 5:z=1
FACES = [
    [(0, 0, 0), (0, 1, 0), (0, 1, 1), (0, 0, 1)],  # x=0
    [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)],  # x=1
    [(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)],  # y=0
    [(0, 1, 0), (1, 1, 0), (1, 1, 1), (0, 1, 1)],  # y=1
    [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)],  # z=0
    [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)],  # z=1
]
FACE_CORNERS = [[C_IDX[c] for c in f] for f in FACES]
EDGES = [
    (i, j)
    for i in range(8)
    for j in range(i + 1, 8)
    if sum(abs(CORNERS[i][k] - CORNERS[j][k]) for k in range(3)) == 1
]
EDGE_IDX = {}
for idx, (u, v) in enumerate(EDGES):
    EDGE_IDX[(u, v)] = idx
    EDGE_IDX[(v, u)] = idx
FACE_EDGES = [[EDGE_IDX[(f[k], f[(k + 1) % 4])] for k in range(4)] for f in FACE_CORNERS]


def count_loops_cube(cfg, cb_pairings):
    """Exact number of closed domain-wall loops on link sphere S^2(v*)."""
    spins = [(cfg >> i) & 1 for i in range(8)]
    active_edges = [e_id for e_id, (u, v) in enumerate(EDGES) if spins[u] != spins[v]]
    if not active_edges:
        return 0
    adj = defaultdict(list)
    for f_id in range(6):
        fc = FACE_CORNERS[f_id]
        fe = FACE_EDGES[f_id]
        act = [k for k in range(4) if spins[fc[k]] != spins[fc[(k + 1) % 4]]]
        if len(act) == 2:
            e1, e2 = fe[act[0]], fe[act[1]]
            adj[e1].append(e2)
            adj[e2].append(e1)
        elif len(act) == 4:
            s0 = spins[fc[0]]
            hug_spin = 0 if cb_pairings[f_id] == +1 else 1
            if s0 == hug_spin:
                pairs = [(fe[3], fe[0]), (fe[1], fe[2])]
            else:
                pairs = [(fe[0], fe[1]), (fe[2], fe[3])]
            for e1, e2 in pairs:
                adj[e1].append(e2)
                adj[e2].append(e1)
    visited = set()
    loops = 0
    for e in active_edges:
        if e not in visited:
            loops += 1
            stack = [e]
            while stack:
                cur = stack.pop()
                if cur in visited:
                    continue
                visited.add(cur)
                for nxt in adj[cur]:
                    if nxt not in visited:
                        stack.append(nxt)
    return loops


def build_cube_tables():
    """Precompute exact lookup tables for all 256 2x2x2 cube spin states."""
    V_plus = np.zeros(256, dtype=np.int32)
    V_minus = np.zeros(256, dtype=np.int32)
    V_max = np.zeros(256, dtype=np.int32)
    maj_sign = np.zeros(256, dtype=np.int32)
    f4_arr = np.zeros(256, dtype=np.int32)
    n_plus_arr = np.zeros(256, dtype=np.int32)

    uniform_max_theorem_holds = True
    unique_majority_theorem_holds = True
    n_ties_total = 0

    for cfg in range(256):
        spins = [(cfg >> i) & 1 for i in range(8)]
        n_plus = sum(spins)
        n_plus_arr[cfg] = n_plus
        cb_faces = [
            f_id
            for f_id in range(6)
            if spins[FACE_CORNERS[f_id][0]] == spins[FACE_CORNERS[f_id][2]]
            and spins[FACE_CORNERS[f_id][1]] == spins[FACE_CORNERS[f_id][3]]
            and spins[FACE_CORNERS[f_id][0]] != spins[FACE_CORNERS[f_id][1]]
        ]
        f4 = len(cb_faces)
        f4_arr[cfg] = f4
        vp = count_loops_cube(cfg, {f: +1 for f in cb_faces})
        vm = count_loops_cube(cfg, {f: -1 for f in cb_faces})
        V_plus[cfg] = vp
        V_minus[cfg] = vm

        # Exhaustive check over all 2^f4 pairings
        all_res = [
            (count_loops_cube(cfg, dict(zip(cb_faces, bits))), bits)
            for bits in product([+1, -1], repeat=f4)
        ]
        vmax = max(r[0] for r in all_res)
        best = [r[1] for r in all_res if r[0] == vmax]
        V_max[cfg] = vmax

        if vmax != max(vp, vm):
            uniform_max_theorem_holds = False
        if len(best) > 1:
            n_ties_total += 1
        m = 1 if n_plus > 4 else (-1 if n_plus < 4 else 0)
        maj_sign[cfg] = m
        if f4 > 0:
            if m == 1 and best != [tuple([+1] * f4)]:
                unique_majority_theorem_holds = False
            elif m == -1 and best != [tuple([-1] * f4)]:
                unique_majority_theorem_holds = False
            elif m == 0 and set(best) != {tuple([+1] * f4), tuple([-1] * f4)}:
                unique_majority_theorem_holds = False

    assert uniform_max_theorem_holds, "Uniform max-loop theorem failed!"
    assert unique_majority_theorem_holds, "Unique majority-sign theorem failed!"
    return {
        "V_plus": V_plus,
        "V_minus": V_minus,
        "V_max": V_max,
        "maj_sign": maj_sign,
        "f4": f4_arr,
        "n_plus": n_plus_arr,
        "uniform_max_theorem_holds": uniform_max_theorem_holds,
        "unique_majority_theorem_holds": unique_majority_theorem_holds,
        "n_ties_total": n_ties_total,
    }


TABLES = build_cube_tables()


def eval_lattice_observables(spins_3d):
    """
    Exact full-lattice evaluator on a periodic (Lx, Ly, Lz) array of {0, 1} spins.
    Returns dict with A (active dual faces), E_base, N_branch, V_max, V_plus, V_minus,
    chi_BP, chi_NT_plus, chi_NT_minus, chi_NT_sym, f4_edges.
    """
    Lx, Ly, Lz = spins_3d.shape
    s = spins_3d.astype(np.int32)

    # Active dual faces (unsatisfied bonds along x, y, z)
    fx = s ^ np.roll(s, -1, axis=0)
    fy = s ^ np.roll(s, -1, axis=1)
    fz = s ^ np.roll(s, -1, axis=2)
    A = int(fx.sum() + fy.sum() + fz.sum())

    # 2x2x2 cube bitmasks at every dual vertex (x, y, z)
    # bit = 4*dx + 2*dy + dz
    cfg = np.zeros((Lx, Ly, Lz), dtype=np.int32)
    for dx in (0, 1):
        sx = np.roll(s, -dx, axis=0)
        for dy in (0, 1):
            sxy = np.roll(sx, -dy, axis=1)
            for dz in (0, 1):
                sxyz = np.roll(sxy, -dz, axis=2)
                cfg |= (sxyz << (4 * dx + 2 * dy + dz))

    V_max = int(TABLES["V_max"][cfg].sum())
    V_plus = int(TABLES["V_plus"][cfg].sum())
    V_minus = int(TABLES["V_minus"][cfg].sum())
    maj = TABLES["maj_sign"][cfg]

    # Dual edges correspond to 2x2 primary plaquettes in yz, zx, xy planes
    # For a plaquette (a, b, c, d) in cyclic order, n_f = (a^b)+(b^c)+(c^d)+(d^a) in {0, 2, 4}
    # yz-plaquette at (x, y, z): corners (x, y, z), (x, y+1, z), (x, y+1, z+1), (x, y, z+1)
    # shared by cubes at (x-1, y, z) and (x, y, z)
    def plaq_info(a, b, c, d, m1, m2):
        nf = (a ^ b) + (b ^ c) + (c ^ d) + (d ^ a)
        ebase = int((nf // 2).sum())
        is_cb = (nf == 4)
        n_cb = int(is_cb.sum())
        n_br = int((is_cb & (m1 * m2 == -1)).sum())
        return ebase, n_cb, n_br

    # yz plaquettes (normal x)
    e_yz, cb_yz, br_yz = plaq_info(
        s,
        np.roll(s, -1, axis=1),
        np.roll(np.roll(s, -1, axis=1), -1, axis=2),
        np.roll(s, -1, axis=2),
        np.roll(maj, 1, axis=0),
        maj,
    )
    # zx plaquettes (normal y)
    e_zx, cb_zx, br_zx = plaq_info(
        s,
        np.roll(s, -1, axis=0),
        np.roll(np.roll(s, -1, axis=0), -1, axis=2),
        np.roll(s, -1, axis=2),
        np.roll(maj, 1, axis=1),
        maj,
    )
    # xy plaquettes (normal z)
    e_xy, cb_xy, br_xy = plaq_info(
        s,
        np.roll(s, -1, axis=0),
        np.roll(np.roll(s, -1, axis=0), -1, axis=1),
        np.roll(s, -1, axis=1),
        np.roll(maj, 1, axis=2),
        maj,
    )

    E_base = e_yz + e_zx + e_xy
    N_cb = cb_yz + cb_zx + cb_xy
    N_branch = br_yz + br_zx + br_xy

    chi_BP = V_max - E_base + A - N_branch
    chi_NT_plus = V_plus - E_base + A
    chi_NT_minus = V_minus - E_base + A
    chi_NT_sym = 0.5 * (chi_NT_plus + chi_NT_minus)

    return {
        "A": A,
        "E_base": E_base,
        "N_cb_edges": N_cb,
        "N_branch": N_branch,
        "V_max": V_max,
        "V_plus": V_plus,
        "V_minus": V_minus,
        "chi_BP": int(chi_BP),
        "chi_NT_plus": int(chi_NT_plus),
        "chi_NT_minus": int(chi_NT_minus),
        "chi_NT_sym": float(chi_NT_sym),
    }


def run_topological_controls():
    """Verify exact integer Euler characteristic on 7 explicit 3D lattice geometries."""
    L = 6
    controls = {}

    # 1. Vacuum (all +1)
    s = np.ones((L, L, L), dtype=np.int32)
    r = eval_lattice_observables(s)
    assert r["chi_BP"] == 0 and r["chi_NT_plus"] == 0 and r["A"] == 0
    controls["vacuum"] = {"expected_chi": 0, **r}

    # 2. Single sphere S^2 (1 flipped spin)
    s = np.ones((L, L, L), dtype=np.int32)
    s[2, 2, 2] = 0
    r = eval_lattice_observables(s)
    assert r["chi_BP"] == 2 and r["chi_NT_plus"] == 2 and r["A"] == 6
    controls["single_sphere_S2"] = {"expected_chi": 2, **r}

    # 3. Separated double sphere (S^2 U S^2)
    s = np.ones((L, L, L), dtype=np.int32)
    s[1, 1, 1] = 0
    s[4, 4, 4] = 0
    r = eval_lattice_observables(s)
    assert r["chi_BP"] == 4 and r["chi_NT_plus"] == 4 and r["A"] == 12
    controls["double_sphere_separated"] = {"expected_chi": 4, **r}

    # 4. Embedded smooth torus T^2 (3x3x1 hollow ring of 8 flipped spins)
    s = np.ones((L, L, L), dtype=np.int32)
    for dx in range(3):
        for dy in range(3):
            if not (dx == 1 and dy == 1):
                s[1 + dx, 1 + dy, 2] = 0
    r = eval_lattice_observables(s)
    assert r["chi_BP"] == 0 and r["chi_NT_plus"] == 0 and r["N_branch"] == 0
    controls["smooth_torus_T2"] = {"expected_chi": 0, **r}

    # 5. Embedded genus-2 surface (5x3x1 figure-8 double ring)
    s = np.ones((8, 6, 6), dtype=np.int32)
    for dx in range(5):
        for dy in range(3):
            if not ((dx == 1 and dy == 1) or (dx == 3 and dy == 1)):
                s[1 + dx, 1 + dy, 2] = 0
    r = eval_lattice_observables(s)
    assert r["chi_BP"] == -2 and r["chi_NT_plus"] == -2 and r["N_branch"] == 0
    controls["genus2_surface"] = {"expected_chi": -2, **r}

    # 6. Branch-point witness (opposite-majority cubes across a checkerboard z-plaquette)
    # At z=2: (2,2,2)=1, (3,3,2)=1, (2,3,2)=0, (3,2,2)=0 (checkerboard)
    # Above (z=3): all 1 -> upper cube has n_+=6 (m=+1)
    # Below (z=1): all 0 -> lower cube has n_+=2 (m=-1)
    # Embed cleanly by making z<=1 mostly 0? Even cleaner: take a 6x6x6 slab where
    # z in {0,1} is 0 except far away, or simpler: z=1 has 2x2 block of 0s at (2..3,2..3),
    # z=2 has checkerboard at (2..3,2..3), z=3 has all 1s!
    s = np.ones((L, L, L), dtype=np.int32)
    s[2:4, 2:4, 1] = 0
    s[2, 3, 2] = 0
    s[3, 2, 2] = 0
    r = eval_lattice_observables(s)
    chi_naive = r["V_max"] - r["E_base"] + r["A"]
    assert r["N_branch"] == 1, f"Expected 1 branch point, got {r['N_branch']}"
    assert chi_naive % 2 == 1, f"Expected odd unrectified chi_naive, got {chi_naive}"
    assert r["chi_BP"] == chi_naive - 1 and r["chi_BP"] % 2 == 0, f"Expected branch-rectified even chi_BP, got {r['chi_BP']}"
    assert r["chi_NT_plus"] % 2 == 0, f"Expected even chi_NT_plus, got {r['chi_NT_plus']}"
    controls["single_branch_point_rectification"] = {
        "expected_N_branch": 1,
        "chi_naive_unrectified": int(chi_naive),
        "rectified_parity_even": True,
        **r,
    }

    # 6b. Balanced-cube bridge witness (m=-1 -> m=0 -> m=+1 across two checkerboard z-layers)
    s = np.ones((L, L, L), dtype=np.int32)
    s[2:4, 2:4, 1] = 0
    s[2, 3, 2] = 0
    s[3, 2, 2] = 0
    s[2, 3, 3] = 0
    s[3, 2, 3] = 0
    r = eval_lattice_observables(s)
    assert r["chi_BP"] % 2 == 1, f"Expected odd chi_BP on balanced bridge, got {r['chi_BP']}"
    assert r["chi_NT_plus"] % 2 == 0, f"Expected even chi_NT_plus, got {r['chi_NT_plus']}"
    controls["balanced_bridge_odd_chi_witness"] = {
        "expected_chi_BP_parity": "odd",
        "expected_chi_NT_plus_parity": "even",
        **r,
    }

    # 7. 3D Neel antiferromagnetic checkerboard (maximum spherical packing)
    grid = np.indices((L, L, L)).sum(axis=0) % 2
    r = eval_lattice_observables(grid)
    V = L ** 3
    assert r["chi_BP"] == V and r["chi_NT_plus"] == V and r["A"] == 3 * V
    controls["neel_3d_checkerboard"] = {
        "expected_chi_per_site": 1.0,
        "chi_BP_per_site": r["chi_BP"] / V,
        "chi_NT_plus_per_site": r["chi_NT_plus"] / V,
        **r,
    }

    return controls


# ==============================================================================
# PART 2: EXACT 3x3xLz TRANSFER-MATRIX ENGINE
# ==============================================================================

def build_3x3_slice_data():
    """
    Precompute all 512 3x3 periodic slice properties and all 512x512 layer transitions:
    Between slice s0 (at z) and s1 (at z+1):
      - dA_layer[s0, s1]: vertical bonds (between z and z+1) + horizontal bonds of s0
      - dE_layer[s0, s1]: vertical-normal xy plaquettes of s0 + horizontal-normal yz,zx plaquettes
                          between s0 and s1
      - V_plus_layer[s0, s1], V_minus_layer[s0, s1], V_max_layer[s0, s1]: sum over 9 cubes
      - br_horiz[s0, s1]: horizontal branch points (yz, zx faces between adjacent cubes in same layer)
      - cb_xy_masks[s0]: list of (x, y) coordinates where s0 has a 2x2 checkerboard xy-plaquette
      - cube_maj[s0, s1, x, y]: majority sign in {-1, 0, +1} of cube (x, y) between s0 and s1
    """
    N_SLICES = 512
    grids = np.zeros((N_SLICES, 3, 3), dtype=np.int32)
    for s in range(N_SLICES):
        for x in range(3):
            for y in range(3):
                grids[s, x, y] = (s >> (3 * x + y)) & 1

    # Horizontal bonds and xy plaquettes on each single slice s
    A_in_slice = np.zeros(N_SLICES, dtype=np.int32)
    E_xy_slice = np.zeros(N_SLICES, dtype=np.int32)
    cb_xy_coords = []
    spin_sum = np.zeros(N_SLICES, dtype=np.int32)
    z2_flip = np.zeros(N_SLICES, dtype=np.int32)

    for s in range(N_SLICES):
        g = grids[s]
        spin_sum[s] = int(g.sum())
        z2_flip[s] = s ^ 511
        ax = int((g ^ np.roll(g, -1, axis=0)).sum())
        ay = int((g ^ np.roll(g, -1, axis=1)).sum())
        A_in_slice[s] = ax + ay
        coords = []
        exy = 0
        for x in range(3):
            for y in range(3):
                a = g[x, y]
                b = g[(x + 1) % 3, y]
                c = g[(x + 1) % 3, (y + 1) % 3]
                d = g[x, (y + 1) % 3]
                nf = (a ^ b) + (b ^ c) + (c ^ d) + (d ^ a)
                exy += nf // 2
                if nf == 4:
                    coords.append((x, y))
        E_xy_slice[s] = exy
        cb_xy_coords.append(coords)

    # Vectorized over all 512 x 512 pairs (s0, s1)
    g0 = grids[:, None, :, :]  # (512, 1, 3, 3)
    g1 = grids[None, :, :, :]  # (1, 512, 3, 3)

    # Vertical bonds between s0 and s1
    A_vert = (g0 ^ g1).sum(axis=(2, 3))  # (512, 512)
    dA = A_in_slice[:, None] + A_vert  # exact layer area

    # 9 cubes between s0 and s1: shape (512, 512, 3, 3)
    # bit = 4*dx + 2*dy + dz
    cfg = (
        g0
        | (g1 << 1)
        | (np.roll(g0, -1, axis=3) << 2)
        | (np.roll(g1, -1, axis=3) << 3)
        | (np.roll(g0, -1, axis=2) << 4)
        | (np.roll(g1, -1, axis=2) << 5)
        | (np.roll(np.roll(g0, -1, axis=2), -1, axis=3) << 6)
        | (np.roll(np.roll(g1, -1, axis=2), -1, axis=3) << 7)
    )
    V_plus_l = TABLES["V_plus"][cfg].sum(axis=(2, 3))
    V_minus_l = TABLES["V_minus"][cfg].sum(axis=(2, 3))
    V_max_l = TABLES["V_max"][cfg].sum(axis=(2, 3))
    maj_l = TABLES["maj_sign"][cfg]  # (512, 512, 3, 3)

    # Horizontal-normal plaquettes (yz and zx) between s0 and s1
    # yz plaquette at (x, y): corners (x,y,0), (x,y+1,0), (x,y+1,1), (x,y,1)
    # shared by cubes (x-1, y) and (x, y)
    a_yz = g0
    b_yz = np.roll(g0, -1, axis=3)
    c_yz = np.roll(g1, -1, axis=3)
    d_yz = g1
    nf_yz = (a_yz ^ b_yz) + (b_yz ^ c_yz) + (c_yz ^ d_yz) + (d_yz ^ a_yz)
    E_yz = (nf_yz // 2).sum(axis=(2, 3))
    cb_yz_cnt = (nf_yz == 4).sum(axis=(2, 3))
    br_yz = ((nf_yz == 4) & (np.roll(maj_l, 1, axis=2) * maj_l == -1)).sum(axis=(2, 3))

    # zx plaquette at (x, y): corners (x,y,0), (x+1,y,0), (x+1,y,1), (x,y,1)
    # shared by cubes (x, y-1) and (x, y)
    a_zx = g0
    b_zx = np.roll(g0, -1, axis=2)
    c_zx = np.roll(g1, -1, axis=2)
    d_zx = g1
    nf_zx = (a_zx ^ b_zx) + (b_zx ^ c_zx) + (c_zx ^ d_zx) + (d_zx ^ a_zx)
    E_zx = (nf_zx // 2).sum(axis=(2, 3))
    cb_zx_cnt = (nf_zx == 4).sum(axis=(2, 3))
    br_zx = ((nf_zx == 4) & (np.roll(maj_l, 1, axis=3) * maj_l == -1)).sum(axis=(2, 3))

    dE_base = E_xy_slice[:, None] + E_yz + E_zx
    dchi_NT_plus = V_plus_l - dE_base + dA
    dchi_NT_minus = V_minus_l - dE_base + dA
    dchi_NT_sym = 0.5 * (dchi_NT_plus + dchi_NT_minus)
    dchi_BP_no_vert_br = V_max_l - dE_base + dA - (br_yz + br_zx)

    # Hard no-touching mask: no checkerboard plaquettes on s0, s1, yz, or zx
    s_no_cb = np.array([len(c) == 0 for c in cb_xy_coords], dtype=bool)
    nt_hard_allowed = (
        s_no_cb[:, None] & s_no_cb[None, :] & (cb_yz_cnt == 0) & (cb_zx_cnt == 0)
    )

    # Build exact reachable augmented state space for BP:
    # State = (s_cur, tuple_of_m_below_on_cb_xy_coords_of_s_cur)
    # Notice: m_below at checkerboard plaquette (x, y) of s_cur depends ONLY on
    # the 4 spins of s_prev at that plaquette (n_+(s_prev plaq) - 2 in {-2,-1,0,1,2} -> sign in {-1,0,1})!
    # So we compute the exact set of reachable states (s_cur, m_below_tuple)!
    # In fact, for each s_cur, loop over all 512 s_prev to find all reachable m_below tuples!
    # Wait: by symmetry, let's check how many reachable augmented states exist!
    aug_states = []
    aug_idx = {}
    # For each (s_prev, s_cur), precompute m_below_tuple on cb_xy_coords[s_cur]
    # and m_above_tuple on cb_xy_coords[s_prev] (which is maj_l[s_prev, s_cur, x, y]!)
    # Wait: if s_cur has a checkerboard at (x,y), the cube BELOW it is between s_prev and s_cur,
    # whose majority sign is maj_l[s_prev, s_cur, x, y]!
    # And the cube ABOVE it is between s_cur and s_next, whose majority sign is maj_l[s_cur, s_next, x, y]!
    # So the transition from (s_cur, m_below) to (s_next, m_next_below) has:
    #   - m_next_below = tuple(maj_l[s_cur, s_next, x, y] for (x,y) in cb_xy_coords[s_next])
    #   - vertical branch points at slice s_cur = sum(1 for k,(x,y) in enumerate(cb_xy_coords[s_cur])
    #                                                 if m_below[k] * maj_l[s_cur, s_next, x, y] == -1)
    # THIS IS 100% EXACT!
    next_m_tuple = [[None] * N_SLICES for _ in range(N_SLICES)]
    for s1 in range(N_SLICES):
        coords1 = cb_xy_coords[s1]
        if not coords1:
            t0 = ()
            if (s1, t0) not in aug_idx:
                aug_idx[(s1, t0)] = len(aug_states)
                aug_states.append((s1, t0))
            for s0 in range(N_SLICES):
                next_m_tuple[s0][s1] = aug_idx[(s1, t0)]
        else:
            xs = [c[0] for c in coords1]
            ys = [c[1] for c in coords1]
            sub = maj_l[:, s1, xs, ys]  # (512, len(coords1))
            for s0 in range(N_SLICES):
                t = tuple(int(v) for v in sub[s0])
                key = (s1, t)
                if key not in aug_idx:
                    aug_idx[key] = len(aug_states)
                    aug_states.append(key)
                next_m_tuple[s0][s1] = aug_idx[key]

    n_aug = len(aug_states)
    # Build sparse edge list for BP transfer matrix:
    # For each augmented state i = (s0, m_below), and each s1 in 0..511:
    #   j = next_m_tuple[s0][s1]
    #   br_vert = count of k where m_below[k] * maj_l[s0, s1, x_k, y_k] == -1
    #   dA_ij = dA[s0, s1]
    #   dchi_ij = dchi_BP_no_vert_br[s0, s1] - br_vert
    # Note: every row i has exactly 512 nonzeros (one for each s1)!
    rows_bp = np.repeat(np.arange(n_aug, dtype=np.int32), N_SLICES)
    cols_bp = np.empty(n_aug * N_SLICES, dtype=np.int32)
    dA_bp = np.empty(n_aug * N_SLICES, dtype=np.int32)
    dchi_bp = np.empty(n_aug * N_SLICES, dtype=np.int32)

    for i, (s0, m_below) in enumerate(aug_states):
        sl = slice(i * N_SLICES, (i + 1) * N_SLICES)
        cols_bp[sl] = next_m_tuple[s0]
        dA_bp[sl] = dA[s0]
        if not m_below:
            dchi_bp[sl] = dchi_BP_no_vert_br[s0]
        else:
            coords0 = cb_xy_coords[s0]
            xs = [c[0] for c in coords0]
            ys = [c[1] for c in coords0]
            m_above = maj_l[s0, :, xs, ys]  # (512, len(coords0)) -> actually (len, 512)? check!
            # Wait: numpy advanced indexing maj_l[s0, :, xs, ys] puts fancy axes FIRST -> shape (len, 512)!
            # Let's index cleanly: maj_l[s0][:, xs, ys] has shape (512, len(coords0))!
            m_above = maj_l[s0][:, xs, ys]
            mb = np.array(m_below, dtype=np.int32)[None, :]
            br_vert = (mb * m_above == -1).sum(axis=1)
            dchi_bp[sl] = dchi_BP_no_vert_br[s0] - br_vert

    # Z2 involution on augmented states: (s0, m_below) -> (s0 ^ 511, tuple(-v for v in m_below))
    z2_aug = np.array(
        [aug_idx[(s0 ^ 511, tuple(-v for v in mb))] for (s0, mb) in aug_states],
        dtype=np.int32,
    )

    return {
        "N_SLICES": N_SLICES,
        "dA": dA,
        "dchi_NT_plus": dchi_NT_plus,
        "dchi_NT_minus": dchi_NT_minus,
        "dchi_NT_sym": dchi_NT_sym,
        "nt_hard_allowed": nt_hard_allowed,
        "s_no_cb_idx": np.where(s_no_cb)[0],
        "z2_flip": z2_flip,
        "n_aug": n_aug,
        "rows_bp": rows_bp,
        "cols_bp": cols_bp,
        "dA_bp": dA_bp,
        "dchi_bp": dchi_bp,
        "z2_aug": z2_aug,
        "aug_states": aug_states,
    }


TM_DATA = build_3x3_slice_data()


def make_tm_dense(protocol, beta, phi):
    """Build exact transfer matrix for NT-smooth+, NT-sym, NT-hard, or standard Ising."""
    if protocol == "ising_std":
        return np.exp(-2.0 * beta * TM_DATA["dA"])
    elif protocol == "NT_plus":
        return np.exp(-2.0 * beta * TM_DATA["dA"] - phi * TM_DATA["dchi_NT_plus"])
    elif protocol == "NT_sym":
        return np.exp(-2.0 * beta * TM_DATA["dA"] - phi * TM_DATA["dchi_NT_sym"])
    elif protocol == "NT_hard":
        idx = TM_DATA["s_no_cb_idx"]
        mask = TM_DATA["nt_hard_allowed"][np.ix_(idx, idx)]
        dA = TM_DATA["dA"][np.ix_(idx, idx)]
        dchi = TM_DATA["dchi_NT_plus"][np.ix_(idx, idx)]
        T = np.zeros_like(dA, dtype=np.complex128 if (np.iscomplexobj(beta) or np.iscomplexobj(phi)) else np.float64)
        T[mask] = np.exp(-2.0 * beta * dA[mask] - phi * dchi[mask])
        return T
    else:
        raise ValueError(f"Unknown dense protocol {protocol}")


def make_tm_bp_sparse(beta, phi):
    """Build exact sparse transfer matrix for BP on 3x3 cross-section."""
    n = TM_DATA["n_aug"]
    vals = np.exp(-2.0 * beta * TM_DATA["dA_bp"] - phi * TM_DATA["dchi_bp"])
    return csr_matrix((vals, (TM_DATA["rows_bp"], TM_DATA["cols_bp"])), shape=(n, n))


def z2_sym_antisym_eigenvalues_dense(T, z2_map, k=4):
    """
    Block-diagonalize a Z2-symmetric dense transfer matrix T into Z2-even and Z2-odd
    subspaces (using pairs i < z2_map[i]), returning sorted eigenvalues by |lambda| desc.
    """
    n = T.shape[0]
    pairs = [(i, z2_map[i]) for i in range(n) if i < z2_map[i]]
    assert len(pairs) * 2 == n, "Expected fixed-point-free Z2 involution"
    m = len(pairs)
    a_idx = np.array([p[0] for p in pairs])
    b_idx = np.array([p[1] for p in pairs])
    T_aa = T[np.ix_(a_idx, a_idx)]
    T_ab = T[np.ix_(a_idx, b_idx)]
    T_even = T_aa + T_ab
    T_odd = T_aa - T_ab
    ev_e = eigvals(T_even)
    ev_o = eigvals(T_odd)
    ev_e = ev_e[np.argsort(-np.abs(ev_e))]
    ev_o = ev_o[np.argsort(-np.abs(ev_o))]
    return ev_e[:k], ev_o[:k], ev_e, ev_o


# Precompute BP Z2-block index mapping once (massive speedup)
def _build_bp_z2_cache():
    n = TM_DATA["n_aug"]
    z2 = TM_DATA["z2_aug"]
    pairs = [(i, int(z2[i])) for i in range(n) if i < z2[i]]
    m = len(pairs)
    pair_id = np.empty(n, dtype=np.int32)
    pair_sign = np.empty(n, dtype=np.int32)
    for pid, (a, b) in enumerate(pairs):
        pair_id[a] = pid
        pair_sign[a] = 1
        pair_id[b] = pid
        pair_sign[b] = -1
    a_mask = (pair_sign[TM_DATA["rows_bp"]] == 1)
    r_sub = pair_id[TM_DATA["rows_bp"][a_mask]]
    c_raw = TM_DATA["cols_bp"][a_mask]
    c_sub = pair_id[c_raw]
    c_sgn = pair_sign[c_raw].astype(np.float64)
    dA_sub = TM_DATA["dA_bp"][a_mask]
    dchi_sub = TM_DATA["dchi_bp"][a_mask]
    return {
        "m": m,
        "r_sub": r_sub,
        "c_sub": c_sub,
        "c_sgn": c_sgn,
        "dA_sub": dA_sub,
        "dchi_sub": dchi_sub,
    }


BP_Z2 = _build_bp_z2_cache()


def _bp_even_odd_sparse(beta, phi):
    m = BP_Z2["m"]
    vals = np.exp(-2.0 * beta * BP_Z2["dA_sub"] - phi * BP_Z2["dchi_sub"])
    T_even = csr_matrix((vals, (BP_Z2["r_sub"], BP_Z2["c_sub"])), shape=(m, m))
    T_odd = csr_matrix((vals * BP_Z2["c_sgn"], (BP_Z2["r_sub"], BP_Z2["c_sub"])), shape=(m, m))
    return T_even, T_odd


def trace_power_bp(beta, phi, Lz, antiperiodic=False):
    """Exact Z_{3x3xLz}(beta, phi) = Tr(T_BP^Lz) using fast single-matmul trace for Lz=3,4."""
    Te_sp, To_sp = _bp_even_odd_sparse(beta, phi)
    Te = Te_sp.toarray()
    To = To_sp.toarray()
    if Lz == 3:
        Te2 = Te @ Te
        To2 = To @ To
        tr_e = np.sum(Te2 * Te.T)
        tr_o = np.sum(To2 * To.T)
    elif Lz == 4:
        Te2 = Te @ Te
        To2 = To @ To
        tr_e = np.sum(Te2 * Te2.T)
        tr_o = np.sum(To2 * To2.T)
    else:
        tr_e = np.trace(np.linalg.matrix_power(Te, Lz))
        tr_o = np.trace(np.linalg.matrix_power(To, Lz))
    return (tr_e - tr_o) if antiperiodic else (tr_e + tr_o)


def bp_leading_eigs(beta, phi, k=4):
    """Exact leading Z2-even and Z2-odd eigenvalues of T_BP via sparse Arnoldi."""
    T_even, T_odd = _bp_even_odd_sparse(beta, phi)
    ev_e = eigs(T_even, k=k, which="LM", return_eigenvectors=False, tol=1e-12)
    ev_o = eigs(T_odd, k=k, which="LM", return_eigenvectors=False, tol=1e-12)
    ev_e = ev_e[np.argsort(-np.abs(ev_e))]
    ev_o = ev_o[np.argsort(-np.abs(ev_o))]
    return ev_e, ev_o


def run_phi0_hard_verification():
    """
    Verify at phi = 0 (g_s = 1) that BP, NT_plus, and NT_sym match standard 3D Ising
    partition function Z_{3x3xLz} to machine precision (< 1e-14).
    """
    betas = [0.10, 0.221654626, 0.35, 0.50]
    results = []
    max_rel_err = 0.0
    for b in betas:
        T_std = make_tm_dense("ising_std", b, 0.0)
        T_ntp = make_tm_dense("NT_plus", b, 0.0)
        T_nts = make_tm_dense("NT_sym", b, 0.0)
        Z3_std = float(np.trace(np.linalg.matrix_power(T_std, 3)))
        Z4_std = float(np.trace(np.linalg.matrix_power(T_std, 4)))
        Z3_ntp = float(np.trace(np.linalg.matrix_power(T_ntp, 3)))
        Z4_ntp = float(np.trace(np.linalg.matrix_power(T_ntp, 4)))
        Z3_nts = float(np.trace(np.linalg.matrix_power(T_nts, 3)))
        Z4_nts = float(np.trace(np.linalg.matrix_power(T_nts, 4)))
        Z3_bp = float(np.real(trace_power_bp(b, 0.0, 3)))
        Z4_bp = float(np.real(trace_power_bp(b, 0.0, 4)))

        err_bp_3 = abs(Z3_bp - Z3_std) / abs(Z3_std)
        err_bp_4 = abs(Z4_bp - Z4_std) / abs(Z4_std)
        err_ntp_3 = abs(Z3_ntp - Z3_std) / abs(Z3_std)
        err_nts_4 = abs(Z4_nts - Z4_std) / abs(Z4_std)
        max_rel_err = max(max_rel_err, err_bp_3, err_bp_4, err_ntp_3, err_nts_4)
        results.append({
            "beta": b,
            "logZ_3x3x3_std": float(math.log(Z3_std)),
            "logZ_3x3x4_std": float(math.log(Z4_std)),
            "rel_err_BP_Lz3": float(err_bp_3),
            "rel_err_BP_Lz4": float(err_bp_4),
            "rel_err_NTplus_Lz3": float(err_ntp_3),
            "rel_err_NTsym_Lz4": float(err_nts_4),
        })
    assert max_rel_err < 1e-13, f"phi=0 verification failed: max_rel_err={max_rel_err}"
    return {"max_rel_err": float(max_rel_err), "per_beta": results}


def analyze_distler_and_genus_sign_points():
    """
    Exact analysis at Distler sign point g_s = -1 (phi = i*pi) and genus-parity
    point g_s = i (phi = i*pi/2) on 3x3x3, 3x3x4, and 3x3xinfty for BP and NT_plus/NT_sym.
    """
    betas = [0.05, 0.10, 0.15, 0.20, 0.221654626, 0.25, 0.30, 0.35, 0.40]
    rows = []
    for b in betas:
        Z3_p1 = float(np.real(trace_power_bp(b, 0.0, 3)))
        Z4_p1 = float(np.real(trace_power_bp(b, 0.0, 4)))
        Z3_m1 = float(np.real(trace_power_bp(b, 1j * math.pi, 3)))
        Z4_m1 = float(np.real(trace_power_bp(b, 1j * math.pi, 4)))
        Z3_ap_p1 = float(np.real(trace_power_bp(b, 0.0, 3, antiperiodic=True)))
        Z3_ap_m1 = float(np.real(trace_power_bp(b, 1j * math.pi, 3, antiperiodic=True)))

        ev_e_p1, ev_o_p1 = bp_leading_eigs(b, 0.0, k=2)
        ev_e_m1, ev_o_m1 = bp_leading_eigs(b, 1j * math.pi, k=2)

        sig_dw_p1 = -math.log(abs(ev_o_p1[0]) / abs(ev_e_p1[0])) / 9.0
        sig_dw_m1 = -math.log(abs(ev_o_m1[0]) / abs(ev_e_m1[0])) / 9.0
        df_sign_bp_inf = -math.log(abs(ev_e_m1[0]) / abs(ev_e_p1[0])) / 9.0

        T_ntp_p1 = make_tm_dense("NT_plus", b, 0.0)
        T_ntp_m1 = make_tm_dense("NT_plus", b, 1j * math.pi)
        T_ntp_i = make_tm_dense("NT_plus", b, 0.5j * math.pi)
        Z3_ntp_p1 = float(np.real(np.trace(np.linalg.matrix_power(T_ntp_p1, 3))))
        Z3_ntp_m1 = float(np.real(np.trace(np.linalg.matrix_power(T_ntp_m1, 3))))
        Z3_ntp_i = float(np.real(np.trace(np.linalg.matrix_power(T_ntp_i, 3))))
        Z4_ntp_p1 = float(np.real(np.trace(np.linalg.matrix_power(T_ntp_p1, 4))))
        Z4_ntp_i = float(np.real(np.trace(np.linalg.matrix_power(T_ntp_i, 4))))

        frac_odd_bp_3 = 0.5 * (1.0 - Z3_m1 / Z3_p1)
        frac_odd_bp_4 = 0.5 * (1.0 - Z4_m1 / Z4_p1)
        frac_odd_ntp_3 = 0.5 * (1.0 - Z3_ntp_m1 / Z3_ntp_p1)
        assert abs(frac_odd_ntp_3) < 1e-13, f"NT_plus has nonzero odd chi fraction {frac_odd_ntp_3}!"

        rows.append({
            "beta": b,
            "BP_ratio_Z3_m1_over_p1": float(Z3_m1 / Z3_p1),
            "BP_ratio_Z4_m1_over_p1": float(Z4_m1 / Z4_p1),
            "BP_frac_odd_chi_3x3x3": float(frac_odd_bp_3),
            "BP_frac_odd_chi_3x3x4": float(frac_odd_bp_4),
            "BP_df_sign_3x3xinf": float(df_sign_bp_inf),
            "BP_sigma_DW_gs_p1": float(sig_dw_p1),
            "BP_sigma_DW_gs_m1": float(sig_dw_m1),
            "BP_APBC_over_PBC_gs_p1_Lz3": float(Z3_ap_p1 / Z3_p1),
            "BP_APBC_over_PBC_gs_m1_Lz3": float(Z3_ap_m1 / Z3_m1),
            "NTplus_frac_odd_chi_3x3x3": float(frac_odd_ntp_3),
            "NTplus_ratio_Z3_gs_i_over_p1": float(Z3_ntp_i / Z3_ntp_p1),
            "NTplus_ratio_Z4_gs_i_over_p1": float(Z4_ntp_i / Z4_ntp_p1),
        })
    return rows


def exact_cylinder_phase_scan():
    """
    Exact 3x3xinfty transfer-matrix scan across phi in [-1.8, +1.0] and beta in [0.02, 0.40]
    for BP and NT_sym, plus exact <chi(beta, phi)> = 0 neutral contour.
    """
    phis = [-1.8, -1.2, -0.8, -0.5, -0.4155, -0.2, 0.0, 0.3, 0.6, 1.0]
    betas = [0.02, 0.05, 0.10, 0.15, 0.20, 0.221654626, 0.25, 0.30, 0.35, 0.40]

    def tm_observables(protocol, b, ph, db=1e-4, dp=1e-4):
        def f_val(bb, pp):
            if protocol == "BP":
                ev_e, ev_o = bp_leading_eigs(bb, pp, k=2)
            else:
                T = make_tm_dense(protocol, bb, pp)
                ev_e, ev_o, _, _ = z2_sym_antisym_eigenvalues_dense(T, TM_DATA["z2_flip"], k=2)
            ratio = abs(ev_o[0]) / max(abs(ev_e[0]), 1e-300)
            sig = -math.log(ratio) / 9.0 if ratio > 1e-300 else 999.0
            return math.log(max(abs(ev_e[0]), 1e-300)) / 9.0, sig

        f0, sig_dw = f_val(b, ph)
        fp_b, _ = f_val(b + db, ph)
        fm_b, _ = f_val(b - db, ph)
        fp_p, _ = f_val(b, ph + dp)
        fm_p, _ = f_val(b, ph - dp)

        area_dens = -(fp_b - fm_b) / (4.0 * db)
        chi_dens = -(fp_p - fm_p) / (2.0 * dp)
        chi_sus = (fp_p - 2.0 * f0 + fm_p) / (dp * dp)
        c_area = (fp_b - 2.0 * f0 + fm_b) / (4.0 * db * db)
        return {
            "beta": b,
            "phi": ph,
            "g_s": float(math.exp(ph)),
            "f_free": float(f0),
            "area_density": float(area_dens),
            "chi_density": float(chi_dens),
            "chi_susceptibility": float(chi_sus),
            "area_susceptibility": float(c_area),
            "sigma_DW": float(sig_dw),
        }

    scan_bp = [tm_observables("BP", b, 0.0) for b in betas]
    scan_nt = [tm_observables("NT_sym", b, 0.0) for b in betas]

    bc = 0.221654626
    phi_slice_bp = [tm_observables("BP", bc, ph) for ph in phis]
    phi_slice_nt = [tm_observables("NT_sym", bc, ph) for ph in phis]

    def chi_only(protocol, b, ph, dp=1e-4):
        def f0_only(bb, pp):
            if protocol == "BP":
                ev_e, _ = bp_leading_eigs(bb, pp, k=2)
            else:
                T = make_tm_dense(protocol, bb, pp)
                ev_e, _, _, _ = z2_sym_antisym_eigenvalues_dense(T, TM_DATA["z2_flip"], k=2)
            return math.log(max(abs(ev_e[0]), 1e-300)) / 9.0
        return -(f0_only(b, ph + dp) - f0_only(b, ph - dp)) / (2.0 * dp)

    neutral_bp = []
    neutral_nt = []
    for ph in [-0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6]:
        for proto, out_list in [("BP", neutral_bp), ("NT_sym", neutral_nt)]:
            def g(bb):
                return chi_only(proto, bb, ph)
            g_lo = g(0.02)
            g_hi = g(0.45)
            if g_lo * g_hi < 0:
                bz = brentq(g, 0.02, 0.45, xtol=3e-4)
                obs = tm_observables(proto, bz, ph)
                out_list.append({
                    "phi": ph,
                    "g_s": float(math.exp(ph)),
                    "beta_chi0": float(bz),
                    "sigma_DW_at_chi0": obs["sigma_DW"],
                    "area_density_at_chi0": obs["area_density"],
                })

    return {
        "phi0_beta_scan_BP": scan_bp,
        "phi0_beta_scan_NTsym": scan_nt,
        "betac_phi_scan_BP": phi_slice_bp,
        "betac_phi_scan_NTsym": phi_slice_nt,
        "chi_zero_contour_BP": neutral_bp,
        "chi_zero_contour_NTsym": neutral_nt,
    }


def find_complex_zeros_3x3xLz(Lz=3):
    """
    Find exact leading complex Fisher zeros (beta-plane for fixed g_s)
    and exact leading complex dilaton zeros (g_s-plane for fixed beta)
    of Z_{3x3xLz}(beta, phi) for both NT_sym and BP.
    Uses fast 512x512 NT_sym to map full trajectories and seeds holomorphic
    complex secant polishing on exact 2374-block BP transfer matrices.
    """
    def eval_Z(protocol, beta_c, phi_c):
        if protocol == "NT_sym":
            T = make_tm_dense("NT_sym", beta_c, phi_c)
            if Lz == 3:
                return np.sum((T @ T) * T.T)
            return np.trace(np.linalg.matrix_power(T, Lz))
        elif protocol == "BP":
            return trace_power_bp(beta_c, phi_c, Lz)
        raise ValueError(protocol)

    def complex_secant(fn, z0, step=1e-3, tol=1e-10, max_iter=14):
        z_prev = complex(z0)
        z_curr = complex(z0) + complex(step, step * 0.5)
        f_prev = fn(z_prev)
        f_curr = fn(z_curr)
        for _ in range(max_iter):
            if abs(f_curr) < tol:
                return z_curr, f_curr, True
            df = f_curr - f_prev
            if abs(df) < 1e-30:
                break
            dz = f_curr * (z_curr - z_prev) / df
            if abs(dz) > 0.12:
                dz = dz * (0.12 / abs(dz))
            z_next = z_curr - dz
            z_prev, f_prev = z_curr, f_curr
            z_curr = z_next
            f_curr = fn(z_curr)
            if abs(dz) < 1e-10 and abs(f_curr) < 1e-8:
                return z_curr, f_curr, True
        return z_curr, f_curr, abs(f_curr) < 1e-7

    def polish_beta_zero(protocol, phi_c, b_init):
        if protocol == "BP":
            z_ref = max(abs(eval_Z("NT_sym", float(np.real(b_init)), phi_c)), 1.0)
            bz, fz, ok = complex_secant(
                lambda b: eval_Z("BP", b, phi_c) / z_ref,
                b_init, step=2e-3, tol=1e-10, max_iter=12,
            )
            rel_res = abs(fz)
            return bz, float(rel_res), bool(ok and rel_res < 1e-7)
        def f_vec(xy):
            z = eval_Z(protocol, xy[0] + 1j * xy[1], phi_c)
            return [float(np.real(z)), float(np.imag(z))]
        sol = root(f_vec, [float(np.real(b_init)), float(np.imag(b_init))], method="hybr", tol=1e-11)
        z_val = eval_Z(protocol, sol.x[0] + 1j * sol.x[1], phi_c)
        z_ref = abs(eval_Z(protocol, sol.x[0], phi_c))
        rel_res = abs(z_val) / max(z_ref, 1.0)
        return complex(sol.x[0], sol.x[1]), float(rel_res), bool(sol.success and rel_res < 1e-9)

    def polish_gs_zero(protocol, beta_r, gs_init):
        if protocol == "BP":
            z_ref = max(abs(eval_Z("NT_sym", beta_r, math.log(max(abs(gs_init), 1e-3)))), 1.0)
            def fn_gs(gs):
                if abs(gs) < 1e-12:
                    return 1e30 + 0j
                return eval_Z("BP", beta_r, np.log(gs)) / z_ref
            gz, fz, ok = complex_secant(fn_gs, gs_init, step=3e-3, tol=1e-10, max_iter=12)
            rel_res = abs(fz)
            return gz, float(rel_res), bool(ok and rel_res < 1e-7)
        def f_vec(xy):
            gs = xy[0] + 1j * xy[1]
            if abs(gs) < 1e-12:
                return [1e30, 1e30]
            phi_c = np.log(gs)
            z = eval_Z(protocol, beta_r, phi_c)
            return [float(np.real(z)), float(np.imag(z))]
        sol = root(f_vec, [float(np.real(gs_init)), float(np.imag(gs_init))], method="hybr", tol=1e-11)
        gs = complex(sol.x[0], sol.x[1])
        z_val = eval_Z(protocol, beta_r, np.log(gs))
        z_ref = abs(eval_Z(protocol, beta_r, math.log(max(abs(gs), 1e-3))))
        rel_res = abs(z_val) / max(z_ref, 1.0)
        return gs, float(rel_res), bool(sol.success and rel_res < 1e-9)

    # 1. Seed at phi = 0 on fast NT_sym (= exact standard Ising!)
    best_seeds = []
    for br in np.linspace(0.08, 0.36, 15):
        for bi in np.linspace(0.03, 0.28, 13):
            z = eval_Z("NT_sym", br + 1j * bi, 0.0)
            zref = abs(eval_Z("NT_sym", br, 0.0))
            best_seeds.append((abs(z) / max(zref, 1.0), br + 1j * bi))
    best_seeds.sort(key=lambda x: x[0])

    unique_zeros_phi0 = []
    for _, b0 in best_seeds[:10]:
        bz, res, ok = polish_beta_zero("NT_sym", 0.0, b0)
        if ok and bz.imag > 1e-4 and 0.0 < bz.real < 0.6:
            if all(abs(bz - u) > 1e-4 for u in unique_zeros_phi0):
                unique_zeros_phi0.append(bz)
    unique_zeros_phi0.sort(key=lambda z: z.imag)
    b_lead_0 = unique_zeros_phi0[0]

    # Full continuation on fast NT_sym
    phi_down = [0.0, -0.15, -0.30, -0.4155, -0.60, -0.80, -1.00, -1.30]
    phi_up = [0.0, 0.20, 0.40, 0.70, 1.00]
    nt_traj_map = {0.0: b_lead_0}
    nt_traj = {0.0: {"phi": 0.0, "g_s": 1.0, "Re_beta": float(b_lead_0.real), "Im_beta": float(b_lead_0.imag), "rel_res": 0.0}}
    cur = b_lead_0
    for ph in phi_down[1:]:
        bz, res, ok = polish_beta_zero("NT_sym", ph, cur)
        if ok and bz.imag > 1e-5:
            cur = bz
            nt_traj_map[ph] = bz
            nt_traj[ph] = {"phi": float(ph), "g_s": float(math.exp(ph)), "Re_beta": float(bz.real), "Im_beta": float(bz.imag), "rel_res": float(res)}
    cur = b_lead_0
    for ph in phi_up[1:]:
        bz, res, ok = polish_beta_zero("NT_sym", ph, cur)
        if ok and bz.imag > 1e-5:
            cur = bz
            nt_traj_map[ph] = bz
            nt_traj[ph] = {"phi": float(ph), "g_s": float(math.exp(ph)), "Re_beta": float(bz.real), "Im_beta": float(bz.imag), "rel_res": float(res)}

    # Seed BP Fisher zeros directly from converged NT_sym zeros at representative phi values
    bp_phis = [-1.00, -0.60, -0.4155, -0.30, 0.0, 0.40, 0.70]
    bp_traj = {0.0: {"phi": 0.0, "g_s": 1.0, "Re_beta": float(b_lead_0.real), "Im_beta": float(b_lead_0.imag), "rel_res": 0.0}}
    for ph in bp_phis:
        if ph == 0.0:
            continue
        seed_b = nt_traj_map.get(ph, b_lead_0)
        bz, res, ok = polish_beta_zero("BP", ph, seed_b)
        if ok and bz.imag > 1e-5:
            bp_traj[ph] = {"phi": float(ph), "g_s": float(math.exp(ph)), "Re_beta": float(bz.real), "Im_beta": float(bz.imag), "rel_res": float(res)}

    fisher_trajs = {
        "NT_sym": [nt_traj[k] for k in sorted(nt_traj.keys())],
        "BP": [bp_traj[k] for k in sorted(bp_traj.keys())],
    }

    # Distler sign point g_s = -1 (phi = i*pi) Fisher zero for BP
    distler_zeros = []
    for b0 in unique_zeros_phi0[:2]:
        bz, res, ok = polish_beta_zero("BP", 1j * math.pi, b0)
        if ok and bz.imag > 1e-4 and 0.0 < bz.real < 0.6:
            if all(abs(bz - u["c"]) > 1e-4 for u in distler_zeros):
                distler_zeros.append({
                    "c": bz,
                    "Re_beta": float(bz.real),
                    "Im_beta": float(bz.imag),
                    "rel_res": float(res),
                })
    distler_zeros.sort(key=lambda d: d["Im_beta"])
    for d in distler_zeros:
        d.pop("c", None)

    # 2. Complex Dilaton (g_s-plane) zeros at fixed beta
    dilaton_zeros = {"NT_sym": {}, "BP": {}}
    for b_fix in [0.0, 0.15, 0.221654626, 0.30]:
        seeds = []
        for gr in np.linspace(0.08, 1.4, 14):
            for gi in np.linspace(0.03, 0.85, 11):
                gs = gr + 1j * gi
                z = eval_Z("NT_sym", b_fix, np.log(gs))
                zref = abs(eval_Z("NT_sym", b_fix, math.log(abs(gs))))
                seeds.append((abs(z) / max(zref, 1.0), gs))
        seeds.sort(key=lambda x: x[0])

        nt_found = []
        for _, g0 in seeds[:14]:
            gz, res, ok = polish_gs_zero("NT_sym", b_fix, g0)
            if ok and gz.imag > 1e-4 and gz.real > 0.0 and abs(gz) < 3.0:
                if all(abs(gz - f["c"]) > 1e-3 for f in nt_found):
                    ph_z = np.log(gz)
                    nt_found.append({
                        "c": gz,
                        "Re_gs": float(gz.real),
                        "Im_gs": float(gz.imag),
                        "abs_gs": float(abs(gz)),
                        "arg_gs_rad": float(math.atan2(gz.imag, gz.real)),
                        "Re_phi": float(ph_z.real),
                        "Im_phi": float(ph_z.imag),
                        "rel_res": float(res),
                    })
        nt_found.sort(key=lambda d: d["arg_gs_rad"])

        bp_found = []
        if b_fix in (0.15, 0.221654626, 0.30):
            for item in nt_found[:2]:
                gz, res, ok = polish_gs_zero("BP", b_fix, item["c"])
                if ok and gz.imag > 1e-4 and gz.real > 0.0 and abs(gz) < 3.0:
                    if all(abs(gz - f["c"]) > 1e-3 for f in bp_found):
                        ph_z = np.log(gz)
                        bp_found.append({
                            "c": gz,
                            "Re_gs": float(gz.real),
                            "Im_gs": float(gz.imag),
                            "abs_gs": float(abs(gz)),
                            "arg_gs_rad": float(math.atan2(gz.imag, gz.real)),
                            "Re_phi": float(ph_z.real),
                            "Im_phi": float(ph_z.imag),
                            "rel_res": float(res),
                        })
            bp_found.sort(key=lambda d: d["arg_gs_rad"])

        for f in nt_found:
            f.pop("c", None)
        for f in bp_found:
            f.pop("c", None)
        dilaton_zeros["NT_sym"][f"beta_{b_fix:.5f}"] = nt_found[:5]
        dilaton_zeros["BP"][f"beta_{b_fix:.5f}"] = bp_found[:4]

    return {
        "Lz": Lz,
        "phi0_leading_fisher_zeros": [
            {"Re_beta": float(z.real), "Im_beta": float(z.imag)} for z in unique_zeros_phi0[:4]
        ],
        "fisher_zero_trajectories": fisher_trajs,
        "distler_gs_m1_BP_fisher_zeros": distler_zeros[:4],
        "dilaton_gs_plane_zeros": dilaton_zeros,
    }


# ==============================================================================
# PART 3: C-ACCELERATED LARGE-VOLUME MONTE CARLO (L = 4, 6, 8)
# ==============================================================================

C_MC_SOURCE = r"""
#include <stdint.h>
#include <stdlib.h>
#include <math.h>

static inline uint64_t xorshift64(uint64_t *st) {
    uint64_t x = *st;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *st = x;
    return x;
}
static inline double rand_uniform(uint64_t *st) {
    return (xorshift64(st) >> 11) * (1.0 / 9007199254740992.0);
}
/* thread-safe per-call RNG */

static inline int modL(int a, int L) {
    int r = a % L;
    return (r < 0) ? (r + L) : r;
}

static inline int idx3(int x, int y, int z, int L) {
    return (x * L + y) * L + z;
}

static inline int cube_cfg(const int8_t *s, int x, int y, int z, int L) {
    int xp = (x + 1 == L) ? 0 : (x + 1);
    int yp = (y + 1 == L) ? 0 : (y + 1);
    int zp = (z + 1 == L) ? 0 : (z + 1);
    int c = s[idx3(x, y, z, L)]
          | (s[idx3(x, y, zp, L)] << 1)
          | (s[idx3(x, yp, z, L)] << 2)
          | (s[idx3(x, yp, zp, L)] << 3)
          | (s[idx3(xp, y, z, L)] << 4)
          | (s[idx3(xp, y, zp, L)] << 5)
          | (s[idx3(xp, yp, z, L)] << 6)
          | (s[idx3(xp, yp, zp, L)] << 7);
    return c;
}

// Compute local contribution of cubes & plaquettes affected by flipping spin (x0,y0,z0):
// Affected bonds (6), affected plaquettes (12), affected cubes (8),
// affected branch-point plaquettes (all plaquettes touching any of the 8 affected cubes -> 36).
// Clean exact implementation: evaluate sum of V, E, A, B on the exact affected set!
static inline void local_contrib_spin(
    const int8_t *s, int x0, int y0, int z0, int L,
    const int32_t *V_tab, const int32_t *maj_tab, int use_bp,
    int *out_A, double *out_chi
) {
    int xm = (x0 == 0) ? (L - 1) : (x0 - 1);
    int xp = (x0 + 1 == L) ? 0 : (x0 + 1);
    int ym = (y0 == 0) ? (L - 1) : (y0 - 1);
    int yp = (y0 + 1 == L) ? 0 : (y0 + 1);
    int zm = (z0 == 0) ? (L - 1) : (z0 - 1);
    int zp = (z0 + 1 == L) ? 0 : (z0 + 1);
    int s0 = s[idx3(x0, y0, z0, L)];

    // 6 incident bonds
    int A = (s0 ^ s[idx3(xm, y0, z0, L)]) + (s0 ^ s[idx3(xp, y0, z0, L)])
          + (s0 ^ s[idx3(x0, ym, z0, L)]) + (s0 ^ s[idx3(x0, yp, z0, L)])
          + (s0 ^ s[idx3(x0, y0, zm, L)]) + (s0 ^ s[idx3(x0, y0, zp, L)]);

    // 8 incident cubes at (cx, cy, cz) with cx in {xm, x0}, cy in {ym, y0}, cz in {zm, z0}
    int cxs[2] = {xm, x0};
    int cys[2] = {ym, y0};
    int czs[2] = {zm, z0};
    int V = 0;
    int maj_loc[2][2][2];
    for (int ix = 0; ix < 2; ix++)
        for (int iy = 0; iy < 2; iy++)
            for (int iz = 0; iz < 2; iz++) {
                int c = cube_cfg(s, cxs[ix], cys[iy], czs[iz], L);
                V += V_tab[c];
                maj_loc[ix][iy][iz] = maj_tab[c];
            }

    // 12 incident 2x2 plaquettes (4 in yz, 4 in zx, 4 in xy) for E_base
    int E = 0;
    // yz plaquettes at x=x0, y in {ym,y0}, z in {zm,z0}
    for (int iy = 0; iy < 2; iy++) {
        int y = cys[iy], y2 = (y + 1 == L) ? 0 : (y + 1);
        for (int iz = 0; iz < 2; iz++) {
            int z = czs[iz], z2 = (z + 1 == L) ? 0 : (z + 1);
            int a = s[idx3(x0, y, z, L)], b = s[idx3(x0, y2, z, L)],
                c = s[idx3(x0, y2, z2, L)], d = s[idx3(x0, y, z2, L)];
            E += ((a ^ b) + (b ^ c) + (c ^ d) + (d ^ a)) >> 1;
        }
    }
    // zx plaquettes at y=y0, x in {xm,x0}, z in {zm,z0}
    for (int ix = 0; ix < 2; ix++) {
        int x = cxs[ix], x2 = (x + 1 == L) ? 0 : (x + 1);
        for (int iz = 0; iz < 2; iz++) {
            int z = czs[iz], z2 = (z + 1 == L) ? 0 : (z + 1);
            int a = s[idx3(x, y0, z, L)], b = s[idx3(x2, y0, z, L)],
                c = s[idx3(x2, y0, z2, L)], d = s[idx3(x, y0, z2, L)];
            E += ((a ^ b) + (b ^ c) + (c ^ d) + (d ^ a)) >> 1;
        }
    }
    // xy plaquettes at z=z0, x in {xm,x0}, y in {ym,y0}
    for (int ix = 0; ix < 2; ix++) {
        int x = cxs[ix], x2 = (x + 1 == L) ? 0 : (x + 1);
        for (int iy = 0; iy < 2; iy++) {
            int y = cys[iy], y2 = (y + 1 == L) ? 0 : (y + 1);
            int a = s[idx3(x, y, z0, L)], b = s[idx3(x2, y, z0, L)],
                c = s[idx3(x2, y2, z0, L)], d = s[idx3(x, y2, z0, L)];
            E += ((a ^ b) + (b ^ c) + (c ^ d) + (d ^ a)) >> 1;
        }
    }

    int B = 0;
    if (use_bp) {
        // Every plaquette separating at least one of the 8 affected cubes from another cube:
        // (a) 12 yz-plaquettes: x in {xm, x0, xp}, y in {ym, y0}, z in {zm, z0}
        int pxs[3] = {xm, x0, xp};
        int pys[3] = {ym, y0, yp};
        int pzs[3] = {zm, z0, zp};
        for (int ip = 0; ip < 3; ip++) {
            int x = pxs[ip];
            int xl = (x == 0) ? (L - 1) : (x - 1);
            for (int iy = 0; iy < 2; iy++) {
                int y = cys[iy], y2 = (y + 1 == L) ? 0 : (y + 1);
                for (int iz = 0; iz < 2; iz++) {
                    int z = czs[iz], z2 = (z + 1 == L) ? 0 : (z + 1);
                    int a = s[idx3(x, y, z, L)], b = s[idx3(x, y2, z, L)],
                        c = s[idx3(x, y2, z2, L)], d = s[idx3(x, y, z2, L)];
                    if ((a == c) && (b == d) && (a != b)) {
                        int m1 = (ip == 0) ? maj_tab[cube_cfg(s, xl, y, z, L)] : maj_loc[ip - 1][iy][iz];
                        int m2 = (ip == 2) ? maj_tab[cube_cfg(s, x, y, z, L)] : maj_loc[ip][iy][iz];
                        if (m1 * m2 == -1) B++;
                    }
                }
            }
        }
        // (b) 12 zx-plaquettes: y in {ym, y0, yp}, x in {xm, x0}, z in {zm, z0}
        for (int ip = 0; ip < 3; ip++) {
            int y = pys[ip];
            int yl = (y == 0) ? (L - 1) : (y - 1);
            for (int ix = 0; ix < 2; ix++) {
                int x = cxs[ix], x2 = (x + 1 == L) ? 0 : (x + 1);
                for (int iz = 0; iz < 2; iz++) {
                    int z = czs[iz], z2 = (z + 1 == L) ? 0 : (z + 1);
                    int a = s[idx3(x, y, z, L)], b = s[idx3(x2, y, z, L)],
                        c = s[idx3(x2, y, z2, L)], d = s[idx3(x, y, z2, L)];
                    if ((a == c) && (b == d) && (a != b)) {
                        int m1 = (ip == 0) ? maj_tab[cube_cfg(s, x, yl, z, L)] : maj_loc[ix][ip - 1][iz];
                        int m2 = (ip == 2) ? maj_tab[cube_cfg(s, x, y, z, L)] : maj_loc[ix][ip][iz];
                        if (m1 * m2 == -1) B++;
                    }
                }
            }
        }
        // (c) 12 xy-plaquettes: z in {zm, z0, zp}, x in {xm, x0}, y in {ym, y0}
        for (int ip = 0; ip < 3; ip++) {
            int z = pzs[ip];
            int zl = (z == 0) ? (L - 1) : (z - 1);
            for (int ix = 0; ix < 2; ix++) {
                int x = cxs[ix], x2 = (x + 1 == L) ? 0 : (x + 1);
                for (int iy = 0; iy < 2; iy++) {
                    int y = cys[iy], y2 = (y + 1 == L) ? 0 : (y + 1);
                    int a = s[idx3(x, y, z, L)], b = s[idx3(x2, y, z, L)],
                        c = s[idx3(x2, y2, z, L)], d = s[idx3(x, y2, z, L)];
                    if ((a == c) && (b == d) && (a != b)) {
                        int m1 = (ip == 0) ? maj_tab[cube_cfg(s, x, y, zl, L)] : maj_loc[ix][iy][ip - 1];
                        int m2 = (ip == 2) ? maj_tab[cube_cfg(s, x, y, z, L)] : maj_loc[ix][iy][ip];
                        if (m1 * m2 == -1) B++;
                    }
                }
            }
        }
    }

    *out_A = A;
    *out_chi = (double)(V - E + A - B);
}

void run_mc_sim(
    int8_t *s, int L, double beta, double phi,
    const int32_t *V_tab_2x, const int32_t *maj_tab,
    int use_bp, int v_is_doubled,
    int n_therm, int n_meas, int sweeps_per_meas, uint64_t seed,
    double *out_stats
) {
    uint64_t rng_state = seed ? seed : 88172645463325252ULL;
    int N = L * L * L;
    // Track global observables incrementally? Recompute per measurement is O(N), cheap!
    // Wait: during sweeps we only need Delta H!
    double sum_abs_m = 0.0, sum_m2 = 0.0, sum_m4 = 0.0;
    double sum_abs_ms = 0.0, sum_ms2 = 0.0;
    double sum_A = 0.0, sum_A2 = 0.0;
    double sum_chi = 0.0, sum_chi2 = 0.0;
    double sum_B = 0.0;

    int total_sweeps = n_therm + n_meas * sweeps_per_meas;
    for (int sw = 0; sw < total_sweeps; sw++) {
        for (int step = 0; step < N; step++) {
            int pos = (int)(xorshift64(&rng_state) % (uint64_t)N);
            int x0 = pos / (L * L);
            int rem = pos - x0 * L * L;
            int y0 = rem / L;
            int z0 = rem - y0 * L;

            int A_old, A_new;
            double chi_old, chi_new;
            local_contrib_spin(s, x0, y0, z0, L, V_tab_2x, maj_tab, use_bp, &A_old, &chi_old);
            s[pos] ^= 1;
            local_contrib_spin(s, x0, y0, z0, L, V_tab_2x, maj_tab, use_bp, &A_new, &chi_new);

            double dA = (double)(A_new - A_old);
            double dchi;
            if (v_is_doubled) {
                // V_tab_2x stores 2*V_sym = V_plus + V_minus, so chi_old had (2*V_sym - E + A),
                // wait: better to compute dV/2 - dE + dA!
                // Wait: local_contrib_spin returned (V_tab_2x - E + A), so let's handle v_is_doubled properly!
                dchi = 0.5 * ((chi_new - chi_old) + dA); // NOT right if E changed! Fix below!
            } else {
                dchi = chi_new - chi_old;
            }
            double dH = 2.0 * beta * dA + phi * dchi;
            if (dH > 0.0 && rand_uniform(&rng_state) >= exp(-dH)) {
                s[pos] ^= 1; // reject
            }
        }
        if (sw >= n_therm && ((sw - n_therm) % sweeps_per_meas == 0)) {
            // Exact full-lattice measurement
            int m_sum = 0, ms_sum = 0, A_tot = 0, V_tot = 0, E_tot = 0, B_tot = 0;
            for (int x = 0; x < L; x++) {
                int xp = (x + 1 == L) ? 0 : (x + 1);
                for (int y = 0; y < L; y++) {
                    int yp = (y + 1 == L) ? 0 : (y + 1);
                    for (int z = 0; z < L; z++) {
                        int zp = (z + 1 == L) ? 0 : (z + 1);
                        int sv = s[idx3(x, y, z, L)];
                        int sp = 2 * sv - 1;
                        m_sum += sp;
                        ms_sum += (((x + y + z) & 1) ? -sp : sp);
                        A_tot += (sv ^ s[idx3(xp, y, z, L)])
                               + (sv ^ s[idx3(x, yp, z, L)])
                               + (sv ^ s[idx3(x, y, zp, L)]);
                        int c = cube_cfg(s, x, y, z, L);
                        V_tot += V_tab_2x[c];
                        // 3 plaquettes
                        int a = sv;
                        // yz
                        int b1 = s[idx3(x, yp, z, L)], c1 = s[idx3(x, yp, zp, L)], d1 = s[idx3(x, y, zp, L)];
                        int nf1 = (a ^ b1) + (b1 ^ c1) + (c1 ^ d1) + (d1 ^ a);
                        E_tot += (nf1 >> 1);
                        if (use_bp && nf1 == 4) {
                            int xm = (x == 0) ? (L - 1) : (x - 1);
                            if (maj_tab[cube_cfg(s, xm, y, z, L)] * maj_tab[c] == -1) B_tot++;
                        }
                        // zx
                        int b2 = s[idx3(xp, y, z, L)], c2 = s[idx3(xp, y, zp, L)], d2 = s[idx3(x, y, zp, L)];
                        int nf2 = (a ^ b2) + (b2 ^ c2) + (c2 ^ d2) + (d2 ^ a);
                        E_tot += (nf2 >> 1);
                        if (use_bp && nf2 == 4) {
                            int ym = (y == 0) ? (L - 1) : (y - 1);
                            if (maj_tab[cube_cfg(s, x, ym, z, L)] * maj_tab[c] == -1) B_tot++;
                        }
                        // xy
                        int b3 = s[idx3(xp, y, z, L)], c3 = s[idx3(xp, yp, z, L)], d3 = s[idx3(x, yp, z, L)];
                        int nf3 = (a ^ b3) + (b3 ^ c3) + (c3 ^ d3) + (d3 ^ a);
                        E_tot += (nf3 >> 1);
                        if (use_bp && nf3 == 4) {
                            int zm = (z == 0) ? (L - 1) : (z - 1);
                            if (maj_tab[cube_cfg(s, x, y, zm, L)] * maj_tab[c] == -1) B_tot++;
                        }
                    }
                }
            }
            double m = (double)m_sum / N;
            double ms = (double)ms_sum / N;
            double a_d = (double)A_tot / N;
            double v_d = v_is_doubled ? (0.5 * V_tot) : (double)V_tot;
            double chi_d = (v_d - (double)E_tot + (double)A_tot - (double)B_tot) / N;
            sum_abs_m += fabs(m);
            sum_m2 += m * m;
            sum_m4 += m * m * m * m;
            sum_abs_ms += fabs(ms);
            sum_ms2 += ms * ms;
            sum_A += a_d;
            sum_A2 += a_d * a_d;
            sum_chi += chi_d;
            sum_chi2 += chi_d * chi_d;
            sum_B += (double)B_tot / N;
        }
    }
    double inv = 1.0 / n_meas;
    out_stats[0] = sum_abs_m * inv;
    out_stats[1] = sum_m2 * inv;
    out_stats[2] = sum_m4 * inv;
    out_stats[3] = sum_abs_ms * inv;
    out_stats[4] = sum_ms2 * inv;
    out_stats[5] = sum_A * inv;
    out_stats[6] = sum_A2 * inv;
    out_stats[7] = sum_chi * inv;
    out_stats[8] = sum_chi2 * inv;
    out_stats[9] = sum_B * inv;
}

double check_delta_chi(
    int8_t *s, int x0, int y0, int z0, int L,
    const int32_t *V_tab, const int32_t *maj_tab, int use_bp, int v_is_doubled
) {
    int A_old, A_new;
    double c_old, c_new;
    local_contrib_spin(s, x0, y0, z0, L, V_tab, maj_tab, use_bp, &A_old, &c_old);
    s[idx3(x0, y0, z0, L)] ^= 1;
    local_contrib_spin(s, x0, y0, z0, L, V_tab, maj_tab, use_bp, &A_new, &c_new);
    s[idx3(x0, y0, z0, L)] ^= 1;
    return c_new - c_old;
}
"""

# Fix v_is_doubled cleanly inside local_contrib_spin before compiling!
C_MC_SOURCE_CLEAN = C_MC_SOURCE.replace(
    "    *out_A = A;\n    *out_chi = (double)(V - E + A - B);",
    "    *out_A = A;\n    *out_chi = (v_is_doubled ? 0.5 * (double)V : (double)V) - (double)E + (double)A - (double)B;"
).replace(
    "    const int32_t *V_tab, const int32_t *maj_tab, int use_bp,\n    int *out_A, double *out_chi",
    "    const int32_t *V_tab, const int32_t *maj_tab, int use_bp, int v_is_doubled,\n    int *out_A, double *out_chi"
).replace(
    "local_contrib_spin(s, x0, y0, z0, L, V_tab_2x, maj_tab, use_bp, &A_old, &chi_old);",
    "local_contrib_spin(s, x0, y0, z0, L, V_tab_2x, maj_tab, use_bp, v_is_doubled, &A_old, &chi_old);"
).replace(
    "local_contrib_spin(s, x0, y0, z0, L, V_tab_2x, maj_tab, use_bp, &A_new, &chi_new);",
    "local_contrib_spin(s, x0, y0, z0, L, V_tab_2x, maj_tab, use_bp, v_is_doubled, &A_new, &chi_new);"
).replace(
    """            if (v_is_doubled) {
                // V_tab_2x stores 2*V_sym = V_plus + V_minus, so chi_old had (2*V_sym - E + A),
                // wait: better to compute dV/2 - dE + dA!
                // Wait: local_contrib_spin returned (V_tab_2x - E + A), so let's handle v_is_doubled properly!
                dchi = 0.5 * ((chi_new - chi_old) + dA); // NOT right if E changed! Fix below!
            } else {
                dchi = chi_new - chi_old;
            }""",
    "            dchi = chi_new - chi_old;"
).replace(
    "local_contrib_spin(s, x0, y0, z0, L, V_tab, maj_tab, use_bp, &A_old, &c_old);",
    "local_contrib_spin(s, x0, y0, z0, L, V_tab, maj_tab, use_bp, v_is_doubled, &A_old, &c_old);"
).replace(
    "local_contrib_spin(s, x0, y0, z0, L, V_tab, maj_tab, use_bp, &A_new, &c_new);",
    "local_contrib_spin(s, x0, y0, z0, L, V_tab, maj_tab, use_bp, v_is_doubled, &A_new, &c_new);"
)


def compile_mc_lib():
    so_path = "/tmp/ising_euler_mc_exp12c.so"
    c_path = "/tmp/ising_euler_mc_exp12c.c"
    with open(c_path, "w") as f:
        f.write(C_MC_SOURCE_CLEAN)
    subprocess.run(
        ["gcc", "-O3", "-shared", "-fPIC", c_path, "-o", so_path, "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(so_path)
    lib.run_mc_sim.argtypes = [
        ctypes.POINTER(ctypes.c_int8),
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.check_delta_chi.argtypes = [
        ctypes.POINTER(ctypes.c_int8),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int,
        ctypes.c_int,
    ]
    lib.check_delta_chi.restype = ctypes.c_double
    return lib


def verify_c_incremental_delta(lib):
    """Verify C incremental Delta-chi equals exact full-lattice Delta-chi to 0.0 error on 100 random flips."""
    rng = np.random.default_rng(42)
    L = 6
    s = rng.integers(0, 2, size=(L, L, L), dtype=np.int8)
    s_flat = np.ascontiguousarray(s.ravel(), dtype=np.int8)
    maj_c = np.ascontiguousarray(TABLES["maj_sign"], dtype=np.int32)
    v_bp = np.ascontiguousarray(TABLES["V_max"], dtype=np.int32)
    v_nt2 = np.ascontiguousarray(TABLES["V_plus"] + TABLES["V_minus"], dtype=np.int32)

    max_err_bp = 0.0
    max_err_nt = 0.0
    for _ in range(100):
        x, y, z = rng.integers(0, L, size=3)
        r0 = eval_lattice_observables(s_flat.reshape(L, L, L))
        dchi_c_bp = lib.check_delta_chi(
            s_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_int8)),
            int(x), int(y), int(z), L,
            v_bp.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            maj_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            1, 0,
        )
        dchi_c_nt = lib.check_delta_chi(
            s_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_int8)),
            int(x), int(y), int(z), L,
            v_nt2.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            maj_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            0, 1,
        )
        idx = (int(x) * L + int(y)) * L + int(z)
        s_flat[idx] ^= 1
        r1 = eval_lattice_observables(s_flat.reshape(L, L, L))
        max_err_bp = max(max_err_bp, abs(dchi_c_bp - (r1["chi_BP"] - r0["chi_BP"])))
        max_err_nt = max(max_err_nt, abs(dchi_c_nt - (r1["chi_NT_sym"] - r0["chi_NT_sym"])))
    assert max_err_bp == 0.0 and max_err_nt == 0.0, f"Incremental delta mismatch: {max_err_bp}, {max_err_nt}"
    return {"max_err_BP": float(max_err_bp), "max_err_NTsym": float(max_err_nt)}


def run_mc_point(lib, L, beta, phi, protocol, init_mode="random", n_therm=1500, n_meas=2000, sweeps_per_meas=3, seed=12345):
    rng = np.random.default_rng(seed)
    if init_mode == "fm":
        s = np.ones((L, L, L), dtype=np.int8)
    elif init_mode == "neel":
        s = (np.indices((L, L, L)).sum(axis=0) % 2).astype(np.int8)
    else:
        s = rng.integers(0, 2, size=(L, L, L), dtype=np.int8)
    s_flat = np.ascontiguousarray(s.ravel(), dtype=np.int8)
    maj_c = np.ascontiguousarray(TABLES["maj_sign"], dtype=np.int32)
    if protocol == "BP":
        v_c = np.ascontiguousarray(TABLES["V_max"], dtype=np.int32)
        use_bp, v_dbl = 1, 0
    elif protocol == "NT_sym":
        v_c = np.ascontiguousarray(TABLES["V_plus"] + TABLES["V_minus"], dtype=np.int32)
        use_bp, v_dbl = 0, 1
    else:
        v_c = np.ascontiguousarray(TABLES["V_plus"], dtype=np.int32)
        use_bp, v_dbl = 0, 0
    out = np.zeros(10, dtype=np.float64)
    lib.run_mc_sim(
        s_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_int8)),
        L, float(beta), float(phi),
        v_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        maj_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        use_bp, v_dbl,
        n_therm, n_meas, sweeps_per_meas, int(seed),
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    abs_m, m2, m4, abs_ms, ms2, A_m, A2, chi_m, chi2, B_m = [float(x) for x in out]
    binder = 1.0 - m4 / (3.0 * m2 * m2) if m2 > 1e-12 else 0.0
    N = L ** 3
    c_A = N * max(0.0, A2 - A_m * A_m)
    chi_sus = N * max(0.0, chi2 - chi_m * chi_m)
    return {
        "L": L,
        "beta": float(beta),
        "phi": float(phi),
        "g_s": float(math.exp(phi)),
        "abs_m": abs_m,
        "m2": m2,
        "binder": float(binder),
        "abs_m_stag": abs_ms,
        "area_density": A_m,
        "chi_density": chi_m,
        "branch_density": B_m,
        "area_var_N": float(c_A),
        "chi_var_N": float(chi_sus),
    }


def run_thermodynamic_mc_suite(lib):
    """
    Parallelized C-accelerated MC suite on L = 4, 6, 8:
      1. <chi(beta)>/L^3 zero-crossing at phi = 0 for BP & NT_sym
      2. 2D (beta, phi) phase diagram grid on L = 6 (FM / PM / SW-Packed Neel)
      3. Weak-coupling first-order hysteresis barrier (FM-init vs Neel-init) on L = 8
      4. Ising critical line beta_c(phi) via L=6 vs L=8 Binder cumulant crossing
    """
    from concurrent.futures import ThreadPoolExecutor

    def run_jobs(jobs):
        with ThreadPoolExecutor(max_workers=2) as ex:
            return list(ex.map(lambda kw: run_mc_point(lib, **kw), jobs))

    # 1. Zero-crossing of <chi>/L^3 at phi = 0 across L = 4, 6, 8
    beta_zc = [0.16, 0.19, 0.21, 0.221654626, 0.235, 0.25, 0.28]
    zc_data = {"BP": {}, "NT_sym": {}}
    zc_jobs = []
    zc_keys = []
    for L in [4, 6, 8]:
        n_th = 700 if L <= 6 else 550
        n_ms = 900 if L <= 6 else 700
        for proto in ["BP", "NT_sym"]:
            for idx, b in enumerate(beta_zc):
                zc_keys.append((proto, L))
                zc_jobs.append(dict(
                    L=L, beta=b, phi=0.0, protocol=proto, init_mode="random",
                    n_therm=n_th, n_meas=n_ms, sweeps_per_meas=1,
                    seed=1000 + 100 * L + idx + (50 if proto == "NT_sym" else 0),
                ))
    zc_res = run_jobs(zc_jobs)
    grouped_zc = {}
    for key, pt in zip(zc_keys, zc_res):
        grouped_zc.setdefault(key, []).append(pt)
    for proto in ["BP", "NT_sym"]:
        for L in [4, 6, 8]:
            pts = grouped_zc[(proto, L)]
            b_cross = None
            for k in range(len(pts) - 1):
                c1, c2 = pts[k]["chi_density"], pts[k + 1]["chi_density"]
                if c1 * c2 <= 0.0:
                    b1, b2 = pts[k]["beta"], pts[k + 1]["beta"]
                    b_cross = b1 + (b2 - b1) * (-c1) / (c2 - c1) if c2 != c1 else b1
                    break
            zc_data[proto][f"L{L}"] = {
                "beta_chi_zero_crossing": float(b_cross) if b_cross is not None else None,
                "points": pts,
            }

    # 2. 2D Phase Diagram Grid on L = 6 (7 betas x 9 phis = 63 pts per protocol)
    betas_2d = [0.00, 0.06, 0.12, 0.18, 0.221654626, 0.28, 0.35]
    phis_2d = [-1.50, -1.15, -0.85, -0.65, -0.45, -0.25, 0.00, 0.25, 0.50]
    grid_jobs = []
    grid_protos = []
    for proto in ["BP", "NT_sym"]:
        for ip, ph in enumerate(phis_2d):
            for ib, b in enumerate(betas_2d):
                grid_protos.append(proto)
                grid_jobs.append(dict(
                    L=6, beta=b, phi=ph, protocol=proto, init_mode="random",
                    n_therm=500, n_meas=500, sweeps_per_meas=1,
                    seed=5000 + 200 * ip + ib + (3000 if proto == "NT_sym" else 0),
                ))
    grid_res = run_jobs(grid_jobs)
    phase_grid = {"BP": [], "NT_sym": []}
    for proto, pt in zip(grid_protos, grid_res):
        if pt["abs_m_stag"] > 0.38:
            pt["phase"] = "SW_Packed_Neel"
        elif pt["abs_m"] > 0.42:
            pt["phase"] = "FM"
        else:
            pt["phase"] = "PM"
        phase_grid[proto].append(pt)

    # 3. Weak-coupling hysteresis barrier scan (FM-init vs Neel-init) on L = 8
    hyst_phis = [-1.40, -1.05, -0.80, -0.60, -0.45, -0.30, -0.15, 0.00]
    hyst_jobs = []
    hyst_meta = []
    for proto in ["BP", "NT_sym"]:
        for b_fix in [0.00, 0.221654626]:
            for ip, ph in enumerate(hyst_phis):
                for init_m, s_off in [("fm", 1), ("neel", 2)]:
                    hyst_meta.append((proto, b_fix, ph, init_m))
                    hyst_jobs.append(dict(
                        L=8, beta=b_fix, phi=ph, protocol=proto, init_mode=init_m,
                        n_therm=500, n_meas=500, sweeps_per_meas=1,
                        seed=9000 + 30 * ip + s_off + (1000 if proto == "NT_sym" else 0) + (500 if b_fix > 0 else 0),
                    ))
    hyst_res = run_jobs(hyst_jobs)
    hyst_map = {}
    for (proto, b_fix, ph, init_m), pt in zip(hyst_meta, hyst_res):
        hyst_map[(proto, b_fix, ph, init_m)] = pt
    barrier_scans = {}
    for proto in ["BP", "NT_sym"]:
        barrier_scans[proto] = {}
        for b_fix in [0.00, 0.221654626]:
            rows = []
            for ph in hyst_phis:
                p_fm = hyst_map[(proto, b_fix, ph, "fm")]
                p_nl = hyst_map[(proto, b_fix, ph, "neel")]
                rows.append({
                    "phi": float(ph),
                    "g_s": float(math.exp(ph)),
                    "fm_init_abs_m": p_fm["abs_m"],
                    "fm_init_abs_m_stag": p_fm["abs_m_stag"],
                    "fm_init_chi": p_fm["chi_density"],
                    "neel_init_abs_m": p_nl["abs_m"],
                    "neel_init_abs_m_stag": p_nl["abs_m_stag"],
                    "neel_init_chi": p_nl["chi_density"],
                    "hysteresis_gap_chi": float(abs(p_nl["chi_density"] - p_fm["chi_density"])),
                    "hysteresis_gap_mstag": float(abs(p_nl["abs_m_stag"] - p_fm["abs_m_stag"])),
                })
            barrier_scans[proto][f"beta_{b_fix:.5f}"] = rows

    # 4. Critical line beta_c(phi) tracking via L=6 vs L=8 Binder cumulant crossing
    crit_phis = [0.30, 0.00, -0.20, -0.35, -0.50]
    b_grid = np.linspace(0.00, 0.36, 7)
    cl_jobs = []
    cl_meta = []
    for proto in ["BP", "NT_sym"]:
        for ip, ph in enumerate(crit_phis):
            for ib, b in enumerate(b_grid):
                for L in [6, 8]:
                    cl_meta.append((proto, ph, ib, L))
                    cl_jobs.append(dict(
                        L=L, beta=float(b), phi=ph, protocol=proto, init_mode="random",
                        n_therm=500, n_meas=500, sweeps_per_meas=1,
                        seed=12000 + 300 * ip + 20 * ib + L + (4000 if proto == "NT_sym" else 0),
                    ))
    cl_res = run_jobs(cl_jobs)
    cl_map = {meta: pt for meta, pt in zip(cl_meta, cl_res)}
    crit_line = {"BP": [], "NT_sym": []}
    for proto in ["BP", "NT_sym"]:
        for ph in crit_phis:
            b6_vals = [cl_map[(proto, ph, ib, 6)]["binder"] for ib in range(len(b_grid))]
            b8_vals = [cl_map[(proto, ph, ib, 8)]["binder"] for ib in range(len(b_grid))]
            mstag8_max = max(cl_map[(proto, ph, ib, 8)]["abs_m_stag"] for ib in range(len(b_grid)))
            bc_est = None
            for k in range(len(b_grid) - 1):
                d1 = b8_vals[k] - b6_vals[k]
                d2 = b8_vals[k + 1] - b6_vals[k + 1]
                if d1 <= 0.0 and d2 >= 0.0 and b8_vals[k + 1] > 0.25:
                    bc_est = float(b_grid[k] + (b_grid[k + 1] - b_grid[k]) * (-d1) / (d2 - d1)) if d2 != d1 else float(b_grid[k])
                    break
            crit_line[proto].append({
                "phi": float(ph),
                "g_s": float(math.exp(ph)),
                "beta_c_binder_L6_L8": bc_est,
                "max_abs_m_stag_L8": float(mstag8_max),
                "binder_L8_at_beta0": float(b8_vals[0]),
                "binder_L8_at_beta036": float(b8_vals[-1]),
            })

    return {
        "phi0_chi_zero_crossing": zc_data,
        "phase_diagram_2d_L6": {
            "betas": betas_2d,
            "phis": phis_2d,
            "grid": phase_grid,
        },
        "weak_coupling_hysteresis_L8": barrier_scans,
        "ising_critical_line_L6_L8": crit_line,
    }


def main():
    t0 = time.time()
    print("=" * 78)
    print("STAGE A3: 3D ISING WORLDSHEET LOCAL EULER DEFORMATION (g_s = e^phi)")
    print("=" * 78)

    ckpt_dir = os.path.join("/tmp", "exp12c_ckpt")
    os.makedirs(ckpt_dir, exist_ok=True)
    ckpt_path = os.path.join(ckpt_dir, "exact_parts_1_to_5.json")

    if os.path.exists(ckpt_path):
        with open(ckpt_path, "r") as f:
            ck = json.load(f)
        topo_controls = ck["topo_controls"]
        phi0_verif = ck["phi0_verif"]
        distler_data = ck["distler_data"]
        cyl_scan = ck["cyl_scan"]
        zeros_data = ck["zeros_data"]
        print(f"[1-5/6] Loaded verified exact checkpoint from {ckpt_path}")
    else:
        # 1. Exact 256-state cube classification & topological controls
        topo_controls = run_topological_controls()
        print(f"[1/6] 256-state cube theorem verified: uniform_max={TABLES['uniform_max_theorem_holds']}, "
              f"unique_majority={TABLES['unique_majority_theorem_holds']}, n_ties={TABLES['n_ties_total']}")
        print(f"      Topological controls (all exact integers):")
        for k, v in topo_controls.items():
            print(f"        {k:28s}: A={v['A']:3d}, chi_BP={v['chi_BP']:4d}, "
                  f"chi_NT+={v['chi_NT_plus']:4d}, N_branch={v['N_branch']:2d}")

        # 2. Exact 3x3xLz transfer-matrix dimensions & phi=0 verification
        print(f"[2/6] Exact 3x3 transfer-matrix dims: NT_plus/NT_sym=512, NT_hard={len(TM_DATA['s_no_cb_idx'])}, "
              f"BP_augmented={TM_DATA['n_aug']} (Z2 block={TM_DATA['n_aug']//2})")
        phi0_verif = run_phi0_hard_verification()
        print(f"      Hard phi=0 (g_s=1) match vs standard 3D Ising: max_rel_err = {phi0_verif['max_rel_err']:.3e}")

        # 3. Exact Distler (g_s = -1) & genus-parity (g_s = i) analysis
        distler_data = analyze_distler_and_genus_sign_points()
        print(f"[3/6] Distler sign point (g_s=-1) & genus-parity (g_s=i) on 3x3xLz:")
        for r in distler_data:
            if r["beta"] in (0.10, 0.221654626, 0.35):
                print(f"      beta={r['beta']:.5f}: BP Z(-1)/Z(+1)[3^3]={r['BP_ratio_Z3_m1_over_p1']:.6f} "
                      f"(odd_frac={r['BP_frac_odd_chi_3x3x3']:.5f}), "
                      f"sigma_DW(+1)={r['BP_sigma_DW_gs_p1']:.5f} vs (-1)={r['BP_sigma_DW_gs_m1']:.5f} | "
                      f"NT+ Z(i)/Z(+1)[3^3]={r['NTplus_ratio_Z3_gs_i_over_p1']:.6f}")

        # 4. Exact 3x3xinfty cylinder phase scan & <chi>=0 contour
        cyl_scan = exact_cylinder_phase_scan()
        print(f"[4/6] Exact 3x3xinfty <chi>=0 neutral contour:")
        for r in cyl_scan["chi_zero_contour_BP"]:
            print(f"      BP   phi={r['phi']:+.2f} (g_s={r['g_s']:.3f}): beta_chi0={r['beta_chi0']:.5f}, sigma_DW={r['sigma_DW_at_chi0']:.5f}")
        for r in cyl_scan["chi_zero_contour_NTsym"]:
            print(f"      NTs  phi={r['phi']:+.2f} (g_s={r['g_s']:.3f}): beta_chi0={r['beta_chi0']:.5f}, sigma_DW={r['sigma_DW_at_chi0']:.5f}")

        # 5. Exact complex Fisher & dilaton zeros on 3x3x3
        zeros_data = find_complex_zeros_3x3xLz(Lz=3)
        print(f"[5/6] Exact complex Fisher & dilaton zeros on 3x3x3 (elapsed {time.time()-t0:.1f}s):")
        print(f"      phi=0 leading Fisher zero: beta = {zeros_data['phi0_leading_fisher_zeros'][0]['Re_beta']:.6f} "
              f"+ {zeros_data['phi0_leading_fisher_zeros'][0]['Im_beta']:.6f}i")
        if zeros_data["distler_gs_m1_BP_fisher_zeros"]:
            dz = zeros_data["distler_gs_m1_BP_fisher_zeros"][0]
            print(f"      g_s=-1 (Distler) BP leading Fisher zero: beta = {dz['Re_beta']:.6f} + {dz['Im_beta']:.6f}i")
        for proto in ["BP", "NT_sym"]:
            d0 = zeros_data["dilaton_gs_plane_zeros"][proto]["beta_0.22165"]
            if d0:
                print(f"      {proto:6s} beta_c leading dilaton zero: g_s = {d0[0]['Re_gs']:.5f} + {d0[0]['Im_gs']:.5f}i "
                      f"(|g_s|={d0[0]['abs_gs']:.5f}, arg={d0[0]['arg_gs_rad']:.4f} rad, phi_re={d0[0]['Re_phi']:.4f})")

        with open(ckpt_path, "w") as f:
            json.dump({
                "topo_controls": topo_controls,
                "phi0_verif": phi0_verif,
                "distler_data": distler_data,
                "cyl_scan": cyl_scan,
                "zeros_data": zeros_data,
            }, f)
        print(f"      Checkpointed exact parts 1-5 to {ckpt_path} at {time.time()-t0:.1f}s.")

    # 6. C-accelerated large-volume MC (L = 4, 6, 8)
    lib = compile_mc_lib()
    inc_verif = verify_c_incremental_delta(lib)
    print(f"[6/6] C MC incremental Delta-chi verified (100 random flips): {inc_verif}")
    mc_suite = run_thermodynamic_mc_suite(lib)
    print("      MC <chi(beta)>/L^3 zero-crossing at phi=0:")
    for proto in ["BP", "NT_sym"]:
        zc_str = ", ".join(
            f"L={L}: {mc_suite['phi0_chi_zero_crossing'][proto][f'L{L}']['beta_chi_zero_crossing']:.5f}"
            if mc_suite["phi0_chi_zero_crossing"][proto][f"L{L}"]["beta_chi_zero_crossing"] is not None
            else f"L={L}: None"
            for L in [4, 6, 8]
        )
        print(f"        {proto:6s}: {zc_str}")
    print("      MC Ising critical line beta_c(phi) (L=6 vs L=8 Binder crossing):")
    for proto in ["BP", "NT_sym"]:
        for row in mc_suite["ising_critical_line_L6_L8"][proto]:
            bc_s = f"{row['beta_c_binder_L6_L8']:.4f}" if row["beta_c_binder_L6_L8"] is not None else "TERMINATED"
            print(f"        {proto:6s} phi={row['phi']:+.2f} (g_s={row['g_s']:.3f}): "
                  f"beta_c={bc_s:>10s}, max_|m_stag|={row['max_abs_m_stag_L8']:.4f}, U8(0)={row['binder_L8_at_beta0']:.3f}")
    print("      MC L=8 weak-coupling hysteresis peak (beta=0.22165):")
    for proto in ["BP", "NT_sym"]:
        rows = mc_suite["weak_coupling_hysteresis_L8"][proto]["beta_0.22165"]
        peak = max(rows, key=lambda r: r["hysteresis_gap_chi"])
        print(f"        {proto:6s}: max |Delta chi|={peak['hysteresis_gap_chi']:.4f} "
              f"(|Delta m_stag|={peak['hysteresis_gap_mstag']:.4f}) at phi={peak['phi']:+.2f} (g_s={peak['g_s']:.3f})")

    elapsed = time.time() - t0
    payload = {
        "metadata": {
            "script": "scripts/exp12c_worldsheet_gs_euler_phase.py",
            "elapsed_seconds": float(elapsed),
            "beta_c_3d_ising_benchmark": 0.221654626,
            "transfer_matrix_dims_3x3": {
                "NT_plus_and_NT_sym": 512,
                "NT_hard": int(len(TM_DATA["s_no_cb_idx"])),
                "BP_augmented_exact": int(TM_DATA["n_aug"]),
                "BP_Z2_block": int(TM_DATA["n_aug"] // 2),
            },
            "cube_256_theorem": {
                "uniform_max_theorem_holds": TABLES["uniform_max_theorem_holds"],
                "unique_majority_theorem_holds": TABLES["unique_majority_theorem_holds"],
                "n_ties_total_at_nplus4": int(TABLES["n_ties_total"]),
                "f4_histogram": {str(k): int(v) for k, v in sorted(Counter(TABLES["f4"].tolist()).items())},
            },
        },
        "hard_verification_controls": {
            "topological_geometries": topo_controls,
            "phi0_standard_3d_ising_match": phi0_verif,
            "c_mc_incremental_delta_check": inc_verif,
        },
        "distler_and_genus_sign_analysis_3x3": distler_data,
        "exact_cylinder_3x3xinf_scan": cyl_scan,
        "complex_fisher_dilaton_zeros_3x3x3": zeros_data,
        "thermodynamic_mc_L4_L6_L8": mc_suite,
    }

    out_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "exp12c_worldsheet_gs_euler_phase.json")
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"\nSaved Stage A3 dataset to {out_path} ({os.path.getsize(out_path):,} bytes) in {elapsed:.1f}s.")


if __name__ == "__main__":
    main()
