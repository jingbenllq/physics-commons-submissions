#!/usr/bin/env python3
"""
Exact reproducible bridge script for Ising3D/Theorem10_GaloisObstruction3D.lean.

Constructs the exact periodic simple-cubic 3D Ising transfer matrices at rational
coupling u = exp(-2K) = 2/3 in the fully symmetric orbit basis (translations,
reflections / D4 axis swap when Lx == Ly, and global Z2 spin flip) for:
  - 2x3 slice (N = 6, 12 periodic in-plane bonds + 6 inter-layer bonds, 8 orbits)
  - 3x3 slice (N = 9, 18 periodic in-plane bonds + 9 inter-layer bonds, 13 orbits)

Uses exact integer scaling M_int = 3^(max_bad) * M (max_bad = 16 for 2x3, 21 for 3x3),
computes the exact monic integer characteristic polynomial in Z[x] via SymPy, parses
the five hardcoded mod-p polynomial lists directly from Theorem10_GaloisObstruction3D.lean,
asserts exact bit-for-bit equality, and verifies modular factor degree patterns.
"""

from collections import defaultdict
from pathlib import Path
import re
import sys
import warnings

import sympy as sp

warnings.filterwarnings("ignore", category=sp.SymPyDeprecationWarning) if hasattr(sp, "SymPyDeprecationWarning") else None
warnings.filterwarnings("ignore", message="Ordered comparisons with modular integers")


def parse_lean_polys(lean_path: Path) -> dict[str, list[int]]:
    text = lean_path.read_text(encoding="utf-8")
    pattern = re.compile(r"def\s+(P_[A-Za-z0-9_]+)\s*:\s*PolyMod\s*:=\s*fromDesc\s*\[([^\]]+)\]")
    polys: dict[str, list[int]] = {}
    for name, body in pattern.findall(text):
        coeffs = [int(tok.strip()) for tok in body.split(",") if tok.strip()]
        polys[name] = coeffs
    return polys


def build_symmetric_orbit_matrix(
    Lx: int, Ly: int, u_num: int, u_den: int, expected_max_bad: int
) -> tuple[sp.Matrix, int, int, int]:
    n_sites = Lx * Ly
    perms = set()
    for dx in range(Lx):
        for dy in range(Ly):
            for rx in (1, -1):
                for ry in (1, -1):
                    for swap in ([False, True] if Lx == Ly else [False]):
                        perm = []
                        for x in range(Lx):
                            for y in range(Ly):
                                nx, ny = (rx * x + dx) % Lx, (ry * y + dy) % Ly
                                if swap:
                                    nx, ny = ny, nx
                                perm.append(nx * Ly + ny)
                        perms.add(tuple(perm))
    perm_list = sorted(perms)

    full_mask = (1 << n_sites) - 1

    def canonical(state: int) -> int:
        best = 1 << n_sites
        for flip in (0, full_mask):
            sf = state ^ flip
            for perm in perm_list:
                ns = 0
                for i in range(n_sites):
                    if (sf >> i) & 1:
                        ns |= 1 << perm[i]
                if ns < best:
                    best = ns
        return best

    orbits: dict[int, list[int]] = defaultdict(list)
    for state in range(1 << n_sites):
        orbits[canonical(state)].append(state)
    reps = sorted(orbits.keys())

    # Directed periodic lattice sum gives 2 * Lx * Ly in-plane bonds (preserving the
    # standard symmetric slice convention on 2x3 where the 2-site cycle contributes twice).
    edges_in = []
    for x in range(Lx):
        for y in range(Ly):
            idx = x * Ly + y
            edges_in.append((idx, ((x + 1) % Lx) * Ly + y))
            edges_in.append((idx, x * Ly + (y + 1) % Ly))

    e_in = [
        sum(1 for a, b in edges_in if ((state >> a) & 1) != ((state >> b) & 1))
        for state in range(1 << n_sites)
    ]

    actual_max_bad = max(
        e_in[r] + (r ^ t).bit_count()
        for r in reps
        for rj in reps
        for t in orbits[rj]
    )
    if actual_max_bad != expected_max_bad:
        raise AssertionError(
            f"{Lx}x{Ly}: expected max_bad={expected_max_bad}, got {actual_max_bad}"
        )

    mat = sp.zeros(len(reps), len(reps))
    for i, r in enumerate(reps):
        for j, rj in enumerate(reps):
            entry = 0
            for t in orbits[rj]:
                eb = e_in[r] + (r ^ t).bit_count()
                entry += (u_num ** eb) * (u_den ** (expected_max_bad - eb))
            mat[i, j] = sp.Integer(entry)

    return mat, len(reps), len(edges_in), actual_max_bad


def verify_slice(
    label: str,
    Lx: int,
    Ly: int,
    u_num: int,
    u_den: int,
    max_bad: int,
    checks: list[tuple[str, int, list[int]]],
    lean_polys: dict[str, list[int]],
) -> None:
    mat, n_orbits, n_edges_in, actual_max = build_symmetric_orbit_matrix(
        Lx, Ly, u_num, u_den, max_bad
    )
    x = sp.Symbol("x")
    cp = sp.Poly(mat.charpoly(x).as_expr(), x, domain=sp.ZZ)
    coeffs_int = [int(c) for c in cp.all_coeffs()]
    assert coeffs_int[0] == 1, f"{label}: characteristic polynomial is not monic"

    print(f"=== {label} (u = {u_num}/{u_den}) ===")
    print(f"  sites={Lx*Ly}, periodic in-plane bonds={n_edges_in}, inter-layer bonds={Lx*Ly}")
    print(f"  symmetric orbits={n_orbits}, max_bad={actual_max}, integer scaling=3^{max_bad}")
    print(f"  charpoly degree={cp.degree()}, monic=True")
    print(f"  Z[x] descending coeffs={coeffs_int}")

    for lean_name, p, expected_degs in checks:
        if lean_name not in lean_polys:
            raise KeyError(f"Missing {lean_name} in Lean source")
        reduced = [c % p for c in coeffs_int]
        lean_target = lean_polys[lean_name]
        matched = reduced == lean_target
        _, mod_factors = sp.factor_list(cp.as_expr(), modulus=p)
        degs = sorted(
            sp.Poly(fac, x).degree()
            for fac, mult in mod_factors
            for _ in range(mult)
        )
        print(
            f"  {lean_name} (mod {p}): lean_match={matched}, "
            f"factor_degrees={degs}, expected={expected_degs}"
        )
        if not matched:
            raise AssertionError(
                f"{lean_name} mismatch!\n  computed: {reduced}\n  lean:     {lean_target}"
            )
        if degs != expected_degs:
            raise AssertionError(
                f"{lean_name} factor degree mismatch: got {degs}, expected {expected_degs}"
            )


def main() -> int:
    script_dir = Path(__file__).resolve().parent
    lean_path = script_dir.parent / "Ising3D" / "Theorem10_GaloisObstruction3D.lean"
    if not lean_path.is_file():
        print(f"ERROR: Lean file not found at {lean_path}", file=sys.stderr)
        return 1

    lean_polys = parse_lean_polys(lean_path)
    print(f"Parsed {len(lean_polys)} polynomials from {lean_path.name}: {sorted(lean_polys)}")

    verify_slice(
        label="3D Ising 2x3 slice",
        Lx=2,
        Ly=3,
        u_num=2,
        u_den=3,
        max_bad=16,
        checks=[
            ("P_2x3_mod47", 47, [8]),
            ("P_2x3_mod11", 11, [1, 2, 5]),
            ("P_2x3_mod31", 31, [1, 7]),
        ],
        lean_polys=lean_polys,
    )
    verify_slice(
        label="3D Ising 3x3 slice",
        Lx=3,
        Ly=3,
        u_num=2,
        u_den=3,
        max_bad=21,
        checks=[
            ("P_3x3_mod53", 53, [13]),
            ("P_3x3_mod31", 31, [1, 1, 2, 9]),
        ],
        lean_polys=lean_polys,
    )

    print("ALL 5/5 LEAN MOD-p POLYNOMIAL CERTIFICATES MATCHED BIT-FOR-BIT.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
