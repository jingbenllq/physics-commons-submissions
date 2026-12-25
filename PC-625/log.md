# Work Log — PC-625 Partial Result (Lean 4.14.0 Obstruction Library & Strict Pressure Bounds)

## Progression Summary
1. **Octic U(1) Pfaffian Pressure Lower Bound (`Theorem6_OcticU1Bound.lean`, `Cyclotomic8.lean`)**:
   - Proved that real single-site and 2x2x2 staggered Pfaffians cannot exceed `(a4, a6) = (3, 10)` under local unit bounds.
   - Constructed exact `Q(zeta_8)` matrix `G*`, verified strictly real cosine-symmetric Bloch determinant, bounded all 15 4x4 sub-Pfaffians (`<= 1`) and 6x6 Pfaffian (`4*sqrt(2)-5 < 1`), and proved the abstract finite-graph Wick triangle inequality closing 100% of the `v^6` bent-6 defect (`a6 = 22`, `a8 = 135/2 + 48*sqrt(2)`).
   - Clarified sign convention: `|Z_{G*}| <= Z_{3D,HT}` yields a lower bound on the dimensionless pressure `P(beta) = -beta * f(beta) = (1/N) ln Z(beta)` (equivalently, an upper bound on physical free energy `f(beta)`).
2. **Nickel Pinch Arithmetic Core (`Theorem7_NickelPinch.lean`)**:
   - Proved exact half-integer branch-cut exponent formula `alpha(m,n) = (m^2 + n^2 - 3)/2`, strict gap `>= 4`, and strictly positive Mehta-Andreief superfactorial products `mehtaMoment m * mehtaMoment n`, with explicit `N=6` certificate (abstracted from full `chi^(N)` integrals).
3. **Transfer-Matrix Integrability & Galois Polynomial Certificates (`Theorem8`, `Theorem10`, `Theorem13`)**:
   - Proved universal exact `(5,3)` generalized Dolan-Grady identity in the single-site `2x2` Pauli algebra (`Mat2`) for all in-plane fields `h in {-4,-2,0,2,4}` alongside failure of ordinary DG3 at `h = +/-4`.
   - Verified mod-p Rabin irreducibility/factorization certificates for `P_2x3` (`p=47, 11, 31`) and `P_3x3` (`p=53, 31`) at `u = 2/3` plus `A_5` 3-cycle commutator perfectness; added `submission/scripts/verify_theorem10_galois.py` reproducing exact integer transfer matrices (`3^16`, `3^21` scaling) and matching all 5 Lean mod-p polynomials bit-for-bit.
   - Proved the 4-body T-junction obstruction and exact homogenized 4-neighbor parity-product identity showing non-degenerate two-spin 3D Ising IRF models violate the Zamolodchikov tetrahedron equation.
4. **12-Loop Kac-Ward Cohomological No-Go (`Theorem9_KacWardNoGo3D.lean`)**:
   - Built an explicit 12-loop integer SNF witness (`<= 8` steps) whose coefficient sum is `1` while all 36 directed turn counts sum to `0`, ruling out every Abelian (`C*`, `U(1)`) and odd-dimensional `GL(2k+1, F)` local transition-weight matrix.
5. **Defect Selection Rules, 2-Form Duality & Retained `Theorem14` (`Theorem11`, `Theorem12`, `Theorem14`)**:
   - Proved exact `Z[sqrt(2)]` defect identities, exhaustive 256-state cube `f4` and local Euler invariants (`4x4x4` odd-`chi` separation witness), 4-staple Makeenko-Migdal & cube Bianchi identities, Wegner self-dual line algebraic equivalence, 2-spin singlet projector / abstract Fock magnon-hop conservation (`swapMagnon`), and the `d=3` BPZ level-2 algebraic separation inequality.

## Local Build & Repair Audit
- Lean toolchain (original build log preserved verbatim in `check_output.txt`): `leanprover/lean4:v4.14.0` (pure stdlib, no Mathlib, 13/13 targets built, 72 `#print axioms` checks, 0 `sorryAx`, 1 harmless unused-variable warning `hq` at `Theorem14_CFTFuzzyEulerInvariants.lean:607`). All `.lean` files left byte-identical during repair.
- Repaired package verification: `verify_theorem10_galois.py` executed with Python 3.14.4 + SymPy (exit code `0`, 5/5 Lean mod-p polynomials matched bit-for-bit).
- Fixed `Chang et al. (2025)` author list (`arXiv:2411.15300`), corrected free-energy vs. dimensionless-pressure sign terminology, clarified formalization boundaries, and noted open upheld Challenge `#6315` on `PC-625`.
- Known limitation: The official gated HuggingFace `OpenPhysics-Bench/physics-commons-tasks` (`tasks/PC-000625/`) checker was not run locally; submitted explicitly as a partial result.
