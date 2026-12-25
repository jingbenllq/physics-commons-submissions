/-
  Ising3D/Theorem11_DefectCubeVirasoro.lean
  =========================================
  Formal Lean 4 proof of Theorem 11 (Three Cross-Domain Exact Invariants):
    - Theorem 11A: Exact Theorem-6 Non-Gaussian Vertex Defect Identities in Z[sqrt(2)]
    - Theorem 11B: Exact Local 3D Elementary Cube Domain-Wall Selection Rule (all 256 states)
    - Theorem 11C: Exact 2D Virasoro Level-2 Kac Determinant Closure at c = 1/2

  Zero sorry, zero floating-point, zero custom axioms.
-/

import Ising3D.Cyclotomic8

set_option maxRecDepth 100000

namespace Ising3D.Theorem11

open Ising3D.ZSqrt2

-- ==============================================================================
-- PART A: EXACT THEOREM 6 NON-GAUSSIAN DEFECT IDENTITIES IN Z[sqrt(2)]
-- ==============================================================================

def vc2D : ZSqrt2 := ⟨-1, 1⟩
def sqrt2 : ZSqrt2 := ⟨0, 1⟩
def pf4Planar : ZSqrt2 := ⟨1, 0⟩
def pf4Bent : ZSqrt2 := ⟨-1, 1⟩
def pf6Full : ZSqrt2 := ⟨-2, 2⟩

theorem non_gaussian_defect_identities :
    ZSqrt2.mul pf4Bent pf4Bent = ⟨3, -2⟩ ∧
    ZSqrt2.mul pf6Full pf6Full = ⟨12, -8⟩ ∧
    ZSqrt2.sub ZSqrt2.one pf4Planar = ZSqrt2.zero ∧
    ZSqrt2.sub ZSqrt2.one pf4Bent = ZSqrt2.mul sqrt2 vc2D ∧
    ZSqrt2.sub ZSqrt2.one pf6Full = ZSqrt2.mul vc2D vc2D := by
  decide

-- ==============================================================================
-- PART B: EXACT 3D ELEMENTARY CUBE DOMAIN-WALL SELECTION RULE (ALL 256 STATES)
-- ==============================================================================

def cubeSpinNat (cfg : Nat) (x y z : Nat) : Bool :=
  ((cfg >>> (4 * x + 2 * y + z)) &&& 1) == 1

def isAltFace (a b c d : Bool) : Bool :=
  (a == c) && (b == d) && (a != b)

def cubeF4Nat (cfg : Nat) : Nat :=
  let s := cubeSpinNat cfg
  let f0 := isAltFace (s 0 0 0) (s 0 1 0) (s 0 1 1) (s 0 0 1)
  let f1 := isAltFace (s 1 0 0) (s 1 1 0) (s 1 1 1) (s 1 0 1)
  let f2 := isAltFace (s 0 0 0) (s 1 0 0) (s 1 0 1) (s 0 0 1)
  let f3 := isAltFace (s 0 1 0) (s 1 1 0) (s 1 1 1) (s 0 1 1)
  let f4 := isAltFace (s 0 0 0) (s 1 0 0) (s 1 1 0) (s 0 1 0)
  let f5 := isAltFace (s 0 0 1) (s 1 0 1) (s 1 1 1) (s 0 1 1)
  (if f0 then 1 else 0) + (if f1 then 1 else 0) + (if f2 then 1 else 0) +
  (if f3 then 1 else 0) + (if f4 then 1 else 0) + (if f5 then 1 else 0)

def countF4 (k : Nat) : Nat :=
  (List.range 256).foldl (fun acc cfg => if cubeF4Nat cfg == k then acc + 1 else acc) 0

/-- **THEOREM 11B.1 (LOCAL 3D CUBE SELECTION RULE & NEEL RIGIDITY)**:
    For every 8-spin configuration `cfg : Fin 256` on a 2x2x2 cube,
    `f_4(cfg) != 4`, `f_4(cfg) != 5`, and `f_4(cfg) >= 4 -> f_4(cfg) = 6`. -/
theorem cube_f4_selection_rule :
    (∀ cfg : Fin 256, cubeF4Nat cfg.val ≠ 4 ∧ cubeF4Nat cfg.val ≠ 5) ∧
    (∀ cfg : Fin 256, cubeF4Nat cfg.val ≥ 4 → cubeF4Nat cfg.val = 6) := by
  decide

/-- **THEOREM 11B.2 (EXACT 256-STATE HISTOGRAM & WHITNEY-UMBRELLA OPEN ENDPOINTS)**:
    `0 -> 136, 1 -> 72, 2 -> 30, 3 -> 16, 4 -> 0, 5 -> 0, 6 -> 2`. -/
theorem cube_f4_exact_histogram :
    countF4 0 = 136 ∧ countF4 1 = 72 ∧ countF4 2 = 30 ∧
    countF4 3 = 16  ∧ countF4 4 = 0  ∧ countF4 5 = 0  ∧ countF4 6 = 2 := by
  decide

-- ==============================================================================
-- PART C: 2D VIRASORO LEVEL-2 KAC DETERMINANT CLOSURE AT c = 1/2 (EXACT ALGEBRA)
-- ==============================================================================

def kacDet2Scaled (h c : Int) : Int :=
  (8 * h + c) * (8 * h * (2 * h + 1)) - (12 * h) * (12 * h)

theorem virasoro_level2_kac_factorization (h c : Int) :
    kacDet2Scaled h c = 8 * h * (16 * h * h + 2 * c * h - 10 * h + c) := by
  unfold kacDet2Scaled
  have e1 : 8 * h * (2 * h + 1) = 16 * (h * h) + 8 * h := by
    rw [Int.mul_add, Int.mul_one, Int.mul_left_comm (8 * h) 2 h, Int.mul_assoc 8 h h]; omega
  have lhs1 : (8 * h + c) * (8 * h * (2 * h + 1)) =
              128 * (h * h * h) + 64 * (h * h) + 16 * (c * (h * h)) + 8 * (c * h) := by
    rw [e1, Int.add_mul, Int.mul_add, Int.mul_add]
    have t1 : 8 * h * (16 * (h * h)) = 128 * (h * h * h) := by
      have s : 8 * h * (16 * (h * h)) = 16 * (8 * (h * (h * h))) := by
        rw [Int.mul_left_comm (8 * h) 16 (h * h), Int.mul_assoc 8 h (h * h)]
      have s' : 128 * (h * h * h) = 128 * (h * (h * h)) := by rw [Int.mul_assoc h h h]
      rw [s, s']; omega
    have t2 : 8 * h * (8 * h) = 64 * (h * h) := by
      rw [Int.mul_left_comm (8 * h) 8 h, Int.mul_assoc 8 h h]; omega
    have t3 : c * (16 * (h * h)) = 16 * (c * (h * h)) := by
      rw [Int.mul_left_comm c 16 (h * h)]
    have t4 : c * (8 * h) = 8 * (c * h) := by
      rw [Int.mul_left_comm c 8 h]
    rw [t1, t2, t3, t4]; omega
  have lhs2 : (12 * h) * (12 * h) = 144 * (h * h) := by
    rw [Int.mul_left_comm (12 * h) 12 h, Int.mul_assoc 12 h h]; omega
  have rhs1 : 8 * h * (16 * h * h + 2 * c * h - 10 * h + c) =
              128 * (h * h * h) + 16 * (c * (h * h)) - 80 * (h * h) + 8 * (c * h) := by
    rw [Int.mul_add, Int.mul_sub, Int.mul_add]
    have r1 : 8 * h * (16 * h * h) = 128 * (h * h * h) := by
      have s : 8 * h * (16 * h * h) = 16 * (8 * (h * (h * h))) := by
        rw [Int.mul_assoc 16 h h, Int.mul_left_comm (8 * h) 16 (h * h), Int.mul_assoc 8 h (h * h)]
      have s' : 128 * (h * h * h) = 128 * (h * (h * h)) := by rw [Int.mul_assoc h h h]
      rw [s, s']; omega
    have r2 : 8 * h * (2 * c * h) = 16 * (c * (h * h)) := by
      have s : 8 * h * (2 * c * h) = 2 * (8 * (c * (h * h))) := by
        rw [Int.mul_assoc 2 c h, Int.mul_left_comm (8 * h) 2 (c * h),
            Int.mul_assoc 8 h (c * h), Int.mul_left_comm h c h]
      rw [s]; omega
    have r3 : 8 * h * (10 * h) = 80 * (h * h) := by
      rw [Int.mul_left_comm (8 * h) 10 h, Int.mul_assoc 8 h h]; omega
    have r4 : 8 * h * c = 8 * (c * h) := by
      rw [Int.mul_assoc 8 h c, Int.mul_comm h c]
    rw [r1, r2, r3, r4]
  rw [lhs1, lhs2, rhs1]; omega

theorem ising2D_c_half_kac_roots_and_null_vector (H : Int) :
    16 * H * H - 144 * H + 128 = 16 * (H - 1) * (H - 8) ∧
    (16 * (-3 : Int) + 12 * 4 = 0 ∧ 12 * (-3 : Int) + 9 * 4 = 0) := by
  constructor
  · have e1 : (H - 1) * (H - 8) = H * H - 9 * H + 8 := by
      rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm H 8]; omega
    rw [Int.mul_assoc 16 (H - 1) (H - 8), e1, Int.mul_add, Int.mul_sub, ← Int.mul_assoc 16 H H]
    omega
  · decide

end Ising3D.Theorem11
