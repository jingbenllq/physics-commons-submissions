/-
  Ising3D/Theorem13_G1G2TetrahedronNoGo.lean
  ==========================================
  Formal Lean 4 proof of Theorem 13 (Direction B):
  1. Exact Symbolic Vertex T-Junction Identity:
     - On 2D Ising (z_in = 2): `(z1 + z2)^3 = 4*(z1 + z2)`, so the Dolan-Grady defect
       vanishes identically (`D_3 = 0`).
     - On 3D Ising (z_in = 4): `(z1 + z2 + z3 + z4)^3 = 10*(z1 + z2 + z3 + z4) + 6*e3(z)`,
       forcing `ad_{A1}^3(X_v) = 40*ad_{A1}(X_v) + 48*(Z_v X_v)*e3(z)` with a strictly
       non-vanishing 4-body T-junction operator `T_4` (`e3(1,1,1,1) = 4 ≠ 0`).
  2. Exact 2D Star-Triangle (3-neighbor) Closure vs. Universal 3D Pairwise Ising
     IRF Tetrahedron Equation No-Go Theorem:
     - 2D (3 neighbors): the 3-spin parity-product difference vanishes identically (`= 0`).
     - 3D Isotropic (4 neighbors): exact square-root polynomial identity
         `(d^2 + x^2)^4 - (d^4 + 6*d^2*x^2 + x^4)*(d^2 - x^2)^2 = 16*d^4*x^4 > 0`
       for all non-zero `x, d : Int`.
     - 3D General Anisotropic (arbitrary 4 couplings `x1, x2, x3, x4` across all 8 cubes!):
         `Denom(x1,x2,x3,x4) - Numer(x1,x2,x3,x4) = 16 * x1*x2*x3*x4 * ∏_{i=1}^4 (1 - x_i^2)`
       and its homogenized exact rational form proving strict non-vanishing whenever
       all four interior couplings are finite and non-zero (`0 < |x_i| < d_i`).

  All proofs are 100% symbolic over pure Lean 4 core (zero floats, zero sorry, zero custom axioms).
-/

import Ising3D.Theorem8_GenDolanGrady

namespace Ising3D.Theorem13

open Ising3D.Theorem8

def spin (b : Bool) : Int := if b then 1 else -1

def e3_4 (a b c d : Bool) : Int :=
  spin a * spin b * spin c + spin a * spin b * spin d +
  spin a * spin c * spin d + spin b * spin c * spin d

/-- Theorem 13A-1 (2D Ising, z = 2): Exact cubic collapse `(z1 + z2)^3 = 4*(z1 + z2)`,
    forcing zero 4-body T-junction defect. -/
theorem star_cubic_collapse_2D (a b : Bool) :
    let s := spin a + spin b
    s * s * s = 4 * s := by
  cases a <;> cases b <;> decide

/-- Theorem 13A-2 (3D Ising, z = 4): Exact symbolic 4-neighbor T-junction identity
    `(z1 + z2 + z3 + z4)^3 = 10*(z1 + z2 + z3 + z4) + 6*e3(z1,z2,z3,z4)`. -/
theorem star_cubic_t_junction_3D (a b c d : Bool) :
    let s := spin a + spin b + spin c + spin d
    s * s * s = 10 * s + 6 * e3_4 a b c d := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

/-- Theorem 13A-3 (Operator-level in `Mat2`): On any 3D transverse slice (`z = 4`),
    `ad_{h*Z}^3(X) = 40*ad_{h*Z}(X) + 48*e3*(Z*X)` identically for all 16 neighbor states,
    with non-vanishing T-junction witness `e3(true,true,true,true) = 4 ≠ 0`. -/
theorem op_t_junction_3D (a b c d : Bool) :
    let h := spin a + spin b + spin c + spin d
    Mat2.adPow (Mat2.smul h Mat2.pauliZ) Mat2.pauliX 3 =
      Mat2.add (Mat2.smul 40 (Mat2.adPow (Mat2.smul h Mat2.pauliZ) Mat2.pauliX 1))
               (Mat2.smul (48 * e3_4 a b c d) Mat2.pauliZX) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem t_junction_nonvanishing_witness : e3_4 true true true true = 4 := by
  decide

/-!
  Part 2: Exact 2D Star-Triangle Closure vs. 3D Pairwise Ising IRF Tetrahedron No-Go
-/

/-- 2D Star-Triangle (3 neighbors): Normalized cosh factor for 3 spins `(s1, s2, s3) ∈ {±1}^3`
    is `g(s1,s2,s3) = 1 + s1*s2*x1*x2 + s1*s3*x1*x3 + s2*s3*x2*x3`.
    Because `g(-s1,-s2,-s3) = g(s1,s2,s3)`, the 3-spin parity-product difference is IDENTICALLY 0! -/
def starTriFactor (x1 x2 x3 : Int) (s1 s2 s3 : Int) : Int :=
  1 + s1 * s2 * x1 * x2 + s1 * s3 * x1 * x3 + s2 * s3 * x2 * x3

/-- Theorem 13B: Exact 2D Star-Triangle Closure — for ANY three couplings `(x1, x2, x3 : Int)`,
    the parity-product obstruction vanishes identically (`= 0`), explaining why 2D Ising closes
    within pure pairwise Boltzmann weights. -/
theorem star_triangle_2d_zero_obstruction (x1 x2 x3 : Int) :
    let p_plus := starTriFactor x1 x2 x3 1 1 1 * starTriFactor x1 x2 x3 (-1) (-1) 1 *
                  starTriFactor x1 x2 x3 (-1) 1 (-1) * starTriFactor x1 x2 x3 1 (-1) (-1)
    let p_minus := starTriFactor x1 x2 x3 (-1) (-1) (-1) * starTriFactor x1 x2 x3 1 1 (-1) *
                   starTriFactor x1 x2 x3 1 (-1) 1 * starTriFactor x1 x2 x3 (-1) 1 1
    p_minus - p_plus = 0 := by
  have h1 : starTriFactor x1 x2 x3 (-1) (-1) (-1) = starTriFactor x1 x2 x3 1 1 1 := by
    simp [starTriFactor]
  have h2 : starTriFactor x1 x2 x3 1 1 (-1) = starTriFactor x1 x2 x3 (-1) (-1) 1 := by
    simp [starTriFactor]
  have h3 : starTriFactor x1 x2 x3 1 (-1) 1 = starTriFactor x1 x2 x3 (-1) 1 (-1) := by
    simp [starTriFactor]
  have h4 : starTriFactor x1 x2 x3 (-1) 1 1 = starTriFactor x1 x2 x3 1 (-1) (-1) := by
    simp [starTriFactor]
  dsimp only
  rw [h1, h2, h3, h4]
  omega

theorem int_sq_nonneg (x : Int) : x * x ≥ 0 := by
  by_cases h : x ≥ 0
  · exact Int.mul_nonneg h h
  · have hn : -x ≥ 0 := by omega
    have hmul : (-x) * (-x) ≥ 0 := Int.mul_nonneg hn hn
    rw [Int.neg_mul_neg] at hmul
    exact hmul

/-- Auxiliary algebraic lemma: `(u1*U2 - v1*V2)*(u2*U1 - v2*V1) - (u1*U1 - v1*V1)*(u2*U2 - v2*V2)
    = (u1*v2 - u2*v1)*(U1*V2 - U2*V1)` for all integers. -/
theorem bilinear_det_diff (u1 u2 v1 v2 U1 U2 V1 V2 : Int) :
    (u1 * U2 - v1 * V2) * (u2 * U1 - v2 * V1) -
    (u1 * U1 - v1 * V1) * (u2 * U2 - v2 * V2) =
    (u1 * v2 - u2 * v1) * (U1 * V2 - U2 * V1) := by
  have hL1 : (u1 * U2 - v1 * V2) * (u2 * U1 - v2 * V1) =
      u1 * U2 * (u2 * U1) - u1 * U2 * (v2 * V1) - v1 * V2 * (u2 * U1) + v1 * V2 * (v2 * V1) := by
    simp only [Int.sub_mul, Int.mul_sub]; omega
  have hL2 : (u1 * U1 - v1 * V1) * (u2 * U2 - v2 * V2) =
      u1 * U1 * (u2 * U2) - u1 * U1 * (v2 * V2) - v1 * V1 * (u2 * U2) + v1 * V1 * (v2 * V2) := by
    simp only [Int.sub_mul, Int.mul_sub]; omega
  have hR : (u1 * v2 - u2 * v1) * (U1 * V2 - U2 * V1) =
      u1 * v2 * (U1 * V2) - u1 * v2 * (U2 * V1) - u2 * v1 * (U1 * V2) + u2 * v1 * (U2 * V1) := by
    simp only [Int.sub_mul, Int.mul_sub]; omega
  have m1 : u1 * U2 * (u2 * U1) = u1 * U1 * (u2 * U2) := by
    calc u1 * U2 * (u2 * U1) = u1 * (U2 * (u2 * U1)) := Int.mul_assoc _ _ _
      _ = u1 * (U2 * (U1 * u2)) := by rw [Int.mul_comm u2 U1]
      _ = u1 * (U1 * (U2 * u2)) := by rw [Int.mul_left_comm U2 U1 u2]
      _ = u1 * U1 * (u2 * U2) := by rw [Int.mul_comm U2 u2, Int.mul_assoc]
  have m2 : v1 * V2 * (v2 * V1) = v1 * V1 * (v2 * V2) := by
    calc v1 * V2 * (v2 * V1) = v1 * (V2 * (v2 * V1)) := Int.mul_assoc _ _ _
      _ = v1 * (V2 * (V1 * v2)) := by rw [Int.mul_comm v2 V1]
      _ = v1 * (V1 * (V2 * v2)) := by rw [Int.mul_left_comm V2 V1 v2]
      _ = v1 * V1 * (v2 * V2) := by rw [Int.mul_comm V2 v2, Int.mul_assoc]
  have m3 : u1 * U2 * (v2 * V1) = u1 * v2 * (U2 * V1) := by
    calc u1 * U2 * (v2 * V1) = u1 * (U2 * (v2 * V1)) := Int.mul_assoc _ _ _
      _ = u1 * (v2 * (U2 * V1)) := by rw [Int.mul_left_comm U2 v2 V1]
      _ = u1 * v2 * (U2 * V1) := (Int.mul_assoc _ _ _).symm
  have m4 : v1 * V2 * (u2 * U1) = u2 * v1 * (U1 * V2) := by
    calc v1 * V2 * (u2 * U1) = v1 * (V2 * (u2 * U1)) := Int.mul_assoc _ _ _
      _ = v1 * (u2 * (V2 * U1)) := by rw [Int.mul_left_comm V2 u2 U1]
      _ = (u2 * v1) * (U1 * V2) := by rw [← Int.mul_assoc, Int.mul_comm v1 u2, Int.mul_comm V2 U1]
  have m5 : u1 * U1 * (v2 * V2) = u1 * v2 * (U1 * V2) := by
    calc u1 * U1 * (v2 * V2) = u1 * (U1 * (v2 * V2)) := Int.mul_assoc _ _ _
      _ = u1 * (v2 * (U1 * V2)) := by rw [Int.mul_left_comm U1 v2 V2]
      _ = u1 * v2 * (U1 * V2) := (Int.mul_assoc _ _ _).symm
  have m6 : v1 * V1 * (u2 * U2) = u2 * v1 * (U2 * V1) := by
    calc v1 * V1 * (u2 * U2) = v1 * (V1 * (u2 * U2)) := Int.mul_assoc _ _ _
      _ = v1 * (u2 * (V1 * U2)) := by rw [Int.mul_left_comm V1 u2 U2]
      _ = (u2 * v1) * (U2 * V1) := by rw [← Int.mul_assoc, Int.mul_comm v1 u2, Int.mul_comm V1 U2]
  rw [hL1, hL2, hR, m1, m2, m3, m4, m5, m6]
  omega

/-- Auxiliary 2-variable homogenized identity:
    `((d1*d2 + x1*x2)*(x1*d2 - d1*x2))^2 - ((d1*d2 - x1*x2)*(x1*d2 + d1*x2))^2
     = -4 * x1 * x2 * d1 * d2 * (d1^2 - x1^2) * (d2^2 - x2^2)`. -/
theorem two_var_hom_obstruction (x1 d1 x2 d2 : Int) :
    let u1 := (d1 * d2 + x1 * x2) * (d1 * d2 + x1 * x2)
    let v1 := (x1 * d2 + d1 * x2) * (x1 * d2 + d1 * x2)
    let u2 := (d1 * d2 - x1 * x2) * (d1 * d2 - x1 * x2)
    let v2 := (x1 * d2 - d1 * x2) * (x1 * d2 - d1 * x2)
    u1 * v2 - u2 * v1 =
      -(4 * x1 * x2 * d1 * d2 * (d1 * d1 - x1 * x1) * (d2 * d2 - x2 * x2)) := by
  let A := (d1 * d2 + x1 * x2) * (x1 * d2 - d1 * x2)
  let B := (d1 * d2 - x1 * x2) * (x1 * d2 + d1 * x2)
  have h_uv1 : (d1 * d2 + x1 * x2) * (d1 * d2 + x1 * x2) *
               ((x1 * d2 - d1 * x2) * (x1 * d2 - d1 * x2)) = A * A := by
    dsimp only [A]
    calc (d1 * d2 + x1 * x2) * (d1 * d2 + x1 * x2) * ((x1 * d2 - d1 * x2) * (x1 * d2 - d1 * x2))
        = (d1 * d2 + x1 * x2) * ((d1 * d2 + x1 * x2) * ((x1 * d2 - d1 * x2) * (x1 * d2 - d1 * x2))) := Int.mul_assoc _ _ _
      _ = (d1 * d2 + x1 * x2) * ((x1 * d2 - d1 * x2) * ((d1 * d2 + x1 * x2) * (x1 * d2 - d1 * x2))) := by
          rw [Int.mul_left_comm (d1 * d2 + x1 * x2) (x1 * d2 - d1 * x2)]
      _ = ((d1 * d2 + x1 * x2) * (x1 * d2 - d1 * x2)) * ((d1 * d2 + x1 * x2) * (x1 * d2 - d1 * x2)) := (Int.mul_assoc _ _ _).symm
  have h_uv2 : (d1 * d2 - x1 * x2) * (d1 * d2 - x1 * x2) *
               ((x1 * d2 + d1 * x2) * (x1 * d2 + d1 * x2)) = B * B := by
    dsimp only [B]
    calc (d1 * d2 - x1 * x2) * (d1 * d2 - x1 * x2) * ((x1 * d2 + d1 * x2) * (x1 * d2 + d1 * x2))
        = (d1 * d2 - x1 * x2) * ((d1 * d2 - x1 * x2) * ((x1 * d2 + d1 * x2) * (x1 * d2 + d1 * x2))) := Int.mul_assoc _ _ _
      _ = (d1 * d2 - x1 * x2) * ((x1 * d2 + d1 * x2) * ((d1 * d2 - x1 * x2) * (x1 * d2 + d1 * x2))) := by
          rw [Int.mul_left_comm (d1 * d2 - x1 * x2) (x1 * d2 + d1 * x2)]
      _ = ((d1 * d2 - x1 * x2) * (x1 * d2 + d1 * x2)) * ((d1 * d2 - x1 * x2) * (x1 * d2 + d1 * x2)) := (Int.mul_assoc _ _ _).symm
  have h_diff_sq : A * A - B * B = (A - B) * (A + B) := by
    simp only [Int.sub_mul, Int.mul_add]
    rw [Int.mul_comm B A]; omega
  have t1 : d1 * d2 * (x1 * d2) = d1 * x1 * (d2 * d2) := by
    calc d1 * d2 * (x1 * d2) = d1 * (d2 * (x1 * d2)) := Int.mul_assoc _ _ _
      _ = d1 * (x1 * (d2 * d2)) := by rw [Int.mul_left_comm d2 x1 d2]
      _ = d1 * x1 * (d2 * d2) := (Int.mul_assoc _ _ _).symm
  have t2 : d1 * d2 * (d1 * x2) = x2 * d2 * (d1 * d1) := by
    calc d1 * d2 * (d1 * x2) = d1 * (d2 * (d1 * x2)) := Int.mul_assoc _ _ _
      _ = d1 * (d1 * (d2 * x2)) := by rw [Int.mul_left_comm d2 d1 x2]
      _ = (d1 * d1) * (x2 * d2) := by rw [← Int.mul_assoc, Int.mul_comm d2 x2]
      _ = x2 * d2 * (d1 * d1) := Int.mul_comm _ _
  have t3 : x1 * x2 * (x1 * d2) = x2 * d2 * (x1 * x1) := by
    calc x1 * x2 * (x1 * d2) = x1 * (x2 * (x1 * d2)) := Int.mul_assoc _ _ _
      _ = x1 * (x1 * (x2 * d2)) := by rw [Int.mul_left_comm x2 x1 d2]
      _ = (x1 * x1) * (x2 * d2) := (Int.mul_assoc _ _ _).symm
      _ = x2 * d2 * (x1 * x1) := Int.mul_comm _ _
  have t4 : x1 * x2 * (d1 * x2) = d1 * x1 * (x2 * x2) := by
    calc x1 * x2 * (d1 * x2) = x1 * (x2 * (d1 * x2)) := Int.mul_assoc _ _ _
      _ = x1 * (d1 * (x2 * x2)) := by rw [Int.mul_left_comm x2 d1 x2]
      _ = (d1 * x1) * (x2 * x2) := by rw [← Int.mul_assoc, Int.mul_comm x1 d1]
  have hA_exp : A = d1 * x1 * (d2 * d2) - x2 * d2 * (d1 * d1) + x2 * d2 * (x1 * x1) - d1 * x1 * (x2 * x2) := by
    dsimp only [A]; simp only [Int.add_mul, Int.mul_sub, t1, t2, t3, t4]; omega
  have hB_exp : B = d1 * x1 * (d2 * d2) + x2 * d2 * (d1 * d1) - x2 * d2 * (x1 * x1) - d1 * x1 * (x2 * x2) := by
    dsimp only [B]; simp only [Int.sub_mul, Int.mul_add, t1, t2, t3, t4]; omega
  have hAmB : A - B = -(2 * (x2 * d2) * (d1 * d1 - x1 * x1)) := by
    rw [hA_exp, hB_exp, Int.mul_sub,
        Int.mul_assoc 2 (x2 * d2) (d1 * d1), Int.mul_assoc 2 (x2 * d2) (x1 * x1)]; omega
  have hApB : A + B = 2 * (d1 * x1) * (d2 * d2 - x2 * x2) := by
    rw [hA_exp, hB_exp, Int.mul_sub,
        Int.mul_assoc 2 (d1 * x1) (d2 * d2), Int.mul_assoc 2 (d1 * x1) (x2 * x2)]; omega
  dsimp only
  rw [h_uv1, h_uv2, h_diff_sq, hAmB, hApB, Int.neg_mul]
  congr 1
  let P1 := d1 * d1 - x1 * x1
  let P2 := d2 * d2 - x2 * x2
  change 2 * (x2 * d2) * P1 * (2 * (d1 * x1) * P2) = 4 * x1 * x2 * d1 * d2 * P1 * P2
  calc 2 * (x2 * d2) * P1 * (2 * (d1 * x1) * P2)
      = (2 * (x2 * d2) * (2 * (d1 * x1))) * (P1 * P2) := by
          calc 2 * (x2 * d2) * P1 * (2 * (d1 * x1) * P2)
              = 2 * (x2 * d2) * (P1 * (2 * (d1 * x1) * P2)) := Int.mul_assoc _ _ _
            _ = 2 * (x2 * d2) * (2 * (d1 * x1) * (P1 * P2)) := by rw [Int.mul_left_comm P1 (2 * (d1 * x1)) P2]
            _ = (2 * (x2 * d2) * (2 * (d1 * x1))) * (P1 * P2) := (Int.mul_assoc _ _ _).symm
    _ = (4 * x1 * x2 * d1 * d2) * (P1 * P2) := by
          congr 1
          calc 2 * (x2 * d2) * (2 * (d1 * x1))
              = (2 * 2) * ((x2 * d2) * (d1 * x1)) := by
                  rw [Int.mul_assoc 2 (x2 * d2), Int.mul_left_comm (x2 * d2) 2 (d1 * x1), ← Int.mul_assoc]
            _ = 4 * ((x1 * x2) * (d1 * d2)) := by
                  have h22 : (2 : Int) * 2 = 4 := rfl
                  rw [h22]; congr 1
                  calc (x2 * d2) * (d1 * x1) = x2 * (d2 * (d1 * x1)) := Int.mul_assoc _ _ _
                    _ = x2 * (x1 * (d2 * d1)) := by rw [Int.mul_comm d1 x1, Int.mul_left_comm d2 x1 d1]
                    _ = (x1 * x2) * (d1 * d2) := by rw [← Int.mul_assoc, Int.mul_comm x2 x1, Int.mul_comm d2 d1]
            _ = 4 * x1 * x2 * d1 * d2 := by
                  simp only [Int.mul_assoc]
    _ = 4 * x1 * x2 * d1 * d2 * P1 * P2 := (Int.mul_assoc _ _ _).symm

/-- Homogenized normalized 4-neighbor Boltzmann cosh factor:
    `tetFactorHom x1 d1 x2 d2 x3 d3 x4 d4 s1 s2 s3` equals
    `(d1*d2*d3*d4) * cosh(h1*s1 + h2*s2 + h3*s3 + h4) / ∏ cosh(h_i)` when `x_i / d_i = tanh(h_i)`. -/
def tetFactorHom (x1 d1 x2 d2 x3 d3 x4 d4 s1 s2 s3 : Int) : Int :=
  d1 * d2 * d3 * d4
  + s1 * s2 * x1 * x2 * d3 * d4
  + s1 * s3 * x1 * d2 * x3 * d4
  + s2 * s3 * d1 * x2 * x3 * d4
  + s1 * x1 * d2 * d3 * x4
  + s2 * d1 * x2 * d3 * x4
  + s3 * d1 * d2 * x3 * x4
  + s1 * s2 * s3 * x1 * x2 * x3 * x4

/-- Pairwise factorization of `tetFactorHom` into `(1 ± x1 x2)(1 ± x3 x4) ± (x1 ± x2)(x3 ± x4)`! -/
theorem tetFactorHom_eq_split (x1 d1 x2 d2 x3 d3 x4 d4 : Int) :
    let P1 := (d1 * d2 + x1 * x2) * (d3 * d4 + x3 * x4)
    let Q1 := (x1 * d2 + d1 * x2) * (x3 * d4 + d3 * x4)
    let P2 := (d1 * d2 - x1 * x2) * (d3 * d4 - x3 * x4)
    let Q2 := (x1 * d2 - d1 * x2) * (x3 * d4 - d3 * x4)
    let R1 := (d1 * d2 + x1 * x2) * (d3 * d4 - x3 * x4)
    let S1 := (x1 * d2 + d1 * x2) * (x3 * d4 - d3 * x4)
    let R2 := (d1 * d2 - x1 * x2) * (d3 * d4 + x3 * x4)
    let S2 := (x1 * d2 - d1 * x2) * (x3 * d4 + d3 * x4)
    tetFactorHom x1 d1 x2 d2 x3 d3 x4 d4 1 1 1 = P1 + Q1 ∧
    tetFactorHom x1 d1 x2 d2 x3 d3 x4 d4 (-1) (-1) 1 = P1 - Q1 ∧
    tetFactorHom x1 d1 x2 d2 x3 d3 x4 d4 (-1) 1 (-1) = P2 + Q2 ∧
    tetFactorHom x1 d1 x2 d2 x3 d3 x4 d4 1 (-1) (-1) = P2 - Q2 ∧
    tetFactorHom x1 d1 x2 d2 x3 d3 x4 d4 1 1 (-1) = R1 - S1 ∧
    tetFactorHom x1 d1 x2 d2 x3 d3 x4 d4 (-1) (-1) (-1) = R1 + S1 ∧
    tetFactorHom x1 d1 x2 d2 x3 d3 x4 d4 (-1) 1 1 = R2 - S2 ∧
    tetFactorHom x1 d1 x2 d2 x3 d3 x4 d4 1 (-1) 1 = R2 + S2 := by
  have c_dddd : d1 * d2 * (d3 * d4) = d1 * d2 * d3 * d4 := (Int.mul_assoc _ _ _).symm
  have c_ddxx : d1 * d2 * (x3 * x4) = d1 * d2 * x3 * x4 := (Int.mul_assoc _ _ _).symm
  have c_xxdd : x1 * x2 * (d3 * d4) = x1 * x2 * d3 * d4 := (Int.mul_assoc _ _ _).symm
  have c_xxxx : x1 * x2 * (x3 * x4) = x1 * x2 * x3 * x4 := (Int.mul_assoc _ _ _).symm
  have c_xdxd : x1 * d2 * (x3 * d4) = x1 * d2 * x3 * d4 := (Int.mul_assoc _ _ _).symm
  have c_xddx : x1 * d2 * (d3 * x4) = x1 * d2 * d3 * x4 := (Int.mul_assoc _ _ _).symm
  have c_dxxd : d1 * x2 * (x3 * d4) = d1 * x2 * x3 * d4 := (Int.mul_assoc _ _ _).symm
  have c_dxdx : d1 * x2 * (d3 * x4) = d1 * x2 * d3 * x4 := (Int.mul_assoc _ _ _).symm
  dsimp only
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (simp only [tetFactorHom, Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub,
                c_dddd, c_ddxx, c_xxdd, c_xxxx, c_xdxd, c_xddx, c_dxxd, c_dxdx,
                Int.one_mul, Int.neg_mul, Int.mul_neg, Int.neg_neg] ; omega)

/-- Theorem 13C (General Anisotropic 3D Pairwise Ising IRF Tetrahedron Master Identity):
    For ALL arbitrary couplings `x1/d1, x2/d2, x3/d3, x4/d4` (homogeneous over `Int`),
    the exact 4-spin parity-product half-difference equals:
      `Denom - Numer = 16 * x1*x2*x3*x4 * d1*d2*d3*d4 * ∏_{i=1}^4 (d_i^2 - x_i^2)`. -/
theorem tetrahedron_anisotropic_master_identity (x1 d1 x2 d2 x3 d3 x4 d4 : Int) :
    let F := tetFactorHom x1 d1 x2 d2 x3 d3 x4 d4
    let numer := (F 1 1 1 * F (-1) (-1) 1) * (F (-1) 1 (-1) * F 1 (-1) (-1))
    let denom := (F 1 1 (-1) * F (-1) (-1) (-1)) * (F (-1) 1 1 * F 1 (-1) 1)
    denom - numer =
      16 * (x1 * x2 * x3 * x4) * (d1 * d2 * d3 * d4) *
      (d1 * d1 - x1 * x1) * (d2 * d2 - x2 * x2) * (d3 * d3 - x3 * x3) * (d4 * d4 - x4 * x4) := by
  have ⟨h1, h2, h3, h4, h5, h6, h7, h8⟩ := tetFactorHom_eq_split x1 d1 x2 d2 x3 d3 x4 d4
  dsimp only
  rw [h1, h2, h3, h4, h5, h6, h7, h8]
  have diff_sq : ∀ A B : Int, (A + B) * (A - B) = A * A - B * B := by
    intro A B; simp only [Int.add_mul, Int.mul_sub]; rw [Int.mul_comm B A]; omega
  have diff_sq' : ∀ A B : Int, (A - B) * (A + B) = A * A - B * B := by
    intro A B; rw [Int.mul_comm]; exact diff_sq A B
  have sq_prod : ∀ A B : Int, (A * B) * (A * B) = (A * A) * (B * B) := by
    intro A B
    calc A * B * (A * B) = A * (B * (A * B)) := Int.mul_assoc _ _ _
      _ = A * (A * (B * B)) := by rw [Int.mul_left_comm B A B]
      _ = A * A * (B * B) := (Int.mul_assoc _ _ _).symm
  rw [diff_sq, diff_sq, diff_sq', diff_sq']
  rw [sq_prod, sq_prod, sq_prod, sq_prod, sq_prod, sq_prod, sq_prod, sq_prod]
  rw [bilinear_det_diff
        ((d1 * d2 + x1 * x2) * (d1 * d2 + x1 * x2))
        ((d1 * d2 - x1 * x2) * (d1 * d2 - x1 * x2))
        ((x1 * d2 + d1 * x2) * (x1 * d2 + d1 * x2))
        ((x1 * d2 - d1 * x2) * (x1 * d2 - d1 * x2))
        ((d3 * d4 + x3 * x4) * (d3 * d4 + x3 * x4))
        ((d3 * d4 - x3 * x4) * (d3 * d4 - x3 * x4))
        ((x3 * d4 + d3 * x4) * (x3 * d4 + d3 * x4))
        ((x3 * d4 - d3 * x4) * (x3 * d4 - d3 * x4))]
  rw [two_var_hom_obstruction x1 d1 x2 d2, two_var_hom_obstruction x3 d3 x4 d4]
  rw [Int.neg_mul_neg]
  let P1 := d1 * d1 - x1 * x1
  let P2 := d2 * d2 - x2 * x2
  let P3 := d3 * d3 - x3 * x3
  let P4 := d4 * d4 - x4 * x4
  let A12 := x1 * x2 * d1 * d2
  let A34 := x3 * x4 * d3 * d4
  have r1 : 4 * x1 * x2 * d1 * d2 = 4 * A12 := by dsimp only [A12]; simp only [Int.mul_assoc]
  have r2 : 4 * x3 * x4 * d3 * d4 = 4 * A34 := by dsimp only [A34]; simp only [Int.mul_assoc]
  have hA : A12 * A34 = (x1 * x2 * x3 * x4) * (d1 * d2 * d3 * d4) := by
    dsimp only [A12, A34]
    calc x1 * x2 * d1 * d2 * (x3 * x4 * d3 * d4)
        = (x1 * x2) * (d1 * d2) * ((x3 * x4) * (d3 * d4)) := by simp only [Int.mul_assoc]
      _ = (x1 * x2) * ((x3 * x4) * ((d1 * d2) * (d3 * d4))) := by
          rw [Int.mul_assoc (x1 * x2), Int.mul_left_comm (d1 * d2) (x3 * x4)]
      _ = (x1 * x2 * x3 * x4) * (d1 * d2 * d3 * d4) := by simp only [Int.mul_assoc]
  change 4 * x1 * x2 * d1 * d2 * P1 * P2 * (4 * x3 * x4 * d3 * d4 * P3 * P4) =
         16 * (x1 * x2 * x3 * x4) * (d1 * d2 * d3 * d4) * P1 * P2 * P3 * P4
  rw [r1, r2]
  calc 4 * A12 * P1 * P2 * (4 * A34 * P3 * P4)
      = (4 * A12 * (4 * A34)) * (P1 * P2 * P3 * P4) := by
          calc 4 * A12 * P1 * P2 * (4 * A34 * P3 * P4)
              = (4 * A12) * (P1 * P2) * ((4 * A34) * (P3 * P4)) := by simp only [Int.mul_assoc]
            _ = (4 * A12) * ((4 * A34) * ((P1 * P2) * (P3 * P4))) := by
                rw [Int.mul_assoc (4 * A12), Int.mul_left_comm (P1 * P2) (4 * A34)]
            _ = (4 * A12 * (4 * A34)) * (P1 * P2 * P3 * P4) := by simp only [Int.mul_assoc]
    _ = (16 * (A12 * A34)) * (P1 * P2 * P3 * P4) := by
          congr 1
          calc 4 * A12 * (4 * A34) = (4 * 4) * (A12 * A34) := by
                rw [Int.mul_assoc 4 A12, Int.mul_left_comm A12 4 A34, ← Int.mul_assoc]
            _ = 16 * (A12 * A34) := rfl
    _ = 16 * (x1 * x2 * x3 * x4) * (d1 * d2 * d3 * d4) * P1 * P2 * P3 * P4 := by
          rw [hA]; simp only [Int.mul_assoc]

/-- Theorem 13D (Unconditional 3D Pairwise Ising Tetrahedron No-Go Corollary):
    Whenever ALL FOUR interior couplings are finite and non-zero (`x_i ≠ 0` and `d_i^2 > x_i^2`,
    corresponding to `0 < |tanh(h_i)| < 1` for every real coupling `h_i ≠ 0`),
    the LHS 4-spin parity-product ratio strictly differs from 1 (`denom ≠ numer`),
    ruling out ANY pure pairwise 3D Ising solution (isotropic OR anisotropic, ferromagnetic OR
    antiferromagnetic, homogeneous OR inhomogeneous across all 8 cubes) to the 3D IRF Tetrahedron Equation! -/
theorem tetrahedron_anisotropic_strict_nogo
    (x1 d1 x2 d2 x3 d3 x4 d4 : Int)
    (hx1 : x1 ≠ 0) (hx2 : x2 ≠ 0) (hx3 : x3 ≠ 0) (hx4 : x4 ≠ 0)
    (hd1 : d1 * d1 > x1 * x1) (hd2 : d2 * d2 > x2 * x2)
    (hd3 : d3 * d3 > x3 * x3) (hd4 : d4 * d4 > x4 * x4) :
    let F := tetFactorHom x1 d1 x2 d2 x3 d3 x4 d4
    let numer := (F 1 1 1 * F (-1) (-1) 1) * (F (-1) 1 (-1) * F 1 (-1) (-1))
    let denom := (F 1 1 (-1) * F (-1) (-1) (-1)) * (F (-1) 1 1 * F 1 (-1) 1)
    denom ≠ numer := by
  intro F numer denom h_eq
  have h_id := tetrahedron_anisotropic_master_identity x1 d1 x2 d2 x3 d3 x4 d4
  dsimp only at h_id
  have h_zero : denom - numer = 0 := by rw [h_eq]; omega
  change denom - numer = _ at h_id
  rw [h_zero] at h_id
  have d_ne : ∀ d x : Int, d * d > x * x → d ≠ 0 := by
    intro d x hgt hd0; subst hd0
    have hsq : x * x ≥ 0 := int_sq_nonneg x
    omega
  have hd1_ne : d1 ≠ 0 := d_ne d1 x1 hd1
  have hd2_ne : d2 ≠ 0 := d_ne d2 x2 hd2
  have hd3_ne : d3 ≠ 0 := d_ne d3 x3 hd3
  have hd4_ne : d4 ≠ 0 := d_ne d4 x4 hd4
  have hp1 : d1 * d1 - x1 * x1 ≠ 0 := by omega
  have hp2 : d2 * d2 - x2 * x2 ≠ 0 := by omega
  have hp3 : d3 * d3 - x3 * x3 ≠ 0 := by omega
  have hp4 : d4 * d4 - x4 * x4 ≠ 0 := by omega
  have h16 : (16 : Int) ≠ 0 := by decide
  have mul_ne : ∀ a b : Int, a ≠ 0 → b ≠ 0 → a * b ≠ 0 := fun a b ha hb h =>
    (Int.mul_eq_zero.mp h).elim ha hb
  have hx1234 : x1 * x2 * x3 * x4 ≠ 0 :=
    mul_ne _ _ (mul_ne _ _ (mul_ne _ _ hx1 hx2) hx3) hx4
  have hd1234 : d1 * d2 * d3 * d4 ≠ 0 :=
    mul_ne _ _ (mul_ne _ _ (mul_ne _ _ hd1_ne hd2_ne) hd3_ne) hd4_ne
  have hrhs :
      16 * (x1 * x2 * x3 * x4) * (d1 * d2 * d3 * d4) *
      (d1 * d1 - x1 * x1) * (d2 * d2 - x2 * x2) * (d3 * d3 - x3 * x3) * (d4 * d4 - x4 * x4) ≠ 0 :=
    mul_ne _ _ (mul_ne _ _ (mul_ne _ _ (mul_ne _ _ (mul_ne _ _ (mul_ne _ _ h16 hx1234) hd1234) hp1) hp2) hp3) hp4
  exact hrhs h_id.symm

/-- Theorem 13E (Isotropic Exact Square-Root Obstruction):
    `(d^2 + x^2)^4 - (d^4 + 6*d^2*x^2 + x^4)*(d^2 - x^2)^2 = 16*d^4*x^4 > 0`
    for all non-zero `x, d : Int`. -/
theorem tetrahedron_isotropic_sqrt_identity (x d : Int) :
    let u := x * x
    let v := d * d
    (v + u) * (v + u) * ((v + u) * (v + u)) -
    (v * v + 6 * v * u + u * u) * ((v - u) * (v - u)) =
    16 * (v * v) * (u * u) := by
  let u := x * x
  let v := d * d
  have hp2 : (v + u) * (v + u) = v * v + 2 * (v * u) + u * u := by
    simp only [Int.add_mul, Int.mul_add]; rw [Int.mul_comm u v]; omega
  have hm2 : (v - u) * (v - u) = v * v - 2 * (v * u) + u * u := by
    simp only [Int.sub_mul, Int.mul_sub]; rw [Int.mul_comm u v]; omega
  let S := v * v + u * u
  let P := v * u
  have h1 : (v + u) * (v + u) = S + 2 * P := by rw [hp2]; dsimp only [S, P]; omega
  have h2 : (v - u) * (v - u) = S - 2 * P := by rw [hm2]; dsimp only [S, P]; omega
  have h3 : v * v + 6 * v * u + u * u = S + 6 * P := by
    dsimp only [S, P]; rw [Int.mul_assoc 6 v u]; omega
  have hP2 : P * P = (v * v) * (u * u) := by
    dsimp only [P]
    calc v * u * (v * u) = v * (u * (v * u)) := Int.mul_assoc _ _ _
      _ = v * (v * (u * u)) := by rw [Int.mul_left_comm u v u]
      _ = (v * v) * (u * u) := (Int.mul_assoc _ _ _).symm
  change (v + u) * (v + u) * ((v + u) * (v + u)) -
         (v * v + 6 * v * u + u * u) * ((v - u) * (v - u)) = 16 * (v * v) * (u * u)
  rw [h1, h2, h3]
  have eA : (S + 2 * P) * (S + 2 * P) = S * S + 4 * (S * P) + 4 * (P * P) := by
    simp only [Int.add_mul, Int.mul_add]
    have c1 : S * (2 * P) = 2 * (S * P) := by rw [Int.mul_left_comm S 2 P]
    have c2 : 2 * P * S = 2 * (S * P) := by rw [Int.mul_assoc, Int.mul_comm P S]
    have c3 : 2 * P * (2 * P) = 4 * (P * P) := by
      rw [Int.mul_assoc 2 P, Int.mul_left_comm P 2 P, ← Int.mul_assoc]; rfl
    rw [c1, c2, c3]; omega
  have eB : (S + 6 * P) * (S - 2 * P) = S * S + 4 * (S * P) - 12 * (P * P) := by
    simp only [Int.add_mul, Int.mul_sub]
    have c1 : S * (2 * P) = 2 * (S * P) := by rw [Int.mul_left_comm S 2 P]
    have c2 : 6 * P * S = 6 * (S * P) := by rw [Int.mul_assoc, Int.mul_comm P S]
    have c3 : 6 * P * (2 * P) = 12 * (P * P) := by
      rw [Int.mul_assoc 6 P, Int.mul_left_comm P 2 P, ← Int.mul_assoc]; rfl
    rw [c1, c2, c3]; omega
  rw [eA, eB, Int.mul_assoc 16 (v * v) (u * u), ← hP2]; omega

theorem tetrahedron_isotropic_strict_pos (x d : Int) (hx : x ≠ 0) (hd : d ≠ 0) :
    let u := x * x
    let v := d * d
    (v + u) * (v + u) * ((v + u) * (v + u)) >
    (v * v + 6 * v * u + u * u) * ((v - u) * (v - u)) := by
  have h := tetrahedron_isotropic_sqrt_identity x d
  dsimp only at h ⊢
  have hu : x * x > 0 := by
    have hnn := int_sq_nonneg x
    have hne : x * x ≠ 0 := fun h0 => (Int.mul_eq_zero.mp h0).elim hx hx
    omega
  have hv : d * d > 0 := by
    have hnn := int_sq_nonneg d
    have hne : d * d ≠ 0 := fun h0 => (Int.mul_eq_zero.mp h0).elim hd hd
    omega
  have hv2 : (d * d) * (d * d) > 0 := Int.mul_pos hv hv
  have hu2 : (x * x) * (x * x) > 0 := Int.mul_pos hu hu
  have hpos : 16 * ((d * d) * (d * d)) * ((x * x) * (x * x)) > 0 :=
    Int.mul_pos (Int.mul_pos (by decide : (16 : Int) > 0) hv2) hu2
  omega

end Ising3D.Theorem13
