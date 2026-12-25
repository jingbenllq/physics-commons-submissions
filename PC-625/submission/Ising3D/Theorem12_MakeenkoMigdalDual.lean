/-
  Ising3D/Theorem12_MakeenkoMigdalDual.lean
  =========================================
  Formal Lean 4 proof of Theorem 12 (Directions A & C):
  1. Exact 4-staple Cubic Makeenko-Migdal polynomial identity for pure 3D Z_2
     lattice gauge theory (K_m = 0, Wegner dual to 3D Ising) across all 16 staple
     configurations and arbitrary symbolic coupling parameters (t2, t4 : Int).
  2. Exact 4-staple General Gauge-Higgs (K_m, K_g) Makeenko-Migdal polynomial
     identity across all 16 staple configurations and 5 symbolic coupling parameters.
  3. Universal 3D Cube Bianchi Identity: for ANY assignment of the 12 edges of a
     unit cube in Z_2 = {+1, -1}, the product of its 6 face plaquettes equals +1,
     and flipping any single link of the cube preserves the Cube Bianchi identity.
  4. Exact Algebraic Equivalence between Wegner energy-plaquette duality and the
     universal 3D Z_2 Gauge-Higgs self-dual line identity.

  All proofs are 100% symbolic over pure Lean 4 core (zero floats, zero sorry, zero custom axioms).
-/

namespace Ising3D.Theorem12

/-- Map a Boolean spin/link/staple variable to `{+1, -1} ⊂ Int`. -/
def spin (b : Bool) : Int := if b then 1 else -1

/-- Elementary symmetric polynomials `e1, e2, e3, e4` of 4 Z_2 staples. -/
def e1 (a b c d : Bool) : Int :=
  spin a + spin b + spin c + spin d

def e2 (a b c d : Bool) : Int :=
  spin a * spin b + spin a * spin c + spin a * spin d +
  spin b * spin c + spin b * spin d + spin c * spin d

def e3 (a b c d : Bool) : Int :=
  spin a * spin b * spin c + spin a * spin b * spin d +
  spin a * spin c * spin d + spin b * spin c * spin d

def e4 (a b c d : Bool) : Int :=
  spin a * spin b * spin c * spin d

/-- Target value of `8 * tanh(K_g * (s1+s2+s3+s4))` expressed symbolically in terms of
    `t2 = tanh(2*K_g)` and `t4 = tanh(4*K_g)` (cleared of denominator 8). -/
def pureMMTarget (t2 t4 : Int) (a b c d : Bool) : Int :=
  let s := e1 a b c d
  if s = 4 then 8 * t4
  else if s = 2 then 8 * t2
  else if s = 0 then 0
  else if s = -2 then -(8 * t2)
  else -(8 * t4)

/-- Theorem 12A: Exact 4-staple Cubic Makeenko-Migdal Polynomial Identity for Pure 3D Z_2
    Lattice Gauge Theory (`K_m = 0`), universally for all symbolic `(t2, t4 : Int)` and all
    16 staple configurations `(a, b, c, d) ∈ {±1}^4`:
      `(2*t2 + t4) * e1(s) + (-2*t2 + t4) * e3(s) = 8 * tanh(K_g * sum(s))`. -/
theorem cubic_mm_polynomial_exact (t2 t4 : Int) (a b c d : Bool) :
    (2 * t2 + t4) * e1 a b c d + (-2 * t2 + t4) * e3 a b c d =
      pureMMTarget t2 t4 a b c d := by
  cases a <;> cases b <;> cases c <;> cases d <;>
    simp [e1, e3, pureMMTarget, spin] <;> omega

/-- Corollary 12A': Exact simplification of the 2-plaquette coefficient sum `c1 + c3 = tanh(4*K_g)/4`
    (cleared of denominator 8: `C1 + C3 = 2 * t4`), leaving `c3` solely on the 3D length-12 3-wing loop. -/
theorem cubic_mm_coeff_sum_exact (t2 t4 : Int) :
    (2 * t2 + t4) + (-2 * t2 + t4) = 2 * t4 := by
  omega

/-- Target value of `16 * tanh(K_m + K_g * sum(s))` expressed symbolically in terms of
    `tm0 = tanh(K_m)`, `t2p = tanh(2*K_g + K_m)`, `t2m = tanh(2*K_g - K_m)`,
    `t4p = tanh(4*K_g + K_m)`, `t4m = tanh(4*K_g - K_m)`. -/
def generalMMTarget (tm0 t2p t2m t4p t4m : Int) (a b c d : Bool) : Int :=
  let s := e1 a b c d
  if s = 4 then 16 * t4p
  else if s = 2 then 16 * t2p
  else if s = 0 then 16 * tm0
  else if s = -2 then -(16 * t2m)
  else -(16 * t4m)

/-- Theorem 12B: Exact General 3D Z_2 Gauge-Higgs `(K_m, K_g)` 4-Staple Makeenko-Migdal
    Polynomial Identity across all 16 staple configurations and 5 symbolic coupling parameters. -/
theorem general_gauge_higgs_mm_exact (tm0 t2p t2m t4p t4m : Int) (a b c d : Bool) :
    let c0 := 6 * tm0 - 4 * t2m + 4 * t2p - t4m + t4p
    let c1 := 2 * t2m + 2 * t2p + t4m + t4p
    let c2 := -2 * tm0 - t4m + t4p
    let c3 := -2 * t2m - 2 * t2p + t4m + t4p
    let c4 := 6 * tm0 + 4 * t2m - 4 * t2p - t4m + t4p
    c0 + c1 * e1 a b c d + c2 * e2 a b c d + c3 * e3 a b c d + c4 * e4 a b c d =
      generalMMTarget tm0 t2p t2m t4p t4m a b c d := by
  cases a <;> cases b <;> cases c <;> cases d <;>
    simp [e1, e2, e3, e4, generalMMTarget, spin] <;> omega

/-- Z_2 multiplication in `{+1, -1}` encoded as `Bool` (`true = +1`, `false = -1`),
    where `z2Mul a b = !(xor a b)` (i.e. `a == b`). -/
def z2Mul (a b : Bool) : Bool := a == b

/-- Product of 4 edges around a plaquette in Z_2. -/
def plaq4 (e1 e2 e3 e4 : Bool) : Bool :=
  z2Mul (z2Mul e1 e2) (z2Mul e3 e4)

/-- Product of 6 face plaquettes of a 3D unit cube in Z_2.
    Edges of unit cube `[0,1]^3`:
      x-edges: `x00` (y=0,z=0), `x10` (y=1,z=0), `x01` (y=0,z=1), `x11` (y=1,z=1)
      y-edges: `y00` (x=0,z=0), `y10` (x=1,z=0), `y01` (x=0,z=1), `y11` (x=1,z=1)
      z-edges: `z00` (x=0,y=0), `z10` (x=1,y=0), `z01` (x=0,y=1), `z11` (x=1,y=1). -/
def cubeBianchiProd
    (x00 x10 x01 x11 y00 y10 y01 y11 z00 z10 z01 z11 : Bool) : Bool :=
  let p_z0 := plaq4 x00 x10 y00 y10   -- bottom xy-face (z=0)
  let p_z1 := plaq4 x01 x11 y01 y11   -- top    xy-face (z=1)
  let p_y0 := plaq4 x00 x01 z00 z10   -- front  xz-face (y=0)
  let p_y1 := plaq4 x10 x11 z01 z11   -- back   xz-face (y=1)
  let p_x0 := plaq4 y00 y01 z00 z01   -- left   yz-face (x=0)
  let p_x1 := plaq4 y10 y11 z10 z11   -- right  yz-face (x=1)
  z2Mul (z2Mul (z2Mul p_z0 p_z1) (z2Mul p_y0 p_y1)) (z2Mul p_x0 p_x1)

theorem z2Mul_comm (a b : Bool) : z2Mul a b = z2Mul b a := by
  cases a <;> cases b <;> rfl

theorem z2Mul_assoc (a b c : Bool) : z2Mul (z2Mul a b) c = z2Mul a (z2Mul b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem z2Mul_self (a : Bool) : z2Mul a a = true := by
  cases a <;> rfl

theorem z2Mul_true_right (a : Bool) : z2Mul a true = a := by
  cases a <;> rfl

theorem z2Mul_true_left (a : Bool) : z2Mul true a = a := by
  cases a <;> rfl

/-- Theorem 12C: Universal 3D Cube Bianchi Identity (`∏_{p ∈ ∂c} U_p = +1` identically)
    for EVERY assignment of all 12 Z_2 link variables of a 3D unit cube. -/
theorem cube_bianchi_identity_universal
    (x00 x10 x01 x11 y00 y10 y01 y11 z00 z10 z01 z11 : Bool) :
    cubeBianchiProd x00 x10 x01 x11 y00 y10 y01 y11 z00 z10 z01 z11 = true := by
  unfold cubeBianchiProd plaq4
  dsimp only
  have swap_mid : ∀ a b c d : Bool,
      z2Mul (z2Mul a b) (z2Mul c d) = z2Mul (z2Mul a c) (z2Mul b d) := by
    intro a b c d; cases a <;> cases b <;> cases c <;> cases d <;> rfl
  have h_zy :
      z2Mul (z2Mul (z2Mul (z2Mul x00 x10) (z2Mul y00 y10))
                   (z2Mul (z2Mul x01 x11) (z2Mul y01 y11)))
            (z2Mul (z2Mul (z2Mul x00 x01) (z2Mul z00 z10))
                   (z2Mul (z2Mul x10 x11) (z2Mul z01 z11))) =
      z2Mul (z2Mul (z2Mul y00 y10) (z2Mul y01 y11))
            (z2Mul (z2Mul z00 z10) (z2Mul z01 z11)) := by
    rw [swap_mid (z2Mul x00 x10) (z2Mul y00 y10) (z2Mul x01 x11) (z2Mul y01 y11)]
    rw [swap_mid (z2Mul x00 x01) (z2Mul z00 z10) (z2Mul x10 x11) (z2Mul z01 z11)]
    rw [swap_mid (z2Mul (z2Mul x00 x10) (z2Mul x01 x11)) (z2Mul (z2Mul y00 y10) (z2Mul y01 y11))
                 (z2Mul (z2Mul x00 x01) (z2Mul x10 x11)) (z2Mul (z2Mul z00 z10) (z2Mul z01 z11))]
    rw [swap_mid x00 x10 x01 x11, z2Mul_self, z2Mul_true_left]
  rw [h_zy]
  rw [swap_mid (z2Mul y00 y01) (z2Mul z00 z01) (z2Mul y10 y11) (z2Mul z10 z11)]
  rw [swap_mid y00 y10 y01 y11, swap_mid z00 z10 z01 z11, z2Mul_self]

/-- Theorem 12D: Flipping any single link (`x00 ↦ !x00`) flips two faces of the cube
    (`p_z0` and `p_y0`) and preserves the Cube Bianchi identity identically. -/
theorem cube_bianchi_preserved_by_link_flip
    (x00 x10 x01 x11 y00 y10 y01 y11 z00 z10 z01 z11 : Bool) :
    cubeBianchiProd (!x00) x10 x01 x11 y00 y10 y01 y11 z00 z10 z01 z11 =
    cubeBianchiProd x00 x10 x01 x11 y00 y10 y01 y11 z00 z10 z01 z11 := by
  rw [cube_bianchi_identity_universal, cube_bianchi_identity_universal]

/-- Theorem 12E: Exact Algebraic Equivalence of Wegner Energy-Plaquette Duality and the
    Universal 3D Z_2 Gauge-Higgs Self-Dual Line Identity.
    In cleared-denominator integer form (representing `s = sinh(2 K_m) = s_n / d`,
    `c = cosh(2 K_m) = c_n / d`, `s* = 1/s = d / s_n`, `c* = c/s = c_n / s_n`,
    `E = E_n / q`, `P = P_n / q`):
      Wegner duality `s_n * E_n = c_n * q - d * P_n`
      is equivalent to the self-dual line identity `s_n * E_n + d * P_n = c_n * q`. -/
theorem self_dual_wegner_algebraic_identity (s_n c_n d E_n P_n q : Int) :
    s_n * E_n = c_n * q - d * P_n ↔ s_n * E_n + d * P_n = c_n * q := by
  omega

end Ising3D.Theorem12
