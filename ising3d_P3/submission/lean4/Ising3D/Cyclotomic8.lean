/-
  Ising3D.Cyclotomic8
  ===================
  Exact algebraic arithmetic over:
    1. ZSqrt2 = Z[sqrt(2)] (with provably sound order decision procedure over ANY ordered ring containing sqrt(2))
    2. Z8     = Z[zeta_8] ~= Z[x]/(x^4 + 1) (8th cyclotomic integers, zero denominators, zero floating point)
    3. QSqrt2 = Q(sqrt(2)) (exact rational quadratic field for HT series coefficients a_2, a_4, a_6, a_8)

  Zero external dependencies (pure Lean 4.14.0 core). Zero `sorry`. Zero custom axioms.
-/

namespace Ising3D

/-! ## 1. Exact Ring Z[sqrt(2)] and Sound Order Bridge to Any Ordered Ring with sqrt(2) -/

/-- Exact element `a + b * sqrt(2)` in `Z[sqrt(2)]`. -/
structure ZSqrt2 where
  a : Int
  b : Int
  deriving DecidableEq, Repr

namespace ZSqrt2

def zero : ZSqrt2 := ⟨0, 0⟩
def one : ZSqrt2 := ⟨1, 0⟩
def sqrt2 : ZSqrt2 := ⟨0, 1⟩
def ofInt (n : Int) : ZSqrt2 := ⟨n, 0⟩

def add (x y : ZSqrt2) : ZSqrt2 := ⟨x.a + y.a, x.b + y.b⟩
def neg (x : ZSqrt2) : ZSqrt2 := ⟨-x.a, -x.b⟩
def sub (x y : ZSqrt2) : ZSqrt2 := ⟨x.a - y.a, x.b - y.b⟩
def mul (x y : ZSqrt2) : ZSqrt2 := ⟨x.a * y.a + 2 * x.b * y.b, x.a * y.b + x.b * y.a⟩

instance : OfNat ZSqrt2 0 := ⟨zero⟩
instance : OfNat ZSqrt2 1 := ⟨one⟩
instance : Add ZSqrt2 := ⟨add⟩
instance : Neg ZSqrt2 := ⟨neg⟩
instance : Sub ZSqrt2 := ⟨sub⟩
instance : Mul ZSqrt2 := ⟨mul⟩

/-- Exact computable decision procedure for `a + b * sqrt(2) >= 0` in exact integer arithmetic. -/
def nonneg (x : ZSqrt2) : Bool :=
  if x.a ≥ 0 then
    if x.b ≥ 0 then true else decide (x.a * x.a ≥ 2 * x.b * x.b)
  else
    if x.b > 0 then decide (2 * x.b * x.b ≥ x.a * x.a) else false

/-- Exact computable decision procedure for `a + b * sqrt(2) > 0` in exact integer arithmetic. -/
def pos (x : ZSqrt2) : Bool :=
  if x.a > 0 then
    if x.b ≥ 0 then true else decide (x.a * x.a > 2 * x.b * x.b)
  else if x.a == 0 then
    decide (x.b > 0)
  else
    if x.b > 0 then decide (2 * x.b * x.b > x.a * x.a) else false

def le (x y : ZSqrt2) : Bool := nonneg (y - x)
def lt (x y : ZSqrt2) : Bool := pos (y - x)

/-- Minimal interface for any totally ordered commutative ring containing a positive square root of 2
    (instantiated by the real numbers `R` with `s = sqrt(2)`). -/
class OrderedRingWithSqrt2 (R : Type) where
  zero : R
  one : R
  ofInt : Int → R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  le : R → R → Prop
  lt : R → R → Prop
  s : R
  ofInt_zero : ofInt 0 = zero
  ofInt_add : ∀ m n, ofInt (m + n) = add (ofInt m) (ofInt n)
  ofInt_mul : ∀ m n, ofInt (m * n) = mul (ofInt m) (ofInt n)
  ofInt_neg : ∀ m, ofInt (-m) = neg (ofInt m)
  ofInt_le : ∀ m n : Int, m ≤ n → le (ofInt m) (ofInt n)
  ofInt_lt : ∀ m n : Int, m < n → lt (ofInt m) (ofInt n)
  s_pos : lt zero s
  s_sq : mul s s = ofInt 2
  le_refl : ∀ x, le x x
  le_trans : ∀ x y z, le x y → le y z → le x z
  le_of_lt : ∀ x y, lt x y → le x y
  add_comm : ∀ x y, add x y = add y x
  add_zero : ∀ x, add x zero = x
  mul_comm : ∀ x y, mul x y = mul y x
  mul_assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z)
  neg_mul_left : ∀ x y, mul (neg x) y = neg (mul x y)
  add_le_add : ∀ a b c d, le a b → le c d → le (add a c) (add b d)
  add_lt_add_of_lt_of_le : ∀ a b c d, lt a b → le c d → lt (add a c) (add b d)
  mul_nonneg : ∀ a b, le zero a → le zero b → le zero (mul a b)
  mul_pos : ∀ a b, lt zero a → lt zero b → lt zero (mul a b)
  sq_le_implies_le : ∀ a b, le zero a → le zero b → le (mul a a) (mul b b) → le a b
  sq_lt_implies_lt : ∀ a b, le zero a → le zero b → lt (mul a a) (mul b b) → lt a b
  le_of_neg_le : ∀ a b, le (neg a) b → le zero (add a b)
  lt_of_neg_lt : ∀ a b, lt (neg a) b → lt zero (add a b)

/-- Evaluation of `ZSqrt2` inside any `OrderedRingWithSqrt2 R`. -/
def eval {R : Type} [O : OrderedRingWithSqrt2 R] (x : ZSqrt2) : R :=
  O.add (O.ofInt x.a) (O.mul (O.ofInt x.b) O.s)

private theorem ofInt_nonneg {R : Type} [O : OrderedRingWithSqrt2 R] {n : Int} (h : 0 ≤ n) :
    O.le O.zero (O.ofInt n) := by
  rw [← O.ofInt_zero]
  exact O.ofInt_le 0 n h

private theorem ofInt_pos {R : Type} [O : OrderedRingWithSqrt2 R] {n : Int} (h : 0 < n) :
    O.lt O.zero (O.ofInt n) := by
  rw [← O.ofInt_zero]
  exact O.ofInt_lt 0 n h

private theorem mul_s_sq {R : Type} [O : OrderedRingWithSqrt2 R] (m : Int) :
    O.mul (O.mul (O.ofInt m) O.s) (O.mul (O.ofInt m) O.s) = O.ofInt (2 * m * m) := by
  have h1 : O.mul (O.mul (O.ofInt m) O.s) (O.mul (O.ofInt m) O.s) =
            O.mul (O.mul O.s O.s) (O.mul (O.ofInt m) (O.ofInt m)) := by
    rw [O.mul_assoc (O.ofInt m) O.s (O.mul (O.ofInt m) O.s)]
    rw [← O.mul_assoc O.s (O.ofInt m) O.s]
    rw [O.mul_comm O.s (O.ofInt m)]
    rw [O.mul_assoc (O.ofInt m) O.s O.s]
    rw [← O.mul_assoc (O.ofInt m) (O.ofInt m) (O.mul O.s O.s)]
    rw [O.mul_comm (O.mul (O.ofInt m) (O.ofInt m)) (O.mul O.s O.s)]
  rw [h1, O.s_sq, ← O.ofInt_mul, ← O.ofInt_mul]
  congr 1
  exact (Int.mul_assoc 2 m m).symm

private theorem two_mul_neg_sq (m : Int) : 2 * (-m) * (-m) = 2 * m * m := by
  rw [Int.mul_assoc, Int.neg_mul_neg, ← Int.mul_assoc]

/-- Soundness theorem: whenever `ZSqrt2.nonneg x = true`, `0 ≤ a + b * sqrt(2)` holds
    in EVERY ordered ring containing `sqrt(2)` (in particular in `R`). -/
theorem nonneg_sound {R : Type} [O : OrderedRingWithSqrt2 R] (x : ZSqrt2)
    (h : x.nonneg = true) : O.le O.zero (x.eval (R := R)) := by
  unfold eval
  unfold nonneg at h
  by_cases ha : x.a ≥ 0
  · rw [if_pos ha] at h
    by_cases hb : x.b ≥ 0
    · have h1 := ofInt_nonneg (O := O) ha
      have h2 := O.mul_nonneg _ _ (ofInt_nonneg (O := O) hb) (O.le_of_lt _ _ O.s_pos)
      have h3 := O.add_le_add _ _ _ _ h1 h2
      rw [O.add_zero] at h3
      exact h3
    · rw [if_neg hb] at h
      have hsq : 2 * x.b * x.b ≤ x.a * x.a := of_decide_eq_true h
      have hnb : 0 ≤ -x.b := by omega
      have hsq' : 2 * (-x.b) * (-x.b) ≤ x.a * x.a := by
        rw [two_mul_neg_sq]; exact hsq
      have h_lhs_nonneg : O.le O.zero (O.mul (O.ofInt (-x.b)) O.s) :=
        O.mul_nonneg _ _ (ofInt_nonneg (O := O) hnb) (O.le_of_lt _ _ O.s_pos)
      have h_rhs_nonneg : O.le O.zero (O.ofInt x.a) := ofInt_nonneg (O := O) ha
      have h_sq_le : O.le (O.mul (O.mul (O.ofInt (-x.b)) O.s) (O.mul (O.ofInt (-x.b)) O.s))
                          (O.mul (O.ofInt x.a) (O.ofInt x.a)) := by
        rw [mul_s_sq, ← O.ofInt_mul]
        exact O.ofInt_le _ _ hsq'
      have h_le := O.sq_le_implies_le _ _ h_lhs_nonneg h_rhs_nonneg h_sq_le
      rw [O.ofInt_neg, O.neg_mul_left] at h_le
      rw [O.add_comm]
      exact O.le_of_neg_le _ _ h_le
  · rw [if_neg ha] at h
    by_cases hb : x.b > 0
    · rw [if_pos hb] at h
      have hsq : x.a * x.a ≤ 2 * x.b * x.b := of_decide_eq_true h
      have hna : 0 ≤ -x.a := by omega
      have hsq' : (-x.a) * (-x.a) ≤ 2 * x.b * x.b := by
        rw [Int.neg_mul_neg]; exact hsq
      have h_lhs_nonneg : O.le O.zero (O.ofInt (-x.a)) := ofInt_nonneg (O := O) hna
      have h_rhs_nonneg : O.le O.zero (O.mul (O.ofInt x.b) O.s) :=
        O.mul_nonneg _ _ (ofInt_nonneg (O := O) (by omega)) (O.le_of_lt _ _ O.s_pos)
      have h_sq_le : O.le (O.mul (O.ofInt (-x.a)) (O.ofInt (-x.a)))
                          (O.mul (O.mul (O.ofInt x.b) O.s) (O.mul (O.ofInt x.b) O.s)) := by
        rw [mul_s_sq, ← O.ofInt_mul]
        exact O.ofInt_le _ _ hsq'
      have h_le := O.sq_le_implies_le _ _ h_lhs_nonneg h_rhs_nonneg h_sq_le
      rw [O.ofInt_neg] at h_le
      exact O.le_of_neg_le _ _ h_le
    · rw [if_neg hb] at h
      contradiction

/-- Soundness theorem for strict positivity: `ZSqrt2.pos x = true → 0 < a + b * sqrt(2)`. -/
theorem pos_sound {R : Type} [O : OrderedRingWithSqrt2 R] (x : ZSqrt2)
    (h : x.pos = true) : O.lt O.zero (x.eval (R := R)) := by
  unfold eval
  unfold pos at h
  by_cases ha : x.a > 0
  · rw [if_pos ha] at h
    by_cases hb : x.b ≥ 0
    · have h1 := ofInt_pos (O := O) ha
      have h2 := O.mul_nonneg _ _ (ofInt_nonneg (O := O) hb) (O.le_of_lt _ _ O.s_pos)
      have h3 := O.add_lt_add_of_lt_of_le _ _ _ _ h1 h2
      rw [O.add_zero] at h3
      exact h3
    · rw [if_neg hb] at h
      have hsq : 2 * x.b * x.b < x.a * x.a := of_decide_eq_true h
      have hnb : 0 ≤ -x.b := by omega
      have hsq' : 2 * (-x.b) * (-x.b) < x.a * x.a := by
        rw [two_mul_neg_sq]; exact hsq
      have h_lhs_nonneg : O.le O.zero (O.mul (O.ofInt (-x.b)) O.s) :=
        O.mul_nonneg _ _ (ofInt_nonneg (O := O) hnb) (O.le_of_lt _ _ O.s_pos)
      have h_rhs_nonneg : O.le O.zero (O.ofInt x.a) := ofInt_nonneg (O := O) (by omega)
      have h_sq_lt : O.lt (O.mul (O.mul (O.ofInt (-x.b)) O.s) (O.mul (O.ofInt (-x.b)) O.s))
                          (O.mul (O.ofInt x.a) (O.ofInt x.a)) := by
        rw [mul_s_sq, ← O.ofInt_mul]
        exact O.ofInt_lt _ _ hsq'
      have h_lt := O.sq_lt_implies_lt _ _ h_lhs_nonneg h_rhs_nonneg h_sq_lt
      rw [O.ofInt_neg, O.neg_mul_left] at h_lt
      rw [O.add_comm]
      exact O.lt_of_neg_lt _ _ h_lt
  · rw [if_neg ha] at h
    by_cases ha0 : (x.a == 0) = true
    · rw [if_pos ha0] at h
      have ha_eq : x.a = 0 := beq_iff_eq.mp ha0
      have hb_pos : x.b > 0 := of_decide_eq_true h
      rw [ha_eq, O.ofInt_zero, O.add_comm, O.add_zero]
      exact O.mul_pos _ _ (ofInt_pos (O := O) hb_pos) O.s_pos
    · rw [if_neg ha0] at h
      by_cases hb : x.b > 0
      · rw [if_pos hb] at h
        have hsq : x.a * x.a < 2 * x.b * x.b := of_decide_eq_true h
        have hna : 0 ≤ -x.a := by omega
        have hsq' : (-x.a) * (-x.a) < 2 * x.b * x.b := by
          rw [Int.neg_mul_neg]; exact hsq
        have h_lhs_nonneg : O.le O.zero (O.ofInt (-x.a)) := ofInt_nonneg (O := O) hna
        have h_rhs_nonneg : O.le O.zero (O.mul (O.ofInt x.b) O.s) :=
          O.mul_nonneg _ _ (ofInt_nonneg (O := O) (by omega)) (O.le_of_lt _ _ O.s_pos)
        have h_sq_lt : O.lt (O.mul (O.ofInt (-x.a)) (O.ofInt (-x.a)))
                            (O.mul (O.mul (O.ofInt x.b) O.s) (O.mul (O.ofInt x.b) O.s)) := by
          rw [mul_s_sq, ← O.ofInt_mul]
          exact O.ofInt_lt _ _ hsq'
        have h_lt := O.sq_lt_implies_lt _ _ h_lhs_nonneg h_rhs_nonneg h_sq_lt
        rw [O.ofInt_neg] at h_lt
        exact O.lt_of_neg_lt _ _ h_lt
      · rw [if_neg hb] at h
        contradiction

end ZSqrt2

/-! ## 2. Exact 8th Cyclotomic Integer Ring Z[zeta_8] ~= Z[x]/(x^4 + 1) -/

/-- Element `a + b * zeta_8 + c * zeta_8^2 + d * zeta_8^3` where `zeta_8 = exp(i * pi / 4)`, `zeta_8^4 = -1`. -/
structure Z8 where
  a : Int
  b : Int
  c : Int
  d : Int
  deriving DecidableEq, Repr

namespace Z8

def zero : Z8 := ⟨0, 0, 0, 0⟩
def one  : Z8 := ⟨1, 0, 0, 0⟩
def ofInt (n : Int) : Z8 := ⟨n, 0, 0, 0⟩
/-- Embedding `p + q * sqrt(2) -> Z[zeta_8]` via `sqrt(2) = zeta_8 - zeta_8^3`. -/
def ofZSqrt2 (x : ZSqrt2) : Z8 := ⟨x.a, x.b, 0, -x.b⟩

def add (x y : Z8) : Z8 := ⟨x.a + y.a, x.b + y.b, x.c + y.c, x.d + y.d⟩
def neg (x : Z8) : Z8 := ⟨-x.a, -x.b, -x.c, -x.d⟩
def sub (x y : Z8) : Z8 := ⟨x.a - y.a, x.b - y.b, x.c - y.c, x.d - y.d⟩

/-- Exact multiplication in `Z[zeta_8]` using `zeta_8^4 = -1`. -/
def mul (x y : Z8) : Z8 :=
  ⟨ x.a * y.a - x.b * y.d - x.c * y.c - x.d * y.b,
    x.a * y.b + x.b * y.a - x.c * y.d - x.d * y.c,
    x.a * y.c + x.b * y.b + x.c * y.a - x.d * y.d,
    x.a * y.d + x.b * y.c + x.c * y.b + x.d * y.a ⟩

/-- Exact complex conjugation `conj(zeta_8) = zeta_8^{-1} = -zeta_8^3`. -/
def conj (x : Z8) : Z8 := ⟨x.a, -x.d, -x.c, -x.b⟩

/-- Exact squared modulus `|x|^2 = x * conj(x) ∈ Z[sqrt(2)]`. -/
def normSq (x : Z8) : ZSqrt2 :=
  ⟨ x.a * x.a + x.b * x.b + x.c * x.c + x.d * x.d,
    x.a * x.b + x.b * x.c + x.c * x.d - x.a * x.d ⟩

/-- Exact test for `Im(x) = 0`: since `Im(a + b*z + c*i + d*z^3) = (b + d)/sqrt(2) + c`,
    and `{1, sqrt(2)}` are Q-linearly independent, `Im(x) = 0 ↔ b + d = 0 ∧ c = 0`. -/
def isReal (x : Z8) : Bool := (x.b + x.d == 0) && (x.c == 0)

/-- Exact power `zeta_8^m` for any integer `m` (modulo 8). -/
def zetaPow (m : Int) : Z8 :=
  match m % 8 with
  | 0 => ⟨1, 0, 0, 0⟩
  | 1 => ⟨0, 1, 0, 0⟩
  | 2 => ⟨0, 0, 1, 0⟩
  | 3 => ⟨0, 0, 0, 1⟩
  | 4 => ⟨-1, 0, 0, 0⟩
  | 5 => ⟨0, -1, 0, 0⟩
  | 6 => ⟨0, 0, -1, 0⟩
  | _ => ⟨0, 0, 0, -1⟩

instance : OfNat Z8 0 := ⟨zero⟩
instance : OfNat Z8 1 := ⟨one⟩
instance : Add Z8 := ⟨add⟩
instance : Neg Z8 := ⟨neg⟩
instance : Sub Z8 := ⟨sub⟩
instance : Mul Z8 := ⟨mul⟩

/-- Exact identity `x * conj x = ofZSqrt2 (normSq x)` proved universally for ALL `x : Z8`! -/
theorem mul_conj_eq_normSq (x : Z8) : x * x.conj = ofZSqrt2 x.normSq := by
  cases x with
  | mk a b c d =>
    show mul ⟨a, b, c, d⟩ (conj ⟨a, b, c, d⟩) = ofZSqrt2 (normSq ⟨a, b, c, d⟩)
    unfold mul conj ofZSqrt2 normSq
    simp only [Z8.mk.injEq]
    refine ⟨?_, ?_, ?_, ?_⟩
    · rw [Int.mul_neg b b, Int.mul_neg c c, Int.mul_neg d d]; omega
    · rw [Int.mul_neg a d, Int.mul_neg c b, Int.mul_neg d c, Int.mul_comm b a, Int.mul_comm c b, Int.mul_comm d c]; omega
    · rw [Int.mul_neg a c, Int.mul_neg b d, Int.mul_neg d b, Int.mul_comm c a, Int.mul_comm d b]; omega
    · rw [Int.mul_neg a b, Int.mul_neg b c, Int.mul_neg c d, Int.mul_comm d a]; omega

/-- Exact equivalence: `x` is invariant under complex conjugation iff `x.isReal = true`. -/
theorem conj_eq_self_iff_isReal (x : Z8) : x.conj = x ↔ x.isReal = true := by
  cases x with
  | mk a b c d =>
    simp only [conj, isReal, Bool.and_eq_true, beq_iff_eq, Z8.mk.injEq]
    constructor
    · intro ⟨_, h1, h2, _⟩
      omega
    · intro ⟨h1, h2⟩
      exact ⟨trivial, by omega, by omega, by omega⟩

end Z8

/-! ## 3. Exact Rational Quadratic Field Q(sqrt(2)) for High-Temperature Series -/

/-- Element `(p + q * sqrt(2)) / den` in `Q(sqrt(2))` with `den > 0`. -/
structure QSqrt2 where
  p : Int
  q : Int
  den : Nat
  den_pos : den > 0
  deriving Repr

namespace QSqrt2

def normalize (p q : Int) (d : Nat) (hd : d > 0) : QSqrt2 :=
  let g1 := Nat.gcd p.natAbs q.natAbs
  let g := Nat.gcd g1 d
  if hg : g > 1 then
    let d' := d / g
    have hd' : d' > 0 := by
      have hle : g ≤ d := Nat.le_of_dvd hd (Nat.gcd_dvd_right g1 d)
      exact Nat.pos_of_ne_zero (fun h0 => by
        have hmod := Nat.div_add_mod d g
        have hlt := Nat.mod_lt d (by omega : 0 < g)
        have h0' : d / g = 0 := h0
        rw [h0'] at hmod
        omega)
    ⟨p / (g : Int), q / (g : Int), d', hd'⟩
  else
    ⟨p, q, d, hd⟩

def ofInt (n : Int) : QSqrt2 := ⟨n, 0, 1, by omega⟩
def ofZSqrt2 (x : ZSqrt2) : QSqrt2 := ⟨x.a, x.b, 1, by omega⟩
def ofRat (n : Int) (d : Nat) (hd : d > 0) : QSqrt2 := normalize n 0 d hd

def add (x y : QSqrt2) : QSqrt2 :=
  normalize (x.p * y.den + y.p * x.den) (x.q * y.den + y.q * x.den) (x.den * y.den)
    (Nat.mul_pos x.den_pos y.den_pos)

def neg (x : QSqrt2) : QSqrt2 := ⟨-x.p, -x.q, x.den, x.den_pos⟩
def sub (x y : QSqrt2) : QSqrt2 := add x (neg y)

def mul (x y : QSqrt2) : QSqrt2 :=
  normalize (x.p * y.p + 2 * x.q * y.q) (x.p * y.q + x.q * y.p) (x.den * y.den)
    (Nat.mul_pos x.den_pos y.den_pos)

def equiv (x y : QSqrt2) : Prop :=
  x.p * (y.den : Int) = y.p * (x.den : Int) ∧ x.q * (y.den : Int) = y.q * (x.den : Int)

instance : DecidableEq QSqrt2 := fun x y =>
  if h : x.p = y.p ∧ x.q = y.q ∧ x.den = y.den then
    isTrue (by cases x; cases y; simp_all)
  else
    isFalse (by intro heq; subst heq; exact h ⟨rfl, rfl, rfl⟩)

instance : OfNat QSqrt2 0 := ⟨ofInt 0⟩
instance : OfNat QSqrt2 1 := ⟨ofInt 1⟩
instance : Add QSqrt2 := ⟨add⟩
instance : Neg QSqrt2 := ⟨neg⟩
instance : Sub QSqrt2 := ⟨sub⟩
instance : Mul QSqrt2 := ⟨mul⟩

end QSqrt2

end Ising3D
