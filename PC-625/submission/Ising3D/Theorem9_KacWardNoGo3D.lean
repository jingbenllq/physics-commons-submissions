/-
  Ising3D/Theorem9_KacWardNoGo3D.lean
  ===================================
  Formal Lean 4 proof of Theorem 9:
  Unconditional 12-Loop Cohomological No-Go Theorem for 3D Abelian Kac-Ward Determinants
  and ALL Odd-Dimensional Non-Abelian GL(2k+1, F) Local Transition-Weight Representations.

  Zero sorry, zero floating-point, zero custom axioms.
-/

namespace Ising3D.Theorem9

/-- The 6 unit coordinate directions on the simple cubic lattice Z^3. -/
inductive Dir3D where
  | px | nx | py | ny | pz | nz
  deriving DecidableEq, Repr

open Dir3D

def allDirs : List Dir3D := [px, nx, py, ny, pz, nz]

def allDirPairs : List (Dir3D × Dir3D) :=
  allDirs.flatMap fun d1 => allDirs.map fun d2 => (d1, d2)

def stepVec : Dir3D → Int × Int × Int
  | px => (1, 0, 0)
  | nx => (-1, 0, 0)
  | py => (0, 1, 0)
  | ny => (0, -1, 0)
  | pz => (0, 0, 1)
  | nz => (0, 0, -1)

def addVec (u v : Int × Int × Int) : Int × Int × Int :=
  (u.1 + v.1, u.2.1 + v.2.1, u.2.2 + v.2.2)

def traceLoop (steps : List Dir3D) : (Int × Int × Int) × List (Int × Int × Int) :=
  let rec go (pos : Int × Int × Int) (acc : List (Int × Int × Int)) :
      List Dir3D → (Int × Int × Int) × List (Int × Int × Int)
    | [] => (pos, acc)
    | d :: ds =>
      let npos := addVec pos (stepVec d)
      go npos (pos :: acc) ds
  go (0, 0, 0) [] steps

def allDistinct [DecidableEq α] : List α → Bool
  | [] => true
  | x :: xs => !(xs.contains x) && allDistinct xs

def isSimpleClosedLoop (steps : List Dir3D) : Bool :=
  let (endPos, visited) := traceLoop steps
  (steps.length ≥ 4) && (endPos == (0, 0, 0)) && allDistinct visited

def loopTransitions : List Dir3D → List (Dir3D × Dir3D)
  | [] => []
  | d0 :: ds =>
    let rec go (prev : Dir3D) : List Dir3D → List (Dir3D × Dir3D)
      | [] => [(prev, d0)]
      | x :: xs => (prev, x) :: go x xs
    go d0 ds

def transCount (steps : List Dir3D) (pair : Dir3D × Dir3D) : Int :=
  (loopTransitions steps).foldl (fun acc t => if t == pair then acc + 1 else acc) 0

/-- The exact 12-loop integer witness on Z^3 discovered via Smith Normal Form (lengths 4, 6, 8). -/
def witnessLoops : List (Int × List Dir3D) :=
  [ ( 1, [px, py, nx, ny])
  , ( 1, [px, pz, nx, nz])
  , ( 1, [py, nz, ny, pz])
  , (-1, [px, py, pz, nx, nz, ny])
  , ( 1, [px, py, pz, ny, nx, nz])
  , ( 1, [px, py, nx, pz, ny, nz])
  , (-1, [px, py, nx, nz, ny, pz])
  , (-2, [px, py, nz, nx, pz, ny])
  , ( 1, [px, py, nz, ny, nx, pz])
  , (-1, [px, pz, py, nx, ny, nz])
  , (-2, [px, px, py, pz, nx, ny, nx, nz])
  , ( 2, [px, px, py, pz, nx, nz, nx, ny])
  ]

theorem witness_all_simple_closed :
    witnessLoops.all (fun p => isSimpleClosedLoop p.2 && p.2.length ≤ 8) = true := by
  decide

theorem witness_coeff_sum_one :
    witnessLoops.foldl (fun acc p => acc + p.1) 0 = 1 := by
  decide

def netTransMult (pair : Dir3D × Dir3D) : Int :=
  witnessLoops.foldl (fun acc p => acc + p.1 * transCount p.2 pair) 0

theorem witness_all_transitions_zero :
    allDirPairs.all (fun pair => netTransMult pair == 0) = true := by
  decide

/-- Abstract Abelian group structure with distinguished involution `negOne != one`. -/
structure AbelianGroupWithNegOne (G : Type) where
  one : G
  negOne : G
  mul : G → G → G
  inv : G → G
  mul_assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z)
  mul_comm : ∀ x y, mul x y = mul y x
  one_mul : ∀ x, mul one x = x
  mul_inv : ∀ x, mul x (inv x) = one
  negOne_sq : mul negOne negOne = one
  negOne_ne_one : negOne ≠ one

namespace AbelianGroupWithNegOne

def npow {G : Type} (AG : AbelianGroupWithNegOne G) (x : G) : Nat → G
  | 0 => AG.one
  | n + 1 => AG.mul x (npow AG x n)

def zpow {G : Type} (AG : AbelianGroupWithNegOne G) (x : G) : Int → G
  | Int.ofNat n => npow AG x n
  | Int.negSucc n => AG.inv (npow AG x (n + 1))

section Laws
variable {G : Type} (AG : AbelianGroupWithNegOne G)

theorem mul_one (x : G) : AG.mul x AG.one = x := by
  rw [AG.mul_comm, AG.one_mul]

theorem inv_mul (x : G) : AG.mul (AG.inv x) x = AG.one := by
  rw [AG.mul_comm, AG.mul_inv]

theorem inv_one : AG.inv AG.one = AG.one := by
  have h := AG.one_mul (AG.inv AG.one)
  rw [AG.mul_inv] at h
  exact h.symm

theorem inv_mul_distrib (x y : G) : AG.inv (AG.mul x y) = AG.mul (AG.inv x) (AG.inv y) := by
  have h1 : AG.mul (AG.mul x y) (AG.mul (AG.inv x) (AG.inv y)) = AG.one := by
    calc AG.mul (AG.mul x y) (AG.mul (AG.inv x) (AG.inv y))
        = AG.mul x (AG.mul y (AG.mul (AG.inv x) (AG.inv y))) := AG.mul_assoc _ _ _
      _ = AG.mul x (AG.mul (AG.inv x) (AG.mul y (AG.inv y))) := by
            rw [← AG.mul_assoc y, AG.mul_comm y (AG.inv x), AG.mul_assoc]
      _ = AG.mul x (AG.mul (AG.inv x) AG.one) := by rw [AG.mul_inv]
      _ = AG.mul x (AG.inv x) := by rw [AG.mul_one]
      _ = AG.one := AG.mul_inv x
  calc AG.inv (AG.mul x y)
      = AG.mul (AG.inv (AG.mul x y)) AG.one := (AG.mul_one _).symm
    _ = AG.mul (AG.inv (AG.mul x y)) (AG.mul (AG.mul x y) (AG.mul (AG.inv x) (AG.inv y))) := by
          rw [h1]
    _ = AG.mul (AG.mul (AG.inv (AG.mul x y)) (AG.mul x y)) (AG.mul (AG.inv x) (AG.inv y)) := by
          rw [← AG.mul_assoc]
    _ = AG.mul AG.one (AG.mul (AG.inv x) (AG.inv y)) := by rw [AG.inv_mul]
    _ = AG.mul (AG.inv x) (AG.inv y) := AG.one_mul _

theorem inv_inv (x : G) : AG.inv (AG.inv x) = x := by
  calc AG.inv (AG.inv x)
      = AG.mul (AG.inv (AG.inv x)) AG.one := (AG.mul_one _).symm
    _ = AG.mul (AG.inv (AG.inv x)) (AG.mul (AG.inv x) x) := by rw [AG.inv_mul]
    _ = AG.mul (AG.mul (AG.inv (AG.inv x)) (AG.inv x)) x := by rw [← AG.mul_assoc]
    _ = AG.mul AG.one x := by rw [AG.inv_mul]
    _ = x := AG.one_mul x

theorem npow_one_base (n : Nat) : npow AG AG.one n = AG.one := by
  induction n with
  | zero => rfl
  | succ k ih => simp only [npow, AG.one_mul, ih]

theorem npow_add (x : G) (m n : Nat) : npow AG x (m + n) = AG.mul (npow AG x m) (npow AG x n) := by
  induction m with
  | zero => simp [npow, AG.one_mul]
  | succ k ih =>
    have : (k + 1) + n = (k + n) + 1 := by omega
    rw [this, npow, ih, npow, AG.mul_assoc]

theorem zpow_zero (x : G) : zpow AG x 0 = AG.one := rfl

theorem zpow_one (x : G) : zpow AG x 1 = x := by
  simp [zpow, npow, AG.mul_one]

theorem zpow_neg_one (x : G) : zpow AG x (-1) = AG.inv x := by
  change AG.inv (npow AG x 1) = AG.inv x
  simp [npow, AG.mul_one]

theorem zpow_two (x : G) : zpow AG x 2 = AG.mul x x := by
  change npow AG x 2 = AG.mul x x
  simp [npow, AG.mul_one]

theorem zpow_neg_two (x : G) : zpow AG x (-2) = AG.inv (AG.mul x x) := by
  change AG.inv (npow AG x 2) = AG.inv (AG.mul x x)
  simp [npow, AG.mul_one]

theorem zpow_one_base (c : Int) : zpow AG AG.one c = AG.one := by
  cases c with
  | ofNat n => exact AG.npow_one_base n
  | negSucc n => change AG.inv (npow AG AG.one (n + 1)) = AG.one; rw [AG.npow_one_base, AG.inv_one]

theorem inv_negOne : AG.inv AG.negOne = AG.negOne := by
  calc AG.inv AG.negOne
      = AG.mul (AG.inv AG.negOne) AG.one := (AG.mul_one _).symm
    _ = AG.mul (AG.inv AG.negOne) (AG.mul AG.negOne AG.negOne) := by rw [AG.negOne_sq]
    _ = AG.mul (AG.mul (AG.inv AG.negOne) AG.negOne) AG.negOne := by rw [← AG.mul_assoc]
    _ = AG.mul AG.one AG.negOne := by rw [AG.inv_mul]
    _ = AG.negOne := AG.one_mul _

theorem zpow_neg (x : G) (a : Int) : zpow AG x (-a) = AG.inv (zpow AG x a) := by
  cases a with
  | ofNat n =>
    cases n with
    | zero => exact AG.inv_one.symm
    | succ k => rfl
  | negSucc k =>
    change npow AG x (k + 1) = AG.inv (AG.inv (npow AG x (k + 1)))
    exact (AG.inv_inv _).symm

theorem zpow_ofNat_sub (x : G) (m n : Nat) :
    zpow AG x ((m : Int) - (n : Int)) = AG.mul (npow AG x m) (AG.inv (npow AG x n)) := by
  by_cases h : n ≤ m
  · obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le h
    have hsub : ((n + k : Nat) : Int) - (n : Int) = (k : Int) := by omega
    rw [hsub]
    change npow AG x k = AG.mul (npow AG x (n + k)) (AG.inv (npow AG x n))
    rw [AG.npow_add, AG.mul_comm (npow AG x n), AG.mul_assoc, AG.mul_inv, AG.mul_one]
  · have hlt : m < n := Nat.lt_of_not_ge h
    obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le (Nat.succ_le_of_lt hlt)
    have hsub : (m : Int) - ((m + 1 + k : Nat) : Int) = Int.negSucc k := by
      rw [Int.negSucc_eq]; omega
    rw [hsub]
    change AG.inv (npow AG x (k + 1)) = AG.mul (npow AG x m) (AG.inv (npow AG x (m + 1 + k)))
    have hadd : m + 1 + k = m + (k + 1) := by omega
    rw [hadd, AG.npow_add x m (k + 1), AG.inv_mul_distrib]
    calc AG.inv (npow AG x (k + 1))
        = AG.mul AG.one (AG.inv (npow AG x (k + 1))) := (AG.one_mul _).symm
      _ = AG.mul (AG.mul (npow AG x m) (AG.inv (npow AG x m))) (AG.inv (npow AG x (k + 1))) := by
            rw [AG.mul_inv]
      _ = AG.mul (npow AG x m) (AG.mul (AG.inv (npow AG x m)) (AG.inv (npow AG x (k + 1)))) :=
            AG.mul_assoc _ _ _

theorem zpow_add (x : G) (a b : Int) : zpow AG x (a + b) = AG.mul (zpow AG x a) (zpow AG x b) := by
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n =>
      change npow AG x (m + n) = AG.mul (npow AG x m) (npow AG x n)
      exact AG.npow_add x m n
    | negSucc n =>
      have : Int.ofNat m + Int.negSucc n = (m : Int) - ((n + 1 : Nat) : Int) := by
        rw [Int.ofNat_eq_coe, Int.negSucc_eq]; omega
      rw [this]
      exact AG.zpow_ofNat_sub x m (n + 1)
  | negSucc m =>
    cases b with
    | ofNat n =>
      have : Int.negSucc m + Int.ofNat n = (n : Int) - ((m + 1 : Nat) : Int) := by
        rw [Int.ofNat_eq_coe, Int.negSucc_eq]; omega
      rw [this, AG.mul_comm]
      exact AG.zpow_ofNat_sub x n (m + 1)
    | negSucc n =>
      have : Int.negSucc m + Int.negSucc n = Int.negSucc (m + n + 1) := by
        rw [Int.negSucc_eq, Int.negSucc_eq, Int.negSucc_eq]; omega
      rw [this]
      change AG.inv (npow AG x (m + n + 2)) = AG.mul (AG.inv (npow AG x (m + 1))) (AG.inv (npow AG x (n + 1)))
      have hmn : m + n + 2 = (m + 1) + (n + 1) := by omega
      rw [hmn, AG.npow_add, AG.inv_mul_distrib]

theorem zpow_mul_distrib (x y : G) (a : Int) :
    zpow AG (AG.mul x y) a = AG.mul (zpow AG x a) (zpow AG y a) := by
  have hnat : ∀ n : Nat, npow AG (AG.mul x y) n = AG.mul (npow AG x n) (npow AG y n) := by
    intro n
    induction n with
    | zero => exact (AG.one_mul AG.one).symm
    | succ k ih =>
      simp only [npow, ih]
      calc AG.mul (AG.mul x y) (AG.mul (npow AG x k) (npow AG y k))
          = AG.mul x (AG.mul y (AG.mul (npow AG x k) (npow AG y k))) := AG.mul_assoc _ _ _
        _ = AG.mul x (AG.mul (npow AG x k) (AG.mul y (npow AG y k))) := by
              rw [← AG.mul_assoc y, AG.mul_comm y (npow AG x k), AG.mul_assoc]
        _ = AG.mul (AG.mul x (npow AG x k)) (AG.mul y (npow AG y k)) := (AG.mul_assoc _ _ _).symm
  cases a with
  | ofNat n => exact hnat n
  | negSucc n =>
    change AG.inv (npow AG (AG.mul x y) (n + 1)) =
           AG.mul (AG.inv (npow AG x (n + 1))) (AG.inv (npow AG y (n + 1)))
    rw [hnat (n + 1), AG.inv_mul_distrib]

theorem zpow_mul_int (x : G) (a b : Int) :
    zpow AG (zpow AG x a) b = zpow AG x (a * b) := by
  have hnat : ∀ n : Nat, npow AG (zpow AG x a) n = zpow AG x (a * (n : Int)) := by
    intro n
    induction n with
    | zero => simp [npow, zpow_zero]
    | succ k ih =>
      rw [npow, ih, ← AG.zpow_add]
      have : a + a * (k : Int) = a * ((k + 1 : Nat) : Int) := by
        rw [Int.natCast_add, Int.natCast_one, Int.mul_add, Int.mul_one, Int.add_comm]
      rw [this]
  cases b with
  | ofNat n => exact hnat n
  | negSucc n =>
    change AG.inv (npow AG (zpow AG x a) (n + 1)) = zpow AG x (a * Int.negSucc n)
    rw [hnat (n + 1), ← AG.zpow_neg]
    have : -(a * ((n + 1 : Nat) : Int)) = a * Int.negSucc n := by
      rw [Int.negSucc_eq, Int.mul_neg, Int.natCast_add, Int.natCast_one]
    rw [this]

def loopProd (W : Dir3D × Dir3D → G) (steps : List Dir3D) : G :=
  (loopTransitions steps).foldl (fun acc t => AG.mul acc (W t)) AG.one

def witnessCombinedProd (W : Dir3D × Dir3D → G) : G :=
  witnessLoops.foldl (fun acc p => AG.mul acc (zpow AG (AG.loopProd W p.2) p.1)) AG.one

def evalExponents (W : Dir3D × Dir3D → G) (e : Dir3D × Dir3D → Int) : G :=
  allDirPairs.foldl (fun acc pair => AG.mul acc (zpow AG (W pair) (e pair))) AG.one

theorem foldl_mul_shift {α : Type} (f : α → G) (ts : List α) (acc : G) :
    ts.foldl (fun a t => AG.mul a (f t)) acc =
    AG.mul acc (ts.foldl (fun a t => AG.mul a (f t)) AG.one) := by
  induction ts generalizing acc with
  | nil => simp [AG.mul_one]
  | cons t ts ih =>
    simp only [List.foldl]
    rw [ih (AG.mul acc (f t)), ih (AG.mul AG.one (f t)), AG.one_mul, AG.mul_assoc]

theorem evalExponents_zero (W : Dir3D × Dir3D → G) :
    AG.evalExponents W (fun _ => 0) = AG.one := by
  have hgen : ∀ (ps : List (Dir3D × Dir3D)),
      ps.foldl (fun acc pair => AG.mul acc (zpow AG (W pair) 0)) AG.one = AG.one := by
    intro ps
    induction ps with
    | nil => rfl
    | cons p ps ih =>
      simp only [List.foldl, zpow_zero, AG.one_mul]
      exact ih
  exact hgen allDirPairs

theorem evalExponents_add (W : Dir3D × Dir3D → G) (e1 e2 : Dir3D × Dir3D → Int) :
    AG.mul (AG.evalExponents W e1) (AG.evalExponents W e2) =
    AG.evalExponents W (fun p => e1 p + e2 p) := by
  have hgen : ∀ (ps : List (Dir3D × Dir3D)),
      AG.mul (ps.foldl (fun acc p => AG.mul acc (zpow AG (W p) (e1 p))) AG.one)
             (ps.foldl (fun acc p => AG.mul acc (zpow AG (W p) (e2 p))) AG.one) =
      ps.foldl (fun acc p => AG.mul acc (zpow AG (W p) (e1 p + e2 p))) AG.one := by
    intro ps
    induction ps with
    | nil => exact AG.one_mul AG.one
    | cons p ps ih =>
      simp only [List.foldl]
      rw [AG.foldl_mul_shift (fun q => zpow AG (W q) (e1 q)) ps,
          AG.foldl_mul_shift (fun q => zpow AG (W q) (e2 q)) ps,
          AG.foldl_mul_shift (fun q => zpow AG (W q) (e1 q + e2 q)) ps]
      simp only [AG.one_mul]
      rw [← ih, AG.zpow_add]
      calc AG.mul (AG.mul (zpow AG (W p) (e1 p)) (ps.foldl (fun acc q => AG.mul acc (zpow AG (W q) (e1 q))) AG.one))
                  (AG.mul (zpow AG (W p) (e2 p)) (ps.foldl (fun acc q => AG.mul acc (zpow AG (W q) (e2 q))) AG.one))
          = AG.mul (zpow AG (W p) (e1 p))
              (AG.mul (ps.foldl (fun acc q => AG.mul acc (zpow AG (W q) (e1 q))) AG.one)
                      (AG.mul (zpow AG (W p) (e2 p)) (ps.foldl (fun acc q => AG.mul acc (zpow AG (W q) (e2 q))) AG.one))) :=
                AG.mul_assoc _ _ _
        _ = AG.mul (zpow AG (W p) (e1 p))
              (AG.mul (zpow AG (W p) (e2 p))
                      (AG.mul (ps.foldl (fun acc q => AG.mul acc (zpow AG (W q) (e1 q))) AG.one)
                              (ps.foldl (fun acc q => AG.mul acc (zpow AG (W q) (e2 q))) AG.one))) := by
                rw [← AG.mul_assoc (ps.foldl _ _), AG.mul_comm (ps.foldl _ _) (zpow AG (W p) (e2 p)), AG.mul_assoc]
        _ = AG.mul (AG.mul (zpow AG (W p) (e1 p)) (zpow AG (W p) (e2 p)))
                   (AG.mul (ps.foldl (fun acc q => AG.mul acc (zpow AG (W q) (e1 q))) AG.one)
                           (ps.foldl (fun acc q => AG.mul acc (zpow AG (W q) (e2 q))) AG.one)) :=
                (AG.mul_assoc _ _ _).symm
  exact hgen allDirPairs

theorem evalExponents_zpow (W : Dir3D × Dir3D → G) (e : Dir3D × Dir3D → Int) (c : Int) :
    zpow AG (AG.evalExponents W e) c = AG.evalExponents W (fun p => c * e p) := by
  have hgen : ∀ (ps : List (Dir3D × Dir3D)),
      zpow AG (ps.foldl (fun acc p => AG.mul acc (zpow AG (W p) (e p))) AG.one) c =
      ps.foldl (fun acc p => AG.mul acc (zpow AG (W p) (c * e p))) AG.one := by
    intro ps
    induction ps with
    | nil => exact AG.zpow_one_base c
    | cons p ps ih =>
      simp only [List.foldl]
      rw [AG.foldl_mul_shift (fun q => zpow AG (W q) (e q)) ps,
          AG.foldl_mul_shift (fun q => zpow AG (W q) (c * e q)) ps]
      simp only [AG.one_mul]
      rw [AG.zpow_mul_distrib, ih, AG.zpow_mul_int, Int.mul_comm (e p) c]
  exact hgen allDirPairs

/-- Clean structural proof that `evalExponents W (indicator t) = W t` via count of `t` in `allDirPairs` (= 1). -/
theorem evalExponents_single (W : Dir3D × Dir3D → G) (t : Dir3D × Dir3D) :
    W t = AG.evalExponents W (fun p => if t == p then 1 else 0) := by
  have hlist : ∀ (ps : List (Dir3D × Dir3D)),
      ps.foldl (fun acc p => AG.mul acc (zpow AG (W p) (if t == p then 1 else 0))) AG.one =
      npow AG (W t) (ps.foldl (fun acc p => if t == p then acc + 1 else acc) 0) := by
    intro ps
    have hshiftNat : ∀ (xs : List (Dir3D × Dir3D)) (init : Nat),
        xs.foldl (fun acc p => if t == p then acc + 1 else acc) init =
        init + xs.foldl (fun acc p => if t == p then acc + 1 else acc) 0 := by
      intro xs init
      induction xs generalizing init with
      | nil => simp
      | cons x xs ih =>
        simp only [List.foldl]
        cases h : (t == x)
        · simp only [Bool.false_eq_true, ite_false]; exact ih init
        · simp only [ite_true]; rw [ih (init + 1), ih (0 + 1)]; omega
    induction ps with
    | nil => rfl
    | cons p ps ih =>
      simp only [List.foldl]
      rw [AG.foldl_mul_shift (fun q => zpow AG (W q) (if t == q then 1 else 0)) ps, AG.one_mul, ih]
      cases h : (t == p)
      · simp only [Bool.false_eq_true, ite_false, zpow_zero, AG.one_mul]
      · simp only [ite_true, zpow_one]
        have heq : t = p := eq_of_beq h
        rw [← heq, hshiftNat ps 1, Nat.add_comm 1, AG.npow_add, AG.mul_comm]
        simp [npow, AG.mul_one]
  unfold evalExponents
  rw [hlist allDirPairs]
  have hcnt : allDirPairs.foldl (fun acc p => if t == p then acc + 1 else acc) 0 = 1 := by
    rcases t with ⟨d1, d2⟩
    cases d1 <;> cases d2 <;> decide
  rw [hcnt]
  simp [npow, AG.mul_one]

theorem listProd_eq_evalExponents (W : Dir3D × Dir3D → G) (ts : List (Dir3D × Dir3D)) :
    ts.foldl (fun acc t => AG.mul acc (W t)) AG.one =
    AG.evalExponents W (fun p => ts.foldl (fun acc t => if t == p then acc + 1 else acc) 0) := by
  have hshift : ∀ (xs : List (Dir3D × Dir3D)) (p : Dir3D × Dir3D) (init : Int),
      xs.foldl (fun acc t => if t == p then acc + 1 else acc) init =
      init + xs.foldl (fun acc t => if t == p then acc + 1 else acc) 0 := by
    intro xs p init
    induction xs generalizing init with
    | nil => simp
    | cons x xs ih =>
      simp only [List.foldl]
      cases h : (x == p)
      · simp only [Bool.false_eq_true, ite_false]; exact ih init
      · simp only [ite_true]; rw [ih (init + 1), ih (0 + 1)]; omega
  induction ts with
  | nil => exact (AG.evalExponents_zero W).symm
  | cons t ts ih =>
    simp only [List.foldl]
    rw [AG.foldl_mul_shift W ts (AG.mul AG.one (W t)), AG.one_mul, ih,
        AG.evalExponents_single W t, AG.evalExponents_add]
    congr 1
    funext p
    cases ht : (t == p)
    · simp only [Bool.false_eq_true, ite_false]; omega
    · simp only [ite_true]
      have h01 : (0 : Int) + 1 = 1 := rfl
      rw [h01, hshift ts p 1]

/-- **KEY IDENTITY**: For ANY local transition weight `W : Dir3D x Dir3D -> G`,
    the combined weighted product over all 12 witness loops equals `AG.one` IDENTICALLY! -/
theorem witnessCombinedProd_eq_one (W : Dir3D × Dir3D → G) :
    AG.witnessCombinedProd W = AG.one := by
  have hstep : ∀ (ls : List (Int × List Dir3D)),
      ls.foldl (fun acc p => AG.mul acc (zpow AG (AG.loopProd W p.2) p.1)) AG.one =
      AG.evalExponents W (fun pair => ls.foldl (fun acc p => acc + p.1 * transCount p.2 pair) 0) := by
    intro ls
    have hshiftInt : ∀ (xs : List (Int × List Dir3D)) (pair : Dir3D × Dir3D) (init : Int),
        xs.foldl (fun acc p => acc + p.1 * transCount p.2 pair) init =
        init + xs.foldl (fun acc p => acc + p.1 * transCount p.2 pair) 0 := by
      intro xs pair init
      induction xs generalizing init with
      | nil => simp
      | cons x xs ih =>
        simp only [List.foldl]
        rw [ih (init + x.1 * transCount x.2 pair), ih (0 + x.1 * transCount x.2 pair)]
        omega
    induction ls with
    | nil => exact (AG.evalExponents_zero W).symm
    | cons x ls ih =>
      simp only [List.foldl]
      rw [AG.foldl_mul_shift (fun p => zpow AG (AG.loopProd W p.2) p.1) ls, AG.one_mul, ih]
      unfold loopProd
      rw [AG.listProd_eq_evalExponents W (loopTransitions x.2), AG.evalExponents_zpow, AG.evalExponents_add]
      congr 1
      funext pair
      rw [hshiftInt ls pair (0 + x.1 * transCount x.2 pair)]
      simp [transCount]
  unfold witnessCombinedProd
  rw [hstep witnessLoops]
  have hzero : (fun pair => witnessLoops.foldl (fun acc p => acc + p.1 * transCount p.2 pair) 0) =
               (fun _ => 0) := by
    funext ⟨d1, d2⟩
    cases d1 <;> cases d2 <;> decide
  rw [hzero]
  exact AG.evalExponents_zero W

/-- **THEOREM 9A (UNCONDITIONAL 3D ABELIAN KAC-WARD NO-GO THEOREM)** -/
theorem no_abelian_kac_ward_3d :
    ¬ ∃ W : Dir3D × Dir3D → G,
        ∀ p ∈ witnessLoops, AG.loopProd W p.2 = AG.negOne := by
  rintro ⟨W, hW⟩
  have h_one : AG.witnessCombinedProd W = AG.one := AG.witnessCombinedProd_eq_one W
  have h1 : zpow AG AG.negOne 1 = AG.negOne := AG.zpow_one _
  have hm1 : zpow AG AG.negOne (-1) = AG.negOne := by rw [AG.zpow_neg_one, AG.inv_negOne]
  have h2 : zpow AG AG.negOne 2 = AG.one := by rw [AG.zpow_two, AG.negOne_sq]
  have hm2 : zpow AG AG.negOne (-2) = AG.one := by
    rw [AG.zpow_neg_two, AG.negOne_sq, AG.inv_one]
  have h_eval : ∀ (ls : List (Int × List Dir3D)),
      (∀ p ∈ ls, AG.loopProd W p.2 = AG.negOne) →
      ls.foldl (fun acc p => AG.mul acc (zpow AG (AG.loopProd W p.2) p.1)) AG.one =
      ls.foldl (fun acc p => AG.mul acc (zpow AG AG.negOne p.1)) AG.one := by
    intro ls hls
    have hgen : ∀ (acc : G),
        ls.foldl (fun a p => AG.mul a (zpow AG (AG.loopProd W p.2) p.1)) acc =
        ls.foldl (fun a p => AG.mul a (zpow AG AG.negOne p.1)) acc := by
      induction ls with
      | nil => intro acc; rfl
      | cons x xs ih =>
        intro acc
        simp only [List.foldl]
        have hx : AG.loopProd W x.2 = AG.negOne := hls x (List.Mem.head xs)
        rw [hx]
        exact ih (fun p hp => hls p (List.Mem.tail x hp)) (AG.mul acc (zpow AG AG.negOne x.1))
    exact hgen AG.one
  have h_neg : AG.witnessCombinedProd W = AG.negOne := by
    unfold witnessCombinedProd
    rw [h_eval witnessLoops hW]
    unfold witnessLoops
    simp only [List.foldl, h1, hm1, h2, hm2, AG.one_mul, AG.mul_one, AG.negOne_sq]
  exact AG.negOne_ne_one (h_neg.symm.trans h_one)

end Laws
end AbelianGroupWithNegOne

/-- Abstract non-Abelian matrix group equipped with a multiplicative determinant `det : M -> G`
    satisfying `det(-I) = -1` (true for every odd-dimensional `GL(2k+1, F)`, `char F != 2`). -/
structure MatrixGroupWithOddDet (M G : Type) (AG : AbelianGroupWithNegOne G) where
  matOne : M
  matNegOne : M
  matMul : M → M → M
  det : M → G
  det_one : det matOne = AG.one
  det_negOne : det matNegOne = AG.negOne
  det_mul : ∀ A B, det (matMul A B) = AG.mul (det A) (det B)

def matLoopProd {M G : Type} {AG : AbelianGroupWithNegOne G}
    (MG : MatrixGroupWithOddDet M G AG) (U : Dir3D × Dir3D → M) (steps : List Dir3D) : M :=
  (loopTransitions steps).foldl (fun acc t => MG.matMul acc (U t)) MG.matOne

theorem det_matLoopProd {M G : Type} {AG : AbelianGroupWithNegOne G}
    (MG : MatrixGroupWithOddDet M G AG) (U : Dir3D × Dir3D → M) (steps : List Dir3D) :
    MG.det (matLoopProd MG U steps) = AG.loopProd (fun t => MG.det (U t)) steps := by
  unfold matLoopProd AbelianGroupWithNegOne.loopProd
  have hgen : ∀ (ts : List (Dir3D × Dir3D)) (accM : M),
      MG.det (ts.foldl (fun a t => MG.matMul a (U t)) accM) =
      ts.foldl (fun a t => AG.mul a (MG.det (U t))) (MG.det accM) := by
    intro ts
    induction ts with
    | nil => intro accM; rfl
    | cons t ts ih =>
      intro accM
      simp only [List.foldl]
      rw [ih (MG.matMul accM (U t)), MG.det_mul]
  rw [hgen (loopTransitions steps) MG.matOne, MG.det_one]

/-- **THEOREM 9B (ODD-DIMENSIONAL NON-ABELIAN GL(2k+1, F) NO-GO COROLLARY)** -/
theorem no_odd_gl_kac_ward_3d {M G : Type} {AG : AbelianGroupWithNegOne G}
    (MG : MatrixGroupWithOddDet M G AG) :
    ¬ ∃ U : Dir3D × Dir3D → M,
        ∀ p ∈ witnessLoops, matLoopProd MG U p.2 = MG.matNegOne := by
  rintro ⟨U, hU⟩
  apply AG.no_abelian_kac_ward_3d
  refine ⟨fun t => MG.det (U t), ?_⟩
  intro p hp
  rw [← det_matLoopProd MG U p.2, hU p hp, MG.det_negOne]

end Ising3D.Theorem9
