import Mathlib

noncomputable section
namespace GaussianFoundations.Cost
open Filter Matrix

structure Coeffs (K A : Type) [Field K] [Ring A] where
  U : Ultrafilter ℕ
  N : ℕ → ℕ
  tendsto : Tendsto N U atTop
  I : ℕ → Type
  [fin : ∀ n, Fintype (I n)]
  [dec : ∀ n, DecidableEq (I n)]
  card : ∃ L : ℕ, ∀ᶠ n in U, 1 ≤ Fintype.card (I n) ∧ Fintype.card (I n) ≤ N n ^ L
  val : A → ∀ n, Matrix (I n) (I n) K
  val_one : ∀ᶠ n in U, val 1 n = 1
  val_add : ∀ a b, ∀ᶠ n in U, val (a + b) n = val a n + val b n
  val_mul : ∀ a b, ∀ᶠ n in U, val (a * b) n = val a n * val b n

attribute [instance] Coeffs.fin Coeffs.dec

variable {K A : Type} [Field K] [Ring A]

def Coeffs.Small (Φ : Coeffs K A) (v : AbsoluteValue K ℝ) (a : A) (b : ℝ) : Prop :=
  ∀ b' > b, ∀ᶠ n in Φ.U, ∀ i j, v (Φ.val a n i j) ≤ Real.exp (b' * Φ.N n)

def Coeffs.Bounded (Φ : Coeffs K A) (v : AbsoluteValue K ℝ) : Prop := ∀ a, ∃ b, Φ.Small v a b

structure Coeffs.Covers (Φ : Coeffs K A) {P : Type} [Fintype P] (v : P → AbsoluteValue K ℝ) :
    Prop where
  nonempty : Nonempty P
  bounded : ∀ p, Φ.Bounded (v p)
  integral : ∃ O : Subring K, (∀ x ∈ O, x ≠ 0 → 1 ≤ ∏ p, v p x) ∧
    ∀ a, ∀ᶠ n in Φ.U, ∀ i j, Φ.val a n i j ∈ O

variable (K) in
open Classical in
def zero : AbsoluteValue K ℝ := AbsoluteValue.trivial

section Gates
variable {s : Type} [DecidableEq s]

abbrev State (s : Type) := (s → Bool) × (s → Bool)

def swapPerm (Z : Finset s) : Equiv.Perm (State s) :=
  Function.Involutive.toPerm
    (fun x => (fun i => if i ∈ Z then x.2 i else x.1 i, fun i => if i ∈ Z then x.1 i else x.2 i))
    (fun x => by ext i <;> by_cases h : i ∈ Z <;> simp [h])

variable (s) in
def Gam : Subgroup (Equiv.Perm (State s)) :=
  Subgroup.closure ({γ | ∃ g h : Equiv.Perm (s → Bool), γ = g.prodCongr h} ∪ Set.range swapPerm)

def loc (g h : Equiv.Perm (s → Bool)) : Gam s :=
  ⟨g.prodCongr h, Subgroup.subset_closure (.inl ⟨g, h, rfl⟩)⟩

def swap (Z : Finset s) : Gam s := ⟨swapPerm Z, Subgroup.subset_closure (.inr ⟨Z, rfl⟩)⟩

variable (A s) in
abbrev Lam := MonoidAlgebra A (Gam s × Multiplicative ℝ)

def term (a : A) (γ : Gam s) (e : ℝ) : Lam A s := MonoidAlgebra.single (γ, .ofAdd e) a

variable (A s) in
def shift (e : ℝ) : Lam A s := term 1 1 e

variable (s) in
def Coeffs.int (Φ : Coeffs K A) (v : AbsoluteValue K ℝ) (ε : ℝ) : Subring (Lam A s) :=
  Subring.closure {x | ∃ a γ e, Φ.Small v a (e / ε) ∧ x = term a γ e}

variable (s) in
def Coeffs.intLoc (Φ : Coeffs K A) (v : AbsoluteValue K ℝ) (ε : ℝ) : Subring (Lam A s) :=
  Subring.closure {x | ∃ a g h e, Φ.Small v a (e / ε) ∧ x = term a (loc g h) e}

variable (A) in
def mergeRow (Z : Finset s) (a : ℝ) : Matrix Unit Bool (Lam A s) :=
  .of fun _ b => if b then term 1 (swap Z) a else 1

end Gates

abbrev MatFun (Λ : Type) := ∀ ⦃ι κ : Type⦄ [Fintype ι] [Fintype κ], Matrix ι κ Λ → ℝ

structure IsComplexityMeasure {s : Type} [DecidableEq s] (O O' : Subring (Lam A s)) (c : MatFun (Lam A s)) :
    Prop where
  nonneg {ι κ : Type} [Fintype ι] [Fintype κ] (m : Matrix ι κ (Lam A s)) : 0 ≤ c m
  one : c (1 : Matrix Unit Unit (Lam A s)) ≤ 1
  left {ι ι' κ : Type} [Fintype ι] [Fintype ι'] [Fintype κ] (f : Matrix ι' ι (Lam A s))
    (m : Matrix ι κ (Lam A s)) : (∀ i j, f i j ∈ O) → c (f * m) ≤ c m
  right {ι κ κ' : Type} [Fintype ι] [Fintype κ] [Fintype κ'] (m : Matrix ι κ (Lam A s))
    (a : Matrix κ κ' (Lam A s)) : (∀ i j, a i j ∈ O') → c (m * a) ≤ c m
  tri {ι ι' κ κ' : Type} [Fintype ι] [Fintype ι'] [Fintype κ] [Fintype κ']
    (a : Matrix ι κ (Lam A s)) (x : Matrix ι κ' (Lam A s)) (b : Matrix ι' κ' (Lam A s)) :
    c (fromBlocks a 0 0 b) ≤ c (fromBlocks a x 0 b)
  add {ι ι' κ κ' : Type} [Fintype ι] [Fintype ι'] [Fintype κ] [Fintype κ']
    (a : Matrix ι κ (Lam A s)) (b : Matrix ι' κ' (Lam A s)) : c (fromBlocks a 0 0 b) ≤ c a + c b
  unit {ι κ : Type} [Fintype ι] [Fintype κ] (z : Matrix ι κ (Lam A s)) : 0 < c z →
    1 + c z ≤ c (fromBlocks (1 : Matrix Unit Unit (Lam A s)) 0 0 z)
  smul {ι κ : Type} [Fintype ι] [Fintype κ] (e : ℝ) (m : Matrix ι κ (Lam A s)) :
    c (shift A s e • m) = Real.exp (-e) * c m
  copies {ι ι' κ κ' : Type} [Fintype ι] [Fintype ι'] [Fintype κ] [Fintype κ'] (r : ℕ) (hr : 0 < r)
    (a : Matrix ι κ (Lam A s)) (z : Matrix ι' κ' (Lam A s)) :
    c (fromBlocks (blockDiagonal fun _ : Fin r => shift A s (Real.log r) • a) 0 0 z) =
      c (fromBlocks a 0 0 z)

variable (K) in
structure ComplexityMeasureFamily where
  cost {A : Type} [Ring A] (Φ : Coeffs K A) (s : Type) [Fintype s] [DecidableEq s] (j : ℕ)
    (v : AbsoluteValue K ℝ) (ε : ℝ) : MatFun (Lam A s)
  isComplexityMeasure₂Cost {A : Type} [Ring A] (Φ : Coeffs K A) (s : Type) [Fintype s] [DecidableEq s] (j : ℕ)
    (v : AbsoluteValue K ℝ) (ε : ℝ) : Φ.Bounded v → 0 < ε →
    IsComplexityMeasure (Φ.int s v ε) (Φ.intLoc s v ε) (cost Φ s j v ε)
  product {A : Type} [Ring A] (Φ : Coeffs K A) (s : Type) [Fintype s] [DecidableEq s] (j : ℕ)
    {P : Type} [Fintype P] (v : P → AbsoluteValue K ℝ) (ε : ℝ) {ι κ : Type} [Fintype ι] [Fintype κ]
    (m : Matrix ι κ (Lam A s)) : Φ.Covers v → 0 < ε →
    Fintype.card P * cost Φ s j (zero K) 1 m ≤ ∑ p, cost Φ s j (v p) ε m
  compare {A : Type} [Ring A] (Φ : Coeffs K A) (s : Type) [Fintype s] [DecidableEq s] (j : ℕ)
    (v : AbsoluteValue K ℝ) (ε : ℝ) {ι κ : Type} [Fintype ι] [Fintype κ]
    (m : Matrix ι κ (Lam A s)) (b : ι → ℝ) : Φ.Bounded v → 0 < ε → (∀ i, 0 ≤ b i) →
    (∀ i k, m i k ∈ AddSubgroup.closure {x | ∃ a γ e, Φ.Small v a (b i) ∧ x = term a γ e}) →
    cost Φ s j v ε m ≤ cost Φ s j (zero K) 1 (.of fun i k => shift A s (-(ε * b i)) * m i k)
  same {A A' : Type} [Ring A] [Ring A'] (Φ : Coeffs K A) (Φ' : Coeffs K A') {s s' : Type}
    [Fintype s] [DecidableEq s] [Fintype s'] [DecidableEq s'] (j j' : ℕ) (Z : Finset s)
    (Z' : Finset s') {n : Type} [Fintype n] [DecidableEq n] (a : n → ℝ) :
    Φ.U = Φ'.U → Φ.N = Φ'.N → Z.card * 4 ^ j' = Z'.card * 4 ^ j →
    cost Φ s j (zero K) 1 (blockDiagonal fun i => mergeRow A Z (a i)) ≤
      cost Φ' s' j' (zero K) 1 (blockDiagonal fun i => mergeRow A' Z' (a i))
  upper : ∃ C : ℝ, ∀ {A : Type} [Ring A] (Φ : Coeffs K A) (j : ℕ) (a : ℝ), 0 ≤ a →
    cost Φ Unit j (zero K) 1 (mergeRow A {()} a) ≤ 1 + C / 2 ^ j * Real.exp (-(2 ^ j * a))
  lower : ∀ {A : Type} [Ring A] (Φ : Coeffs K A), ∃ (L n : ℕ) (γ : Fin n → Gam (Fin L)),
    1 < cost Φ (Fin L) 0 (zero K) 1 (.of fun (_ : Unit) i => term 1 (γ i) 0)

end GaussianFoundations.Cost
