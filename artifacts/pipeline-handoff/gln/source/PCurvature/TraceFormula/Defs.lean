import PCurvature.Defs
import Mathlib.Algebra.Polynomial.Expand
import Mathlib.Analysis.Normed.Group.Ultra
import Mathlib.Analysis.Normed.Ring.Ultra
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.FieldTheory.IsAlgClosed.Basic
import Mathlib.RingTheory.PowerSeries.Inverse
import Mathlib.RingTheory.PowerSeries.Trunc

noncomputable section
namespace PCurvatureTheory.Trace
open Polynomial Matrix Filter Real
open scoped PowerSeries

section Formal
variable {R J ι κ : Type*} [CommRing R]

def stretch (Q : ℕ) (f : R⟦X⟧) : R⟦X⟧ := .mk fun k => if Q ∣ k then PowerSeries.coeff (k / Q) f else 0

def cartier (Q a : ℕ) : Module.End R R⟦X⟧ where
  toFun f := .mk fun k => PowerSeries.coeff (Q * k + a) f
  map_add' f g := by ext; simp
  map_smul' c f := by ext; simp

@[simp] theorem coeff_cartier (Q a k : ℕ) (f : R⟦X⟧) : PowerSeries.coeff k (cartier Q a f) = PowerSeries.coeff (Q * k + a) f := by
  simp [cartier]

def dwork [Fintype ι] (Q a : ℕ) (g : Matrix ι ι R⟦X⟧) : Module.End R (ι → R⟦X⟧) :=
  (cartier Q a).compLeft ι ∘ₗ g.vecMulLinear.restrictScalars R

theorem dwork_apply [Fintype ι] (Q a : ℕ) (g : Matrix ι ι R⟦X⟧) (h : ι → R⟦X⟧) (j : ι) :
    dwork Q a g h j = cartier Q a ((h ᵥ* g) j) := rfl

def tensor [Fintype J] (M : J → Matrix ι κ R) : Matrix (J → ι) (J → κ) R := .of fun a b => ∏ j, M j (a j) (b j)

structure Represents {E : Type*} [AddCommGroup E] [Module R E] [Fintype κ] (u : Module.End R E) (N M : Submodule R E) (v : κ → E)
    (B : Matrix κ κ R) : Prop where
  span : Submodule.span R (Set.range v) ⊔ N = M
  free (c : κ → R) : ∑ a, c a • v a ∈ N → c = 0
  eq (a) : u (v a) - ∑ b, B a b • v b ∈ N

end Formal

section Field
variable {K ι : Type*} [Field K]

def poles (q : K[X]) (n : ℕ) : Submodule K K⟦X⟧ where
  carrier := {f | ∀ k, (q.natDegree + 1) * n ≤ k → PowerSeries.coeff k ((q : K⟦X⟧) ^ n * f) = 0}
  add_mem' hf hg k hk := by rw [mul_add, map_add, hf k hk, hg k hk, add_zero]
  zero_mem' := by simp
  smul_mem' c f hf k hk := by rw [mul_smul_comm, map_smul, hf k hk, smul_zero]

def nabla [Fintype ι] (S : Sys K ι) : Module.End K (ι → K⟦X⟧) :=
  (PowerSeries.derivative (R := K)).toLinearMap.compLeft ι +
    (S.A.map fun a : K[X] => (S.q : K⟦X⟧)⁻¹ * (a : K⟦X⟧)).vecMulLinear.restrictScalars K

theorem nabla_apply [Fintype ι] (S : Sys K ι) (h : ι → K⟦X⟧) (j : ι) :
    nabla S h j = PowerSeries.derivative (h j) + ∑ i, h i * ((S.q : K⟦X⟧)⁻¹ * (S.A i j : K⟦X⟧)) := rfl

end Field

variable {K ι : Type*} [NormedField K]

structure Unital (q : K[X]) : Prop where
  le_one (k) : ‖q.coeff k‖ ≤ 1
  zero : ‖q.coeff 0‖ = 1

structure Stable (q : K[X]) (Q : ℕ) : Prop extends Unital q where
  one_lt : 1 < Q
  small : ‖(Q : K)‖ < 1
  frob (k) : ‖(q ^ Q - expand K Q q).coeff k‖ < 1

structure Apart (q : K[X]) : Prop where
  leading : ‖q.leadingCoeff‖ = 1
  roots (s t) : q.IsRoot s → q.IsRoot t → s ≠ t → ‖s - t‖ = 1

def Within (q : K[X]) (ε b : ℝ) (f : K⟦X⟧) : Prop :=
  ∀ n k, (q.natDegree + 1) * n ≤ k → ‖PowerSeries.coeff k ((q : K⟦X⟧) ^ n * f)‖ ≤ b * exp (-ε * n)

def Over (q : K[X]) (f : K⟦X⟧) : Prop := ∃ ε > 0, ∃ b, Within q ε b f

def value (q : K[X]) (α : K) (f : K⟦X⟧) : K :=
  limUnder atTop fun n : ℕ => (PowerSeries.trunc ((q.natDegree + 1) * n) ((q : K⟦X⟧) ^ n * f)).eval α / q.eval α ^ n

def rows (q : K[X]) (ι : Type*) : Submodule K (ι → K⟦X⟧) := .span K {h | ∀ i, Over q (h i)}

def Banded (q : K[X]) (u : Module.End K (ι → K⟦X⟧)) : Prop :=
  (∃ c, ∀ n f, (∀ i, f i ∈ poles q n) → ∀ i, u f i ∈ poles q (n + c)) ∧
    ∀ ε > 0, ∃ C, ∀ n f, (∀ i, f i ∈ poles q n) → ∀ b ≥ 0, (∀ i k, ‖PowerSeries.coeff k (f i)‖ ≤ b) →
      ∀ i k, ‖PowerSeries.coeff k (u f i)‖ ≤ C * exp (ε * n) * b

open scoped Classical in
def points (q : K[X]) (Q : ℕ) : Finset K := (X ^ Q - X : K[X]).roots.toFinset.filter fun α => ‖q.eval α‖ = 1

variable [Fintype ι] [DecidableEq ι]

def frobAt (q : K[X]) (Q : ℕ) (g : Matrix ι ι K⟦X⟧) (α : K) (n : ℕ) : Matrix ι ι K :=
  ((List.range n).map fun i => g.map (value q (α ^ Q ^ i))).prod

def Solvable (S : Sys K ι) : Prop :=
  ∀ ε > 0, ∃ C, ∀ n i j k, ‖(higher S.q S.A n i j).coeff k‖ ≤ C * exp (ε * n) * ‖(n.factorial : K)‖

structure IsFrobenius [CharZero K] (S : Sys K ι) (Q : ℕ) (g : Matrix ι ι K⟦X⟧) : Prop where
  stable : Stable S.q Q
  isOver (i j) : Over S.q (g i j)
  eq : S.fund * g.map (fun f => PowerSeries.C (PowerSeries.constantCoeff f)) = g * S.fund.map (stretch Q)

structure IsCrystal [CharZero K] (S : Sys K ι) (Q : ℕ) (g : Matrix ι ι K⟦X⟧) : Prop extends IsFrobenius S Q g where
  apart : Apart S.q
  tame : S.Tame
  solvable : Solvable S

end PCurvatureTheory.Trace
