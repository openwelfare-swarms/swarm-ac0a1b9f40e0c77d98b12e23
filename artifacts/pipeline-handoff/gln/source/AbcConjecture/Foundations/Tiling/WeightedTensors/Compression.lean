module

public import AbcConjecture.Foundations.Tiling.WeightedTensors.Products

@[expose] public section

open Finset
noncomputable section
namespace AbcFoundations.Tiling.WeightedValue
open WeightedPlacedTensor

section active
variable {ι : Type} {L : ι → Type} {X : ∀ i, L i → Type} [∀ i, Fintype (L i)] [∀ i, DecidableEq (L i)]
  [∀ i l, Fintype (X i l)] {i : ι} {T : (∀ l, X i l) → ℚ} {z : ∀ p : Σ i, L i, Option (X p.1 p.2)}

theorem active_eq {x : ∀ l, X i l} (h0 : ∀ j l, j ≠ i → z ⟨j, l⟩ = none) (h : ∀ l, z ⟨i, l⟩ = some (x l)) :
    active i T z = T x := by
  rw [active, ite_eq_left h0, sum_eq_single x (fun x' _ hx' => ite_eq_right fun h' => hx' ?_) (by simp),
    ite_eq_left h]
  exact funext fun l => Option.some_injective _ ((h' l).symm.trans (h l))

theorem ne_none_iff_of_active (h : active i T z ≠ 0) (p : Σ i, L i) : z p ≠ none ↔ i = p.1 := by
  classical
  obtain ⟨h0, h1⟩ := ite_ne_right_iff.1 h
  obtain ⟨x, -, hx⟩ := exists_ne_zero_of_sum_ne_zero h1
  obtain ⟨j, l⟩ := p
  refine ⟨fun hz => by_contra fun hj => hz (h0 j l (Ne.symm hj)), ?_⟩
  rintro rfl
  rw [(ite_ne_right_iff.1 hx).1 l]
  exact Option.some_ne_none _
end active

section compress
variable {A : Type} {n k : ℕ}

def Comp (P : Finset (Fin n)) (h : #P = k) (η : Fin n → Option A) (ξ : Fin k → A) : Prop :=
  (∀ i ∉ P, η i = none) ∧ ∀ j, η (P.orderEmbOfFin h j) = some (ξ j)

variable {P : Finset (Fin n)} {h : #P = k} {η η' : Fin n → Option A} {ξ ξ' : Fin k → A}

theorem exists_orderEmb (h : #P = k) {i : Fin n} (hi : i ∈ P) : ∃ j, P.orderEmbOfFin h j = i :=
  (P.range_orderEmbOfFin h).ge hi

theorem Comp.ne_none_iff (hc : Comp P h η ξ) (i : Fin n) : η i ≠ none ↔ i ∈ P := by
  refine ⟨fun hi => by_contra fun hP => hi (hc.1 i hP), fun hi => ?_⟩
  obtain ⟨j, rfl⟩ := exists_orderEmb h hi
  rw [hc.2]
  exact Option.some_ne_none _

theorem Comp.left_unique (hc : Comp P h η ξ) (hc' : Comp P h η' ξ) : η = η' := by
  funext i
  by_cases hi : i ∈ P
  · obtain ⟨j, rfl⟩ := exists_orderEmb h hi
    rw [hc.2, hc'.2]
  · rw [hc.1 i hi, hc'.1 i hi]

theorem Comp.right_unique (hc : Comp P h η ξ) (hc' : Comp P h η ξ') : ξ = ξ' :=
  funext fun j => Option.some_injective _ ((hc.2 j).symm.trans (hc'.2 j))

theorem exists_comp_left (h : #P = k) (ξ : Fin k → A) : ∃ η, Comp P h η ξ :=
  ⟨Function.extend (P.orderEmbOfFin h) (fun j => some (ξ j)) fun _ => none,
    fun _ hi => Function.extend_apply' _ _ _ fun ⟨j, hj⟩ => hi (hj ▸ P.orderEmbOfFin_mem h j),
    (P.orderEmbOfFin h).injective.extend_apply _ _⟩

theorem exists_comp_right (h : #P = k) (hη : ∀ i, η i ≠ none ↔ i ∈ P) : ∃ ξ, Comp P h η ξ := by
  choose ξ hξ using fun j => Option.ne_none_iff_exists'.1 ((hη _).2 (P.orderEmbOfFin_mem h j))
  exact ⟨ξ, fun i hi => not_not.1 fun h' => hi ((hη i).1 h'), hξ⟩

@[to_additive] theorem prod_orderEmb {R : Type} [CommMonoid R] (h : #P = k) (g : Fin n → R) :
    ∏ i ∈ P, g i = ∏ j, g (P.orderEmbOfFin h j) := by
  conv_lhs => rw [← P.map_orderEmbOfFin_univ h]
  exact prod_map ..

theorem Comp.sum_eq (hc : Comp P h η ξ) (w : A → ℝ) : ∑ i, (η i).elim 0 w = ∑ j, w (ξ j) := by
  rw [← sum_subset (subset_univ P) fun i _ hi => by rw [hc.1 i hi, Option.elim_none], sum_orderEmb h]
  exact sum_congr rfl fun j _ => by rw [hc.2, Option.elim_some]
end compress

variable {M : Type} [Fintype M] {n : ℕ} (Y : M → WeightedPlacedTensor)

open Classical in
def fib (ω : Fin n → M) (m : M) : Finset (Fin n) := {i | ω i = m}

omit [Fintype M] in
theorem mem_fib {ω : Fin n → M} {m : M} {i : Fin n} : i ∈ fib ω m ↔ ω i = m := by simp [fib]

variable {ω : Fin n → M} {k : M → ℕ} (h : ∀ m, #(fib ω m) = k m)
  {η : ∀ p : Σ m, (Y m).V, Fin n → Option ((Y p.1).X p.2)} {ξ : ∀ p : Σ m, (Y m).V, Fin (k p.1) → (Y p.1).X p.2}
  (hc : ∀ p, Comp (fib ω p.1) (h p.1) (η p) (ξ p))
include hc

theorem prod_active : ∏ i, active (X := fun m => (Y m).X) (ω i) (Y (ω i)).T (fun p => η p i) =
    (pi fun m => pow (Y m) (k m)).T ξ := by
  classical
  rw [← prod_fiberwise univ ω]
  refine prod_congr rfl fun m _ => ?_
  refine (prod_orderEmb (h m) _).trans (prod_congr rfl fun j _ => ?_)
  have hj : ω ((fib ω m).orderEmbOfFin (h m) j) = m := mem_fib.1 (orderEmbOfFin_mem ..)
  rw [hj]
  exact active_eq (fun m' l hm' => (hc ⟨m', l⟩).1 _ fun hi => hm' ((mem_fib.1 hi).symm.trans hj))
    fun l => (hc ⟨m, l⟩).2 j

theorem sum_active : ∑ i, ((Y (ω i)).w0 + ∑ p : Σ m, (Y m).V, (η p i).elim 0 ((Y p.1).wt p.2)) =
    (pi fun m => pow (Y m) (k m)).tot ξ := by
  rw [sum_add_distrib, sum_comm, sum_eq_sum_cnt (fun m => m) ω fun m => (Y m).w0, add_comm]
  exact congrArg₂ (· + ·) (sum_congr rfl fun p _ => (hc p).sum_eq _)
    (sum_congr rfl fun m _ => (mul_comm ..).trans (congrArg (fun r : ℕ => r * (Y m).w0) (h m)))

end AbcFoundations.Tiling.WeightedValue
