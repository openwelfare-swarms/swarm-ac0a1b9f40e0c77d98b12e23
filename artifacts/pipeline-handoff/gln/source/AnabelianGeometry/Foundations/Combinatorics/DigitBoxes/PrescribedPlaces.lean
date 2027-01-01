import Mathlib
import AnabelianGeometry.Foundations.Combinatorics.DigitPatterns.Reduction
import AnabelianGeometry.Foundations.Combinatorics.DigitPatterns.Rotation

noncomputable section

namespace PadicSections
namespace G
namespace PrescribedArcLengths

open Finset KummerReductionSourceData PadicSections.G.DigitBackgroundSet

variable {K : Type} [Field K]

theorem card_backgroundLetters (q : ℕ) (hq : 2 ≤ q) : (backgroundLetters q).card = 3 * q := by
  unfold backgroundLetters
  rw [card_biUnion]
  · have : ∀ d ∈ range q, ({![d, 0, q - 1], ![d, q - 1, 0], ![d, q - 1, q - 1]} : Finset (Fin 3 → ℕ)).card = 3 := by
      intro d _
      rw [card_insert_of_notMem, card_insert_of_notMem, card_singleton]
      · simp [funext_iff, Fin.forall_fin_succ]; omega
      · simp [funext_iff, Fin.forall_fin_succ]; omega
    rw [sum_congr rfl this]; simp [mul_comm]
  · intro d1 _ d2 _ hne
    simp only [Function.onFun]
    rw [Finset.disjoint_left]
    intro a ha hb
    have h1 : a 0 = d1 := by
      simp only [mem_insert, mem_singleton] at ha; rcases ha with rfl | rfl | rfl <;> rfl
    have h2 : a 0 = d2 := by
      simp only [mem_insert, mem_singleton] at hb; rcases hb with rfl | rfl | rfl <;> rfl
    exact hne (h1.symm.trans h2)

theorem mem_backgroundLetters_of_inBackground (q : ℕ) (l : Fin 3 → ℕ) (h : InBackground q l) : l ∈ backgroundLetters q := by
  unfold backgroundLetters
  rw [mem_biUnion]
  refine ⟨l 0, mem_range.2 h.1, ?_⟩
  simp only [mem_insert, mem_singleton]
  rcases h.2 with ⟨a, b⟩ | ⟨a, b⟩ | ⟨a, b⟩
  · left; funext i; fin_cases i <;> simp [a, b]
  · right; left; funext i; fin_cases i <;> simp [a, b]
  · right; right; funext i; fin_cases i <;> simp [a, b]

end PrescribedArcLengths
end G
end PadicSections

namespace PadicSections
namespace G
namespace PrescribedArcLengths

open Finset KummerReductionSourceData PadicSections.G.DigitBackgroundSet

variable {K : Type} [Field K]

theorem prescribedValue_mod₂ (n : ℕ) (arcs : List (ℕ × List (Fin 3 → ℕ))) (y : ℕ) : pv n arcs (y % n) = pv n arcs y := by
  simp [pv, Nat.mod_mod]

theorem prescribedValue_cons_isSome (n : ℕ) (a : ℕ × List (Fin 3 → ℕ)) (as : List (ℕ × List (Fin 3 → ℕ))) (y : ℕ) :
    (pv n (a :: as) y).isSome = (decide ((y % n + n - a.1 % n) % n < a.2.length) || (pv n as y).isSome) := by
  unfold pv
  rw [List.find?_cons]
  by_cases h : (y % n + n - a.1 % n) % n < a.2.length <;> simp [h]

theorem mem_arc_of (n s len y : ℕ) (hn : 0 < n) (h : (y % n + n - s % n) % n < len) : y % n ∈ arc n s len := by
  unfold arc
  rw [mem_image]
  refine ⟨(y % n + n - s % n) % n, mem_range.2 h, ?_⟩
  have := PadicSections.G.DigitBackgroundSet.add_sub_mod_add_mod_cancel (y % n) (s % n) n (Nat.mod_lt _ hn) (Nat.mod_lt _ hn)
  rw [add_comm, Nat.add_mod, Nat.mod_mod]
  rw [Nat.add_mod] at this
  simpa [Nat.mod_mod] using this

def PrescribedPlaces (n : ℕ) (arcs : List (ℕ × List (Fin 3 → ℕ))) : Finset ℕ :=
  (range n).filter (fun y => (pv n arcs y).isSome)

theorem arc_card (n s len : ℕ) : (arc n s len).card ≤ len := by
  unfold arc; exact card_image_le.trans (by simp)

theorem card_prescribedPlaces_le (n : ℕ) (hn : 0 < n) (arcs : List (ℕ × List (Fin 3 → ℕ))) :
    (PrescribedPlaces n arcs).card ≤ (arcs.map (fun a => a.2.length)).sum := by
  induction arcs with
  | nil => simp [PrescribedPlaces, pv]
  | cons a as ih =>
    have hsub : PrescribedPlaces n (a :: as) ⊆ arc n a.1 a.2.length ∪ PrescribedPlaces n as := by
      intro y hy
      simp only [PrescribedPlaces, mem_filter, mem_range] at hy
      rw [prescribedValue_cons_isSome] at hy
      rw [mem_union]
      by_cases h : (y % n + n - a.1 % n) % n < a.2.length
      · left
        have := mem_arc_of n a.1 a.2.length y hn h
        rwa [Nat.mod_eq_of_lt hy.1] at this
      · right
        simp only [PrescribedPlaces, mem_filter, mem_range]
        refine ⟨hy.1, ?_⟩
        simpa [h] using hy.2
    calc (PrescribedPlaces n (a :: as)).card ≤ (arc n a.1 a.2.length ∪ PrescribedPlaces n as).card := card_le_card hsub
      _ ≤ (arc n a.1 a.2.length).card + (PrescribedPlaces n as).card := card_union_le _ _
      _ ≤ a.2.length + (as.map (fun a => a.2.length)).sum := Nat.add_le_add (arc_card _ _ _) ih
      _ = _ := by simp

theorem exists_arc_of_prescribedValue_isSome (n : ℕ) (hn : 0 < n) (arcs : List (ℕ × List (Fin 3 → ℕ))) (y : ℕ)
    (h : (pv n arcs y).isSome) : ∃ a ∈ arcs, y % n ∈ arc n a.1 a.2.length := by
  induction arcs with
  | nil => simp [pv] at h
  | cons a as ih =>
    rw [prescribedValue_cons_isSome] at h
    by_cases h1 : (y % n + n - a.1 % n) % n < a.2.length
    · exact ⟨a, List.mem_cons_self, mem_arc_of n a.1 a.2.length y hn h1⟩
    · have h2 : (pv n as y).isSome := by simpa [h1] using h
      obtain ⟨b, hb, hb2⟩ := ih h2
      exact ⟨b, List.mem_cons_of_mem _ hb, hb2⟩

theorem dW_eq_dP_prescribedPlaces (X : Src K) (wep : List (Idx X.J X.t → ℕ)) (blk : List (Fin 3 → ℕ)) (i ta : ℕ)
    (h : FreeDigitWord (qq X) i) :
    dW X wep blk i ta h = dP (PrescribedPlaces i.factorial (arcsOf X wep blk i.factorial ta))
      (fun y => (pv i.factorial (arcsOf X wep blk i.factorial ta) y).getD 0) h := by
  funext y
  unfold dW dP
  have hm := prescribedValue_mod₂ i.factorial (arcsOf X wep blk i.factorial ta) y
  have hlt : y % i.factorial < i.factorial := Nat.mod_lt _ (Nat.factorial_pos i)
  cases hp : pv i.factorial (arcsOf X wep blk i.factorial ta) y with
  | none =>
    rw [hp] at hm
    simp [PrescribedPlaces, hm]
  | some l =>
    rw [hp] at hm
    simp [PrescribedPlaces, hm, hlt]

theorem arcs_sum (X : Src K) (wep : List (Idx X.J X.t → ℕ)) (blk : List (Fin 3 → ℕ)) (n ta : ℕ) :
    ((arcsOf X wep blk n ta).map (fun a => a.2.length)).sum = X.J * wep.length + blk.length := by
  simp [arcsOf, Function.comp_def]

end PrescribedArcLengths
end G
end PadicSections
