import Mathlib
import AnabelianGeometry.Foundations.Assembly.KummerReduction.Statements

noncomputable section

namespace PadicSections
namespace G
namespace DigitBackgroundSet

open Finset KummerReductionSourceData

variable {K : Type} [Field K]

def InBackground (q : ℕ) (l : Fin 3 → ℕ) : Prop :=
  l 0 < q ∧ ((l 1 = 0 ∧ l 2 = q - 1) ∨ (l 1 = q - 1 ∧ l 2 = 0) ∨ (l 1 = q - 1 ∧ l 2 = q - 1))

def aOf (X : Src K) (n : ℕ) (d : ℕ → Fin 3 → ℕ) : Fin 3 → ZMod (qq X ^ n - 1) :=
  fun w => ∑ i ∈ range n, ((d i w : ℕ) : ZMod (qq X ^ n - 1)) * (qq X : ZMod (qq X ^ n - 1)) ^ i

def uL (X : Src K) (n : ℕ) (d : ℕ → Fin 3 → ℕ) (i : ℕ) : Idx X.J X.t → ℕ :=
  fun idx => (xa X n (aOf X n d) idx).val / qq X ^ (i % n) % qq X

def prj {J t : ℕ} (j : Fin J) (l : Idx J t → ℕ) : Fin 3 → ℕ := fun w => l (Sum.inl (j, w))

def arc (n st len : ℕ) : Finset ℕ := (range len).image fun x => (st + x) % n

def D6 : Prop :=
  ∀ (p : ℕ) (X : Src K), SrcAx p X → 2 < qq X → Far X → Ind X →
  ∀ (wep : List (Idx X.J X.t → ℕ)) (wj : Fin X.J → List (Idx X.J X.t → ℕ)) (f1 f2 : List (Fin 3 → ℕ))
    (n₀ b₀ : ℕ) (Bad : ∀ n : ℕ, Finset (Fin 3 → ZMod (qq X ^ n - 1))),
    wep ≠ [] → (∀ j, wj j ≠ []) →
    (∀ l ∈ wep, ∀ idx, l idx < qq X) → (∀ j, ∀ l ∈ wj j, ∀ idx, l idx < qq X) →
    (∀ l ∈ f1, ∀ w, l w < qq X) → (∀ l ∈ f2, ∀ w, l w < qq X) →
    (∀ j, ∀ l ∈ wj j, ∀ j', j' ≠ j → InBackground (qq X) (prj j' l)) →
    (∀ n, (Bad n).card ≤ b₀) →
  ∃ N : ℕ, 1 ≤ N ∧
    let blk : List (Fin 3 → ℕ) :=
      f1 ++ (List.finRange X.J).flatMap (fun j => (List.replicate N ((wj j).map (prj j))).flatten) ++ f2
    let off : Fin X.J → ℕ := fun j =>
      f1.length + N * ∑ j' : Fin X.J, if j' < j then (wj j').length else 0
    ∃ (i : ℕ) (d : ℕ → Fin 3 → ℕ) (ta : ℕ) (c : Fin X.J → ℕ),
      let n := i.factorial
      let L := wep.length
      n₀ ≤ n ∧ aOf X n d ∉ Bad n ∧ aOf X n d 1 ≠ 0 ∧ aOf X n d 2 ≠ 0 ∧
      (∀ x w, d x w < qq X) ∧ (∀ x, d (x % n) = d x) ∧
      (∀ j, ∀ x (hx : x < L), d ((n - (X.la j n).val + x) % n) = prj j (wep.get ⟨x, hx⟩)) ∧
      (∀ x (hx : x < blk.length), d ((ta + x) % n) = blk.get ⟨x, hx⟩) ∧
      (∀ x, x < n → (∀ j, x ∉ arc n (n - (X.la j n).val) L) → x ∉ arc n ta blk.length →
        InBackground (qq X) (d x)) ∧
      (∀ x (hx : x < L), uL X n d x = wep.get ⟨x, hx⟩) ∧
      (∀ j, c j < N ∧ ∀ x (hx : x < (wj j).length),
        uL X n d (ta + (X.la j n).val + off j + c j * (wj j).length + x) = (wj j).get ⟨x, hx⟩) ∧
      L ≤ n ∧ (∀ j, (ta + (X.la j n).val) % n + blk.length ≤ n) ∧
      (∀ j, Disjoint (arc n 0 L) (arc n (ta + (X.la j n).val) blk.length)) ∧
      (∀ j j', j ≠ j' → Disjoint (arc n (ta + (X.la j n).val) blk.length)
        (arc n (ta + (X.la j' n).val) blk.length)) ∧
      (∀ j j', j ≠ j' → Disjoint (arc n (n - (X.la j n).val) L) (arc n (n - (X.la j' n).val) L)) ∧
      (∀ j, Disjoint (arc n (n - (X.la j n).val) L) (arc n ta blk.length))

end DigitBackgroundSet
end G
end PadicSections
