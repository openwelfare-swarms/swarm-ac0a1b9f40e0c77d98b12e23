import Mathlib
import AnabelianGeometry.Foundations.Combinatorics.DigitPatterns.ReadingStatement

noncomputable section

namespace PadicSections
namespace G
namespace DigitBackgroundSet

open Finset KummerReductionSourceData

variable {K : Type} [Field K]

def backgroundLetters (q : ℕ) : Finset (Fin 3 → ℕ) :=
  (range q).biUnion fun d => {![d, 0, q - 1], ![d, q - 1, 0], ![d, q - 1, q - 1]}

abbrev FreeDigitWord (q i : ℕ) : Type := Fin i.factorial → ↥(backgroundLetters q)

def pv (n : ℕ) (arcs : List (ℕ × List (Fin 3 → ℕ))) (y : ℕ) : Option (Fin 3 → ℕ) :=
  (arcs.find? fun a => decide ((y % n + n - a.1 % n) % n < a.2.length)).map
    fun a => a.2.getD ((y % n + n - a.1 % n) % n) (fun _ => 0)

def blkOf (X : Src K) (wj : Fin X.J → List (Idx X.J X.t → ℕ)) (f1 f2 : List (Fin 3 → ℕ)) (N : ℕ) :
    List (Fin 3 → ℕ) :=
  f1 ++ (List.finRange X.J).flatMap (fun j => (List.replicate N ((wj j).map (prj j))).flatten) ++ f2

def offOf (X : Src K) (wj : Fin X.J → List (Idx X.J X.t → ℕ)) (f1 : List (Fin 3 → ℕ)) (N : ℕ)
    (j : Fin X.J) : ℕ :=
  f1.length + N * ∑ j' : Fin X.J, if j' < j then (wj j').length else 0

def arcsOf (X : Src K) (wep : List (Idx X.J X.t → ℕ)) (blk : List (Fin 3 → ℕ)) (n ta : ℕ) :
    List (ℕ × List (Fin 3 → ℕ)) :=
  (List.finRange X.J).map (fun j => (n - (X.la j n).val, wep.map (prj j))) ++ [(ta, blk)]

def dW (X : Src K) (wep : List (Idx X.J X.t → ℕ)) (blk : List (Fin 3 → ℕ)) (i ta : ℕ)
    (h : FreeDigitWord (qq X) i) : ℕ → Fin 3 → ℕ := fun y =>
  match pv i.factorial (arcsOf X wep blk i.factorial ta) y with
  | some l => l
  | none => (h ⟨y % i.factorial, Nat.mod_lt _ (Nat.factorial_pos i)⟩).1

open Classical in
def frac {q i : ℕ} (P : FreeDigitWord q i → Prop) : ℝ :=
  ((univ.filter P).card : ℝ) / (Fintype.card (FreeDigitWord q i) : ℝ)

def PositionsAdmissible (X : Src K) (L B n ta : ℕ) : Prop :=
  L ≤ n ∧ B ≤ n ∧ (∀ j, (ta + (X.la j n).val) % n + B ≤ n) ∧
  (∀ j, Disjoint (arc n 0 L) (arc n (ta + (X.la j n).val) B)) ∧
  (∀ j j', j ≠ j' → Disjoint (arc n (ta + (X.la j n).val) B) (arc n (ta + (X.la j' n).val) B)) ∧
  (∀ j j', j ≠ j' → Disjoint (arc n (n - (X.la j n).val) L) (arc n (n - (X.la j' n).val) L)) ∧
  (∀ j, Disjoint (arc n (n - (X.la j n).val) L) (arc n ta B)) ∧
  (∀ j j', j ≠ j' → ∀ j'', Disjoint (arc n (ta + (X.la j' n).val + n - (X.la j n).val) B)
    (arc n (n - (X.la j'' n).val) L)) ∧
  (∀ j j', j ≠ j' → Disjoint (arc n (ta + (X.la j' n).val + n - (X.la j n).val) B) (arc n ta B)) ∧
  (∀ j' j1 j2, j1 ≠ j' → j2 ≠ j' → j1 ≠ j2 →
    Disjoint (arc n (ta + (X.la j' n).val + n - (X.la j1 n).val) B)
      (arc n (ta + (X.la j' n).val + n - (X.la j2 n).val) B))

def et (X : Src K) (len : ℕ) : ℝ :=
  ((((3 * qq X) ^ (X.J - 1) * qq X ^ X.t : ℕ) : ℝ)⁻¹) ^ len

def CopyOccurs (X : Src K) (wj : Fin X.J → List (Idx X.J X.t → ℕ)) (off : Fin X.J → ℕ) (n ta : ℕ)
    (d : ℕ → Fin 3 → ℕ) (j : Fin X.J) (c : ℕ) : Prop :=
  ∀ x (hx : x < (wj j).length),
    let pos := ta + (X.la j n).val + off j + c * (wj j).length + x
    (∀ r : Fin X.t, uL X n d pos (Sum.inr r) = (wj j).get ⟨x, hx⟩ (Sum.inr r)) ∧
    ∀ j', j' ≠ j → d ((pos + n - (X.la j' n).val) % n) = prj j' ((wj j).get ⟨x, hx⟩)

end DigitBackgroundSet
end G
end PadicSections

namespace PadicSections
namespace G
namespace DigitBackgroundSet

open Finset KummerReductionSourceData

variable {K : Type} [Field K]

def Pos : Prop :=
  ∀ (p : ℕ) (X : Src K), SrcAx p X → Far X → ∀ L B n₀ : ℕ, ∃ i0 : ℕ, ∀ i, i0 ≤ i →
    n₀ ≤ i.factorial ∧ ∃ ta : ℕ, PositionsAdmissible X L B i.factorial ta

def Rot : Prop :=
  ∀ (X : Src K), 2 ≤ qq X → ∀ (n : ℕ), 1 ≤ n → ∀ d : ℕ → Fin 3 → ℕ,
    (∀ x w, d x w < qq X) → (∀ x, d (x % n) = d x) → (∀ w, aOf X n d w ≠ 0) →
    (∀ w, (aOf X n d w).val = ∑ i ∈ range n, d i w * qq X ^ i) ∧
    ∀ j x, prj j (uL X n d x) = d ((x + n - (X.la j n).val) % n)

def dP {q i : ℕ} (P : Finset ℕ) (g : ℕ → Fin 3 → ℕ) (h : FreeDigitWord q i) : ℕ → Fin 3 → ℕ := fun y =>
  if y % i.factorial ∈ P then g (y % i.factorial)
  else (h ⟨y % i.factorial, Nat.mod_lt _ (Nat.factorial_pos i)⟩).1

def Four : Prop :=
  ∀ (p : ℕ) (X : Src K), SrcAx p X → 2 < qq X → Ind X →
  ∀ (b : ℕ) (k : Fin X.t → ℤ), k ≠ 0 → ∀ ε : ℝ, 0 < ε → ∃ i0 : ℕ, ∀ i, i0 ≤ i →
    ∀ (P : Finset ℕ), P.card ≤ b → ∀ (g : ℕ → Fin 3 → ℕ) (ta : ℕ),
      ‖((Fintype.card (FreeDigitWord (qq X) i) : ℂ))⁻¹ * ∑ h : FreeDigitWord (qq X) i,
        Complex.exp (2 * Real.pi * Complex.I * ((∑ r : Fin X.t, (k r : ℝ) *
          ((qq X : ℝ) ^ ta * ((xa X i.factorial (aOf X i.factorial (dP P g h)) (Sum.inr r)).val : ℝ) /
            ((qq X : ℝ) ^ i.factorial - 1)) : ℝ) : ℂ))‖ ≤ ε

def DigitPatternEstimates : Prop :=
  ∀ (p : ℕ) (X : Src K), SrcAx p X → 2 < qq X → Far X → Ind X →
  ∀ (wep : List (Idx X.J X.t → ℕ)) (wj : Fin X.J → List (Idx X.J X.t → ℕ)) (f1 f2 : List (Fin 3 → ℕ)),
    wep ≠ [] → (∀ j, wj j ≠ []) →
    (∀ l ∈ wep, ∀ idx, l idx < qq X) → (∀ j, ∀ l ∈ wj j, ∀ idx, l idx < qq X) →
    (∀ l ∈ f1, ∀ w, l w < qq X) → (∀ l ∈ f2, ∀ w, l w < qq X) →
    (∀ j, ∀ l ∈ wj j, ∀ j', j' ≠ j → InBackground (qq X) (prj j' l)) →
  ∀ N : ℕ, 1 ≤ N → ∀ ε : ℝ, 0 < ε → ∃ i0 : ℕ, ∀ i, i0 ≤ i → ∀ ta : ℕ,
    PositionsAdmissible X wep.length (blkOf X wj f1 f2 N).length i.factorial ta →
    ((qq X : ℝ) ^ (X.t * wep.length))⁻¹ - ε ≤
      frac (q := qq X) (i := i) (fun h => ∀ x (hx : x < wep.length), ∀ r : Fin X.t,
        uL X i.factorial (dW X wep (blkOf X wj f1 f2 N) i ta h) x (Sum.inr r) =
          wep.get ⟨x, hx⟩ (Sum.inr r)) ∧
    ∀ j : Fin X.J, frac (q := qq X) (i := i) (fun h => ¬ ∃ c < N,
        CopyOccurs X wj (offOf X wj f1 N) i.factorial ta (dW X wep (blkOf X wj f1 f2 N) i ta h) j c) ≤
      (1 - et X (wj j).length) ^ N + ε

def Box : Prop := Four (K := K) → DigitPatternEstimates (K := K)

def Un : Prop := Pos (K := K) → Rot (K := K) → DigitPatternEstimates (K := K) → D6b (K := K)

theorem d6b_of_cut (hP : Pos (K := K)) (hR : Rot (K := K)) (hF : Four (K := K)) (hB : Box (K := K))
    (hU : Un (K := K)) : D6b (K := K) :=
  hU hP hR (hB hF)

end DigitBackgroundSet
end G
end PadicSections
