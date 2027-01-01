import Mathlib
import AnabelianGeometry.Foundations.Combinatorics.DigitPatterns.Reduction
import AnabelianGeometry.Foundations.Combinatorics.DigitSums.Defs

noncomputable section

namespace PadicSections
namespace G
namespace DigitBackgroundSet

open Finset KummerReductionSourceData

variable {K : Type} [Field K]

def fourierIntegerVector (X : Src K) (n ta : ℕ) (k : Fin X.t → ℤ) (w : Fin 3) : ℤ :=
  (qq X : ℤ) ^ ta * ∑ r : Fin X.t, k r * ((X.s r w n).val : ℤ)

theorem exists_eq_sum_fourierIntegerVector_digits_add_mul (X : Src K) (n ta : ℕ) (hn : 1 ≤ n) (hq : 2 ≤ qq X) (k : Fin X.t → ℤ)
    (d : ℕ → Fin 3 → ℕ) :
    ∃ z : ℤ, ∑ r : Fin X.t, k r * (qq X : ℤ) ^ ta * ((xa X n (aOf X n d) (Sum.inr r)).val : ℤ) =
      ∑ w : Fin 3, fourierIntegerVector X n ta k w * ∑ y ∈ range n, (d y w : ℤ) * (qq X : ℤ) ^ y +
        ((qq X ^ n - 1 : ℕ) : ℤ) * z := by
  set Q1 := qq X ^ n - 1
  have hQ1 : 1 ≤ Q1 := by
    have : qq X ≤ qq X ^ n := Nat.le_self_pow (by omega) _
    omega
  have : NeZero Q1 := ⟨by omega⟩
  have hr : ∀ r : Fin X.t, ((Q1 : ℕ) : ℤ) ∣ ((xa X n (aOf X n d) (Sum.inr r)).val : ℤ) -
      ∑ w : Fin 3, ((X.s r w n).val : ℤ) * ∑ y ∈ range n, (d y w : ℤ) * (qq X : ℤ) ^ y := by
    intro r
    rw [← ZMod.intCast_zmod_eq_zero_iff_dvd]
    push_cast
    simp only [xa, aOf, ZMod.natCast_zmod_val, sub_self]
  choose z hz using hr
  refine ⟨∑ r, k r * (qq X : ℤ) ^ ta * z r, ?_⟩
  have : ∀ r, ((xa X n (aOf X n d) (Sum.inr r)).val : ℤ) = ∑ w : Fin 3, ((X.s r w n).val : ℤ) *
      ∑ y ∈ range n, (d y w : ℤ) * (qq X : ℤ) ^ y + (Q1 : ℤ) * z r := fun r => by
    have := hz r; linarith
  simp_rw [this, fourierIntegerVector, mul_add, Finset.sum_add_distrib, Finset.mul_sum, Finset.sum_mul]
  congr 1
  · rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun w _ => ?_
    rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun y _ => Finset.sum_congr rfl fun r _ => ?_
    ring
  · refine Finset.sum_congr rfl fun r _ => ?_; ring

def fourTh (X : Src K) (n ta : ℕ) (k : Fin X.t → ℤ) (y : ℕ) (w : Fin 3) : ℝ :=
  (qq X : ℝ) ^ y * (fourierIntegerVector X n ta k w : ℝ) / ((qq X : ℝ) ^ n - 1)

theorem exists_phase_eq_sum_digit_mul_frequency_add_int (X : Src K) (n ta : ℕ) (hn : 1 ≤ n) (hq : 2 ≤ qq X) (k : Fin X.t → ℤ)
    (d : ℕ → Fin 3 → ℕ) :
    ∃ z : ℤ, ∑ r : Fin X.t, (k r : ℝ) * ((qq X : ℝ) ^ ta *
        ((xa X n (aOf X n d) (Sum.inr r)).val : ℝ) / ((qq X : ℝ) ^ n - 1)) =
      ∑ y ∈ range n, ∑ w : Fin 3, (d y w : ℝ) * fourTh X n ta k y w + z := by
  obtain ⟨z, hz⟩ := exists_eq_sum_fourierIntegerVector_digits_add_mul X n ta hn hq k d
  refine ⟨z, ?_⟩
  have hQ : (1 : ℝ) < (qq X : ℝ) ^ n := one_lt_pow₀ (by exact_mod_cast (by omega : 1 < qq X)) (by omega)
  have hQ0 : (qq X : ℝ) ^ n - 1 ≠ 0 := by linarith
  have hQc : ((qq X ^ n - 1 : ℕ) : ℝ) = (qq X : ℝ) ^ n - 1 := by
    have : 1 ≤ qq X ^ n := Nat.one_le_pow _ _ (by omega)
    push_cast [Nat.cast_sub this]; ring
  have h := congrArg (Int.cast : ℤ → ℝ) hz
  push_cast at h
  rw [hQc] at h
  have e1 : ∑ r : Fin X.t, (k r : ℝ) * ((qq X : ℝ) ^ ta *
        ((xa X n (aOf X n d) (Sum.inr r)).val : ℝ) / ((qq X : ℝ) ^ n - 1)) =
      (∑ r : Fin X.t, (k r : ℝ) * (qq X : ℝ) ^ ta * ((xa X n (aOf X n d) (Sum.inr r)).val : ℝ)) /
        ((qq X : ℝ) ^ n - 1) := by
    rw [Finset.sum_div]; refine Finset.sum_congr rfl fun r _ => ?_; ring
  rw [e1, h, add_div, mul_div_cancel_left₀ _ hQ0]
  congr 1
  rw [Finset.sum_div, Finset.sum_comm]
  refine Finset.sum_congr rfl fun w _ => ?_
  rw [Finset.mul_sum, Finset.sum_div]
  refine Finset.sum_congr rfl fun y _ => ?_
  unfold fourTh; ring

theorem bg_eq_image_backgroundLetters (q : ℕ) (hq : 1 ≤ q) :
    DigitNearestInteger.bg q = (backgroundLetters q).image (fun l : Fin 3 → ℕ => fun w => (l w : ℤ)) := by
  unfold DigitNearestInteger.bg backgroundLetters
  rw [Finset.biUnion_image]
  refine Finset.biUnion_congr rfl fun d _ => ?_
  simp only [Finset.image_insert, Finset.image_singleton]
  have hc : ((q - 1 : ℕ) : ℤ) = (q : ℤ) - 1 := by push_cast [Nat.cast_sub hq]; ring
  have e : ∀ a b c : ℕ, (fun w => ((![a, b, c] : Fin 3 → ℕ) w : ℤ)) = ![(a : ℤ), (b : ℤ), (c : ℤ)] := by
    intro a b c; funext w; fin_cases w <;> rfl
  rw [e, e, e, hc]; simp

end DigitBackgroundSet
end G
end PadicSections
