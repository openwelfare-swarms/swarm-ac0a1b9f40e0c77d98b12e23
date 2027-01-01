import Mathlib
import AnabelianGeometry.Foundations.Combinatorics.DigitFourier.Phase

noncomputable section

namespace PadicSections
namespace G
namespace DigitBackgroundSet

open Finset KummerReductionSourceData

variable {K : Type} [Field K]

theorem average_exp_backgroundLetters_eq (q : ℕ) (hq : 1 ≤ q) (θ : Fin 3 → ℝ) :
    ((Fintype.card ↥(backgroundLetters q) : ℂ))⁻¹ * ∑ l : ↥(backgroundLetters q),
      Complex.exp (2 * ↑Real.pi * Complex.I * ((∑ w, (l.1 w : ℝ) * θ w : ℝ) : ℂ)) = DigitNearestInteger.sh q θ := by
  have inj : Function.Injective (fun l : Fin 3 → ℕ => fun w => (l w : ℤ)) := by
    intro a b h; funext w; have := congrFun h w; simpa using this
  unfold DigitNearestInteger.sh
  rw [bg_eq_image_backgroundLetters q hq, Finset.card_image_of_injective _ inj, Finset.sum_image inj.injOn,
    Fintype.card_coe]
  congr 1
  rw [Finset.sum_coe_sort (backgroundLetters q) (fun l => Complex.exp (2 * ↑Real.pi * Complex.I *
    ((∑ w, (l w : ℝ) * θ w : ℝ) : ℂ)))]
  refine Finset.sum_congr rfl fun l _ => ?_
  push_cast; rfl

def fourierFactorAt (q : ℕ) (P : Finset ℕ) (g : ℕ → Fin 3 → ℕ) (θ : ℕ → Fin 3 → ℝ) (y : ℕ) (l : ↥(backgroundLetters q)) : ℂ :=
  Complex.exp (2 * ↑Real.pi * Complex.I *
    ((∑ w : Fin 3, ((if y ∈ P then g y w else l.1 w : ℕ) : ℝ) * θ y w : ℝ) : ℂ))

theorem exp_phase_eq_prod_fourierFactorAt (X : Src K) (hq : 2 ≤ qq X) (k : Fin X.t → ℤ) (i : ℕ) (P : Finset ℕ)
    (g : ℕ → Fin 3 → ℕ) (ta : ℕ) (h : FreeDigitWord (qq X) i) :
    Complex.exp (2 * Real.pi * Complex.I * ((∑ r : Fin X.t, (k r : ℝ) *
          ((qq X : ℝ) ^ ta * ((xa X i.factorial (aOf X i.factorial (dP P g h)) (Sum.inr r)).val : ℝ) /
            ((qq X : ℝ) ^ i.factorial - 1)) : ℝ) : ℂ)) =
      ∏ y : Fin i.factorial, fourierFactorAt (qq X) P g (fourTh X i.factorial ta k) y (h y) := by
  obtain ⟨z, hz⟩ := exists_phase_eq_sum_digit_mul_frequency_add_int X i.factorial ta (Nat.factorial_pos i) hq k (dP P g h)
  rw [hz]
  have hz1 : Complex.exp (2 * ↑Real.pi * Complex.I * (z : ℂ)) = 1 := by
    rw [show 2 * ↑Real.pi * Complex.I * (z : ℂ) = z * (2 * ↑Real.pi * Complex.I) by ring]
    exact Complex.exp_int_mul_two_pi_mul_I z
  push_cast
  rw [mul_add, Complex.exp_add, hz1, mul_one, Finset.mul_sum, Complex.exp_sum, Finset.prod_range]
  refine Finset.prod_congr rfl fun y _ => ?_
  unfold fourierFactorAt
  congr 1; congr 1; push_cast
  refine Finset.sum_congr rfl fun w _ => ?_
  have hy : (y : ℕ) % i.factorial = y := Nat.mod_eq_of_lt y.2
  simp only [dP, hy]
  split_ifs <;> rfl

theorem norm_character_sum_eq_prod_norm_letter_average (X : Src K) (hq : 2 ≤ qq X) (k : Fin X.t → ℤ) (i : ℕ) (P : Finset ℕ)
    (g : ℕ → Fin 3 → ℕ) (ta : ℕ) :
    ‖((Fintype.card (FreeDigitWord (qq X) i) : ℂ))⁻¹ * ∑ h : FreeDigitWord (qq X) i,
        Complex.exp (2 * Real.pi * Complex.I * ((∑ r : Fin X.t, (k r : ℝ) *
          ((qq X : ℝ) ^ ta * ((xa X i.factorial (aOf X i.factorial (dP P g h)) (Sum.inr r)).val : ℝ) /
            ((qq X : ℝ) ^ i.factorial - 1)) : ℝ) : ℂ))‖ =
      ∏ y ∈ (range i.factorial).filter (fun y => y ∉ P),
        ‖DigitNearestInteger.sh (qq X) (fourTh X i.factorial ta k y)‖ := by
  simp_rw [exp_phase_eq_prod_fourierFactorAt X hq k i P g ta]
  rw [← Fintype.prod_sum]
  have hc : Fintype.card (FreeDigitWord (qq X) i) = Fintype.card ↥(backgroundLetters (qq X)) ^ i.factorial := by
    simp [FreeDigitWord]
  have hp : ((Fintype.card ↥(backgroundLetters (qq X)) : ℂ) ^ i.factorial)⁻¹ =
      ∏ _y : Fin i.factorial, ((Fintype.card ↥(backgroundLetters (qq X)) : ℂ))⁻¹ := by
    rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin, inv_pow]
  rw [hc, Nat.cast_pow, hp, ← Finset.prod_mul_distrib, norm_prod,
    ← Finset.prod_range (fun y => ‖((Fintype.card ↥(backgroundLetters (qq X)) : ℂ))⁻¹ *
      ∑ l : ↥(backgroundLetters (qq X)), fourierFactorAt (qq X) P g (fourTh X i.factorial ta k) y l‖), Finset.prod_filter]
  refine Finset.prod_congr rfl fun y _ => ?_
  have hne : (Fintype.card ↥(backgroundLetters (qq X)) : ℂ) ≠ 0 := by
    have : 0 < Fintype.card ↥(backgroundLetters (qq X)) := by
      rw [Fintype.card_pos_iff]
      refine ⟨⟨![0, 0, qq X - 1], ?_⟩⟩
      unfold backgroundLetters; simp only [Finset.mem_biUnion, Finset.mem_range]
      exact ⟨0, by omega, by simp⟩
    exact_mod_cast this.ne'
  split_ifs with hy
  · unfold fourierFactorAt
    simp only [if_pos hy, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    rw [← mul_assoc, inv_mul_cancel₀ hne, one_mul]
    rw [show ∀ s : ℝ, 2 * ↑Real.pi * Complex.I * (s : ℂ) = ((2 * Real.pi * s : ℝ) : ℂ) * Complex.I by
      intro s; push_cast; ring]
    exact Complex.norm_exp_ofReal_mul_I _
  · unfold fourierFactorAt
    simp only [if_neg hy]
    rw [average_exp_backgroundLetters_eq (qq X) (by omega)]

end DigitBackgroundSet
end G
end PadicSections
