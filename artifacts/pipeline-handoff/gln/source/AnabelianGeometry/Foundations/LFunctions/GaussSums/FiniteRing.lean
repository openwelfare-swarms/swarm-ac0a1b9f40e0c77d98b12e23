import Mathlib

noncomputable section
open scoped Classical

namespace PadicSections
namespace G
namespace FunctionFieldLFunctionRoots₂

theorem sum_addChar_mul_eq_ite {R Ω : Type} [CommRing R] [Fintype R] [Field Ω] (ψ : AddChar R Ω)
    (hψ : ∀ c : R, c ≠ 0 → ∃ b, ψ (b * c) ≠ 1) (c : R) :
    ∑ y : R, ψ (c * y) = if c = 0 then (Fintype.card R : Ω) else 0 := by
  split_ifs with hc
  · simp [hc]
  · obtain ⟨b, hb⟩ := hψ c hc
    have h1 : ∑ y : R, ψ (c * (y + b)) = ∑ y : R, ψ (c * y) :=
      Fintype.sum_equiv (Equiv.addRight b) _ _ (fun y => rfl)
    have h2 : ∀ y, ψ (c * (y + b)) = ψ (c * y) * ψ (b * c) := fun y => by
      rw [mul_add, AddChar.map_add_eq_mul, mul_comm c b]
    simp only [h2, ← Finset.sum_mul] at h1
    have h3 : (∑ y : R, ψ (c * y)) * (ψ (b * c) - 1) = 0 := by rw [mul_sub, h1, mul_one, sub_self]
    rcases mul_eq_zero.1 h3 with h | h
    · exact h
    · exact absurd (sub_eq_zero.1 h) hb

theorem sum_units_eq_sum_filter_isUnit {R Ω : Type} [CommRing R] [Fintype R] [AddCommMonoid Ω] (g : R → Ω) :
    ∑ u : Rˣ, g u = ∑ y ∈ Finset.univ.filter (fun y : R => IsUnit y), g y := by
  refine Finset.sum_bij (fun u _ => (u : R)) (fun u _ => by simp) (fun a _ b _ h => Units.ext h)
    (fun y hy => ?_) (fun u _ => rfl)
  obtain ⟨u, rfl⟩ := (Finset.mem_filter.1 hy).2
  exact ⟨u, Finset.mem_univ _, rfl⟩

theorem sum_char_mul_addChar_eq_zero_of_mul_eq {R Ω : Type} [CommRing R] [Fintype R] [Field Ω] (ψ : AddChar R Ω) (χ : Rˣ →* Ωˣ)
    (y : R) (h : Rˣ) (hh : χ h ≠ 1) (hy : y * h = y) :
    ∑ t : Rˣ, (χ t : Ω) * ψ (t * y) = 0 := by
  have h1 : ∑ t : Rˣ, (χ (t * h) : Ω) * ψ ((t * h : Rˣ) * y) = ∑ t : Rˣ, (χ t : Ω) * ψ (t * y) :=
    Fintype.sum_equiv (Equiv.mulRight h) _ _ (fun t => rfl)
  have h2 : ∀ t : Rˣ, (χ (t * h) : Ω) * ψ ((t * h : Rˣ) * y) = (χ t : Ω) * ψ (t * y) * (χ h : Ω) := by
    intro t
    rw [map_mul, Units.val_mul, Units.val_mul, mul_assoc (t : R), mul_comm (h : R) y, hy]
    ring
  simp only [h2, ← Finset.sum_mul] at h1
  have hh' : (χ h : Ω) ≠ 1 := fun e => hh (Units.ext e)
  have h3 : (∑ t : Rˣ, (χ t : Ω) * ψ (t * y)) * ((χ h : Ω) - 1) = 0 := by rw [mul_sub, h1, mul_one, sub_self]
  rcases mul_eq_zero.1 h3 with e | e
  · exact e
  · exact absurd (sub_eq_zero.1 e) hh'


theorem gaussSum_mul_gaussSum_inv_eq_card {R Ω : Type} [CommRing R] [Fintype R] [Field Ω] (ψ : AddChar R Ω) (χ : Rˣ →* Ωˣ)
    (hψ : ∀ c : R, c ≠ 0 → ∃ b, ψ (b * c) ≠ 1)
    (hχ : ∀ y : R, ¬ IsUnit y → ∃ h : Rˣ, χ h ≠ 1 ∧ y * h = y)
    (hm : χ (-1) = 1) :
    (∑ u : Rˣ, (χ u : Ω) * ψ u) * (∑ u : Rˣ, (χ⁻¹ u : Ω) * ψ u) = Fintype.card R := by
  rw [Finset.sum_mul_sum]
  have step1 : ∀ w : Rˣ, ∑ u : Rˣ, (χ u : Ω) * ψ u * ((χ⁻¹ w : Ω) * ψ w) =
      ∑ t : Rˣ, (χ t : Ω) * ψ (((t : R) + 1) * w) := by
    intro w
    refine (Fintype.sum_equiv (Equiv.mulRight w) _ _ (fun t => ?_)).symm
    have hw : (χ w : Ω) * ((χ w)⁻¹ : Ωˣ) = 1 := Units.mul_inv _
    simp only [Equiv.coe_mulRight, map_mul, Units.val_mul, MonoidHom.inv_apply, add_mul, one_mul,
      AddChar.map_add_eq_mul]
    linear_combination (-((χ t : Ω) * ψ ((t : R) * w) * ψ w)) * hw
  rw [Finset.sum_comm]
  simp only [step1]
  rw [Finset.sum_comm]
  have step2 : ∀ t : Rˣ, ∑ w : Rˣ, (χ t : Ω) * ψ (((t : R) + 1) * w) =
      (χ t : Ω) * ((if (t : R) + 1 = 0 then (Fintype.card R : Ω) else 0) -
        ∑ y ∈ Finset.univ.filter (fun y : R => ¬ IsUnit y), ψ (((t : R) + 1) * y)) := by
    intro t
    rw [← Finset.mul_sum, ← sum_addChar_mul_eq_ite ψ hψ, sum_units_eq_sum_filter_isUnit (fun y => ψ (((t : R) + 1) * y)),
      ← Finset.sum_filter_add_sum_filter_not Finset.univ (fun y : R => IsUnit y)]
    ring
  simp only [step2, mul_sub, Finset.sum_sub_distrib]
  have hA : ∑ t : Rˣ, (χ t : Ω) * (if (t : R) + 1 = 0 then (Fintype.card R : Ω) else 0) = Fintype.card R := by
    have : ∀ t : Rˣ, (χ t : Ω) * (if (t : R) + 1 = 0 then (Fintype.card R : Ω) else 0) =
        if t = -1 then (Fintype.card R : Ω) else 0 := by
      intro t
      by_cases ht : t = -1
      · subst ht; simp [hm]
      · have : ¬ ((t : R) + 1 = 0) := by
          intro e; apply ht; ext; simp [eq_neg_of_add_eq_zero_left e]
        simp [ht, this]
    simp only [this, Finset.sum_ite_eq', Finset.mem_univ, if_true]
  have hB : ∑ t : Rˣ, (χ t : Ω) * ∑ y ∈ Finset.univ.filter (fun y : R => ¬ IsUnit y), ψ (((t : R) + 1) * y) = 0 := by
    simp only [Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_eq_zero
    intro y hy
    obtain ⟨h, hh, hyh⟩ := hχ y (Finset.mem_filter.1 hy).2
    have hz := sum_char_mul_addChar_eq_zero_of_mul_eq ψ χ y h hh hyh
    have : ∀ t : Rˣ, (χ t : Ω) * ψ (((t : R) + 1) * y) = (χ t : Ω) * ψ (t * y) * ψ y := by
      intro t; rw [add_mul, one_mul, AddChar.map_add_eq_mul]; ring
    simp only [this, ← Finset.sum_mul, hz, zero_mul]
  rw [hA, hB, sub_zero]

end FunctionFieldLFunctionRoots₂
end G
end PadicSections
