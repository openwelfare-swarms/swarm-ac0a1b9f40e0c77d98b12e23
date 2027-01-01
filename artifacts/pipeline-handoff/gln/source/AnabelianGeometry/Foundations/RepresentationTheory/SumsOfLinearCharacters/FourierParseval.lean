import AnabelianGeometry.Foundations.RepresentationTheory.SumsOfLinearCharacters.IsotypicProjection

namespace PadicSections.G.FreeT1Four

open Module PadicSections.G.FreeT1Proj

variable {P : Type} [CommGroup P] [Fintype P]

noncomputable def chiTop (χ : AddChar (Additive P) ℂ) : (⊤ : Subgroup P) →* ℂ where
  toFun h := χ (Additive.ofMul (h : P))
  map_one' := by simp
  map_mul' a b := by simp only [Subgroup.coe_mul, ofMul_mul, AddChar.map_add_eq_mul]

noncomputable instance fintypeTop : Fintype (⊤ : Subgroup P) := Fintype.ofFinite _

theorem finrank_eq {V : Type} [AddCommGroup V] [Module ℂ V] [FiniteDimensional ℂ V]
    (σ : P →* (V →ₗ[ℂ] V)) (χ : AddChar (Additive P) ℂ) :
    (finrank ℂ (LinearMap.range (proj σ ⊤ (chiTop χ))) : ℂ) =
      (Fintype.card P : ℂ)⁻¹ * ∑ y : P, χ (Additive.ofMul y⁻¹) * LinearMap.trace ℂ V (σ y) := by
  rw [← trace_proj_eq_finrank]
  have h := trace_mul_proj σ ⊤ (chiTop χ) 1
  rw [map_one, one_mul] at h
  rw [h]
  have hc : Fintype.card (⊤ : Subgroup P) = Fintype.card P :=
    Fintype.card_congr Subgroup.topEquiv.toEquiv
  rw [hc]
  congr 1
  refine Fintype.sum_equiv Subgroup.topEquiv.toEquiv _ _ (fun h => ?_)
  simp [chiTop]

variable {V₁ V₂ : Type} [AddCommGroup V₁] [Module ℂ V₁] [FiniteDimensional ℂ V₁]
  [AddCommGroup V₂] [Module ℂ V₂] [FiniteDimensional ℂ V₂]

noncomputable def bco (σ₁ : P →* (V₁ →ₗ[ℂ] V₁)) (σ₂ : P →* (V₂ →ₗ[ℂ] V₂))
    (χ : AddChar (Additive P) ℂ) : ℤ :=
  (finrank ℂ (LinearMap.range (proj σ₁ ⊤ (chiTop χ))) : ℤ) -
    finrank ℂ (LinearMap.range (proj σ₂ ⊤ (chiTop χ)))

variable (σ₁ : P →* (V₁ →ₗ[ℂ] V₁)) (σ₂ : P →* (V₂ →ₗ[ℂ] V₂)) (th : P → ℂ)
  (hth : ∀ y, th y = LinearMap.trace ℂ V₁ (σ₁ y) - LinearMap.trace ℂ V₂ (σ₂ y))

include hth in
theorem characterCoeff_eq_fourier_sum (χ : AddChar (Additive P) ℂ) :
    (bco σ₁ σ₂ χ : ℂ) = (Fintype.card P : ℂ)⁻¹ * ∑ y : P, χ (Additive.ofMul y⁻¹) * th y := by
  rw [bco, Int.cast_sub, Int.cast_natCast, Int.cast_natCast, finrank_eq, finrank_eq, ← mul_sub,
    ← Finset.sum_sub_distrib]
  congr 1
  refine Finset.sum_congr rfl fun y _ => ?_
  rw [hth, mul_sub]

include hth in
theorem inversion (y : P) :
    th y = ∑ χ : AddChar (Additive P) ℂ, (bco σ₁ σ₂ χ : ℂ) * χ (Additive.ofMul y) := by
  classical
  simp_rw [characterCoeff_eq_fourier_sum σ₁ σ₂ th hth, Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  have key : ∀ x : P, ∑ χ : AddChar (Additive P) ℂ,
      (Fintype.card P : ℂ)⁻¹ * (χ (Additive.ofMul x⁻¹) * th x) * χ (Additive.ofMul y) =
      (Fintype.card P : ℂ)⁻¹ * th x * (if Additive.ofMul (y * x⁻¹) = 0 then
        (Fintype.card (Additive P) : ℂ) else 0) := by
    intro x
    rw [← AddChar.sum_apply_eq_ite, Finset.mul_sum]
    refine Finset.sum_congr rfl fun χ _ => ?_
    rw [ofMul_mul, AddChar.map_add_eq_mul]
    ring
  rw [Finset.sum_congr rfl fun x _ => key x]
  rw [Finset.sum_eq_single y]
  · rw [mul_inv_cancel, ofMul_one, if_pos rfl]
    have : (Fintype.card (Additive P) : ℂ) = Fintype.card P := by
      exact_mod_cast Fintype.card_congr Additive.toMul
    rw [this, mul_comm (Fintype.card P : ℂ)⁻¹, mul_assoc,
      inv_mul_cancel₀ (by exact_mod_cast Fintype.card_ne_zero), mul_one]
  · intro x _ hx
    rw [if_neg, mul_zero]
    intro h
    apply hx
    have : y * x⁻¹ = 1 := h
    exact (mul_inv_eq_one.1 this).symm
  · intro h; exact absurd (Finset.mem_univ y) h

include hth in
theorem parseval :
    ∑ χ : AddChar (Additive P) ℂ, ((bco σ₁ σ₂ χ : ℂ)) ^ 2 =
      (Fintype.card P : ℂ)⁻¹ * ∑ y : P, th y * th y⁻¹ := by
  have h1 : ∀ χ : AddChar (Additive P) ℂ, ((bco σ₁ σ₂ χ : ℂ)) ^ 2 =
      (Fintype.card P : ℂ)⁻¹ * ∑ y : P, th y * ((bco σ₁ σ₂ χ : ℂ) * χ (Additive.ofMul y⁻¹)) := by
    intro χ
    rw [sq]
    conv_lhs => arg 2; rw [characterCoeff_eq_fourier_sum σ₁ σ₂ th hth]
    rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun y _ => ?_
    ring
  rw [Finset.sum_congr rfl fun χ _ => h1 χ, ← Finset.mul_sum, Finset.sum_comm]
  congr 1
  refine Finset.sum_congr rfl fun y _ => ?_
  rw [← Finset.mul_sum, ← inversion σ₁ σ₂ th hth]

end PadicSections.G.FreeT1Four
