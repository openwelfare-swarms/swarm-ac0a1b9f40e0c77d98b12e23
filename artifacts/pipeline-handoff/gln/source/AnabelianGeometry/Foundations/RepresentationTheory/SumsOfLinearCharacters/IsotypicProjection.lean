import Mathlib

namespace PadicSections.G.FreeT1Proj

open Module

variable {P V : Type} [Group P] [AddCommGroup V] [Module ℂ V] [FiniteDimensional ℂ V]

noncomputable def proj (σ : P →* (V →ₗ[ℂ] V)) (H : Subgroup P) [Fintype H] (χ : H →* ℂ) :
    V →ₗ[ℂ] V :=
  ((Fintype.card H : ℂ)⁻¹) • ∑ h : H, χ h⁻¹ • σ h

variable (σ : P →* (V →ₗ[ℂ] V)) (H : Subgroup P) [Fintype H] (χ : H →* ℂ)

theorem comp_proj (g : H) : σ g * proj σ H χ = χ g • proj σ H χ := by
  have key : ∑ h : H, χ h⁻¹ • (σ g * σ h) = χ g • ∑ h : H, χ h⁻¹ • σ h := by
    rw [Finset.smul_sum, ← Equiv.sum_comp (Equiv.mulLeft g⁻¹)]
    refine Finset.sum_congr rfl fun h _ => ?_
    simp only [Equiv.coe_mulLeft]
    rw [← map_mul σ, Subgroup.coe_mul, Subgroup.coe_inv, mul_inv_cancel_left, mul_inv_rev, inv_inv,
      map_mul, smul_smul, mul_comm]
  unfold proj
  rw [mul_smul_comm, Finset.mul_sum]
  simp_rw [mul_smul_comm]
  rw [key, smul_comm]

theorem proj_idem : proj σ H χ * proj σ H χ = proj σ H χ := by
  have hh : ∀ h : H, χ h⁻¹ • (σ h * proj σ H χ) = proj σ H χ := fun h => by
    rw [comp_proj, smul_smul, ← map_mul, inv_mul_cancel, map_one, one_smul]
  calc proj σ H χ * proj σ H χ
      = ((Fintype.card H : ℂ)⁻¹ • ∑ h : H, χ h⁻¹ • σ h) * proj σ H χ := rfl
    _ = (Fintype.card H : ℂ)⁻¹ • ∑ h : H, χ h⁻¹ • (σ h * proj σ H χ) := by
        rw [smul_mul_assoc, Finset.sum_mul]; simp_rw [smul_mul_assoc]
    _ = (Fintype.card H : ℂ)⁻¹ • ∑ _h : H, proj σ H χ := by simp_rw [hh]
    _ = proj σ H χ := by
        rw [Finset.sum_const, Finset.card_univ, ← Nat.cast_smul_eq_nsmul ℂ, smul_smul,
          inv_mul_cancel₀ (by exact_mod_cast Fintype.card_ne_zero), one_smul]

theorem trace_proj_eq_finrank :
    LinearMap.trace ℂ V (proj σ H χ) = (finrank ℂ (LinearMap.range (proj σ H χ)) : ℂ) := by
  have h : IsIdempotentElem (proj σ H χ) := proj_idem σ H χ
  exact (LinearMap.IsIdempotentElem.isProj_range _ h).trace

omit [FiniteDimensional ℂ V] in
theorem trace_mul_proj (g : P) :
    LinearMap.trace ℂ V (σ g * proj σ H χ) =
      (Fintype.card H : ℂ)⁻¹ * ∑ h : H, χ h⁻¹ * LinearMap.trace ℂ V (σ (g * h)) := by
  unfold proj
  rw [mul_smul_comm, Finset.mul_sum, map_smul, map_sum, smul_eq_mul]
  congr 1
  apply Finset.sum_congr rfl
  intro h _
  rw [mul_smul_comm, map_smul, smul_eq_mul, ← map_mul]

end PadicSections.G.FreeT1Proj

namespace PadicSections.G.FreeT1Proj

open Module

variable {P V : Type} [Group P] [AddCommGroup V] [Module ℂ V] [FiniteDimensional ℂ V]
variable (σ : P →* (V →ₗ[ℂ] V)) (H : Subgroup P) [Fintype H] (χ : H →* ℂ)

theorem proj_comm (descentField1 : ∀ h ∈ H, ∀ g : P, g * h = h * g) (g : P) :
    σ g * proj σ H χ = proj σ H χ * σ g := by
  unfold proj
  rw [mul_smul_comm, smul_mul_assoc, Finset.mul_sum, Finset.sum_mul]
  congr 1
  refine Finset.sum_congr rfl fun h _ => ?_
  rw [mul_smul_comm, smul_mul_assoc, ← map_mul, ← map_mul, descentField1 h h.2 g]

theorem stable (descentField1 : ∀ h ∈ H, ∀ g : P, g * h = h * g) (g : P) :
    ∀ x ∈ LinearMap.range (proj σ H χ), σ g x ∈ LinearMap.range (proj σ H χ) := by
  rintro x ⟨y, rfl⟩
  refine ⟨σ g y, ?_⟩
  have := LinearMap.congr_fun (proj_comm σ H χ descentField1 g) y
  simpa [Module.End.mul_apply] using this.symm

theorem proj_of_mem {x : V} (hx : x ∈ LinearMap.range (proj σ H χ)) : proj σ H χ x = x := by
  obtain ⟨y, rfl⟩ := hx
  have := LinearMap.congr_fun (proj_idem σ H χ) y
  simpa [Module.End.mul_apply] using this

noncomputable def resRep (descentField1 : ∀ h ∈ H, ∀ g : P, g * h = h * g) :
    P →* (LinearMap.range (proj σ H χ) →ₗ[ℂ] LinearMap.range (proj σ H χ)) where
  toFun g := (σ g).restrict (stable σ H χ descentField1 g)
  map_one' := by ext x; simp [LinearMap.restrict_apply]
  map_mul' := by intro a b; ext x; simp [LinearMap.restrict_apply, map_mul, Module.End.mul_apply]


theorem resRep_apply (descentField1 : ∀ h ∈ H, ∀ g : P, g * h = h * g) (g : P) (x : LinearMap.range (proj σ H χ)) :
    ((resRep σ H χ descentField1 g x : LinearMap.range (proj σ H χ)) : V) = σ g x := rfl

theorem resRep_H (descentField1 : ∀ h ∈ H, ∀ g : P, g * h = h * g) (h : H) : resRep σ H χ descentField1 h = χ h • LinearMap.id := by
  ext ⟨x, hx⟩
  obtain ⟨y, rfl⟩ := hx
  rw [resRep_apply]
  have := LinearMap.congr_fun (comp_proj σ H χ h) y
  simpa [Module.End.mul_apply] using this

theorem trace_resRep (descentField1 : ∀ h ∈ H, ∀ g : P, g * h = h * g) (g : P) :
    LinearMap.trace ℂ _ (resRep σ H χ descentField1 g) = LinearMap.trace ℂ V (σ g * proj σ H χ) := by
  have hf : ∀ x, (σ g * proj σ H χ) x ∈ LinearMap.range (proj σ H χ) := fun x =>
    stable σ H χ descentField1 g _ ⟨x, rfl⟩
  rw [← LinearMap.trace_restrict_eq_of_forall_mem _ _ hf]
  congr 1
  ext ⟨x, hx⟩
  simp only [LinearMap.restrict_apply, Module.End.mul_apply, resRep_apply]
  rw [proj_of_mem σ H χ hx]

theorem det_pow (descentField1 : ∀ h ∈ H, ∀ g : P, g * h = h * g) (hcomm : H ≤ commutator P) (h : H) :
    χ h ^ finrank ℂ (LinearMap.range (proj σ H χ)) = 1 := by
  let φ : P →* ℂ := LinearMap.det.comp (resRep σ H χ descentField1)
  have hker : (h : P) ∈ φ.toHomUnits.ker :=
    Abelianization.commutator_subset_ker _ (hcomm h.2)
  rw [MonoidHom.mem_ker] at hker
  have h1 : φ h = 1 := by
    have := congrArg Units.val hker
    simpa using this
  have h2 : φ h = χ h ^ finrank ℂ (LinearMap.range (proj σ H χ)) := by
    simp only [φ, MonoidHom.coe_comp, Function.comp_apply]
    rw [resRep_H, LinearMap.det_smul, LinearMap.det_id, mul_one]
  rw [← h2, h1]

end PadicSections.G.FreeT1Proj
