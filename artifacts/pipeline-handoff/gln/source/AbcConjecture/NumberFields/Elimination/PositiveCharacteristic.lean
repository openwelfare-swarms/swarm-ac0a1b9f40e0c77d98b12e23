import AbcConjecture.NumberFields.Elimination.Statement

open MvPolynomial Finsupp
noncomputable section
namespace AbcNumberFields.Elimination
open AbcFoundations.WittJets.WittPolynomials

section coeffMap
variable {σ K L : Type} [CommRing K] [CommRing L] [Algebra K L]

private def coeffMap (ℓ : L →ₗ[K] K) (F : MvPolynomial σ L) : MvPolynomial σ K :=
  ∑ a ∈ F.support, monomial a (ℓ (F.coeff a))

private theorem coeff_coeffMap (ℓ : L →ₗ[K] K) (F : MvPolynomial σ L) (b : σ →₀ ℕ) :
    (coeffMap ℓ F).coeff b = ℓ (F.coeff b) := by
  classical
  simp only [coeffMap, coeff_sum, coeff_monomial, Finset.sum_ite_eq', MvPolynomial.mem_support_iff]
  split_ifs with h
  · rfl
  · rw [not_not.1 h, map_zero]

private theorem coeffMap_add (ℓ : L →ₗ[K] K) (F G : MvPolynomial σ L) :
    coeffMap ℓ (F + G) = coeffMap ℓ F + coeffMap ℓ G := by
  ext b
  simp [coeff_coeffMap]

private theorem coeffMap_monomial (ℓ : L →ₗ[K] K) (a : σ →₀ ℕ) (c : L) :
    coeffMap ℓ (monomial a c) = monomial a (ℓ c) := by
  classical
  ext b
  rw [coeff_coeffMap, coeff_monomial, coeff_monomial]
  split_ifs
  · rfl
  · exact map_zero ℓ

private theorem coeffMap_map_mul (ℓ : L →ₗ[K] K) (F : MvPolynomial σ K) (G : MvPolynomial σ L) :
    coeffMap ℓ (map (algebraMap K L) F * G) = F * coeffMap ℓ G := by
  classical
  ext b
  rw [coeff_coeffMap, coeff_mul, coeff_mul, map_sum]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [coeff_map, coeff_coeffMap, ← Algebra.smul_def, map_smul, smul_eq_mul]

end coeffMap

variable {p : ℕ} [Fact p.Prime] {ι : Type} {dep : ι → ℕ} {K L : Type} [Field K] [Field L] [Algebra K L]

omit [Fact p.Prime] in
private theorem bar_C (R : Type) [Field R] (c : R) : bar p dep R (C c) = C c := by
  rw [bar, aeval_C, algebraMap_eq]

omit [Fact p.Prime] in
private theorem map_uni_coeff_zero (l : ι) :
    map (algebraMap K L) ((uni p dep K l).coeff 0) = (uni p dep L l).coeff 0 := by
  simp only [uni, WittVector.coeff_mk]
  split_ifs
  · exact map_X _ _
  · exact map_zero _

omit [Fact p.Prime] in
private theorem map_bar (g : MvPolynomial ι K) :
    map (algebraMap K L) (bar p dep K g) = bar p dep L (map (algebraMap K L) g) := by
  induction g using MvPolynomial.induction_on with
  | C c => simp [bar, algebraMap_eq]
  | add f g hf hg => rw [map_add, map_add, hf, hg, map_add, map_add]
  | mul_X g l ih =>
    rw [map_mul, map_mul, ih, map_mul, map_X, map_mul]
    simp only [bar, aeval_X, map_pow, map_uni_coeff_zero]

omit [Fact p.Prime] in
private theorem coeffMap_bar (ℓ : L →ₗ[K] K) (h : MvPolynomial ι L) :
    coeffMap ℓ (bar p dep L h) = bar p dep K (coeffMap ℓ h) := by
  induction h using MvPolynomial.induction_on' with
  | monomial a c =>
    have e : ∀ (R : Type) [CommRing R] (c : R), (monomial a c : MvPolynomial ι R) = C c * monomial a 1 :=
      fun R _ c => by rw [C_mul_monomial, mul_one]
    rw [coeffMap_monomial, e L c, e K (ℓ c), map_mul, map_mul, bar_C, bar_C]
    have h1 : (monomial a 1 : MvPolynomial ι L) = map (algebraMap K L) (monomial a 1) := by
      rw [map_monomial, (algebraMap K L).map_one]
    rw [h1, ← map_bar, mul_comm, coeffMap_map_mul, ← monomial_zero', coeffMap_monomial, monomial_zero', mul_comm]
  | add f g hf hg => rw [map_add, coeffMap_add, hf, hg, coeffMap_add, map_add]

private theorem coeffMap_mem_derivativeIdeal (ℓ : L →ₗ[K] K) {c : ℝ} {Q : O K dep} {x : O L dep}
    (hx : x ∈ DerivativeIdeal₂ p c (map (algebraMap K L) Q)) : coeffMap ℓ x ∈ DerivativeIdeal₂ p c Q := by
  suffices h : ∀ G : O L dep, coeffMap ℓ (G * x) ∈ DerivativeIdeal₂ p c Q by simpa using h 1
  induction hx using Submodule.span_induction with
  | mem y hy =>
    obtain ⟨I, hI, rfl⟩ := hy
    intro G
    rw [D_map, mul_comm, coeffMap_map_mul]
    exact Ideal.mul_mem_right _ _ (Ideal.subset_span ⟨I, hI, rfl⟩)
  | zero =>
    intro G
    rw [mul_zero, show coeffMap ℓ (0 : O L dep) = 0 by ext b; simp [coeff_coeffMap]]
    exact zero_mem _
  | add y z _ _ hy hz => intro G; rw [mul_add, coeffMap_add]; exact add_mem (hy G) (hz G)
  | smul a y _ ih => intro G; rw [smul_eq_mul, ← mul_assoc]; exact ih _

theorem elimOf : ElimOf := by
  intro hc p _ K _ _ r m N Q γ hN hb hQ hγ hγN
  let L := AlgebraicClosure K
  have : CharP L p := charP_of_injective_algebraMap (algebraMap K L).injective p
  have hQ' : map (algebraMap K L) Q ≠ 0 := by
    rw [Ne, ← map_zero (map (algebraMap K L) : MvPolynomial _ K →+* _)]
    exact (map_injective _ (algebraMap K L).injective).ne hQ
  have hγ' : map (algebraMap K L) Q ∈ dEq p _ L 1 γ := by
    rw [dEq, mem_restrictSupport_iff, support_map_of_injective _ (algebraMap K L).injective]
    exact (mem_restrictSupport_iff K).1 hγ
  obtain ⟨h, δ, h0, hh, hδ, hmem⟩ := hc p L r m N _ γ hN hb hQ' hγ' hγN
  obtain ⟨a, ha⟩ := ne_zero_iff.1 h0
  obtain ⟨ℓ, hℓ⟩ : ∃ ℓ : Module.Dual K L, ℓ (h.coeff a) ≠ 0 := by
    by_contra hn
    push Not at hn
    exact ha ((Module.forall_dual_apply_eq_zero_iff K _).1 hn)
  refine ⟨coeffMap ℓ h, δ, fun e => hℓ ?_, fun d hd => hh fun e => hd ?_, hδ, ?_⟩
  · rw [← coeff_coeffMap, e]
    rfl
  · rw [coeff_coeffMap, e, map_zero]
  · rw [← coeffMap_bar]
    exact coeffMap_mem_derivativeIdeal ℓ hmem

end AbcNumberFields.Elimination
