import PCurvature.StepanovMethod.TraceRelation
import PCurvature.StepanovMethod.AlgebraicTrace

namespace PCurvatureTheory
open Stepanov Polynomial NumberField
open scoped PowerSeries TensorProduct

variable {K ι : Type} [Field K] [NumberField K] [Fintype ι] [DecidableEq ι]

theorem Stepanov.smul_aeval_trace {B : Type} [CommRing B] [Algebra K[X] B] [Algebra ℤ B] {Y : Matrix ι ι K⟦X⟧} {u : ℤ[X]} {c : (𝓞 K)[X]}
    (h : c • aeval tr u ∈ RingHom.ker (generic (algebraMap (𝓞 K) K) Y) ⊔ .span {.X .w}) (a b : K⟦X⟧ →ₐ[K[X]] B) :
    c.map (algebraMap _ K) • aeval (Y.map a * Y⁻¹.map b).trace u = 0 := by
  have e (a : K⟦X⟧ →ₐ[K[X]] B) (f : K[X]) : a f = algebraMap _ B f := by simpa [PowerSeries.algebraMap_apply'] using a.commutes f
  let _ := ((algebraMap K[X] B).comp C).toAlgebra
  let r (a : K⟦X⟧ →ₐ[K[X]] B) : K⟦X⟧ →ₐ[K] B := ⟨a.toRingHom, fun c => (congrArg a (coe_C c)).symm.trans (e a _)⟩
  have : _ ≤ RingHom.ker (pair (algebraMap (𝓞 K) K) Y a.toRingHom b.toRingHom) :=
    sup_le (a := RingHom.ker (generic (algebraMap (𝓞 K) K) Y)) (b := .span {.X .w}) (fun f hf => pair_eq_zero hf (r a) (r b))
      (by rw [Ideal.span_singleton_le_iff_mem, RingHom.mem_ker, pair, ev_w, ← coe_X]; exact sub_eq_zero.2 ((e b _).trans (e a _).symm))
  have := RingHom.mem_ker.1 (this h)
  rw [Algebra.smul_def, map_mul, pair, ev_tr, ev_algebraMap, ← hom_eval₂, ← eval₂_map, eval₂_C_X_eq_coe] at this
  rwa [Algebra.smul_def, ← e a]

theorem Sys.Irred.algebraic_of_torsion {S : Sys K ι} (hS : S.Irred) {C m : ℕ} (hm : 0 < m)
    (h : ∀ p₀, ∃ p ≥ p₀, ∃ (_ : Fact p.Prime) (R : S.Reduction C p), R.Torsion m) : S.Algebraic := by
  obtain ⟨u, hu, hk⟩ := exists_killer (Fintype.card ι) hm
  obtain ⟨c, hc, h0⟩ := exists_relation (S := S) (c := C) (u := u) (Filter.frequently_atTop.2 fun p₀ => by
    obtain ⟨p, hp, _, R, hR⟩ := h p₀
    exact ⟨p, hp, ‹_›, R, kills R hR hk⟩)
  let L := FractionRing K⟦X⟧
  let v := IsScalarTower.toAlgHom K[X] K⟦X⟧ L
  have inj : Function.Injective v := IsFractionRing.injective _ _
  have e (f : K[X]) : algebraMap K[X] K⟦X⟧ f = f := by simp [PowerSeries.algebraMap_apply']
  have : FaithfulSMul K[X] L := (faithfulSMul_iff_algebraMap_injective _ _).2 fun a b h =>
    coe_injective K (by rw [← e, ← e]; exact inj h)
  have : CharZero L := charZero_of_injective_algebraMap (FaithfulSMul.algebraMap_injective K[X] L)
  have ind : LinearIndependent K[X] fun k : ι × ι => S.fund k.1 k.2 := Fintype.linearIndependent_iff.2 fun a ha k =>
    congrFun₂ (hS (.of fun i j => a (i, j)) (by simpa only [Fintype.sum_prod_type, Algebra.smul_def, e, Matrix.of_apply] using ha)) k.1 k.2
  exact isAlgebraic_of_pairs v inj S.isUnit_fund ind hu ((Polynomial.map_ne_zero_iff RingOfIntegers.coe_injective).2 h0)
    fun _ _ _ _ => smul_aeval_trace hc

end PCurvatureTheory
