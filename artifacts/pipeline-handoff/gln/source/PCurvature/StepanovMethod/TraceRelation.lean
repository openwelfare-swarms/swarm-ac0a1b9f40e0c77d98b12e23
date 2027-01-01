import PCurvature.StepanovMethod.AuxiliaryFunctionCount
import PCurvature.StepanovMethod.FrobeniusProduct

noncomputable section
namespace PCurvatureTheory.Stepanov
open Polynomial Submodule NumberField
open scoped PowerSeries

variable {O R R' K ι : Type} [CommRing O] [CommRing R] [CommRing R'] [Field K] [NumberField K] [Fintype ι] [DecidableEq ι]

def Obeys (g : O →+* R) (q : O[X]) (A : Matrix ι ι O[X]) (Y : Matrix ι ι R⟦X⟧) : Prop :=
  ∀ i j, (q.map g : R[X]) * PowerSeries.derivative (Y i j) = ∑ l, ((A i l).map g : R[X]) * Y l j

omit [DecidableEq ι] in
theorem obeys_map {g : O →+* R} {q A} {Y : Matrix ι ι R⟦X⟧} (h : R →+* R') : Obeys (h.comp g) q A (Y.map (PowerSeries.map h)) ↔
    ∀ i j, PowerSeries.map h ((q.map g : R[X]) * PowerSeries.derivative (Y i j)) = PowerSeries.map h (∑ l, ((A i l).map g : R[X]) * Y l j) := by
  have e (a : O[X]) : PowerSeries.map h (a.map g : R[X]) = (a.map (h.comp g) : R'[X]) := by ext; simp
  have e' (y : R⟦X⟧) : PowerSeries.map h (PowerSeries.derivative y) = PowerSeries.derivative (PowerSeries.map h y) := by
    ext; simp [PowerSeries.coeff_derivative]
  simp only [Obeys, map_mul, map_sum, e, e', Matrix.map_apply]

theorem exists_model (S : Sys K ι) : ∃ q ≠ 0, ∃ A, Obeys (algebraMap (𝓞 K) K) q A S.fund := by
  let _ := Polynomial.algebra (𝓞 K) K
  have := Polynomial.isLocalization (nonZeroDivisors (𝓞 K)) K
  obtain ⟨b, hb⟩ := IsLocalization.exist_integer_multiples_of_finite ((nonZeroDivisors (𝓞 K)).map C)
    fun o : Option (ι × ι) => o.elim S.q fun k => S.A k.1 k.2
  choose a ha using hb
  replace ha (o) : (a o).map (algebraMap _ K) = algebraMap _ K[X] b.1 * _ := (ha o).trans (Algebra.smul_def _ _)
  refine ⟨a none, fun h => ?_, .of fun i j => a (some (i, j)), fun i j => ?_⟩
  · exact mul_ne_zero (IsLocalization.map_units K[X] b).ne_zero S.q_ne_zero ((ha none).symm.trans (by simp [h]))
  · simp only [Matrix.of_apply, ha, Polynomial.coe_mul, mul_assoc, ← Finset.mul_sum]
    exact congrArg _ (congrFun₂ S.solves_fund i j)

theorem exists_restriction {p : ℕ} [Fact p.Prime] (f : K →+* ℚ_[p]) :
    ∃ g : 𝓞 K →+* ℤ_[p], PadicInt.Coe.ringHom.comp g = f.comp (algebraMap _ K) :=
  ⟨(f.comp (algebraMap _ K)).codRestrict (PadicInt.subring p) fun a => by
    obtain ⟨b, hb⟩ := IsIntegrallyClosed.isIntegral_iff.1 ((map_isIntegral_int f a.2).tower_top (A := ℤ_[p]))
    exact (congrArg norm hb).ge.trans b.2, rfl⟩

theorem eventually_unit {a : K} (ha : a ≠ 0) :
    ∀ᶠ p : ℕ in .atTop, ∀ (_ : Fact p.Prime) (f : K →+* ℚ_[p]) (b : ℤ_[p]), b = f a → PadicInt.toZMod b ≠ 0 := by
  obtain ⟨N, hN, h⟩ := ((IsFractionRing.isAlgebraic_iff ℤ ℚ K).2 (Algebra.IsAlgebraic.isAlgebraic a⁻¹)).exists_integral_multiple
  filter_upwards [Filter.eventually_gt_atTop N.natAbs] with p hp _ f b hb h0
  obtain ⟨g, hg⟩ := exists_restriction f
  have e : (g ⟨_, h⟩ : ℚ_[p]) = f (N • a⁻¹) := RingHom.congr_fun hg ⟨_, h⟩
  have : g ⟨_, h⟩ * b = N := PadicInt.ext (by rw [PadicInt.coe_mul, e, hb]; simp [ha])
  have : (N : ZMod p) = 0 := by rw [← map_intCast (PadicInt.toZMod (p := p)), ← this, map_mul, h0, mul_zero]
  exact hN (Int.eq_zero_of_dvd_of_natAbs_lt_natAbs ((ZMod.intCast_zmod_eq_zero_iff_dvd _ _).1 this) hp)

omit [DecidableEq ι] in
theorem aeval_tr_mem (u : ℤ[X]) : aeval tr u ∈ linear O ι ^ u.natDegree := by
  rw [aeval_eq_sum_range]
  refine sum_mem fun i hi => smul_of_tower_mem _ _ ?_
  have : linear O ι ^ i ≤ linear O ι ^ u.natDegree :=
    pow_le_pow_right' (one_le.2 (subset_span (Set.mem_insert ..))) (Finset.mem_range_succ_iff.1 hi)
  exact this (pow_mem_pow _ (sum_mem fun j _ => subset_span (.inr ⟨(j, j), rfl⟩)) i)

theorem exists_relation {S : Sys K ι} {c : ℕ} {u : ℤ[X]}
    (h : ∃ᶠ p in .atTop, ∃ (_ : Fact p.Prime) (R : S.Reduction c p), Kills (AlgebraicClosure (ZMod p)) u (red R) (2 * c) p) :
    ∃ a : (𝓞 K)[X], a • aeval tr u ∈ RingHom.ker (generic (algebraMap (𝓞 K) K) S.fund) ⊔ .span {.X .w} ∧ a ≠ 0 := by
  by_contra! ht
  obtain ⟨q, hq, A, hY⟩ := exists_model S
  let D : Poly (𝓞 K) ι →+ Poly (𝓞 K) ι := der q A
  have hD (a b) : D (a * b) = a * D b + D a * b := by simp [D, mul_comm]
  have hR (a : (𝓞 K)[X]) : ∃ a' : (𝓞 K)[X], D (algebraMap _ _ a) = algebraMap _ _ a' :=
    ⟨derivative a * q, by simp [D, algebraMap_poly, der]⟩
  have hW : span (𝓞 K)[X] {1, .X .w} ∈ stable _ D hD hR := span_mem_stable (by simp) (by
    rintro _ (rfl | rfl)
    · simp [D]
    · simpa [D, der, Algebra.smul_def] using smul_mem (span (𝓞 K)[X] {(1 : Poly (𝓞 K) ι), .X .w}) q (subset_span (Set.mem_insert ..)))
  have hU : linear (𝓞 K) ι ∈ stable _ D hD hR := span_mem_stable ((Set.finite_range _).insert _) (by
    rintro _ (rfl | ⟨k, rfl⟩)
    · simp [D]
    · rw [show D _ = _ from MvPolynomial.mkDerivation_X ..]
      exact sum_mem fun l _ => smul_mem _ _ (subset_span (.inr ⟨(l, k.2), rfl⟩)))
  obtain ⟨b, f, hf, h0, hJ⟩ := exists_auxiliary (RingHom.ker_isPrime (generic (algebraMap (𝓞 K) K) S.fund))
    (fun h => by simpa [generic, pair] using congrArg (PowerSeries.coeff 1) (RingHom.mem_ker.1 h))
    hW (pow_mem hU _) (aeval_tr_mem u) ht (2 * c * u.natDegree + 1)
  obtain ⟨n, hn⟩ := PowerSeries.exists_coeff_ne_zero_iff_ne_zero.2 h0
  obtain ⟨m, hm⟩ := PowerSeries.exists_coeff_ne_zero_iff_ne_zero.2 hn
  obtain ⟨p, ⟨_, R, hK⟩, hp, h1, h2⟩ := (h.and_eventually ((Filter.eventually_gt_atTop (b + 2 * c * u.natDegree)).and
    ((eventually_unit hm).and (eventually_unit (a := (q.leadingCoeff : K)) (by simpa using hq))))).exists
  obtain ⟨g, hg⟩ := exists_restriction R.f
  have inj := PowerSeries.map_injective (PadicInt.Coe.ringHom (p := p)) Subtype.val_injective
  have lift (f) : PowerSeries.map (PowerSeries.map PadicInt.Coe.ringHom) (generic g R.Y f) =
      PowerSeries.map (PowerSeries.map R.f) (generic (algebraMap (𝓞 K) K) S.fund f) := by
    rw [← generic_map (isUnit_Y R), hg, map_Y, generic_map ((Matrix.isUnit_iff_isUnit_det _).1 S.isUnit_fund)]
  have down (f) : generic (PadicInt.toZMod.comp g) (red R) f = _ := generic_map (isUnit_Y R) _ f
  have hY' : Obeys g q A R.Y := fun i j => inj ((obeys_map _).1 (by
    rw [hg, map_Y]; exact (obeys_map _).2 fun i j => congrArg _ (hY i j)) i j)
  have ker : RingHom.ker (generic (algebraMap (𝓞 K) K) S.fund) ≤ RingHom.ker (generic (PadicInt.toZMod.comp g) (red R)) := fun f hf => by
    have : generic g R.Y f = 0 := PowerSeries.map_injective _ inj (by rw [lift, RingHom.mem_ker.1 hf, map_zero, map_zero])
    rw [RingHom.mem_ker, down, this, map_zero]
  have := hK.eq_zero (g := PadicInt.toZMod.comp g) (q := q) (A := A)
    (fun h => h2 _ R.f (g q.leadingCoeff) (RingHom.congr_fun hg _) (by simpa using congrArg (coeff · q.natDegree) h))
    ((obeys_map _).2 fun i j => congrArg _ (hY' i j)) hf hp
    fun i hi => sup_le_sup_right (sup_le_sup_right ker _) _ (hJ i (by omega))
  refine h1 _ R.f (PowerSeries.coeff m (PowerSeries.coeff n (generic g R.Y f))) ?_ ?_
  · exact congrArg (fun y => PowerSeries.coeff m (PowerSeries.coeff n y)) (lift f)
  · simpa [down] using congrArg (fun y => PowerSeries.coeff m (PowerSeries.coeff n y)) this

end PCurvatureTheory.Stepanov
