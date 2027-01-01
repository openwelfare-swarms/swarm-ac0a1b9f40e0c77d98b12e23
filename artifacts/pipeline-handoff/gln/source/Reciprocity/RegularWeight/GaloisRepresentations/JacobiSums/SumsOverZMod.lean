import Mathlib.FieldTheory.Finite.Basic
import Reciprocity.RegularWeight.Families.Monodromy.BurnsideAdjointAction
import Mathlib
import Reciprocity.RegularWeight.GaloisRepresentations.JacobiSums.OddTraceStatements
import Reciprocity.RegularWeight.Families.Monodromy.Statement
import Functoriality.SmallRank.AutomorphicForms.DefiniteUnitaryGroups.EmbeddingsAndPlaces
import Functoriality.SmallRank.GaloisRepresentations.FontaineMazurCompatibleSystems.PadicRootsOfUnity
import Reciprocity.RegularWeight.GaloisRepresentations.JacobiSums.TorusSums
import Reciprocity.RegularWeight.GaloisRepresentations.JacobiSums.TeichmullerCharacters
import Reciprocity.RegularWeight.GaloisRepresentations.JacobiSums.GaloisTransport
import Reciprocity.RegularWeight.GaloisRepresentations.ResidualImage.CyclotomicEmbeddings
import Reciprocity.RegularWeight.GaloisRepresentations.JacobiSums.Norm
section

open scoped Classical

namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.ZModUnitSums

theorem sum_range_eq_univ {R : Type*} [AddCommMonoid R] (e : ℕ) [NeZero e] (f : ZMod e → R) :
    ∑ y ∈ Finset.range e, f (y : ZMod e) = ∑ z : ZMod e, f z := by
  refine Finset.sum_bij' (fun y _ => (y : ZMod e)) (fun z _ => z.val) ?_ ?_ ?_ ?_ ?_
  · intros; exact Finset.mem_univ _
  · intro z _; exact Finset.mem_range.2 (ZMod.val_lt z)
  · intro y hy; rw [ZMod.val_natCast, Nat.mod_eq_of_lt (Finset.mem_range.1 hy)]
  · intro z _; exact ZMod.natCast_zmod_val z
  · intros; rfl

theorem sum_coprime_eq_units {R : Type*} [AddCommMonoid R] (N : ℕ) [NeZero N] (g : ZMod N → R) :
    ∑ t ∈ (Finset.range N).filter (fun t => Nat.Coprime t N), g (t : ZMod N) =
      ∑ a : (ZMod N)ˣ, g (a : ZMod N) := by
  refine Finset.sum_bij' (fun t ht => ZMod.unitOfCoprime t (Finset.mem_filter.1 ht).2)
    (fun a _ => (a : ZMod N).val) ?_ ?_ ?_ ?_ ?_
  · intros; exact Finset.mem_univ _
  · intro a _
    exact Finset.mem_filter.2 ⟨Finset.mem_range.2 (ZMod.val_lt _), ZMod.val_coe_unit_coprime a⟩
  · intro t ht
    rw [ZMod.coe_unitOfCoprime, ZMod.val_natCast,
      Nat.mod_eq_of_lt (Finset.mem_range.1 (Finset.mem_filter.1 ht).1)]
  · intro a _; ext; rw [ZMod.coe_unitOfCoprime, ZMod.natCast_zmod_val]
  · intro t _; rw [ZMod.coe_unitOfCoprime]

theorem sum_range_mul {R : Type*} [AddCommMonoid R] (M : ℕ) (f : ℕ → R) : ∀ e : ℕ,
    ∑ x ∈ Finset.range (M * e), f x = ∑ q ∈ Finset.range e, ∑ w ∈ Finset.range M, f (M * q + w)
  | 0 => by simp
  | e + 1 => by rw [Nat.mul_succ, Finset.sum_range_add, sum_range_mul M f e, Finset.sum_range_succ]

theorem sum_pow_range (e : ℕ) (he : e.Prime) (m : ℕ) (hm : m < e - 1) :
    ∑ q ∈ Finset.range e, (q : ZMod e) ^ m = 0 := by
  have := Fact.mk he
  have : NeZero e := ⟨he.ne_zero⟩
  rw [sum_range_eq_univ e (fun z => z ^ m)]
  exact FiniteField.sum_pow_lt_card_sub_one (K := ZMod e) m (by rwa [ZMod.card])

theorem not_dvd_totient {e M : ℕ} (he : e.Prime) (hM : M ≠ 0)
    (h : ∀ p : ℕ, p.Prime → p ∣ M → p < e) : ¬ e ∣ Nat.totient M := by
  rw [Nat.totient_eq_prod_factorization hM, Finsupp.prod]
  intro hd
  obtain ⟨p, hp, hdp⟩ := (Prime.dvd_finsetProd_iff he.prime _).1 hd
  rw [Nat.support_factorization] at hp
  have hpp : p.Prime := Nat.prime_of_mem_primeFactors hp
  have hlt := h p hpp (Nat.dvd_of_mem_primeFactors hp)
  have h2 := hpp.two_le
  rcases (Nat.Prime.dvd_mul he).1 hdp with h1 | h1
  · have := (Nat.prime_dvd_prime_iff_eq he hpp).1 (he.dvd_of_dvd_pow h1); omega
  · have := Nat.le_of_dvd (by omega) h1; omega

theorem orderOf_dvd_totient {N u : ℕ} [NeZero N] (h : orderOf (u : ZMod N) ≠ 0) :
    orderOf (u : ZMod N) ∣ Nat.totient N := by
  have hu : IsUnit (u : ZMod N) := by
    refine IsUnit.of_mul_eq_one ((u : ZMod N) ^ (orderOf (u : ZMod N) - 1)) ?_
    rw [← pow_succ', Nat.sub_add_cancel (Nat.pos_of_ne_zero h), pow_orderOf_eq_one]
  obtain ⟨v, hv⟩ := hu
  apply orderOf_dvd_of_pow_eq_one
  rw [← hv, ← Units.val_pow_eq_pow_val, ZMod.pow_totient, Units.val_one]

end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.ZModUnitSums
end
section

open scoped Classical

namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.PowerSumPolynomial

noncomputable def CarrySum (e k q : ℕ) : ZMod e :=
  ∑ s ∈ Finset.range e, (s : ZMod e) ^ k * (if e ≤ q + s then 1 else 0)

theorem sum_succ_pow (e k q : ℕ) (hk : 0 < k) :
    ∑ j ∈ Finset.range q, ((j + 1 : ℕ) : ZMod e) ^ k =
      ∑ r ∈ Finset.range q, (r : ZMod e) ^ k + (q : ZMod e) ^ k := by
  have h := Finset.sum_range_succ' (fun r => (r : ZMod e) ^ k) q
  rw [← Finset.sum_range_succ, h]
  simp [zero_pow hk.ne']

theorem pq_eq_neg_one_pow_mul_sum (e k q : ℕ) (hk : 0 < k) (hq : q ≤ e) :
    CarrySum e k q = (-1) ^ k * (∑ r ∈ Finset.range q, (r : ZMod e) ^ k + (q : ZMod e) ^ k) := by
  unfold CarrySum
  rw [← Finset.sum_range_reflect]
  have h1 : ∀ j ∈ Finset.range e,
      ((e - 1 - j : ℕ) : ZMod e) ^ k * (if e ≤ q + (e - 1 - j) then 1 else 0) =
        if j < q then (-1) ^ k * ((j + 1 : ℕ) : ZMod e) ^ k else 0 := by
    intro j hj
    have hj' := Finset.mem_range.1 hj
    have hc : ((e - 1 - j : ℕ) : ZMod e) = -((j + 1 : ℕ) : ZMod e) := by
      rw [show e - 1 - j = e - (j + 1) by omega, Nat.cast_sub (by omega), ZMod.natCast_self, zero_sub]
    rw [hc, neg_pow]
    by_cases h : j < q
    · rw [if_pos (by omega), if_pos h, mul_one]
    · rw [if_neg (by omega), if_neg h, mul_zero]
  rw [Finset.sum_congr rfl h1, ← Finset.sum_filter]
  have h2 : (Finset.range e).filter (fun j => j < q) = Finset.range q := by
    ext j; simp only [Finset.mem_filter, Finset.mem_range]; omega
  rw [h2, ← Finset.mul_sum, sum_succ_pow e k q hk]

def PowH : Prop := ∀ (e a b : ℕ), e.Prime →
  (a + b + 1 < e - 1 → ∑ i ∈ Finset.range e, (i : ZMod e) ^ a * ∑ q ∈ Finset.range i, (q : ZMod e) ^ b = 0) ∧
  (a + b + 1 = e - 1 → ∑ i ∈ Finset.range e, (i : ZMod e) ^ a * ∑ q ∈ Finset.range i, (q : ZMod e) ^ b =
    -((b + 1 : ℕ) : ZMod e)⁻¹)

theorem sum_pow_mul_zmod_eq (hpow : PowH) (e d k N' w : ℕ) (he : e.Prime) (hk : 0 < k) (hdk : d + k + 2 = e) :
    ∑ q ∈ Finset.range e, ((N' * q + w : ℕ) : ZMod e) ^ d * CarrySum e k q =
      (-1) ^ k * (N' : ZMod e) ^ d * -((k + 1 : ℕ) : ZMod e)⁻¹ := by
  have step : ∀ q ∈ Finset.range e, ((N' * q + w : ℕ) : ZMod e) ^ d * CarrySum e k q =
      ∑ c ∈ Finset.range (d + 1), ((N' : ZMod e) ^ c * (w : ZMod e) ^ (d - c) * (d.choose c : ZMod e) * (-1) ^ k) *
        ((q : ZMod e) ^ c * ∑ r ∈ Finset.range q, (r : ZMod e) ^ k + (q : ZMod e) ^ (c + k)) := by
    intro q hq
    rw [pq_eq_neg_one_pow_mul_sum e k q hk (Finset.mem_range.1 hq).le, Nat.cast_add, Nat.cast_mul, add_pow, Finset.sum_mul]
    refine Finset.sum_congr rfl (fun c _ => ?_)
    ring
  rw [Finset.sum_congr rfl step, Finset.sum_comm]
  simp_rw [← Finset.mul_sum]
  rw [Finset.sum_eq_single d]
  · rw [Finset.sum_add_distrib, (hpow e d k he).2 (by omega), ZModUnitSums.sum_pow_range e he (d + k) (by omega),
      Nat.sub_self, pow_zero, Nat.choose_self, Nat.cast_one, add_zero]
    ring
  · intro c hc hcd
    have hc' : c < d := by have := Finset.mem_range.1 hc; omega
    rw [Finset.sum_add_distrib, (hpow e c k he).1 (by omega), ZModUnitSums.sum_pow_range e he (c + k) (by omega),
      add_zero, mul_zero]
  · intro h; exact absurd (Finset.mem_range.2 (Nat.lt_succ_self d)) h

end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.PowerSumPolynomial
end
section

open scoped Classical

namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.FermatInnerSum

theorem pq_eq_sum_univ (e k q : ℕ) [NeZero e] :
    PowerSumPolynomial.CarrySum e k q = ∑ z : ZMod e, z ^ k * (if e ≤ q + z.val then (1 : ZMod e) else 0) := by
  unfold PowerSumPolynomial.CarrySum
  rw [← ZModUnitSums.sum_range_eq_univ e (fun z => z ^ k * (if e ≤ q + z.val then (1 : ZMod e) else 0))]
  refine Finset.sum_congr rfl (fun s hs => ?_)
  rw [ZMod.val_natCast, Nat.mod_eq_of_lt (Finset.mem_range.1 hs)]

theorem inv_pow_fermat (e d k : ℕ) (he : e.Prime) (T : ZMod e) (hT : T ≠ 0) (hdk : d + k + 2 = e) :
    T⁻¹ * T⁻¹ ^ k = T ^ d := by
  have := Fact.mk he
  have h1 : T ^ d * T ^ (k + 1) = 1 := by
    rw [← pow_add, show d + (k + 1) = e - 1 by omega, ZMod.pow_card_sub_one_eq_one hT]
  rw [← pow_succ', inv_pow]
  exact (eq_inv_of_mul_eq_one_left h1).symm

theorem inner_y (e d k q t : ℕ) (he : e.Prime) (ht : ¬ e ∣ t) (hk : 0 < k) (hdk : d + k + 2 = e) :
    (t : ZMod e)⁻¹ * ∑ y ∈ (Finset.range e).filter (fun y => 0 < y),
      (y : ZMod e) ^ k * (if e ≤ q + t * y % e then (1 : ZMod e) else 0) = (t : ZMod e) ^ d * PowerSumPolynomial.CarrySum e k q := by
  have : NeZero e := ⟨he.ne_zero⟩
  have := Fact.mk he
  set T : ZMod e := (t : ZMod e) with hTdef
  have hT : T ≠ 0 := by rw [hTdef, Ne, ZMod.natCast_eq_zero_iff]; exact ht
  rw [Finset.sum_filter_of_ne (fun y _ hy => by
    rcases Nat.eq_zero_or_pos y with h | h
    · subst h; simp [zero_pow hk.ne'] at hy
    · exact h)]
  have h2 : ∀ y ∈ Finset.range e, (y : ZMod e) ^ k * (if e ≤ q + t * y % e then (1 : ZMod e) else 0) =
      (fun z : ZMod e => z ^ k * (if e ≤ q + (T * z).val then (1 : ZMod e) else 0)) (y : ZMod e) := by
    intro y _
    simp only [hTdef]
    rw [← Nat.cast_mul, ZMod.val_natCast]
  rw [Finset.sum_congr rfl h2,
    ZModUnitSums.sum_range_eq_univ e (fun z : ZMod e => z ^ k * (if e ≤ q + (T * z).val then (1 : ZMod e) else 0))]
  rw [Fintype.sum_equiv (Equiv.mulLeft₀ T hT) _
    (fun w : ZMod e => (T⁻¹ * w) ^ k * (if e ≤ q + w.val then (1 : ZMod e) else 0))
    (fun z => by
      show z ^ k * _ = (T⁻¹ * (T * z)) ^ k * (if e ≤ q + (T * z).val then (1 : ZMod e) else 0)
      rw [inv_mul_cancel_left₀ hT])]
  simp_rw [mul_pow, mul_assoc]
  rw [← Finset.mul_sum, ← mul_assoc, inv_pow_fermat e d k he T hT hdk, pq_eq_sum_univ]

end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.FermatInnerSum
end
section

open scoped Classical

namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.DigitSubstitution

theorem subst_x (N N' e d k i : ℕ) [NeZero N] (hdiv : e ∣ N) (u : ZMod N) (hu : IsUnit u)
    (hud : (ZMod.castHom hdiv (ZMod e) u) ^ d = 1) :
    ∑ t ∈ (Finset.range N).filter (fun t => Nat.Coprime t N),
      (t : ZMod e) ^ d * PowerSumPolynomial.CarrySum e k (((t : ZMod N) * u ^ i).val / N') =
    ∑ x ∈ (Finset.range N).filter (fun x => Nat.Coprime x N), (x : ZMod e) ^ d * PowerSumPolynomial.CarrySum e k (x / N') := by
  set c := ZMod.castHom hdiv (ZMod e) with hc
  have hcast : ∀ t : ℕ, c (t : ZMod N) = (t : ZMod e) := fun t => map_natCast c t
  obtain ⟨V, hV⟩ := hu
  have h1 := ZModUnitSums.sum_coprime_eq_units N (fun a : ZMod N => (c a) ^ d * PowerSumPolynomial.CarrySum e k ((a * u ^ i).val / N'))
  have h2 := ZModUnitSums.sum_coprime_eq_units N (fun a : ZMod N => (c a) ^ d * PowerSumPolynomial.CarrySum e k (a.val / N'))
  simp only [hcast] at h1 h2
  rw [h1]
  have h3 : ∀ x ∈ (Finset.range N).filter (fun x => Nat.Coprime x N),
      (x : ZMod e) ^ d * PowerSumPolynomial.CarrySum e k (x / N') = (x : ZMod e) ^ d * PowerSumPolynomial.CarrySum e k ((x : ZMod N).val / N') := by
    intro x hx; rw [ZMod.val_natCast, Nat.mod_eq_of_lt (Finset.mem_range.1 (Finset.mem_filter.1 hx).1)]
  rw [Finset.sum_congr rfl h3, h2]
  exact Fintype.sum_equiv (Equiv.mulRight (V ^ i)) _ _ (fun a => by
    simp only [Equiv.coe_mulRight]
    rw [Units.val_mul, Units.val_pow_eq_pow_val, hV, map_mul, mul_pow, map_pow, ← pow_mul, mul_comm i d, pow_mul,
      hud, one_pow, mul_one])

theorem digits (N N' e d k : ℕ) (he : e.Prime) (hN : N = e * N') (hN' : 0 < N') (hd : 0 < d) :
    ∑ x ∈ (Finset.range N).filter (fun x => Nat.Coprime x N), (x : ZMod e) ^ d * PowerSumPolynomial.CarrySum e k (x / N') =
    ∑ w ∈ (Finset.range N').filter (fun w => Nat.Coprime w N'),
      ∑ q ∈ Finset.range e, ((N' * q + w : ℕ) : ZMod e) ^ d * PowerSumPolynomial.CarrySum e k q := by
  subst hN
  rw [Finset.sum_filter, Finset.sum_filter]
  have h1 : ∀ x ∈ Finset.range (e * N'),
      (if Nat.Coprime x (e * N') then (x : ZMod e) ^ d * PowerSumPolynomial.CarrySum e k (x / N') else 0) =
      if Nat.Coprime x N' then (x : ZMod e) ^ d * PowerSumPolynomial.CarrySum e k (x / N') else 0 := by
    intro x _
    by_cases h2 : Nat.Coprime x N'
    · by_cases h3 : Nat.Coprime x e
      · rw [if_pos (Nat.coprime_mul_iff_right.2 ⟨h3, h2⟩), if_pos h2]
      · have h4 : e ∣ x := by
          rw [Nat.coprime_comm, he.coprime_iff_not_dvd, not_not] at h3; exact h3
        rw [if_neg (fun h => h3 (Nat.coprime_mul_iff_right.1 h).1), if_pos h2, (ZMod.natCast_eq_zero_iff x e).2 h4, zero_pow hd.ne', zero_mul]
    · rw [if_neg (fun h => h2 (Nat.coprime_mul_iff_right.1 h).2), if_neg h2]
  rw [Finset.sum_congr rfl h1, mul_comm e N', ZModUnitSums.sum_range_mul, Finset.sum_comm]
  refine Finset.sum_congr rfl (fun w hw => ?_)
  have hw' := Finset.mem_range.1 hw
  have h5 : ∀ q : ℕ, (N' * q + w) / N' = q := fun q => by
    rw [add_comm, Nat.add_mul_div_left w q hN', Nat.div_eq_of_lt hw', zero_add]
  simp_rw [Nat.coprime_mul_left_add_left, h5]
  by_cases hc : Nat.Coprime w N'
  · simp only [if_pos hc]
  · simp only [if_neg hc, Finset.sum_const_zero]

end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.DigitSubstitution
end
section

open scoped Classical

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
open DworkFamily

namespace MomentFormula

theorem t_term (N N' e n u d k t : ℕ) (he : e.Prime) (ht : ¬ e ∣ t) (hk : 0 < k) (hdk : d + k + 2 = e) :
    ∑ y ∈ (Finset.range e).filter (fun y => 0 < y), (y : ZMod e) ^ k *
      ((t : ZMod e)⁻¹ * ((((Finset.range n).filter
        (fun i => e ≤ qd N N' t ((u : ZMod N) ^ i) + t * y % e)).card : ℕ) : ZMod e)) =
    ∑ i ∈ Finset.range n, (t : ZMod e) ^ d * PowerSumPolynomial.CarrySum e k (qd N N' t ((u : ZMod N) ^ i)) := by
  have h : ∀ i ∈ Finset.range n, (t : ZMod e) ^ d * PowerSumPolynomial.CarrySum e k (qd N N' t ((u : ZMod N) ^ i)) =
      (t : ZMod e)⁻¹ * ∑ y ∈ (Finset.range e).filter (fun y => 0 < y),
        (y : ZMod e) ^ k * (if e ≤ qd N N' t ((u : ZMod N) ^ i) + t * y % e then (1 : ZMod e) else 0) :=
    fun i _ => (FermatInnerSum.inner_y e d k _ t he ht hk hdk).symm
  rw [Finset.sum_congr rfl h]
  simp_rw [Finset.card_filter, Nat.cast_sum, Nat.cast_ite, Nat.cast_one, Nat.cast_zero, Finset.mul_sum]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl (fun i _ => Finset.sum_congr rfl (fun y _ => by ring))

theorem moment_eq (hpow : NzPow) (N n u e N' : ℕ) (hX : IsDworkParameterAnyRank N n u) (he : e.Prime) (hN : N = e * N')
    (hN' : 0 < N') (hdk : orderOf (u : ZMod e) + 2 < e) :
    ∑ y ∈ (Finset.range e).filter (fun y => 0 < y),
      (y : ZMod e) ^ (e - 2 - orderOf (u : ZMod e)) * UnitWeightedCarryCount N N' e n u y =
    (n : ZMod e) * ((Nat.totient N' : ZMod e) * ((-1) ^ (e - 2 - orderOf (u : ZMod e)) *
      (N' : ZMod e) ^ orderOf (u : ZMod e) * -((e - 2 - orderOf (u : ZMod e) + 1 : ℕ) : ZMod e)⁻¹)) := by
  have hdiv : e ∣ N := ⟨N', hN⟩
  have hn3 := hX.n3
  have hpowN : (u : ZMod N) ^ n = 1 := by rw [← hX.ord]; exact pow_orderOf_eq_one _
  have hu : IsUnit (u : ZMod N) := IsUnit.of_mul_eq_one ((u : ZMod N) ^ (n - 1)) (by
    rw [← pow_succ', Nat.sub_add_cancel (by omega), hpowN])
  have hpowe : (u : ZMod e) ^ n = 1 := by
    have := congrArg (ZMod.castHom hdiv (ZMod e)) hpowN
    rwa [map_pow, map_natCast, map_one] at this
  have hd0 : 0 < orderOf (u : ZMod e) :=
    Nat.pos_of_ne_zero (fun h0 => (orderOf_eq_zero_iff'.1 h0) n (by omega) hpowe)
  set d := orderOf (u : ZMod e) with hd
  set k := e - 2 - d with hkdef
  have hk : 0 < k := by omega
  have hdk' : d + k + 2 = e := by omega
  have hNz : NeZero N := ⟨by have := hX.three; omega⟩
  have hud : (ZMod.castHom hdiv (ZMod e) (u : ZMod N)) ^ d = 1 := by
    rw [map_natCast]; exact pow_orderOf_eq_one _
  have hT : ∀ t ∈ (Finset.range N).filter (fun t => Nat.Coprime t N), ¬ e ∣ t := by
    intro t ht h
    have hc := (Finset.mem_filter.1 ht).2
    have h1 : e ∣ Nat.gcd t N := Nat.dvd_gcd h hdiv
    rw [hc] at h1; exact he.one_lt.ne' (Nat.dvd_one.1 h1)
  have hcard : ((Finset.range N').filter (fun w => Nat.Coprime w N')).card = Nat.totient N' := by
    unfold Nat.totient
    exact congrArg Finset.card (Finset.filter_congr (fun w _ => Nat.coprime_comm))
  unfold UnitWeightedCarryCount
  simp_rw [Finset.mul_sum]
  rw [Finset.sum_comm]
  rw [Finset.sum_congr rfl (fun t ht => t_term N N' e n u d k t he (hT t ht) hk hdk')]
  rw [Finset.sum_comm]
  simp only [qd]
  rw [Finset.sum_congr rfl (fun i _ => DigitSubstitution.subst_x N N' e d k i hdiv (u : ZMod N) hu hud), Finset.sum_const,
    Finset.card_range, nsmul_eq_mul, DigitSubstitution.digits N N' e d k he hN hN' hd0,
    Finset.sum_congr rfl (fun w _ => PowerSumPolynomial.sum_pow_mul_zmod_eq hpow e d k N' w he hk hdk'), Finset.sum_const, nsmul_eq_mul, hcard]

end MomentFormula

theorem momentNonzero_holds (hpow : NzPow) : MomentNonzero := by
  intro N n u e N' hX he he2 hN hcop hN1 hprimes hdk
  rw [MomentFormula.moment_eq hpow N n u e N' hX he hN (by omega) hdk]
  have := Fact.mk he
  have hne : ∀ m : ℕ, ¬ e ∣ m → (m : ZMod e) ≠ 0 := fun m h h0 => h ((ZMod.natCast_eq_zero_iff m e).1 h0)
  have hphi : ¬ e ∣ Nat.totient N' := ZModUnitSums.not_dvd_totient he (by omega) hprimes
  have hNz : NeZero N := ⟨by have := hX.three; omega⟩
  have hn : ¬ e ∣ n := by
    intro h
    have h1 : n ∣ Nat.totient N := by
      rw [← hX.ord]; exact ZModUnitSums.orderOf_dvd_totient (by rw [hX.ord]; have := hX.n3; omega)
    rw [hN, Nat.totient_mul hcop, Nat.totient_prime he] at h1
    rcases (Nat.Prime.dvd_mul he).1 (h.trans h1) with h2 | h2
    · have := Nat.le_of_dvd (by have := he.two_le; omega) h2; omega
    · exact hphi h2
  have hN' : ¬ e ∣ N' := by
    intro h
    have h1 : e ∣ Nat.gcd e N' := Nat.dvd_gcd dvd_rfl h
    rw [hcop] at h1; exact he.one_lt.ne' (Nat.dvd_one.1 h1)
  refine mul_ne_zero (hne n hn) (mul_ne_zero (hne _ hphi) (mul_ne_zero (mul_ne_zero ?_ ?_) ?_))
  · exact pow_ne_zero _ (neg_ne_zero.2 one_ne_zero)
  · exact pow_ne_zero _ (hne N' hN')
  · refine neg_ne_zero.2 (inv_ne_zero (hne _ (fun h => ?_)))
    have := Nat.le_of_dvd (by omega) h; omega

end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
end
end
section

namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.CarryDigits

theorem sum_shift (m : ℕ) (f : ZMod (m + 1) → ℤ) (c : ZMod (m + 1)) :
    ∑ i : Fin (m + 1 - 1), f (c + 1 + ((i : ℕ) : ZMod (m + 1))) = ∑ k, f k - f c := by
  have h1 : ∑ k, f k = ∑ i : Fin (m + 1), f (c + 1 + ((i : ℕ) : ZMod (m + 1))) := by
    rw [← Equiv.sum_comp (Equiv.addLeft (c + 1)) f]
    apply Finset.sum_congr rfl
    intro i _
    congr 1
    simp only [Equiv.coe_addLeft]
    congr 1
    exact (ZMod.natCast_zmod_val (n := m + 1) i).symm
  rw [h1, Fin.sum_univ_castSucc]
  have h2 : c + 1 + (((Fin.last m : Fin (m + 1)) : ℕ) : ZMod (m + 1)) = c := by
    simp only [Fin.val_last]
    have : ((m : ℕ) : ZMod (m + 1)) + 1 = 0 := by
      rw [show ((m : ℕ) : ZMod (m + 1)) + 1 = ((m + 1 : ℕ) : ZMod (m + 1)) by push_cast; ring]
      exact ZMod.natCast_self (m + 1)
    rw [add_assoc, add_comm (1 : ZMod (m + 1)), this, add_zero]
  rw [h2]
  simp only [Fin.val_castSucc, add_sub_cancel_right]
  rfl

theorem val_add_carry (N : ℕ) [NeZero N] (a b : ZMod N) :
    (((a + b).val : ℕ) : ℤ) = (a.val : ℤ) + b.val - N * (if N ≤ a.val + b.val then 1 else 0) := by
  have ha := ZMod.val_lt a
  have hb := ZMod.val_lt b
  rw [ZMod.val_add]
  split_ifs with h
  · rw [Nat.mod_eq_sub_mod h, Nat.mod_eq_of_lt (by omega)]
    push_cast [h]
    ring
  · rw [Nat.mod_eq_of_lt (by omega)]
    simp

theorem digit_le (N' e Q s : ℕ) (hs : s < N') : N' * e ≤ N' * Q + s ↔ e ≤ Q := by
  constructor
  · intro h
    by_contra hc
    replace hc := not_le.mp hc
    have h3 := Nat.mul_le_mul_left N' (show Q + 1 ≤ e by omega)
    rw [mul_add, mul_one] at h3
    omega
  · intro h
    have h3 := Nat.mul_le_mul_left N' h
    omega

end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.CarryDigits
end
section

open scoped Classical

namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.ExponentSetSum
open DworkFamily

noncomputable def exponentSetWithZero (N n u : ℕ) : Finset (ZMod N) :=
  insert 0 ((Finset.range n).image (fun i => (u : ZMod N) ^ i))

theorem mem_pset_iff_eq_zero_or_inA (N n u : ℕ) (k : ZMod N) : k ∈ exponentSetWithZero N n u ↔ (k = 0 ∨ MemPowersMod N n u k) := by
  simp only [exponentSetWithZero, Finset.mem_insert, Finset.mem_image, Finset.mem_range, MemPowersMod]
  constructor
  · rintro (h | ⟨i, hi, h⟩)
    · exact Or.inl h
    · exact Or.inr ⟨i, hi, h.symm⟩
  · rintro (h | ⟨i, hi, h⟩)
    · exact Or.inl h
    · exact Or.inr ⟨i, hi, h.symm⟩

theorem zero_not_mem (m n u : ℕ) (hm : 1 ≤ m) (hord : orderOf (u : ZMod (m + 1)) = n) (hn : 0 < n) :
    (0 : ZMod (m + 1)) ∉ (Finset.range n).image (fun i => (u : ZMod (m + 1)) ^ i) := by
  have : Fact (1 < m + 1) := ⟨by omega⟩
  have hu : IsUnit (u : ZMod (m + 1)) := by
    apply IsUnit.of_pow_eq_one (n := n)
    · rw [← hord]; exact pow_orderOf_eq_one _
    · omega
  simp only [Finset.mem_image, not_exists, not_and]
  intro i _ h
  exact (hu.pow i).ne_zero h

theorem inj_pow (N n u : ℕ) (hord : orderOf (u : ZMod N) = n) :
    Set.InjOn (fun i => (u : ZMod N) ^ i) (↑(Finset.range n)) := by
  rw [Finset.coe_range, ← hord]
  exact pow_injOn_Iio_orderOf

theorem sum_entries (m n u : ℕ) (hm : 1 ≤ m) (hord : orderOf (u : ZMod (m + 1)) = n) (hn : 0 < n)
    (j : ZMod (m + 1)) (hj0 : -j ≠ 0) (hjA : ¬ MemPowersMod (m + 1) n u (-j)) (t : ZMod (m + 1)) :
    ((∑ i : Fin (m + 1 - 1), (t * DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.shiftedLabels (m + 1) n u j i).val : ℕ) : ℤ) =
      (∑ k, ((t * k).val : ℤ)) - ∑ i ∈ Finset.range n, ((t * (u : ZMod (m + 1)) ^ i).val : ℤ) +
        (m + 1 : ℤ) * (((Finset.range n).filter
          (fun i => m + 1 ≤ (t * (u : ZMod (m + 1)) ^ i).val + (t * j).val)).card : ℤ) := by
  push_cast
  unfold DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.shiftedLabels
  have hs := CarryDigits.sum_shift m (fun k => ((t * (lab (m + 1) n u k + j)).val : ℤ)) (-j)
  rw [hs]
  have hl : lab (m + 1) n u (-j) = -j := by
    unfold lab; rw [if_neg (not_or.mpr ⟨hj0, hjA⟩)]
  rw [hl, neg_add_cancel, mul_zero, ZMod.val_zero, Nat.cast_zero, sub_zero]
  have hsplit : ∀ k : ZMod (m + 1), ((t * (lab (m + 1) n u k + j)).val : ℤ) =
      ((t * (k + j)).val : ℤ) + (if k ∈ exponentSetWithZero (m + 1) n u then ((t * j).val : ℤ) - (t * (k + j)).val else 0) := by
    intro k
    unfold lab
    by_cases hk : k = 0 ∨ MemPowersMod (m + 1) n u k
    · rw [if_pos hk, if_pos ((mem_pset_iff_eq_zero_or_inA _ _ _ k).mpr hk), zero_add]; ring
    · rw [if_neg hk, if_neg (fun h => hk ((mem_pset_iff_eq_zero_or_inA _ _ _ k).mp h)), add_zero]
  rw [Finset.sum_congr rfl (fun k _ => hsplit k), Finset.sum_add_distrib, Finset.sum_ite_mem, Finset.univ_inter]
  have he := Equiv.sum_comp (Equiv.addRight j) (fun k => ((t * k).val : ℤ))
  simp only [Equiv.coe_addRight] at he
  rw [he]
  unfold exponentSetWithZero
  rw [Finset.sum_insert (zero_not_mem m n u hm hord hn), Finset.sum_image (inj_pow _ _ _ hord)]
  simp only [zero_add, sub_self, zero_add]
  have hc : ∀ i ∈ Finset.range n, ((t * j).val : ℤ) - ((t * ((u : ZMod (m + 1)) ^ i + j)).val : ℤ) =
      -((t * (u : ZMod (m + 1)) ^ i).val : ℤ) + (m + 1 : ℤ) *
        (if m + 1 ≤ (t * (u : ZMod (m + 1)) ^ i).val + (t * j).val then 1 else 0) := by
    intro i _
    rw [mul_add, CarryDigits.val_add_carry]
    push_cast
    ring
  rw [Finset.sum_congr rfl hc, Finset.sum_add_distrib, Finset.sum_neg_distrib, ← Finset.mul_sum, Finset.sum_boole]
  ring

end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.ExponentSetSum
end
section

open scoped Classical

namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
open DworkFamily

namespace CarryCriterion

theorem carry_iff (m N' e t y : ℕ) (hN : m + 1 = e * N') (hN' : 0 < N') (a : ZMod (m + 1)) :
    (m + 1 ≤ ((t : ZMod (m + 1)) * a).val + ((t : ZMod (m + 1)) * ((N' * y : ℕ) : ZMod (m + 1))).val) ↔
      e ≤ qd (m + 1) N' t a + t * y % e := by
  have h1 : ((t : ZMod (m + 1)) * ((N' * y : ℕ) : ZMod (m + 1))).val = N' * (t * y % e) := by
    rw [← Nat.cast_mul, ZMod.val_natCast, hN, show t * (N' * y) = N' * (t * y) by ring, mul_comm e N',
      Nat.mul_mod_mul_left]
  rw [h1]
  unfold qd
  have hx := ZMod.val_lt ((t : ZMod (m + 1)) * a)
  set x := ((t : ZMod (m + 1)) * a).val
  have hd := Nat.div_add_mod x N'
  have hmod := Nat.mod_lt x hN'
  rw [← CarryDigits.digit_le N' e (x / N' + t * y % e) (x % N') hmod, hN, mul_comm e N']
  constructor <;> intro h <;> nlinarith

end CarryCriterion

theorem carryFormula_holds : CarryFormula := by
  intro N n u e N' hpar he he2 hN hcop hN'
  obtain ⟨m, rfl⟩ : ∃ m, N = m + 1 := ⟨N - 1, by have := hpar.three; omega⟩
  have hm : 1 ≤ m := by have := hpar.three; omega
  have hn : 0 < n := hpar.np.pos
  have hord := hpar.ord
  refine ⟨∑ t ∈ (Finset.range (m + 1)).filter (fun t => Nat.Coprime t (m + 1)),
    ((((∑ k, (((t : ZMod (m + 1)) * k).val : ℤ)) -
      ∑ i ∈ Finset.range n, (((t : ZMod (m + 1)) * (u : ZMod (m + 1)) ^ i).val : ℤ)) / (m + 1 : ℤ) : ℤ) : ZMod e) *
        (t : ZMod e)⁻¹, ?_⟩
  intro y hy0 hye
  set j : ZMod (m + 1) := ((N' * y : ℕ) : ZMod (m + 1)) with hjdef
  have hj0 : j ≠ 0 := by
    intro h
    rw [hjdef, ZMod.natCast_eq_zero_iff, hN] at h
    have h2 : e ∣ y := Nat.dvd_of_mul_dvd_mul_right (show 0 < N' by omega) (by rw [mul_comm N' y] at h; exact h)
    have := Nat.le_of_dvd hy0 h2
    omega
  have hjA : ¬ MemPowersMod (m + 1) n u (-j) := by
    rintro ⟨i, _, hi⟩
    have : Fact (1 < m + 1) := ⟨by omega⟩
    have hu : IsUnit (u : ZMod (m + 1)) := by
      apply IsUnit.of_pow_eq_one (n := n)
      · rw [← hord]; exact pow_orderOf_eq_one _
      · omega
    have hjU : IsUnit j := by
      have h3 : IsUnit (-j) := hi ▸ hu.pow i
      simpa using h3.neg
    have h4 : j * (e : ZMod (m + 1)) = 0 := by
      rw [hjdef, ← Nat.cast_mul, ZMod.natCast_eq_zero_iff, hN]
      exact ⟨y, by ring⟩
    have h5 := (hjU.mul_right_eq_zero).mp h4
    rw [ZMod.natCast_eq_zero_iff, hN] at h5
    have h6 := Nat.le_of_dvd (by have := he.pos; omega) h5
    have h7 : e * 2 ≤ e * N' := Nat.mul_le_mul_left e (by omega)
    have := he.pos
    omega
  unfold DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.phi UnitWeightedCarryCount
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro t _
  have hw : ((DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.wt (m + 1) (m + 1 - 1) (shiftedLabels (m + 1) n u j) (t : ZMod (m + 1)) : ℕ) : ℤ) =
      ((∑ k, (((t : ZMod (m + 1)) * k).val : ℤ)) -
        ∑ i ∈ Finset.range n, (((t : ZMod (m + 1)) * (u : ZMod (m + 1)) ^ i).val : ℤ)) / (m + 1 : ℤ) +
      (((Finset.range n).filter (fun i => e ≤ qd (m + 1) N' t ((u : ZMod (m + 1)) ^ i) + t * y % e)).card : ℤ) := by
    unfold DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.wt
    rw [Int.natCast_div, ExponentSetSum.sum_entries m n u hm hord hn j (neg_ne_zero.mpr hj0) hjA]
    rw [Finset.filter_congr (fun i _ => CarryCriterion.carry_iff m N' e t y hN (by omega) ((u : ZMod (m + 1)) ^ i))]
    push_cast
    rw [Int.add_mul_ediv_left _ _ (by positivity)]
  rw [← Int.cast_natCast, hw]
  push_cast
  ring

end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter

end
section

open scoped Classical Pointwise
open CharactersWithLocalConditions AutomorphyLiftingStatement

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂
open DworkFamily DworkFamily.M DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter

def TorFour : Prop := ∀ (N n u : ℕ) (P : Ideal Zb) (Q : ℕ), IsDworkParameterAnyRank N n u → Std N P Q →
  ∃ g : Zb ⧸ P, g ∈ FQx P Q ∧ (∀ r : ℕ, 0 < r → r < N → (g ^ r) ^ ((Q - 1) / N) ≠ 1) ∧
    ∀ i : ZMod N, TorusJacobiSum₃ N P Q (bj N n u i) =
      (((Q - 1) / N : ℕ) : Qb) * ∑ r ∈ Finset.range N, chr N P Q (g ^ r) ^ i.val * tor N n u P (g ^ r) 0 Q

def TorusJacobiSumReduction : Prop := ∀ (N n u : ℕ) (P : Ideal Zb) (Q : ℕ) (j : ZMod N), IsDworkParameterAnyRank N n u → Std N P Q → Q.Prime →
  IsAdmissibleShift₂ N n u j →
  TorusJacobiSum₃ N P Q (bj N n u (-j)) = -((Q : Qb) - 1) * fermatJacobiTwistedCount N (N - 1) (shiftedLabels N n u j) P Q

end DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂
end
end
section

open scoped Classical Pointwise
open CharactersWithLocalConditions AutomorphyLiftingStatement

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂
namespace TorusSumBound
open DworkFamily DworkFamily.M DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter

variable {p : ℕ} [Fact p.Prime]

lemma norm_map_algInt_le_one (j : Qb →+* Ql p) (z : Zb) : ‖j (z : Qb)‖ ≤ 1 := DefiniteUnitaryGroup.int_norm j z

lemma norm_sub_lt_one_of_residue_eq_residue {x y : Ql p} (hx : ‖x‖ ≤ 1) (hy : ‖y‖ ≤ 1) (h : rs p x = rs p y) : ‖x - y‖ < 1 := by
  have hx' : x ∈ Ol p := AutomorphyLiftingStatement.mem_padicClosureIntegers_iff_norm_le_one₂.2 hx
  have hy' : y ∈ Ol p := AutomorphyLiftingStatement.mem_padicClosureIntegers_iff_norm_le_one₂.2 hy
  unfold rs at h
  rw [dif_pos hx', dif_pos hy', ← sub_eq_zero, ← map_sub, IsLocalRing.residue_eq_zero_iff,
    Valuation.mem_maximalIdeal_iff] at h
  have e : ((⟨x, hx'⟩ - ⟨y, hy'⟩ : Ol p) : Ql p) = x - y := rfl
  rw [← e, ← PadicAlgCl.valuation_coe]
  exact_mod_cast h

lemma residue_eq_of_norm_sub_lt_one {x y : Ql p} (hx : ‖x‖ ≤ 1) (h : ‖x - y‖ < 1) : rs p x = rs p y := by
  have hy : ‖y‖ ≤ 1 := by
    have e : y = x - (x - y) := by ring
    rw [e, sub_eq_add_neg]
    refine (IsUltrametricDist.norm_add_le_max _ _).trans (max_le hx ?_)
    rw [norm_neg]
    exact h.le
  have hx' : x ∈ Ol p := AutomorphyLiftingStatement.mem_padicClosureIntegers_iff_norm_le_one₂.2 hx
  have hy' : y ∈ Ol p := AutomorphyLiftingStatement.mem_padicClosureIntegers_iff_norm_le_one₂.2 hy
  unfold rs
  rw [dif_pos hx', dif_pos hy', ← sub_eq_zero, ← map_sub, IsLocalRing.residue_eq_zero_iff,
    Valuation.mem_maximalIdeal_iff]
  have e : ((⟨x, hx'⟩ - ⟨y, hy'⟩ : Ol p) : Ql p) = x - y := rfl
  rw [← e, ← PadicAlgCl.valuation_coe] at h
  exact_mod_cast h

lemma sum_lt {ι : Type} (s : Finset ι) (f : ι → Ql p) (h : ∀ i ∈ s, ‖f i‖ < 1) : ‖∑ i ∈ s, f i‖ < 1 :=
  Finset.sum_induction f (fun x => ‖x‖ < 1)
    (fun _ _ ha hb => (IsUltrametricDist.norm_add_le_max _ _).trans_lt (max_lt ha hb)) (by simp) h

lemma tor_small {N n u : ℕ} {P : Ideal Zb} {Q : ℕ} (h1 : SkFin) (h5 : SkSplit) (j : Qb →+* Ql p)
    (hpar : IsDworkParameterAnyRank N n u) (hs : Std N P Q) (hQ : ‖(Q : Ql p)‖ = 1)
    (hC : ∀ c τ : Zb ⧸ P, c ∈ FQx P Q → c ^ ((Q - 1) / N) ≠ 1 → τ ^ Q = τ →
      rs p (j (cnt N n u P c τ Q)) = rs p (j (cnt N n u P c 0 Q)))
    (hI : ∀ c τ : Zb ⧸ P, c ∈ FQx P Q → c ^ ((Q - 1) / N) ≠ 1 → τ ^ Q = τ → j (cnt N n u P c τ Q) ∈ Ol p)
    {c : Zb ⧸ P} (hc : c ∈ FQx P Q) (hc1 : c ^ ((Q - 1) / N) ≠ 1) : ‖j (tor N n u P c 0 Q)‖ < 1 := by
  obtain ⟨bd, hbd, hsum⟩ := h5 N n u P Q c hpar hs hc
  obtain ⟨hmem, hcard⟩ := h1 N P Q hs
  have Q1 : 1 < Q := hs.2.2.1
  have z0 : (0 : Zb ⧸ P) ^ Q = 0 := zero_pow (by omega)
  have key : (Q : Qb) * tor N n u P c 0 Q = ∑ τ ∈ fq P Q, (cnt N n u P c 0 Q - cnt N n u P c τ Q) := by
    have e1 : ∀ τ ∈ fq P Q, cnt N n u P c 0 Q - cnt N n u P c τ Q =
        tor N n u P c 0 Q - tor N n u P c τ Q := fun τ hτ => by
      rw [hbd τ ((hmem τ).1 hτ), hbd 0 z0]; ring
    rw [Finset.sum_congr rfl e1, Finset.sum_sub_distrib, Finset.sum_const, hcard, hsum, nsmul_eq_mul, sub_zero]
  have t : ‖j ((Q : Qb) * tor N n u P c 0 Q)‖ < 1 := by
    rw [key, map_sum]
    refine sum_lt _ _ fun τ hτ => ?_
    rw [map_sub]
    exact norm_sub_lt_one_of_residue_eq_residue (AutomorphyLiftingStatement.mem_padicClosureIntegers_iff_norm_le_one₂.1 (hI c 0 hc hc1 z0)) (AutomorphyLiftingStatement.mem_padicClosureIntegers_iff_norm_le_one₂.1 (hI c τ hc hc1 ((hmem τ).1 hτ)))
      (hC c τ hc hc1 ((hmem τ).1 hτ)).symm
  rwa [map_mul, map_natCast, norm_mul, hQ, one_mul] at t

end TorusSumBound

open DworkFamily DworkFamily.M DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter TorusSumBound in
theorem twTor_of (h1 : SkFin) (h2 : SkStd) (h5 : SkSplit) (h9 : SkInt) (hv : TwV) (hf : TorFour)
    (hl : TorusJacobiSumReduction) : TwTor := by
  intro N n u p _ j J B hpar hpN hC hI P hP hoff hQ hpP hNP j₁ j₂ hv₁ hv₂
  have hN0 : 0 < N := hpar.odd.pos
  have pp : p.Prime := Fact.out
  have hs : Std N P (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P) := h2 N P hN0 hP hNP hQ
  have := AutomorphyLiftingStatement.fd_cyc hN0
  have := nf (AutomorphyLiftingStatement.cyc N)
  have := hP
  obtain ⟨φ, hF⟩ := exists_frob (AutomorphyLiftingStatement.cyc N) P
  have hs2 : 2 ≤ N - 1 := by have := hpar.three; omega
  have jint : ∀ jj, IsAdmissibleShift₂ N n u jj →
      ‖j (fermatJacobiTwistedCount N (N - 1) (shiftedLabels N n u jj) P (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P))‖ ≤ 1 := fun jj hjj => by
    obtain ⟨ha0, hasum⟩ := hv N n u hpar jj hjj
    have e := J.frob N (N - 1) (shiftedLabels N n u jj) P φ hN0 hpN hs2 ha0 hasum hP hpP hNP hF
    have e2 : j (fermatJacobiTwistedCount N (N - 1) (shiftedLabels N n u jj) P (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P)) =
        (-1) ^ (N - 1) * ((J.th N (N - 1) (shiftedLabels N n u jj) φ⁻¹ : Ol p) : Ql p) := by
      rw [e, ← mul_assoc, ← mul_pow, neg_one_mul, neg_neg, one_pow, one_mul]
    rw [e2, norm_mul, norm_pow, norm_neg, norm_one, one_pow, one_mul]
    exact AutomorphyLiftingStatement.mem_padicClosureIntegers_iff_norm_le_one₂.1 (J.th N (N - 1) (shiftedLabels N n u jj) φ⁻¹ : Ol p).2
  have hj1 := jint j₁ hv₁
  have hC' := hC P hP hoff hQ
  have hI' := hI P hP hoff hQ
  generalize hQd : GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P = Q at hs hC' hI' hQ hj1 ⊢
  have Q1 : 1 < Q := hs.2.2.1
  have hNn : ‖(N : Ql p)‖ = 1 := DworkFamily.StickelbergerRootsOfUnity.nat_norm_one pp DefiniteUnitaryGroup.norm_prime_lt_one₇ hpN
  have hQn : ‖(Q : Ql p)‖ = 1 := by
    refine DworkFamily.StickelbergerRootsOfUnity.nat_norm_one pp DefiniteUnitaryGroup.norm_prime_lt_one₇ fun hd => ?_
    have e := (Nat.prime_dvd_prime_iff_eq pp hQ).1 hd
    obtain ⟨r, f, hr, hrP, hQr⟩ := hs.2.2.2.2
    have f0 : f ≠ 0 := by rintro rfl; rw [pow_zero] at hQr; omega
    apply hpP
    rw [e, hQr, Nat.cast_pow]
    exact Ideal.pow_mem_of_mem P hrP f (Nat.pos_of_ne_zero f0)
  have := hP.isPrime
  obtain ⟨g, hg, hgr, hT⟩ := hf N n u P Q hpar hs
  obtain ⟨-, -, hchr, hchr1⟩ := h9 N n u P Q hpar hs
  have e1 := hl N n u P Q j₁ hpar hs hQ hv₁
  have e2 := hl N n u P Q j₂ hpar hs hQ hv₂
  rw [hT] at e1 e2
  have hNQ : N ∣ Q - 1 := (Nat.modEq_iff_dvd' Q1.le).1 hs.2.2.2.1.symm
  have hM : ((N : ℕ) : Qb) * (((Q - 1) / N : ℕ) : Qb) = (Q : Qb) - 1 := by
    rw [← Nat.cast_mul, Nat.mul_div_cancel' hNQ, Nat.cast_sub Q1.le, Nat.cast_one]
  have hM0 : (((Q - 1) / N : ℕ) : Qb) ≠ 0 := by
    intro h0
    rw [h0, mul_zero] at hM
    have : (Q : Qb) = 1 := (sub_eq_zero.1 hM.symm)
    have : Q = 1 := by exact_mod_cast this
    omega
  set S : ℕ → Qb := fun r => (chr N P Q (g ^ r) ^ (-j₁).val - chr N P Q (g ^ r) ^ (-j₂).val) *
    tor N n u P (g ^ r) 0 Q with hS
  have hdiff : (N : Qb) * (fermatJacobiTwistedCount N (N - 1) (shiftedLabels N n u j₂) P Q - fermatJacobiTwistedCount N (N - 1) (shiftedLabels N n u j₁) P Q) =
      ∑ r ∈ Finset.range N, S r := by
    apply mul_left_cancel₀ hM0
    have e3 : ∑ r ∈ Finset.range N, S r = ∑ r ∈ Finset.range N, chr N P Q (g ^ r) ^ (-j₁).val *
        tor N n u P (g ^ r) 0 Q - ∑ r ∈ Finset.range N, chr N P Q (g ^ r) ^ (-j₂).val * tor N n u P (g ^ r) 0 Q := by
      rw [← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun r _ => by rw [hS]; ring
    rw [e3]
    linear_combination (-1 : Qb) * e1 + e2 + (fermatJacobiTwistedCount N (N - 1) (shiftedLabels N n u j₂) P Q -
      fermatJacobiTwistedCount N (N - 1) (shiftedLabels N n u j₁) P Q) * hM
  have hsmall : ‖j (∑ r ∈ Finset.range N, S r)‖ < 1 := by
    rw [map_sum]
    refine sum_lt _ _ fun r hr => ?_
    simp only [hS]
    by_cases hr0 : r = 0
    · subst hr0
      rw [pow_zero, hchr1 1 (one_pow _), one_pow, one_pow, sub_self, zero_mul, map_zero, norm_zero]
      exact one_pos
    have hgr' : g ^ r ∈ FQx P Q := ⟨by rw [← pow_mul, mul_comm, pow_mul, hg.1], pow_ne_zero _ hg.2⟩
    have t := tor_small h1 h5 j hpar hs hQn hC' hI' hgr' (hgr r (Nat.pos_of_ne_zero hr0) (Finset.mem_range.1 hr))
    obtain ⟨z, hz⟩ := hchr (g ^ r)
    have hz1 := norm_map_algInt_le_one j z
    rw [← hz] at hz1
    have hb : ‖j (chr N P Q (g ^ r) ^ (-j₁).val - chr N P Q (g ^ r) ^ (-j₂).val)‖ ≤ 1 := by
      rw [map_sub, map_pow, map_pow, sub_eq_add_neg]
      refine (IsUltrametricDist.norm_add_le_max _ _).trans (max_le ?_ ?_)
      · rw [norm_pow]; exact pow_le_one₀ (norm_nonneg _) hz1
      · rw [norm_neg, norm_pow]; exact pow_le_one₀ (norm_nonneg _) hz1
    rw [map_mul, norm_mul]
    exact (mul_le_of_le_one_left (norm_nonneg _) hb).trans_lt t
  rw [← hdiff, map_mul, map_natCast, norm_mul, hNn, one_mul, map_sub] at hsmall
  refine residue_eq_of_norm_sub_lt_one hj1 ?_
  rw [← norm_neg, neg_sub]
  exact hsmall

end DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂
end
end
section

open scoped Classical Pointwise
open CharactersWithLocalConditions AutomorphyLiftingStatement

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂
namespace TorusSumReindex
open DworkFamily DworkFamily.M DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSumEvaluation

lemma torusSum_reindex {N s s' : ℕ} {P : Ideal Zb} {Q : ℕ} (e : Fin s' ≃ Fin s) (b : Fin s → ZMod N) :
    TSg N s P Q b = TSg N s' P Q (fun i => b (e i)) := by
  unfold TSg
  refine Finset.sum_equiv (Equiv.arrowCongr e.symm (Equiv.refl _)) (fun y => ?_) (fun y _ => ?_)
  · simp only [Finset.mem_filter, Fintype.mem_piFinset, Equiv.arrowCongr_apply, Equiv.refl_apply,
      Function.comp_apply, Equiv.symm_symm]
    constructor
    · rintro ⟨h1, h2⟩
      exact ⟨fun i => h1 _, by rw [← h2]; exact Fintype.sum_equiv e _ _ (fun _ => rfl)⟩
    · rintro ⟨h1, h2⟩
      refine ⟨fun i => by simpa using h1 (e.symm i), ?_⟩
      rw [← h2]; exact (Fintype.sum_equiv e _ _ (fun _ => rfl)).symm
  · simp only [Equiv.arrowCongr_apply, Equiv.refl_apply, Function.comp_apply, Equiv.symm_symm]
    exact Fintype.prod_equiv e.symm _ _ (fun i => by simp)

end TorusSumReindex

open DworkFamily DworkFamily.M DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSumEvaluation TorusSumReindex in
theorem torusJacobiSumReduction_of (h1 : SkFin) (hv : TwV) : TorusJacobiSumReduction := by
  intro N n u P Q j hpar hs hQ hvj
  have : Fact Q.Prime := ⟨hQ⟩
  have := hs.1
  have hN0 : 0 < N := hpar.odd.pos
  have : NeZero N := ⟨hN0.ne'⟩
  have hN3 := hpar.three
  obtain ⟨hfq, -⟩ := h1 N P Q hs
  have Q1 : 1 < Q := hs.2.2.1
  have hp : (Q : Zb) ∈ P := by
    obtain ⟨r, f, hr, hrP, hQr⟩ := hs.2.2.2.2
    have f0 : f ≠ 0 := by rintro rfl; rw [pow_zero] at hQr; omega
    rw [hQr, Nat.cast_pow]; exact Ideal.pow_mem_of_mem P hrP f (Nat.pos_of_ne_zero f0)
  have hm : ¬ Q ∣ N := fun h => hs.2.1 (by
    obtain ⟨k, hk⟩ := h
    rw [hk, Nat.cast_mul]; exact P.mul_mem_right _ hp)
  have hd : N ∣ Q - 1 := (Nat.modEq_iff_dvd' Q1.le).1 hs.2.2.2.1.symm
  have hMN : N - 1 + 1 = N := by omega
  have hs0 : 0 < N - 1 := by omega
  let c : Fin N := ⟨(-j + 1 : ZMod N).val, ZMod.val_lt _⟩
  let e : Fin (N - 1 + 1) ≃ Fin N := (finCongr hMN).trans (Equiv.addRight c)
  have he : ∀ i : Fin (N - 1 + 1), (((e i).val : ℕ) : ZMod N) = (i.val : ZMod N) + (-j + 1) := fun i => by
    simp only [e, c, Equiv.trans_apply, finCongr_apply, Equiv.coe_addRight, Fin.val_add, Fin.val_cast,
      ZMod.natCast_mod, Nat.cast_add, ZMod.natCast_zmod_val]
  obtain ⟨ha0, -⟩ := hv N n u hpar j hvj
  set b := bj N n u (-j) with hb
  have hcs : ∀ i : Fin (N - 1), b (e (Fin.castSucc i)) = -shiftedLabels N n u j i := fun i => by
    rw [hb, bj, he, shiftedLabels, Fin.coe_castSucc]
    ring_nf
  have hlab : lab N n u (-j) = -j := by
    unfold lab
    rw [if_neg]
    rintro (h | h)
    · exact hvj.1 (neg_eq_zero.1 h)
    · exact hvj.2 h
  have hk0 : b (e (Fin.last (N - 1))) = 0 := by
    rw [hb, bj, he, Fin.val_last]
    have e1 : (((N - 1 : ℕ) : ZMod N) + (-j + 1)) = -j := by
      rw [Nat.cast_sub (by omega : 1 ≤ N), ZMod.natCast_self]; ring
    rw [e1, hlab, sub_self]
  have t1 := torusJacobiSum_succ_of_exponent_zero hp hfq hN0 hm hd hs0 (fun i => b (e i)) (Fin.last (N - 1)) hk0 (fun i => by
    rw [Fin.succAbove_last, hcs]; exact neg_ne_zero.2 (ha0 i))
  have t2 := torusJacobiSum_eq_mul_fermatTwistedCount hp hfq hN0 hm hd hs0 (-shiftedLabels N n u j) (fun i => neg_ne_zero.2 (ha0 i))
  have e3 : (fun i => b (e ((Fin.last (N - 1)).succAbove i))) = -shiftedLabels N n u j := funext fun i => by
    rw [Fin.succAbove_last, hcs]; rfl
  rw [TS_eq_TSg, torusSum_reindex e, t1, e3, t2, neg_neg]
  ring

end DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂
end
end
section

open scoped Classical Pointwise
open CharactersWithLocalConditions AutomorphyLiftingStatement

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂.DworkScaling
open DworkFamily DworkFamily.M DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter

def scale₃ {K : Type} [CommRing K] (N : ℕ) (l : Kˣ) : (Fin N → K) ≃ (Fin N → K) where
  toFun x k := if k.val = 0 then (l : K) * x k else x k
  invFun x k := if k.val = 0 then ((l⁻¹ : Kˣ) : K) * x k else x k
  left_inv x := by funext k; by_cases h : k.val = 0 <;> simp [h]
  right_inv x := by funext k; by_cases h : k.val = 0 <;> simp [h]

lemma dw_scl_eq_dw_mul_pow {K : Type} [CommRing K] (N : ℕ) (c : K) (l : Kˣ) (x : Fin N → K) :
    dw N c 0 (scale₃ N l x) = dw N (c * (l : K) ^ N) 0 x := by
  unfold dw
  simp only [mul_zero, zero_mul, sub_zero]
  refine Finset.sum_congr rfl fun k _ => ?_
  by_cases h : k.val = 0 <;> simp [scale₃, h, mul_pow] <;> ring

lemma scale_ne_zero_iff {K : Type} [CommRing K] [IsDomain K] (N : ℕ) (l : Kˣ) (x : Fin N → K) :
    (∀ i, scale₃ N l x i ≠ 0) ↔ ∀ i, x i ≠ 0 := by
  refine forall_congr' fun i => ?_
  by_cases h : i.val = 0 <;> simp [scale₃, h]

lemma scl_pow_eq_mul_iff {K : Type} [CommRing K] [IsDomain K] (N Q : ℕ) (l : Kˣ) (hlQ : (l : K) ^ Q = l)
    (ξ x : Fin N → K) :
    (∀ i, scale₃ N l x i ^ Q = ξ i * scale₃ N l x i) ↔ ∀ i, x i ^ Q = ξ i * x i := by
  refine forall_congr' fun i => ?_
  by_cases h : i.val = 0
  · simp only [scale₃, Equiv.coe_fn_mk, h, if_true, mul_pow, hlQ]
    constructor
    · intro e
      apply mul_left_cancel₀ l.ne_zero
      rw [e]; ring
    · intro e; rw [e]; ring
  · simp [scale₃, h]


lemma torusCount_mul_pow (N n u : ℕ) (P : Ideal Zb) [P.IsPrime] (Q : ℕ) (c : Zb ⧸ P) (l : (Zb ⧸ P)ˣ)
    (hlQ : (l : Zb ⧸ P) ^ Q = l) : tor N n u P (c * (l : Zb ⧸ P) ^ N) 0 Q = tor N n u P c 0 Q := by
  have key : ∀ ξ : Fin N → Zb ⧸ P,
      Nat.card {x : Fin N → Zb ⧸ P // (∀ i, x i ≠ 0) ∧ dw N (c * (l : Zb ⧸ P) ^ N) 0 x = 0 ∧
        ∀ i, x i ^ Q = ξ i * x i} =
      Nat.card {x : Fin N → Zb ⧸ P // (∀ i, x i ≠ 0) ∧ dw N c 0 x = 0 ∧ ∀ i, x i ^ Q = ξ i * x i} := fun ξ =>
    Nat.card_congr (Equiv.subtypeEquiv (scale₃ N l) fun x => by
      rw [scale_ne_zero_iff, dw_scl_eq_dw_mul_pow, scl_pow_eq_mul_iff N Q l hlQ])
  unfold tor torusPointCount
  simp only [key]

lemma char_mul_pow_eq (N : ℕ) (P : Ideal Zb) (Q : ℕ) (hd : N ∣ Q - 1) (c l : Zb ⧸ P) (hl : l ^ (Q - 1) = 1) :
    chr N P Q (c * l ^ N) = chr N P Q c := by
  unfold chr
  rw [mul_pow, ← pow_mul, Nat.mul_div_cancel' hd, hl, mul_one]

lemma gen_ex {K : Type} [CommRing K] [IsDomain K] (Q : ℕ) (hQ : 1 < Q) (s : Finset K)
    (hs : ∀ x, x ∈ s → x ^ (Q - 1) = 1) (hc : s.card = Q - 1) : ∃ g : Kˣ, orderOf g = Q - 1 := by
  have : NeZero (Q - 1) := ⟨by omega⟩
  obtain ⟨ζ, hζ⟩ := IsCyclic.exists_ofOrder_eq_natCard (α := rootsOfUnity (Q - 1) K)
  refine ⟨ζ, ?_⟩
  rw [Subgroup.orderOf_coe, hζ]
  refine le_antisymm (card_rootsOfUnity K (Q - 1)) ?_
  have hinj := Nat.card_le_card_of_injective
    (fun x : s => (rootsOfUnity.mkOfPowEq (x : K) (hs x x.2) : rootsOfUnity (Q - 1) K)) ?_
  · rw [Nat.card_eq_finsetCard, hc] at hinj
    exact hinj
  intro a b h
  have h' := congrArg (fun z : rootsOfUnity (Q - 1) K => ((z : Kˣ) : K)) h
  simp only [rootsOfUnity.coe_mkOfPowEq] at h'
  exact Subtype.ext h'

lemma sum_per {β : Type*} [AddCommMonoid β] (f : ℕ → β) (N : ℕ) (hf : ∀ k, f (k + N) = f k) (M : ℕ) :
    ∑ k ∈ Finset.range (N * M), f k = M • ∑ r ∈ Finset.range N, f r := by
  have hp : ∀ M x, f (N * M + x) = f x := by
    intro M
    induction M with
    | zero => intro x; simp
    | succ M ih => intro x; rw [show N * (M + 1) + x = (N * M + x) + N by ring, hf, ih]
  induction M with
  | zero => simp
  | succ M ih =>
    rw [show N * (M + 1) = N * M + N by ring, Finset.sum_range_add, ih, succ_nsmul]
    simp only [hp]

lemma sum_gen {β : Type*} [AddCommMonoid β] {K : Type} [CommRing K] (s : Finset K) (g : Kˣ) (m : ℕ)
    (ho : orderOf g = m) (hsub : ∀ k, (g : K) ^ k ∈ s) (hc : s.card = m) (F : K → β) :
    ∑ c ∈ s, F c = ∑ k ∈ Finset.range m, F ((g : K) ^ k) := by
  have ho' : orderOf (g : K) = m := by rw [orderOf_units, ho]
  have inj : Set.InjOn (fun k : ℕ => (g : K) ^ k) ↑(Finset.range m) := by
    intro a ha b hb h
    refine pow_injOn_Iio_orderOf ?_ ?_ h
    · rw [Set.mem_Iio, ho']; simpa using ha
    · rw [Set.mem_Iio, ho']; simpa using hb
  have him : (Finset.range m).image (fun k : ℕ => (g : K) ^ k) = s := by
    refine Finset.eq_of_subset_of_card_le ?_ ?_
    · intro x hx
      obtain ⟨k, -, rfl⟩ := Finset.mem_image.mp hx
      exact hsub k
    · rw [Finset.card_image_of_injOn inj, hc, Finset.card_range]
  rw [← him, Finset.sum_image inj]

end DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂.DworkScaling
end
end
section

open scoped Classical Pointwise
open CharactersWithLocalConditions AutomorphyLiftingStatement

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂
open DworkFamily DworkFamily.M DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂.DworkScaling

theorem torFour_holds (h1 : SkFin) (h6 : SkFour) : TorFour := by
  intro N n u P Q hX hS
  have hP : P.IsMaximal := hS.1
  have := hP.isPrime
  have hQ : 1 < Q := hS.2.2.1
  have hd : N ∣ Q - 1 := (Nat.modEq_iff_dvd' hQ.le).mp hS.2.2.2.1.symm
  set e := (Q - 1) / N with he_def
  have he : N * e = Q - 1 := Nat.mul_div_cancel' hd
  have he0 : 0 < e := by
    rcases Nat.eq_zero_or_pos e with h | h
    · rw [h] at he; omega
    · exact h
  obtain ⟨hfq, hcard⟩ := h1 N P Q hS
  have hmem : ∀ x, x ∈ residueFieldNonzeroElements P Q ↔ x ^ Q = x ∧ x ≠ 0 := by
    intro x; simp [residueFieldNonzeroElements, Finset.mem_filter, hfq]
  have hpw : ∀ x, x ∈ residueFieldNonzeroElements P Q → x ^ (Q - 1) = 1 := by
    intro x hx
    obtain ⟨hx1, hx2⟩ := (hmem x).1 hx
    have h3 : x ^ (Q - 1) * x = 1 * x := by
      rw [← pow_succ, Nat.sub_add_cancel hQ.le, one_mul]; exact hx1
    exact mul_right_cancel₀ hx2 h3
  have hcx : (residueFieldNonzeroElements P Q).card = Q - 1 := by
    have h0 : (0 : Zb ⧸ P) ∈ fq P Q := by rw [hfq]; simp [zero_pow (by omega : Q ≠ 0)]
    rw [residueFieldNonzeroElements, Finset.filter_ne', Finset.card_erase_of_mem h0, hcard]
  obtain ⟨g, hg⟩ := gen_ex Q hQ (residueFieldNonzeroElements P Q) hpw hcx
  have hgo : orderOf (g : Zb ⧸ P) = Q - 1 := by rw [orderOf_units, hg]
  have hg1 : (g : Zb ⧸ P) ^ (Q - 1) = 1 := by rw [← hgo]; exact pow_orderOf_eq_one _
  have hgQ : (g : Zb ⧸ P) ^ Q = g := by
    rw [← Nat.sub_add_cancel hQ.le, pow_succ, hg1, one_mul]
  have hk : ∀ k : ℕ, (g : Zb ⧸ P) ^ k ∈ residueFieldNonzeroElements P Q := by
    intro k
    rw [hmem]
    refine ⟨?_, pow_ne_zero _ g.ne_zero⟩
    rw [← pow_mul, mul_comm, pow_mul, hgQ]
  refine ⟨g, (show (g : Zb ⧸ P) ^ Q = g ∧ (g : Zb ⧸ P) ≠ 0 from ⟨hgQ, g.ne_zero⟩), ?_, ?_⟩
  · intro r hr0 hrN
    rw [← pow_mul]
    refine pow_ne_one_of_lt_orderOf (Nat.mul_ne_zero (by omega) (by omega)) ?_
    rw [hgo, ← he]
    exact Nat.mul_lt_mul_of_pos_right hrN he0
  · intro i
    rw [h6 N n u P Q i hX hS, sum_gen (residueFieldNonzeroElements P Q) g (N * e) (hg.trans he.symm) hk (hcx.trans he.symm),
      sum_per _ N _ e, nsmul_eq_mul]
    intro k
    simp only [pow_add]
    rw [char_mul_pow_eq N P Q hd _ _ hg1, torusCount_mul_pow N n u P Q _ g hgQ]

end DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂

end
end
section

namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter

theorem twTor_holds : TwTor :=
  DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂.twTor_of DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums.skFin_holds DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums.skStd_holds DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums.skSplit_holds
    DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums.skInt_holds OddSumVanishing.twist_statement_holds
    (DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂.torFour_holds DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums.skFin_holds DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums.skFour_holds)
    (DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSum₂.torusJacobiSumReduction_of DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums.skFin_holds OddSumVanishing.twist_statement_holds)

end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter

end
section

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
namespace TraceNontrivialityTwo

theorem twNz_holds : TwNz := TwistNonzeroFromCarryMoment.nonvanishing_of_carry_of_moment carryFormula_holds (momentNonzero_holds NonzeroPower.nzpow)

theorem phiNonconstantOnShifts_holds : PhiNonconstantOnShifts := UnitMultiplication.phiNonconstantOnShifts_of_twNz twNz_holds

theorem trTwoL_of_heckeCharacterCongruentPhi (hk : HeckeCharacterCongruentPhi) : TrTwoL :=
  traceTwo_of_hecke_characters OddSumVanishing.twist_statement_holds twTor_holds twGal_holds hk phiNonconstantOnShifts_holds

theorem trTwoL_of_unitEval (U : DeRhamReciprocity.MonodromyResidualImage.PowerCosetSums.UnitEval) : TrTwoL :=
  trTwoL_of_heckeCharacterCongruentPhi (DeRhamReciprocity.MonodromyResidualImage.PowerCosetSums.of_unitEval U)

end TraceNontrivialityTwo
end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter

namespace DeRhamReciprocity.MonodromyResidualImage.TraceNontriviality

theorem trTwo_of_unitEval (U : DeRhamReciprocity.MonodromyResidualImage.PowerCosetSums.UnitEval) : TrTwo :=
  fun N n u _ j J B hpar hsq hnp norms_le_uniformBound hc hi =>
    DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.TraceNontrivialityTwo.trTwoL_of_unitEval U N n u j J B hpar hsq hnp norms_le_uniformBound hc hi

end DeRhamReciprocity.MonodromyResidualImage.TraceNontriviality

namespace DeRhamReciprocity.MonodromyResidualImage

theorem monodromyNontrivialSquarefree_of_unitEval (U : DeRhamReciprocity.MonodromyResidualImage.PowerCosetSums.UnitEval) : MonodromyNontrivialSquarefree :=
  monodromyNontrivialSquarefree_of_trTwoL (DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter.TraceNontrivialityTwo.trTwoL_of_unitEval U)

end DeRhamReciprocity.MonodromyResidualImage

end
end
