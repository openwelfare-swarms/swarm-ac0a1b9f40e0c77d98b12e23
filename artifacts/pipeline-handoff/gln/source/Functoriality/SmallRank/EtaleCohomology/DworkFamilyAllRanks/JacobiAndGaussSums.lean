import Mathlib
import Functoriality.SmallRank.GaloisRepresentations.DworkMonodromy.CharacterSums
section

open Finset
noncomputable section
namespace DworkFamily.DworkGeometryAllRanks.JacobiGaussSums

section cs
variable {F L : Type*} [Field F] [Fintype F] [DecidableEq F] [Field L]

omit [Fintype F] [DecidableEq F] in
theorem char_sum {ι : Type*} (ψ : AddChar F L) (S : Finset ι) (g : ι → F) :
    ψ (∑ i ∈ S, g i) = ∏ i ∈ S, ψ (g i) := by
  classical
  induction S using Finset.induction_on with
  | empty => simp
  | insert a S ha ih => rw [Finset.sum_insert ha, Finset.prod_insert ha, AddChar.map_add_eq_mul, ih]

theorem add_detect {s : ℕ} (ψ : AddChar F L) (hψ : ψ.IsPrimitive) (f : Fin s → F → L) :
    (Fintype.card F : L) * ∑ y ∈ (univ : Finset (Fin s → F)).filter (fun y => ∑ i, y i = 0), ∏ i, f i (y i)
      = ∑ t : F, ∏ i, ∑ y : F, f i y * ψ (y * t) := by
  have h1 : ∀ t : F, ∏ i, ∑ y : F, f i y * ψ (y * t)
      = ∑ y : Fin s → F, ∏ i, (f i (y i) * ψ (y i * t)) := by
    intro t
    rw [Finset.prod_univ_sum]
    simp
  simp_rw [h1]
  rw [Finset.sum_comm]
  have h2 : ∀ y : Fin s → F, ∑ t : F, ∏ i, (f i (y i) * ψ (y i * t))
      = (∏ i, f i (y i)) * (if ∑ i, y i = 0 then (Fintype.card F : L) else 0) := by
    intro y
    simp_rw [Finset.prod_mul_distrib]
    rw [← Finset.mul_sum]
    congr 1
    have h3 : ∀ t, ∏ i, ψ (y i * t) = ψ (t * ∑ i, y i) := by
      intro t
      rw [← char_sum, Finset.mul_sum]
      simp [mul_comm]
    simp_rw [h3]
    rw [AddChar.sum_mulShift (∑ i, y i) hψ]
    split_ifs <;> simp
  simp_rw [h2]
  rw [Finset.mul_sum, Finset.sum_filter]
  apply Finset.sum_congr rfl
  intro y _
  split_ifs <;> simp [mul_comm]

omit [DecidableEq F] in
theorem mul_sum_shift_eq_gaussSum₂ (χ : MulChar F L) (ψ : AddChar F L) {t : F} (ht : t ≠ 0) :
    χ t * ∑ y : F, χ y * ψ (y * t) = gaussSum χ ψ := by
  have := gaussSum_mulShift χ ψ (Units.mk0 t ht)
  simp only [Units.val_mk0] at this
  rw [← this, gaussSum]
  congr 1
  apply Finset.sum_congr rfl
  intro y _
  simp [AddChar.mulShift_apply, mul_comm]

theorem jac_gauss {s : ℕ} (hs : 0 < s) (χ : Fin s → MulChar F L) (h1 : ∀ i, χ i ≠ 1)
    (hp : ∀ t : F, t ≠ 0 → ∏ i, χ i t = 1) (ψ : AddChar F L) (hψ : ψ.IsPrimitive) :
    (Fintype.card F : L) * ∑ y ∈ (univ : Finset (Fin s → F)).filter (fun y => ∑ i, y i = 0), ∏ i, χ i (y i)
      = ((Fintype.card F : L) - 1) * ∏ i, gaussSum (χ i) ψ := by
  rw [add_detect ψ hψ (fun i => χ i), ← Finset.add_sum_erase _ _ (Finset.mem_univ (0 : F))]
  have z : ∏ i, ∑ y : F, χ i y * ψ (y * 0) = 0 := by
    apply Finset.prod_eq_zero (Finset.mem_univ (⟨0, hs⟩ : Fin s))
    simp [MulChar.sum_eq_zero_of_ne_one (h1 _)]
  have n : ∀ t ∈ (univ : Finset F).erase 0, ∏ i, ∑ y : F, χ i y * ψ (y * t) = ∏ i, gaussSum (χ i) ψ := by
    intro t ht
    have ht0 := (Finset.mem_erase.1 ht).1
    have := Finset.prod_congr (s₁ := (univ : Finset (Fin s))) rfl (fun i _ => mul_sum_shift_eq_gaussSum₂ (χ i) ψ ht0)
    rw [Finset.prod_mul_distrib, hp t ht0, one_mul] at this
    exact this
  rw [z, zero_add, Finset.sum_congr rfl n, Finset.sum_const, Finset.card_erase_of_mem (Finset.mem_univ _),
    Finset.card_univ, nsmul_eq_mul, Nat.cast_sub Fintype.card_pos]
  simp

theorem jac_zero [CharZero L] {s : ℕ} (f : Fin s → F → L) (i₀ j₀ : Fin s) (hi : ∀ y, f i₀ y = 1)
    (χ : MulChar F L) (hχ : χ ≠ 1) (hj : ∀ y, f j₀ y = χ y) (ψ : AddChar F L) (hψ : ψ.IsPrimitive) :
    ∑ y ∈ (univ : Finset (Fin s → F)).filter (fun y => ∑ i, y i = 0), ∏ i, f i (y i) = 0 := by
  have hc : (Fintype.card F : L) ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
  refine (mul_eq_zero.1 ?_).resolve_left hc
  rw [add_detect ψ hψ f]
  apply Finset.sum_eq_zero
  intro t _
  by_cases ht : t = 0
  · subst ht
    apply Finset.prod_eq_zero (Finset.mem_univ j₀)
    simp [hj, MulChar.sum_eq_zero_of_ne_one hχ]
  · apply Finset.prod_eq_zero (Finset.mem_univ i₀)
    simp only [hi, one_mul]
    rw [AddChar.sum_mulShift t hψ]
    simp [ht]

theorem exists_prim [IsAlgClosed L] [CharZero L] : ∃ ψ : AddChar F L, ψ.IsPrimitive := by
  have hne : ringChar L ≠ ringChar F := by
    haveI := ringChar.charP F
    rw [ringChar.eq_zero]
    exact (CharP.char_ne_zero_of_finite F (ringChar F)).symm
  have P := AddChar.FiniteField.primitiveChar F L hne
  obtain ⟨n, c, hc⟩ := P
  haveI : FiniteDimensional L (CyclotomicField n L) :=
    IsCyclotomicExtension.finiteDimensional {(n : ℕ)} L _
  let φ := IsAlgClosed.lift (R := L) (S := CyclotomicField n L) (M := L)
  refine ⟨φ.toRingHom.toMonoidHom.compAddChar c, AddChar.IsPrimitive.of_ne_one ?_⟩
  intro h
  apply hc (one_ne_zero)
  ext x
  have := DFunLike.congr_fun h x
  simp only [MonoidHom.coe_compAddChar, Function.comp, AddChar.one_apply] at this
  simp only [AddChar.mulShift_one, AddChar.one_apply]
  apply φ.toRingHom.injective
  simpa using this

end cs
end DworkFamily.DworkGeometryAllRanks.JacobiGaussSums
end
end
section

open Finset Polynomial
open scoped Classical
noncomputable section
namespace DworkFamily.DworkGeometryAllRanks.JacobiGaussSums

structure Ctx {k F L : Type} [Field k] [Field F] [Fintype F] [Field L]
    (ι : F →+* k) (τ : k → L) (m Q e : ℕ) : Prop where
  hm : 0 < m
  hmk : (m : k) ≠ 0
  hQ : Fintype.card F = Q
  he : Q = m * e + 1
  he0 : 0 < e
  hι : ∀ x : k, x ^ Q = x → ∃ y, ι y = x
  t1 : ∀ ζ : k, ζ ^ m = 1 → τ ζ ^ m = 1
  t2 : ∀ ζ ζ' : k, ζ ^ m = 1 → ζ' ^ m = 1 → τ (ζ * ζ') = τ ζ * τ ζ'
  t3 : ∀ ζ : k, ζ ^ m = 1 → τ ζ = 1 → ζ = 1

variable {k F L : Type} [Field k] [IsAlgClosed k] [Field F] [Fintype F] [Field L]
  {ι : F →+* k} {τ : k → L} {m Q e : ℕ}

def RR (ι : F →+* k) (m : ℕ) (y : F) : Finset k := nthRootsFinset m (ι y)
def nn (ι : F →+* k) (m Q : ℕ) (ζ : k) (y : F) : ℕ := ((RR ι m y).filter (fun x => x ^ Q = ζ * x)).card
def fc (ι : F →+* k) (τ : k → L) (m e c : ℕ) (y : F) : L :=
  if y = 0 then (if m ∣ c then 1 else 0) else (τ (ι y ^ e) ^ c)⁻¹
def NonzeroSumZeroTuples (F : Type) [Field F] [Fintype F] (s : ℕ) : Finset (Fin s → F) :=
  univ.filter (fun y => y ≠ 0 ∧ ∑ i, y i = 0)

theorem Ctx.prim (C : Ctx ι τ m Q e) : ∃ z : k, IsPrimitiveRoot z m := by
  haveI : NeZero (m : k) := ⟨C.hmk⟩
  haveI : NeZero m := ⟨C.hm.ne'⟩
  exact HasEnoughRootsOfUnity.exists_primitiveRoot k m

theorem Ctx.card_roots (C : Ctx ι τ m Q e) {a : k} (ha : a ≠ 0) : (nthRootsFinset m a).card = m := by
  obtain ⟨z, hz⟩ := C.prim
  rw [nthRootsFinset, Multiset.toFinset_card_of_nodup (hz.nthRoots_nodup ha), hz.card_nthRoots, if_pos]
  exact IsAlgClosed.exists_pow_nat_eq a C.hm

theorem Ctx.pow_Q (C : Ctx ι τ m Q e) (y : F) : ι y ^ Q = ι y := by
  rw [← map_pow, ← C.hQ, FiniteField.pow_card]

theorem Ctx.pow_e (C : Ctx ι τ m Q e) {y : F} (hy : y ≠ 0) : (ι y ^ e) ^ m = 1 := by
  have h0 : ι y ≠ 0 := by simpa using hy
  have := C.pow_Q y
  rw [C.he, pow_succ, mul_comm] at this
  have h2 := mul_left_cancel₀ h0 (this.trans (mul_one _).symm)
  rw [← pow_mul, mul_comm]
  exact h2

theorem Ctx.nn_zero (C : Ctx ι τ m Q e) (ζ : k) : nn ι m Q ζ (0 : F) = 1 := by
  have hQ0 : Q ≠ 0 := by rw [C.he]; omega
  have : (RR ι m (0 : F)).filter (fun x => x ^ Q = ζ * x) = {0} := by
    ext x
    simp only [RR, Finset.mem_filter, mem_nthRootsFinset C.hm, map_zero, Finset.mem_singleton]
    constructor
    · rintro ⟨h, -⟩
      exact pow_eq_zero_iff C.hm.ne' |>.1 h
    · rintro rfl
      simp [C.hm.ne', hQ0]
  rw [nn, this, Finset.card_singleton]

theorem Ctx.nn_ne (C : Ctx ι τ m Q e) (ζ : k) {y : F} (hy : y ≠ 0) :
    nn ι m Q ζ y = if ι y ^ e = ζ then m else 0 := by
  have h0 : ι y ≠ 0 := by simpa using hy
  have key : ∀ x ∈ RR ι m y, x ≠ 0 ∧ x ^ Q = ι y ^ e * x := by
    intro x hx
    have hx' : x ^ m = ι y := (mem_nthRootsFinset C.hm _).1 hx
    refine ⟨?_, ?_⟩
    · rintro rfl
      rw [zero_pow C.hm.ne'] at hx'
      exact h0 hx'.symm
    · rw [C.he, pow_succ, pow_mul, hx']
  rw [nn]
  split_ifs with h
  · rw [Finset.filter_true_of_mem]
    · exact C.card_roots h0
    · intro x hx
      rw [(key x hx).2, h]
  · rw [Finset.card_eq_zero, Finset.filter_eq_empty_iff]
    intro x hx hx2
    rw [(key x hx).2] at hx2
    exact h (mul_right_cancel₀ (key x hx).1 hx2)

theorem Ctx.t_one (C : Ctx ι τ m Q e) : τ 1 = 1 := by
  have h := C.t2 1 1 (one_pow _) (one_pow _)
  rw [mul_one] at h
  have h1 := C.t1 1 (one_pow _)
  have h0 : τ 1 ≠ 0 := by
    intro h2
    rw [h2, zero_pow C.hm.ne'] at h1
    exact zero_ne_one h1
  exact (mul_left_cancel₀ h0 ((mul_one _).trans h)).symm

theorem Ctx.t_pow (C : Ctx ι τ m Q e) {ζ : k} (h : ζ ^ m = 1) (c : ℕ) : τ (ζ ^ c) = τ ζ ^ c := by
  induction c with
  | zero => simpa using C.t_one
  | succ c ih =>
    rw [pow_succ, C.t2 _ _ (by rw [← pow_mul, mul_comm, pow_mul, h, one_pow]) h, ih, pow_succ]

theorem Ctx.t_ne (C : Ctx ι τ m Q e) {ζ : k} (h : ζ ^ m = 1) : τ ζ ≠ 0 := by
  intro h2
  have h1 := C.t1 ζ h
  rw [h2, zero_pow C.hm.ne'] at h1
  exact zero_ne_one h1

theorem Ctx.sum_mu (C : Ctx ι τ m Q e) (c : ℕ) :
    ∑ ζ ∈ nthRootsFinset m (1 : k), (τ ζ ^ c)⁻¹ = if m ∣ c then (m : L) else 0 := by
  have hmem : ∀ ζ, ζ ∈ nthRootsFinset m (1 : k) ↔ ζ ^ m = 1 := fun ζ => mem_nthRootsFinset C.hm _
  split_ifs with h
  · have : ∀ ζ ∈ nthRootsFinset m (1 : k), (τ ζ ^ c)⁻¹ = 1 := by
      intro ζ hζ
      obtain ⟨d, rfl⟩ := h
      rw [pow_mul, C.t1 ζ ((hmem ζ).1 hζ), one_pow, inv_one]
    rw [Finset.sum_congr rfl this, Finset.sum_const, C.card_roots one_ne_zero]
    simp
  · obtain ⟨z, hz⟩ := C.prim
    have hzm : z ^ m = 1 := hz.pow_eq_one
    have hz0 : z ≠ 0 := hz.ne_zero C.hm.ne'
    set u : L := (τ z ^ c)⁻¹ with hu
    have hu1 : u ≠ 1 := by
      intro h1
      have h2 : τ z ^ c = 1 := by simpa [hu] using h1
      rw [← C.t_pow hzm] at h2
      have h3 := C.t3 _ (by rw [← pow_mul, mul_comm, pow_mul, hzm, one_pow]) h2
      exact h (hz.dvd_of_pow_eq_one _ h3)
    have hs : u * ∑ ζ ∈ nthRootsFinset m (1 : k), (τ ζ ^ c)⁻¹ = ∑ ζ ∈ nthRootsFinset m (1 : k), (τ ζ ^ c)⁻¹ := by
      rw [Finset.mul_sum]
      refine Finset.sum_nbij' (fun ζ => z * ζ) (fun ζ => z⁻¹ * ζ) ?_ ?_ ?_ ?_ ?_
      · intro ζ hζ
        rw [hmem] at hζ ⊢
        rw [mul_pow, hzm, hζ, one_mul]
      · intro ζ hζ
        rw [hmem] at hζ ⊢
        rw [mul_pow, inv_pow, hzm, hζ, inv_one, one_mul]
      · intro ζ _
        field_simp
      · intro ζ _
        field_simp
      · intro ζ hζ
        rw [hmem] at hζ
        rw [C.t2 _ _ hzm hζ, mul_pow, mul_inv]
    have : (u - 1) * ∑ ζ ∈ nthRootsFinset m (1 : k), (τ ζ ^ c)⁻¹ = 0 := by
      rw [sub_mul, hs, one_mul, sub_self]
    exact (mul_eq_zero.1 this).resolve_left (sub_ne_zero.2 hu1)

theorem Ctx.weighted_count_sum_eq (C : Ctx ι τ m Q e) (c : ℕ) (y : F) :
    ∑ ζ ∈ nthRootsFinset m (1 : k), (τ ζ ^ c)⁻¹ * (nn ι m Q ζ y : L) = (m : L) * fc ι τ m e c y := by
  by_cases hy : y = 0
  · subst hy
    simp only [C.nn_zero, Nat.cast_one, mul_one, C.sum_mu, fc, if_true]
    split_ifs <;> simp
  · simp only [C.nn_ne _ hy, fc, if_neg hy]
    rw [Finset.sum_eq_single (ι y ^ e)]
    · simp [mul_comm]
    · intro ζ _ hne
      simp [Ne.symm hne]
    · intro h
      exact absurd ((mem_nthRootsFinset C.hm _).2 (C.pow_e hy)) h

end DworkFamily.DworkGeometryAllRanks.JacobiGaussSums
end
end
section

open Finset Polynomial
open scoped Classical
noncomputable section
namespace DworkFamily.DworkGeometryAllRanks.JacobiGaussSums

variable {k F L : Type} [Field k] [IsAlgClosed k] [Field F] [Fintype F] [Field L]
  {ι : F →+* k} {τ : k → L} {m Q e : ℕ}

theorem Ctx.count (C : Ctx ι τ m Q e) {s : ℕ} (ξ : Fin s → k) (hξ : ∀ i, ξ i ^ m = 1) :
    Nat.card {x : Fin s → k // x ≠ 0 ∧ ∑ i, x i ^ m = 0 ∧ ∀ i, x i ^ Q = ξ i * x i}
      = ∑ y ∈ NonzeroSumZeroTuples F s, ∏ i, nn ι m Q (ξ i) (y i) := by
  let W : (Fin s → F) → Finset (Fin s → k) := fun y =>
    Fintype.piFinset (fun i => (RR ι m (y i)).filter (fun x => x ^ Q = ξ i * x))
  have hd : ∀ y ∈ NonzeroSumZeroTuples F s, ∀ y' ∈ NonzeroSumZeroTuples F s, y ≠ y' → Disjoint (W y) (W y') := by
    intro y _ y' _ hne
    refine Finset.disjoint_left.2 (fun x hx hx' => hne ?_)
    funext i
    have h1 := (Finset.mem_filter.1 (Fintype.mem_piFinset.1 hx i)).1
    have h2 := (Finset.mem_filter.1 (Fintype.mem_piFinset.1 hx' i)).1
    rw [RR, mem_nthRootsFinset C.hm] at h1 h2
    exact ι.injective (h1.symm.trans h2)
  have hc : ((NonzeroSumZeroTuples F s).biUnion W).card = ∑ y ∈ NonzeroSumZeroTuples F s, ∏ i, nn ι m Q (ξ i) (y i) := by
    rw [Finset.card_biUnion hd]
    exact Finset.sum_congr rfl (fun y _ => Fintype.card_piFinset _)
  rw [← hc]
  have hmem : ∀ x, x ∈ (NonzeroSumZeroTuples F s).biUnion W ↔ (x ≠ 0 ∧ ∑ i, x i ^ m = 0 ∧ ∀ i, x i ^ Q = ξ i * x i) := by
    intro x
    simp only [Finset.mem_biUnion, W, Fintype.mem_piFinset, Finset.mem_filter, RR,
      mem_nthRootsFinset C.hm, NonzeroSumZeroTuples, Finset.mem_univ, true_and]
    constructor
    · rintro ⟨y, ⟨hy0, hys⟩, hx⟩
      refine ⟨?_, ?_, fun i => (hx i).2⟩
      · rintro rfl
        apply hy0
        funext i
        have h1 := (hx i).1
        simp only [Pi.zero_apply, zero_pow C.hm.ne'] at h1
        exact ι.injective (by simpa using h1.symm)
      · simp_rw [fun i => (hx i).1]
        rw [← map_sum, hys, map_zero]
    · rintro ⟨hx0, hxs, hx⟩
      have hex : ∀ i, ∃ y, ι y = x i ^ m := fun i =>
        C.hι _ (by rw [← pow_mul, mul_comm, pow_mul, hx, mul_pow, hξ, one_mul])
      choose y hy using hex
      refine ⟨y, ⟨?_, ?_⟩, fun i => ⟨(hy i).symm, hx i⟩⟩
      · rintro rfl
        apply hx0
        funext i
        have h1 := hy i
        simp only [Pi.zero_apply, map_zero] at h1
        exact pow_eq_zero_iff C.hm.ne' |>.1 h1.symm
      · apply ι.injective
        rw [map_sum, map_zero]
        simp_rw [hy]
        exact hxs
  exact Nat.subtype_card _ hmem

theorem Ctx.total (C : Ctx ι τ m Q e) {s : ℕ} (c : Fin s → ℕ) :
    ∑ ξ ∈ Fintype.piFinset (fun _ : Fin s => nthRootsFinset m (1 : k)), (∏ i, τ (ξ i) ^ c i)⁻¹ *
      (Nat.card {x : Fin s → k // x ≠ 0 ∧ ∑ i, x i ^ m = 0 ∧ ∀ i, x i ^ Q = ξ i * x i} : L)
      = (m : L) ^ s * ∑ y ∈ NonzeroSumZeroTuples F s, ∏ i, fc ι τ m e (c i) (y i) := by
  have h1 : ∀ ξ ∈ Fintype.piFinset (fun _ : Fin s => nthRootsFinset m (1 : k)),
      (∏ i, τ (ξ i) ^ c i)⁻¹ *
        (Nat.card {x : Fin s → k // x ≠ 0 ∧ ∑ i, x i ^ m = 0 ∧ ∀ i, x i ^ Q = ξ i * x i} : L)
      = ∑ y ∈ NonzeroSumZeroTuples F s, ∏ i, ((τ (ξ i) ^ c i)⁻¹ * (nn ι m Q (ξ i) (y i) : L)) := by
    intro ξ hξ
    have hξ' : ∀ i, ξ i ^ m = 1 := fun i =>
      (mem_nthRootsFinset C.hm _).1 (Fintype.mem_piFinset.1 hξ i)
    rw [C.count ξ hξ']
    push_cast
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl (fun y _ => ?_)
    rw [Finset.prod_mul_distrib, Finset.prod_inv_distrib]
  rw [Finset.sum_congr rfl h1, Finset.sum_comm, Finset.mul_sum]
  refine Finset.sum_congr rfl (fun y _ => ?_)
  rw [← Finset.prod_univ_sum (fun _ : Fin s => nthRootsFinset m (1 : k))
    (fun i ζ => (τ ζ ^ c i)⁻¹ * (nn ι m Q ζ (y i) : L))]
  simp_rw [C.weighted_count_sum_eq]
  rw [Finset.prod_mul_distrib]
  simp

theorem Ctx.formula [CharZero L] (C : Ctx ι τ m Q e) {s : ℕ} (c : Fin s → ℕ) :
    ((Nat.card {ξ : Fin s → k | ∀ i, ξ i ^ m = 1} : L) * ((Q : L) - 1))⁻¹ *
      ∑ᶠ (ξ : Fin s → k) (_ : ξ ∈ {ξ : Fin s → k | ∀ i, ξ i ^ m = 1}), (∏ i, τ (ξ i) ^ c i)⁻¹ *
        (Nat.card {x : Fin s → k // x ≠ 0 ∧ ∑ i, x i ^ m = 0 ∧ ∀ i, x i ^ Q = ξ i * x i} : L)
      = ((Q : L) - 1)⁻¹ * ∑ y ∈ NonzeroSumZeroTuples F s, ∏ i, fc ι τ m e (c i) (y i) := by
  have hH : {ξ : Fin s → k | ∀ i, ξ i ^ m = 1}
      = ↑(Fintype.piFinset (fun _ : Fin s => nthRootsFinset m (1 : k))) := by
    ext ξ
    simp [Fintype.mem_piFinset, mem_nthRootsFinset C.hm]
  have hcard : Nat.card {ξ : Fin s → k | ∀ i, ξ i ^ m = 1} = m ^ s := by
    rw [hH, Nat.card_coe_set_eq, Set.ncard_coe_finset, Fintype.card_piFinset_const,
      C.card_roots one_ne_zero]
  have hm0 : (m : L) ≠ 0 := Nat.cast_ne_zero.2 C.hm.ne'
  rw [hcard, hH, finsum_mem_coe_finset, C.total c]
  push_cast
  rw [mul_inv]
  field_simp

def Ctx.theta (C : Ctx ι τ m Q e) : MulChar F L where
  toFun y := if y = 0 then 0 else (τ (ι y ^ e))⁻¹
  map_one' := by simp [C.t_one]
  map_mul' x y := by
    by_cases hx : x = 0
    · simp [hx]
    by_cases hy : y = 0
    · simp [hy]
    simp only [mul_eq_zero, hx, hy, or_self, if_false, map_mul, mul_pow]
    rw [C.t2 _ _ (C.pow_e hx) (C.pow_e hy), mul_inv]
  map_nonunit' x hx := by
    have h0 : x = 0 := by
      by_contra h
      exact hx (Ne.isUnit h)
    simp [h0]

theorem Ctx.theta_apply (C : Ctx ι τ m Q e) {y : F} (hy : y ≠ 0) :
    C.theta y = (τ (ι y ^ e))⁻¹ := by
  change (if y = 0 then 0 else (τ (ι y ^ e))⁻¹) = _
  rw [if_neg hy]

theorem Ctx.theta_pow_apply (C : Ctx ι τ m Q e) (c : ℕ) {y : F} (hy : y ≠ 0) :
    (C.theta ^ c) y = (τ (ι y ^ e) ^ c)⁻¹ := by
  have := MulChar.pow_apply_coe C.theta c (Units.mk0 y hy)
  simp only [Units.val_mk0] at this
  rw [this, C.theta_apply hy, inv_pow]

theorem Ctx.theta_pow_eq_one (C : Ctx ι τ m Q e) (c : ℕ) : C.theta ^ c = 1 ↔ m ∣ c := by
  constructor
  · intro h
    obtain ⟨g, hg⟩ := IsCyclic.exists_generator (α := Fˣ)
    have hord : orderOf g = m * e := by
      rw [orderOf_eq_card_of_forall_mem_zpowers hg, Nat.card_eq_fintype_card, Fintype.card_units,
        C.hQ, C.he]
      simp
    have hg0 : (g : F) ≠ 0 := g.ne_zero
    have h1 : (C.theta ^ c) (g : F) = 1 := by
      rw [h]
      exact MulChar.one_apply g.isUnit
    rw [C.theta_pow_apply c hg0, inv_eq_one, ← C.t_pow (C.pow_e hg0)] at h1
    have h2 := C.t3 _ (by rw [← pow_mul, mul_comm, pow_mul, C.pow_e hg0, one_pow]) h1
    have h3 : g ^ (e * c) = 1 := by
      apply Units.ext
      apply ι.injective
      rw [Units.val_pow_eq_pow_val, map_pow, Units.val_one, map_one, pow_mul, h2]
    have h4 := orderOf_dvd_of_pow_eq_one h3
    rw [hord, mul_comm m e] at h4
    exact Nat.dvd_of_mul_dvd_mul_left C.he0 h4
  · rintro ⟨d, rfl⟩
    ext a
    rw [MulChar.pow_apply_coe, MulChar.one_apply_coe, C.theta_apply a.ne_zero, pow_mul, inv_pow,
      C.t1 _ (C.pow_e a.ne_zero), inv_one, one_pow]

end DworkFamily.DworkGeometryAllRanks.JacobiGaussSums
end
end
section

open Finset Polynomial
open scoped Classical
noncomputable section
namespace DworkFamily.DworkGeometryAllRanks.JacobiGaussSums

variable {k F L : Type} [Field k] [IsAlgClosed k] [Field F] [Fintype F] [Field L]
  {ι : F →+* k} {τ : k → L} {m Q e : ℕ}

theorem Ctx.powerChar_eq_one_of_dvd (C : Ctx ι τ m Q e) {c : ℕ} (h : m ∣ c) (y : F) : fc ι τ m e c y = 1 := by
  by_cases hy : y = 0
  · simp [fc, hy, h]
  · obtain ⟨d, rfl⟩ := h
    rw [fc, if_neg hy, pow_mul, C.t1 _ (C.pow_e hy), one_pow, inv_one]

theorem Ctx.powerChar_eq_theta_pow_of_not_dvd (C : Ctx ι τ m Q e) {c : ℕ} (h : ¬ m ∣ c) (y : F) :
    fc ι τ m e c y = (C.theta ^ c) y := by
  by_cases hy : y = 0
  · subst hy
    rw [MulChar.map_zero]
    simp [fc, h]
  · rw [fc, if_neg hy, C.theta_pow_apply c hy]

theorem Ctx.sum_nonzeroSumZeroTuples_eq_sum_filter (C : Ctx ι τ m Q e) {s : ℕ} (c : Fin s → ℕ) (h : ∃ i, ¬ m ∣ c i) :
    ∑ y ∈ NonzeroSumZeroTuples F s, ∏ i, fc ι τ m e (c i) (y i)
      = ∑ y ∈ (univ : Finset (Fin s → F)).filter (fun y => ∑ i, y i = 0), ∏ i, fc ι τ m e (c i) (y i) := by
  apply Finset.sum_subset
  · intro y hy
    simp only [NonzeroSumZeroTuples, Finset.mem_filter, Finset.mem_univ, true_and] at hy ⊢
    exact hy.2
  · intro y hy hy2
    have hy0 : y = 0 := by
      by_contra h0
      apply hy2
      simp only [NonzeroSumZeroTuples, Finset.mem_filter, Finset.mem_univ, true_and] at hy ⊢
      exact ⟨h0, hy⟩
    subst hy0
    obtain ⟨i, hi⟩ := h
    apply Finset.prod_eq_zero (Finset.mem_univ i)
    simp [fc, hi]

theorem Ctx.jac_vanish [CharZero L] [IsAlgClosed L] (C : Ctx ι τ m Q e) {s : ℕ} (c : Fin s → ℕ)
    (h0 : ∃ i, m ∣ c i) (h1 : ∃ i, ¬ m ∣ c i) : ∑ y ∈ NonzeroSumZeroTuples F s, ∏ i, fc ι τ m e (c i) (y i) = 0 := by
  rw [C.sum_nonzeroSumZeroTuples_eq_sum_filter c h1]
  obtain ⟨i₀, hi⟩ := h0
  obtain ⟨j₀, hj⟩ := h1
  obtain ⟨ψ, hψ⟩ := exists_prim (F := F) (L := L)
  exact jac_zero (fun i => fc ι τ m e (c i)) i₀ j₀ (C.powerChar_eq_one_of_dvd hi) (C.theta ^ c j₀)
    (fun h => hj ((C.theta_pow_eq_one _).1 h)) (C.powerChar_eq_theta_pow_of_not_dvd hj) ψ hψ

theorem Ctx.jac_g [CharZero L] (C : Ctx ι τ m Q e) {s : ℕ} (hs : 0 < s) (c : Fin s → ℕ)
    (h : ∀ i, ¬ m ∣ c i) (hsum : m ∣ ∑ i, c i) (ψ : AddChar F L) (hψ : ψ.IsPrimitive) :
    (Q : L) * ∑ y ∈ NonzeroSumZeroTuples F s, ∏ i, fc ι τ m e (c i) (y i)
      = ((Q : L) - 1) * ∏ i, gaussSum (C.theta ^ c i) ψ := by
  rw [C.sum_nonzeroSumZeroTuples_eq_sum_filter c ⟨⟨0, hs⟩, h _⟩]
  have hq : (Fintype.card F : L) = (Q : L) := by rw [C.hQ]
  have := jac_gauss hs (fun i => C.theta ^ c i) (fun i h1 => h i ((C.theta_pow_eq_one _).1 h1)) ?_ ψ hψ
  · rw [hq] at this
    rw [← this]
    congr 1
    refine Finset.sum_congr rfl (fun y _ => Finset.prod_congr rfl (fun i _ => C.powerChar_eq_theta_pow_of_not_dvd (h i) _))
  · intro t ht
    have h1 : ∀ i, (C.theta ^ c i) t = (τ (ι t ^ e))⁻¹ ^ c i := fun i => by
      rw [C.theta_pow_apply _ ht, inv_pow]
    simp_rw [h1]
    rw [Finset.prod_pow_eq_pow_sum]
    obtain ⟨d, hd⟩ := hsum
    rw [hd, pow_mul, inv_pow, C.t1 _ (C.pow_e ht), inv_one, one_pow]

theorem Ctx.jac_mul [CharZero L] [IsAlgClosed L] (C : Ctx ι τ m Q e) {s : ℕ} (hs : 2 ≤ s)
    (c c' : Fin s → ℕ) (h : ∀ i, ¬ m ∣ c i) (hsum : m ∣ ∑ i, c i) (hc : ∀ i, m ∣ c i + c' i) :
    (((Q : L) - 1)⁻¹ * ∑ y ∈ NonzeroSumZeroTuples F s, ∏ i, fc ι τ m e (c i) (y i)) *
      (((Q : L) - 1)⁻¹ * ∑ y ∈ NonzeroSumZeroTuples F s, ∏ i, fc ι τ m e (c' i) (y i)) = (Q : L) ^ (s - 2) := by
  have hs0 : 0 < s := by omega
  have h' : ∀ i, ¬ m ∣ c' i := fun i h2 => h i ((Nat.dvd_add_left h2).1 (hc i))
  have hsum' : m ∣ ∑ i, c' i := by
    have : m ∣ ∑ i, (c i + c' i) := Finset.dvd_sum (fun i _ => hc i)
    rw [Finset.sum_add_distrib] at this
    exact (Nat.dvd_add_right hsum).1 this
  have hinv : ∀ i, C.theta ^ c' i = (C.theta ^ c i)⁻¹ := fun i => by
    apply eq_inv_of_mul_eq_one_left
    rw [← pow_add, add_comm]
    exact (C.theta_pow_eq_one _).2 (hc i)
  obtain ⟨ψ, hψ⟩ := exists_prim (F := F) (L := L)
  have hψ' : (ψ⁻¹).IsPrimitive := AddChar.IsPrimitive.of_ne_one (fun h1 =>
    hψ one_ne_zero (by rw [AddChar.mulShift_one]; exact inv_eq_one.1 h1))
  have g1 := C.jac_g hs0 c h hsum ψ hψ
  have g2 := C.jac_g hs0 c' h' hsum' ψ⁻¹ hψ'
  have gg : (∏ i, gaussSum (C.theta ^ c i) ψ) * ∏ i, gaussSum (C.theta ^ c' i) ψ⁻¹ = (Q : L) ^ s := by
    rw [← Finset.prod_mul_distrib]
    have : ∀ i, gaussSum (C.theta ^ c i) ψ * gaussSum (C.theta ^ c' i) ψ⁻¹ = (Q : L) := fun i => by
      rw [hinv, gaussSum_mul_gaussSum_eq_card (fun h1 => h i ((C.theta_pow_eq_one _).1 h1)) hψ, C.hQ]
    simp [this]
  have hQ1 : (Q : L) - 1 ≠ 0 := by
    have : (Q : L) = ((m * e + 1 : ℕ) : L) := by rw [C.he]
    rw [this]
    push_cast
    have hm := C.hm
    have he := C.he0
    have : ((m * e : ℕ) : L) ≠ 0 := Nat.cast_ne_zero.2 (by positivity)
    simpa using this
  have hQ0 : (Q : L) ≠ 0 := by
    rw [Ne, Nat.cast_eq_zero, C.he]
    omega
  have hp : (Q : L) ^ s = (Q : L) ^ (s - 2) * (Q : L) ^ 2 := by
    rw [← pow_add]
    congr 1
    omega
  set A := ∑ y ∈ NonzeroSumZeroTuples F s, ∏ i, fc ι τ m e (c i) (y i)
  set B := ∑ y ∈ NonzeroSumZeroTuples F s, ∏ i, fc ι τ m e (c' i) (y i)
  have hAB : (Q : L) ^ 2 * (A * B) = ((Q : L) - 1) ^ 2 * (Q : L) ^ s := by
    rw [← gg]
    linear_combination g1 * ((Q : L) * B) + g2 * (((Q : L) - 1) * ∏ i, gaussSum (C.theta ^ c i) ψ)
  rw [hp] at hAB
  have hAB' : A * B = ((Q : L) - 1) ^ 2 * (Q : L) ^ (s - 2) :=
    mul_left_cancel₀ (pow_ne_zero 2 hQ0) (by rw [hAB]; ring)
  have : (((Q : L) - 1)⁻¹ * A) * (((Q : L) - 1)⁻¹ * B) = (((Q : L) - 1) ^ 2)⁻¹ * (A * B) := by
    field_simp
  rw [this, hAB', ← mul_assoc, inv_mul_cancel₀ (pow_ne_zero 2 hQ1), one_mul]

end DworkFamily.DworkGeometryAllRanks.JacobiGaussSums
end
end
section

open Polynomial CharactersWithLocalConditions AutomorphyLiftingStatement
noncomputable section
namespace DworkFamily.DworkGeometryAllRanks.JacobiGaussSums

theorem exists_F {k : Type} [Field k] [IsAlgClosed k] (p r : ℕ) [Fact p.Prime] [CharP k p] (hr : r ≠ 0) :
    ∃ (F : Type) (_ : Field F) (_ : Fintype F) (ι : F →+* k), Fintype.card F = p ^ r ∧
      ∀ x : k, x ^ (p ^ r) = x → ∃ y, ι y = x := by
  classical
  letI : Algebra (ZMod p) k := ZMod.algebra k p
  letI : Fintype (GaloisField p r) := Fintype.ofFinite _
  have hc : Fintype.card (GaloisField p r) = p ^ r := by
    rw [← Nat.card_eq_fintype_card, GaloisField.card p r hr]
  let ι : GaloisField p r →+* k := (IsAlgClosed.lift (R := ZMod p) (S := GaloisField p r) (M := k)).toRingHom
  refine ⟨GaloisField p r, inferInstance, inferInstance, ι, hc, ?_⟩
  intro x hx
  have hp1 : 1 < p ^ r := Nat.one_lt_pow hr (Fact.out : p.Prime).one_lt
  have hne : (X ^ (p ^ r) - X : k[X]) ≠ 0 := FiniteField.X_pow_card_sub_X_ne_zero k hp1
  have hdeg := FiniteField.X_pow_card_sub_X_natDegree_eq k hp1
  let T := (Finset.univ : Finset (GaloisField p r)).image ι
  let S := (X ^ (p ^ r) - X : k[X]).roots.toFinset
  have hTS : T ⊆ S := by
    intro t ht
    obtain ⟨y, -, rfl⟩ := Finset.mem_image.1 ht
    simp only [S, Multiset.mem_toFinset, mem_roots hne, IsRoot.def, eval_sub, eval_pow, eval_X]
    rw [← map_pow, ← hc, FiniteField.pow_card, sub_self]
  have hTc : T.card = p ^ r := by
    rw [Finset.card_image_of_injective _ ι.injective, Finset.card_univ, hc]
  have hSc : S.card ≤ T.card := by
    rw [hTc]
    calc S.card ≤ Multiset.card (X ^ (p ^ r) - X : k[X]).roots := Multiset.toFinset_card_le _
      _ ≤ _ := card_roots' _
      _ = p ^ r := hdeg
  have hxS : x ∈ S := by
    simp only [S, Multiset.mem_toFinset, mem_roots hne, IsRoot.def, eval_sub, eval_pow, eval_X]
    rw [hx, sub_self]
  have := (Finset.eq_of_subset_of_card_le hTS hSc) ▸ hxS
  obtain ⟨y, -, hy⟩ := Finset.mem_image.1 this
  exact ⟨y, hy⟩

theorem coe_z (z : Zb) : (z : Qb) = algebraMap Zb Qb z := rfl

theorem inj_z : Function.Injective (algebraMap Zb Qb) := FaithfulSMul.algebraMap_injective Zb Qb

theorem int_lift {r : Qb} (h : IsIntegral Zb r) : ∃ z : Zb, algebraMap Zb Qb z = r := by
  have h2 : IsIntegral ℤ r := isIntegral_trans r h
  exact ⟨⟨r, h2⟩, rfl⟩

theorem algClosed_k (P : Ideal Zb) [P.IsMaximal] :
    @IsAlgClosed (Zb ⧸ P) (Ideal.Quotient.field P) := by
  letI := Ideal.Quotient.field P
  refine IsAlgClosed.of_exists_root _ (fun p hp hi => ?_)
  have hs : Function.Surjective (Ideal.Quotient.mk P) := Ideal.Quotient.mk_surjective
  obtain ⟨q, hq, hd, hm⟩ := Polynomial.lifts_and_degree_eq_and_monic
    ((Polynomial.mem_lifts p).2 (Polynomial.map_surjective _ hs p)) hp
  have hdeg : (q.map (algebraMap Zb Qb)).degree ≠ 0 := by
    rw [degree_map_eq_of_injective inj_z, hd]
    exact (degree_pos_of_irreducible hi).ne'
  obtain ⟨r, hr⟩ := IsAlgClosed.exists_root _ hdeg
  have hint : IsIntegral Zb r := ⟨q, hm, by rwa [IsRoot.def, eval_map] at hr⟩
  obtain ⟨z, hz⟩ := int_lift hint
  have hev : q.eval z = 0 := by
    apply inj_z
    rw [map_zero, ← eval₂_at_apply, hz, ← eval_map]
    exact hr
  refine ⟨Ideal.Quotient.mk P z, ?_⟩
  rw [← hq, eval_map, eval₂_at_apply, hev, map_zero]

theorem prim_z {m : ℕ} (hm : 0 < m) : ∃ z : Zb, IsPrimitiveRoot z m := by
  haveI : NeZero (m : Qb) := ⟨Nat.cast_ne_zero.2 hm.ne'⟩
  haveI : NeZero m := ⟨hm.ne'⟩
  obtain ⟨ζ, hζ⟩ := HasEnoughRootsOfUnity.exists_primitiveRoot Qb m
  have hint : IsIntegral Zb ζ := by
    refine IsIntegral.of_pow hm ?_
    rw [hζ.pow_eq_one]
    exact isIntegral_one
  obtain ⟨z, hz⟩ := int_lift hint
  exact ⟨z, IsPrimitiveRoot.of_map_of_injective (f := algebraMap Zb Qb) (by rwa [hz]) inj_z⟩

theorem lift_mu (P : Ideal Zb) [P.IsPrime] {m : ℕ} (hm : 0 < m) (ξ : Zb ⧸ P) (h : ξ ^ m = 1) :
    ∃ z : Zb, z ^ m = 1 ∧ Ideal.Quotient.mk P z = ξ := by
  obtain ⟨w, hw⟩ := prim_z hm
  have he := congrArg (eval₂ (Ideal.Quotient.mk P) ξ) (X_pow_sub_one_eq_prod hm hw)
  simp only [eval₂_sub, eval₂_pow, eval₂_X, eval₂_one, eval₂_finsetProd, eval₂_C, h, sub_self] at he
  obtain ⟨z, hz, h0⟩ := Finset.prod_eq_zero_iff.1 he.symm
  exact ⟨z, (mem_nthRootsFinset hm _).1 hz, (sub_eq_zero.1 h0).symm⟩

theorem lift_uniq (P : Ideal Zb) [P.IsPrime] {m : ℕ} (hm : 0 < m) (hmP : (m : Zb) ∉ P) {z z' : Zb}
    (h : z ^ m = 1) (h' : z' ^ m = 1) (he : Ideal.Quotient.mk P z = Ideal.Quotient.mk P z') : z = z' := by
  obtain ⟨n, rfl⟩ : ∃ n, m = n + 1 := ⟨m - 1, by omega⟩
  set w := z * z' ^ n with hwdef
  have hz'z : z' ^ n * z' = 1 := by rw [← pow_succ, h']
  have hw : w ^ (n + 1) = 1 := by
    rw [hwdef, mul_pow, h, one_mul, ← pow_mul, mul_comm, pow_mul, h', one_pow]
  have hw1 : Ideal.Quotient.mk P w = 1 := by
    rw [hwdef, map_mul, map_pow, he, ← map_pow, ← map_mul, ← pow_succ', h', map_one]
  have hw2 : w = 1 := by
    by_contra hne
    have hg : ∑ j ∈ Finset.range (n + 1), w ^ j = 0 := by
      have := mul_neg_geom_sum w (n + 1)
      rw [hw, sub_self] at this
      exact (mul_eq_zero.1 this).resolve_left (by rw [sub_eq_zero]; exact Ne.symm hne)
    apply hmP
    rw [← Ideal.Quotient.eq_zero_iff_mem]
    have := congrArg (Ideal.Quotient.mk P) hg
    simpa [map_sum, map_pow, hw1] using this
  calc z = z * (z' ^ n * z') := by rw [hz'z, mul_one]
    _ = w * z' := by rw [hwdef, mul_assoc]
    _ = z' := by rw [hw2, one_mul]

end DworkFamily.DworkGeometryAllRanks.JacobiGaussSums
end
end
section
noncomputable section
namespace DworkFamily.DworkGeometryAllRanks
namespace T
def AlgebraicOverRatFuncFieldAnyRank : Prop := Algebra.IsAlgebraic (IntermediateField.adjoin ℚ ({DworkFamily.tt} : Set DworkFamily.Kb)) DworkFamily.Kb
end T
end DworkFamily.DworkGeometryAllRanks
end
end
section

open CharactersWithLocalConditions AutomorphyLiftingStatement
noncomputable section
namespace DworkFamily
structure NP (n : ℕ) : Prop where
  pos : 0 < n
  one_lt : 1 < n
  ne_zero : n ≠ 0
structure IsDworkParameterAnyRank (N n u : ℕ) : Prop where
  odd : Odd N
  three : 3 ≤ N
  np : NP n
  n3 : 3 ≤ n
  ord : orderOf (u : ZMod N) = n
  unit1 : IsUnit ((1 : ZMod N) - (u : ZMod N))
  neg : ¬ MemPowersMod N n u (-1)
theorem NP.of_prime {n : ℕ} (h : n.Prime) : NP n := ⟨h.pos, h.one_lt, h.ne_zero⟩
def DworkFamilyExistsAnyRank : Prop := ∀ (l : ℕ) [Fact l.Prime] (j : Qb →+* Ql l), ∃ J : Jac l j,
  ∀ N n u : ℕ, IsDworkParameterAnyRank N n u → ¬ l ∣ N → Nonempty (Fam N n u l j J)
end DworkFamily
end
end
section

open CharactersWithLocalConditions AutomorphyLiftingStatement
noncomputable section
namespace DworkFamily.DworkPicardLefschetz

def PLr (N n l : ℕ) [Fact l.Prime] (rhob : DworkFamily.GK → GL (Fin n) (kl l)) : Prop :=
  ∀ (t0 : Qb) (p : MoretBaillyTheory.PlaceOverPoint₂ t0) (g : DworkFamily.GK), t0 ^ N = 1 → MoretBaillyTheory.DecOn p g Set.univ id → g DworkFamily.tt = DworkFamily.tt →
    ((rhob g).val - 1).rank ≤ 1

def DworkFamilyPicardLefschetz : Prop := ∀ (l : ℕ) [Fact l.Prime] (j : Qb →+* Ql l), ∃ J : DworkFamily.Jac l j,
  ∀ N n u : ℕ, DworkFamily.IsDworkParameterAnyRank N n u → ¬ l ∣ N → ∃ F : DworkFamily.Fam N n u l j J, PLr N n l F.rhob

theorem dworkFamily_exists_of_picardLefschetz (h : DworkFamilyPicardLefschetz) : DworkFamily.DworkFamilyExistsAnyRank := fun l _ j => by
  obtain ⟨J, hJ⟩ := h l j
  exact ⟨J, fun N n u hP hl => (hJ N n u hP hl).elim fun F _ => ⟨F⟩⟩

def PicardLefschetzUnipotent₂ (N n l : ℕ) [Fact l.Prime] (rhob : DworkFamily.GK → GL (Fin n) (kl l)) : Prop :=
  ∀ (t0 : Qb) (p : MoretBaillyTheory.PlaceOverPoint₂ t0) (g : DworkFamily.GK), t0 ^ N = 1 → MoretBaillyTheory.DecOn p g Set.univ id → g DworkFamily.tt = DworkFamily.tt →
    ((rhob g).val - 1).rank ≤ 1 ∧ ((rhob g).val - 1) ^ 2 = 0

def DworkFamilyPicardLefschetzUnipotent : Prop := ∀ (l : ℕ) [Fact l.Prime] (j : Qb →+* Ql l), ∃ J : DworkFamily.Jac l j,
  ∀ N n u : ℕ, DworkFamily.IsDworkParameterAnyRank N n u → ¬ l ∣ N → ∃ F : DworkFamily.Fam N n u l j J, PicardLefschetzUnipotent₂ N n l F.rhob

theorem PicardLefschetzUnipotent₂.picardLefschetz_residual_of_unipotent {N n l : ℕ} [Fact l.Prime] {rhob : DworkFamily.GK → GL (Fin n) (kl l)} (h : PicardLefschetzUnipotent₂ N n l rhob) : PLr N n l rhob :=
  fun t0 p g h1 h2 h3 => (h t0 p g h1 h2 h3).1

theorem dworkFamily_picardLefschetz_of_unipotent (h : DworkFamilyPicardLefschetzUnipotent) : DworkFamilyPicardLefschetz := fun l _ j => by
  obtain ⟨J, hJ⟩ := h l j
  exact ⟨J, fun N n u hP hl => (hJ N n u hP hl).elim fun F hF => ⟨F, hF.picardLefschetz_residual_of_unipotent⟩⟩

end DworkFamily.DworkPicardLefschetz
end
end
section

open CharactersWithLocalConditions AutomorphyLiftingStatement
noncomputable section
namespace DworkFamily.DworkGeometryAllRanks
namespace T
def K0A : Prop := ∀ N n u : ℕ, DworkFamily.IsDworkParameterAnyRank N n u → ∀ g ∈ Gal (DworkFamily.K0 N n u), ∃ a, DworkFamily.MemPowersMod N n u a ∧ DworkFamily.ActsOnRootsOfUnityByPow N g a
def CyclotomicFrobeniusPowerAnyRank : Prop := ∀ (N : ℕ) (k : Fld) (P : Ideal Zb) (φ : G) (r : ℕ), 0 < N → FiniteDimensional ℚ k → P.IsMaximal →
  (N : Zb) ∉ P → IsFrob k P φ → 0 < r → GaloisComparison.qq k P ^ r ≡ 1 [MOD N] →
  ∃ s r' : ℕ, 0 < s ∧ 0 < r' ∧ r = s * r' ∧ IsFrob (k ⊔ cyc N) P (φ ^ s) ∧ GaloisComparison.qq (k ⊔ cyc N) P = GaloisComparison.qq k P ^ s
end T
end DworkFamily.DworkGeometryAllRanks
end
end
section

open CharactersWithLocalConditions AutomorphyLiftingStatement Polynomial
open scoped NumberField
noncomputable section
namespace DworkFamily.DworkGeometryAllRanks
namespace CyclotomicTraceField

attribute [local instance] Ideal.Quotient.field

theorem root_eq_one {N : ℕ} {P : Ideal Zb} (hN : (N : Zb) ∉ P) {w : Zb} (hw : w ^ N = 1)
    (h1 : w - 1 ∈ P) : w = 1 := by
  by_contra hne
  have h0 : ∑ i ∈ Finset.range N, w ^ i = 0 := by
    have := geom_sum_mul w N
    rw [hw, sub_self] at this
    exact (mul_eq_zero.1 this).resolve_right (sub_ne_zero.2 hne)
  apply hN
  have hw1 : Ideal.Quotient.mk P w = 1 := by simpa using Ideal.Quotient.eq.2 h1
  rw [← Ideal.Quotient.eq_zero_iff_mem]
  have := congrArg (Ideal.Quotient.mk P) h0
  simpa [map_sum, hw1] using this

theorem root_inj {N : ℕ} (h0 : 0 < N) {P : Ideal Zb} (hN : (N : Zb) ∉ P) {z z' : Zb}
    (hz : z ^ N = 1) (hz' : z' ^ N = 1) (h : z - z' ∈ P) : z = z' := by
  have e : z' ^ (N - 1) * z' = 1 := by rw [← pow_succ, Nat.sub_add_cancel h0, hz']
  have hw : (z * z' ^ (N - 1)) ^ N = 1 := by
    rw [mul_pow, hz, one_mul, ← pow_mul, mul_comm, pow_mul, hz', one_pow]
  have h2 : z * z' ^ (N - 1) - 1 ∈ P := by
    have e2 : z * z' ^ (N - 1) - 1 = z' ^ (N - 1) * (z - z') := by linear_combination e
    rw [e2]
    exact P.mul_mem_left _ h
  have w1 := root_eq_one hN hw h2
  calc z = z * (z' ^ (N - 1) * z') := by rw [e, mul_one]
    _ = (z * z' ^ (N - 1)) * z' := by ring
    _ = z' := by rw [w1, one_mul]

theorem pow_congr {M : Type*} [Monoid M] {x : M} {N a b : ℕ} (hx : x ^ N = 1) (h : a ≡ b [MOD N]) :
    x ^ a = x ^ b := by
  rw [pow_eq_pow_mod a hx, pow_eq_pow_mod b hx, show a % N = b % N from h]

theorem lift_root {N : ℕ} (h0 : 0 < N) {z : Qb} (hz : z ^ N = 1) :
    ∃ w : Zb, (w : Qb) = z ∧ w ^ N = 1 := by
  have hi : IsIntegral ℤ z := IsIntegral.of_pow h0 (by rw [hz]; exact isIntegral_one)
  obtain ⟨w, rfl⟩ : ∃ w : Zb, (w : Qb) = z := ⟨⟨z, hi⟩, rfl⟩
  refine ⟨w, rfl, NumberField.RingOfIntegers.ext ?_⟩
  change algebraMap Zb Qb (w ^ N) = algebraMap Zb Qb 1
  rw [map_pow, map_one]
  exact hz

theorem fin_res (k : Fld) [FiniteDimensional ℚ k] (P : Ideal Zb) [P.IsMaximal] :
    Finite (𝓞 k ⧸ P.under (𝓞 k)) := by
  have := nf k
  exact Ideal.finiteQuotientOfFreeOfNeBot _ (under_ne_bot k P)

theorem exists_residueCard_eq_pow_of_le {k k' : Fld} [FiniteDimensional ℚ k] [FiniteDimensional ℚ k'] (h : k ≤ k')
    (P : Ideal Zb) [P.IsMaximal] : ∃ f : ℕ, 0 < f ∧ GaloisComparison.qq k' P = GaloisComparison.qq k P ^ f := by
  have := nf k
  have := nf k'
  have := fin_res k P
  have := fin_res k' P
  let ι : 𝓞 k →+* 𝓞 k' := NumberField.RingOfIntegers.mapRingHom (IntermediateField.inclusion h).toRingHom
  have hι : ∀ a : 𝓞 k, algebraMap (𝓞 k') Zb (ι a) = algebraMap (𝓞 k) Zb a := fun a => rfl
  let f : (𝓞 k ⧸ P.under (𝓞 k)) →+* (𝓞 k' ⧸ P.under (𝓞 k')) :=
    Ideal.quotientMap _ ι (fun a ha => by
      change algebraMap (𝓞 k') Zb (ι a) ∈ P
      rw [hι]
      exact ha)
  let _ := f.toAlgebra
  refine ⟨Module.finrank (𝓞 k ⧸ P.under (𝓞 k)) (𝓞 k' ⧸ P.under (𝓞 k')),
    Module.finrank_pos, ?_⟩
  exact Module.natCard_eq_pow_finrank

theorem one_lt_residueCard₉ (k : Fld) [FiniteDimensional ℚ k] (P : Ideal Zb) [P.IsMaximal] : 1 < GaloisComparison.qq k P := by
  have := fin_res k P
  exact Finite.one_lt_card

theorem pow_residueCard_sub_mem₂ (k : Fld) [FiniteDimensional ℚ k] (P : Ideal Zb) [P.IsMaximal] (x : 𝓞 k) :
    algebraMap (𝓞 k) Zb x ^ GaloisComparison.qq k P - algebraMap (𝓞 k) Zb x ∈ P := by
  have := fin_res k P
  let _ := Fintype.ofFinite (𝓞 k ⧸ P.under (𝓞 k))
  have h : Ideal.Quotient.mk (P.under (𝓞 k)) x ^ GaloisComparison.qq k P = Ideal.Quotient.mk (P.under (𝓞 k)) x := by
    rw [GaloisComparison.qq, Nat.card_eq_fintype_card]
    exact FiniteField.pow_card _
  rw [← map_pow] at h
  have h2 := Ideal.Quotient.eq.1 h
  have h3 : algebraMap (𝓞 k) Zb (x ^ GaloisComparison.qq k P - x) ∈ P := h2
  simpa using h3

theorem residueCard_le_of_smul_sub_pow_mem₂ {k : Fld} [FiniteDimensional ℚ k] (P : Ideal Zb) [P.IsMaximal] {g : G} (hg : g ∈ Gal k)
    {m : ℕ} (hm : 1 < m) (h : ∀ x : Zb, g • x - x ^ m ∈ P) : GaloisComparison.qq k P ≤ m := by
  have := fin_res k P
  let _ := Fintype.ofFinite (𝓞 k ⧸ P.under (𝓞 k))
  have hy : ∀ y : 𝓞 k ⧸ P.under (𝓞 k), y ^ m = y := fun y => by
    obtain ⟨a, rfl⟩ := Ideal.Quotient.mk_surjective y
    rw [← map_pow]
    refine Ideal.Quotient.eq.2 ?_
    have h1 := h (algebraMap _ _ a)
    rw [smul_alg hg] at h1
    have h2 : algebraMap (𝓞 k) Zb (a ^ m - a) ∈ P := by
      have := P.neg_mem h1
      simpa using this
    exact h2
  have hne := FiniteField.X_pow_card_sub_X_ne_zero (𝓞 k ⧸ P.under (𝓞 k)) hm
  have hc := Polynomial.card_le_degree_of_subset_roots
    (p := (X ^ m - X : (𝓞 k ⧸ P.under (𝓞 k))[X])) (Z := Finset.univ) (fun y _ => by
      rw [Polynomial.mem_roots hne]
      simp [Polynomial.IsRoot, hy y])
  rw [FiniteField.X_pow_card_sub_X_natDegree_eq _ hm, Finset.card_univ] at hc
  rw [GaloisComparison.qq, Nat.card_eq_fintype_card]
  exact hc

theorem frk : T.CyclotomicFrobeniusPowerAnyRank := by
  intro N k P φ r h0 hk hP hNP hφ hr hQ
  have hc := fd_cyc h0
  have hk' : FiniteDimensional ℚ (k ⊔ cyc N : Fld) := inferInstance
  have hQ1 := one_lt_residueCard₉ k P
  obtain ⟨f, fpos, hf⟩ := exists_residueCard_eq_pow_of_le (le_sup_left : k ≤ k ⊔ cyc N) P
  have hfp : ∀ (j : ℕ) (x : Zb), Ideal.Quotient.mk P (φ ^ j • x) =
      Ideal.Quotient.mk P x ^ (GaloisComparison.qq k P ^ j) := frob_pow hφ
  generalize GaloisComparison.qq k P = Q at hQ hQ1 hf hfp
  have hone : (Q : ZMod N) ^ r = 1 := by
    have := (ZMod.natCast_eq_natCast_iff _ _ N).2 hQ
    simpa using this
  have hsr : orderOf (Q : ZMod N) ∣ r := orderOf_dvd_of_pow_eq_one hone
  have spos : 0 < orderOf (Q : ZMod N) := Nat.pos_of_dvd_of_pos hsr hr
  have hQs : Q ^ orderOf (Q : ZMod N) ≡ 1 [MOD N] := by
    refine (ZMod.natCast_eq_natCast_iff _ _ N).1 ?_
    simpa using pow_orderOf_eq_one (Q : ZMod N)
  obtain ⟨r', hr'⟩ := hsr
  generalize hs : orderOf (Q : ZMod N) = s at spos hQs hr'
  have hg : φ ^ s ∈ Gal (k ⊔ cyc N) := by
    refine mem_Gal_sup.2 ⟨pow_mem hφ.1 s, mem_Gal_cyc.2 fun z hz => ?_⟩
    obtain ⟨w, rfl, hw⟩ := lift_root h0 hz
    have h1 : (φ ^ s • w : Zb) = w := by
      refine root_inj h0 hNP ?_ hw (Ideal.Quotient.eq.1 ?_)
      · refine NumberField.RingOfIntegers.ext ?_
        change algebraMap Zb Qb (_ ^ N) = algebraMap Zb Qb 1
        rw [map_pow, map_one]
        change ((φ ^ s) (w : Qb)) ^ N = 1
        rw [← map_pow, hz, map_one]
      · rw [hfp, ← map_pow, pow_congr hw hQs, pow_one]
    exact congrArg (fun y : Zb => (y : Qb)) h1
  have hpow : ∀ x : Zb, φ ^ s • x - x ^ (Q ^ s) ∈ P := fun x =>
    Ideal.Quotient.eq.1 (by rw [hfp, map_pow])
  have hle : GaloisComparison.qq (k ⊔ cyc N) P ≤ Q ^ s := residueCard_le_of_smul_sub_pow_mem₂ P hg (Nat.one_lt_pow spos.ne' hQ1) hpow
  have hdiv : s ∣ f := by
    have : NeZero N := ⟨h0.ne'⟩
    obtain ⟨ζ, hζ⟩ := HasEnoughRootsOfUnity.exists_primitiveRoot Qb N
    obtain ⟨w, rfl, hw⟩ := lift_root h0 hζ.pow_eq_one
    have hm : ((w : Zb) : Qb) ∈ (k ⊔ cyc N : Fld) :=
      (le_sup_right : AutomorphyLiftingStatement.cyc N ≤ k ⊔ AutomorphyLiftingStatement.cyc N) (IntermediateField.subset_adjoin _ _ hζ.pow_eq_one)
    obtain ⟨a, ha⟩ := exists_alg w hm
    have h1 := pow_residueCard_sub_mem₂ (k ⊔ cyc N) P a
    rw [ha] at h1
    have h2 : w ^ GaloisComparison.qq (k ⊔ cyc N) P = w :=
      root_inj h0 hNP (by rw [← pow_mul, mul_comm, pow_mul, hw, one_pow]) hw h1
    have hq : 0 < GaloisComparison.qq (k ⊔ cyc N) P := by
      rw [hf]; exact Nat.pow_pos (by omega)
    have h3 : w ^ (GaloisComparison.qq (k ⊔ cyc N) P - 1) = 1 := by
      have hw0 : w ≠ 0 := fun e => by
        rw [e, zero_pow h0.ne'] at hw
        exact zero_ne_one hw
      refine mul_right_cancel₀ hw0 ?_
      rw [← pow_succ, Nat.sub_add_cancel hq, h2, one_mul]
    have h4 : ((w : Zb) : Qb) ^ (GaloisComparison.qq (k ⊔ cyc N) P - 1) = 1 := by
      have := congrArg (algebraMap Zb Qb) h3
      rwa [map_pow, map_one] at this
    have h5 := hζ.dvd_of_pow_eq_one _ h4
    have h6 : 1 ≡ GaloisComparison.qq (k ⊔ cyc N) P [MOD N] := (Nat.modEq_iff_dvd' hq).2 h5
    rw [hf] at h6
    have h7 := (ZMod.natCast_eq_natCast_iff _ _ N).2 h6
    rw [← hs]
    refine orderOf_dvd_of_pow_eq_one ?_
    simpa using h7.symm
  have he : GaloisComparison.qq (k ⊔ cyc N) P = Q ^ s := by
    refine le_antisymm hle ?_
    rw [hf]
    exact Nat.pow_le_pow_right (by omega) (Nat.le_of_dvd fpos hdiv)
  refine ⟨s, r', spos, ?_, hr', ⟨hg, fun x => ?_⟩, he⟩
  · rcases Nat.eq_zero_or_pos r' with e | e
    · rw [e, mul_zero] at hr'
      omega
    · exact e
  · change _ - x ^ GaloisComparison.qq (k ⊔ AutomorphyLiftingStatement.cyc N) P ∈ P
    rw [he]
    exact hpow x

end CyclotomicTraceField
end DworkFamily.DworkGeometryAllRanks
end
end
section

open CharactersWithLocalConditions AutomorphyLiftingStatement Polynomial
open scoped NumberField
noncomputable section
namespace DworkFamily.DworkGeometryAllRanks
namespace CyclotomicTraceField

theorem span_cyc {N : ℕ} {y : Qb} (hy : y ∈ AutomorphyLiftingStatement.cyc N) :
    y ∈ Submodule.span ℚ {z : Qb | z ^ N = 1} := by
  have h1 : (AutomorphyLiftingStatement.cyc N).toSubalgebra = Algebra.adjoin ℚ {z : Qb | z ^ N = 1} :=
    IntermediateField.adjoin_toSubalgebra _
  have h2 : Subalgebra.toSubmodule (Algebra.adjoin ℚ {z : Qb | z ^ N = 1}) =
      Submodule.span ℚ {z : Qb | z ^ N = 1} := by
    refine Algebra.adjoin_eq_span_of_subset ℚ fun z hz => Submodule.subset_span ?_
    induction hz using Submonoid.closure_induction with
    | mem x hx => exact hx
    | one => simp
    | mul x y _ _ hx hy =>
      have hx' : x ^ N = 1 := hx
      have hy' : y ^ N = 1 := hy
      change (x * y) ^ N = 1
      rw [mul_pow, hx', hy', one_mul]
  rw [← h2, ← h1]
  exact hy

theorem normal_cyc (N : ℕ) : Normal ℚ (AutomorphyLiftingStatement.cyc N) := by
  refine IntermediateField.normal_iff_forall_map_le'.2 fun σ => ?_
  rw [AutomorphyLiftingStatement.cyc, IntermediateField.adjoin_map, IntermediateField.adjoin_le_iff]
  rintro _ ⟨z, hz, rfl⟩
  refine IntermediateField.subset_adjoin _ _ ?_
  have hz' : z ^ N = 1 := hz
  change (σ z) ^ N = 1
  rw [← map_pow, hz', map_one]

theorem exists_tau {N u : ℕ} (h0 : 0 < N) (hu : Nat.Coprime u N) :
    ∃ τ : G, ∀ z : Qb, z ^ N = 1 → τ z = z ^ u := by
  have : NeZero N := ⟨h0.ne'⟩
  obtain ⟨ζ, hζ⟩ := HasEnoughRootsOfUnity.exists_primitiveRoot Qb N
  have h1 : IsPrimitiveRoot (ζ ^ u) N := hζ.pow_of_coprime u hu
  have hc : IsConjRoot ℚ (ζ ^ u) ζ := by
    change minpoly ℚ _ = minpoly ℚ _
    rw [← Polynomial.cyclotomic_eq_minpoly_rat hζ h0, ← Polynomial.cyclotomic_eq_minpoly_rat h1 h0]
  obtain ⟨τ, hτ⟩ := isConjRoot_iff_exists_algEquiv.1 hc
  refine ⟨τ, fun z hz => ?_⟩
  obtain ⟨i, -, rfl⟩ := hζ.eq_pow_of_pow_eq_one hz
  rw [map_pow, hτ, ← pow_mul, ← pow_mul, mul_comm]

theorem tau_pow {N u : ℕ} {τ : G} (hτ : ∀ z : Qb, z ^ N = 1 → τ z = z ^ u) (j : ℕ) {z : Qb}
    (hz : z ^ N = 1) : (τ ^ j) z = z ^ (u ^ j) := by
  induction j with
  | zero => simp
  | succ j ih => rw [pow_succ, AlgEquiv.mul_apply, hτ z hz, map_pow, ih, ← pow_mul, ← pow_succ]

def tr (τ : G) (n : ℕ) : Qb →ₗ[ℚ] Qb := ∑ j ∈ Finset.range n, (τ ^ j).toLinearMap

theorem tr_apply (τ : G) (n : ℕ) (y : Qb) : tr τ n y = ∑ j ∈ Finset.range n, (τ ^ j) y := by
  simp [tr, LinearMap.sum_apply]

theorem tr_mem {N n u : ℕ} {τ : G} (hτ : ∀ z : Qb, z ^ N = 1 → τ z = z ^ u) {y : Qb}
    (hy : y ∈ Submodule.span ℚ {z : Qb | z ^ N = 1}) : tr τ n y ∈ DworkFamily.K0 N n u := by
  induction hy using Submodule.span_induction with
  | mem z hz =>
    refine IntermediateField.subset_adjoin _ _ ⟨z, hz, ?_⟩
    rw [tr_apply]
    exact Finset.sum_congr rfl fun j _ => tau_pow hτ j hz
  | zero => rw [map_zero]; exact zero_mem _
  | add x y _ _ hx hy => rw [map_add]; exact add_mem hx hy
  | smul c x _ hx => rw [map_smul]; exact SMulMemClass.smul_mem c hx

theorem k0a : T.K0A := by
  intro N n u hp g hg
  have h0 : 0 < N := by have := hp.three; omega
  have hn0 := hp.np.ne_zero
  have hun : (u : ZMod N) ^ n = 1 := by
    rw [← hp.ord]; exact pow_orderOf_eq_one _
  have hu : Nat.Coprime u N := (ZMod.isUnit_iff_coprime u N).1 (IsUnit.of_pow_eq_one hun hn0)
  obtain ⟨τ, hτ⟩ := exists_tau h0 hu
  have hfd := fd_cyc h0
  have hnor := normal_cyc N
  have hgal : IsGalois ℚ (AutomorphyLiftingStatement.cyc N) := {}
  let τL := τ.restrictNormal (AutomorphyLiftingStatement.cyc N)
  let σ := g.restrictNormal (AutomorphyLiftingStatement.cyc N)
  have hτL : ∀ (j : ℕ) (x : AutomorphyLiftingStatement.cyc N), (((τL ^ j) x : AutomorphyLiftingStatement.cyc N) : Qb) = (τ ^ j) (x : Qb) := by
    intro j x
    induction j with
    | zero => simp
    | succ j ih =>
      rw [pow_succ', AlgEquiv.mul_apply, pow_succ', AlgEquiv.mul_apply, ← ih]
      exact AlgEquiv.restrictNormal_commutes τ (AutomorphyLiftingStatement.cyc N) _
  have hσ : σ ∈ Subgroup.zpowers τL := by
    rw [← IntermediateField.fixingSubgroup_fixedField (Subgroup.zpowers τL)]
    refine (IntermediateField.mem_fixingSubgroup_iff _ _).2 fun x hx => ?_
    have h1 : τL x = x :=
      (IntermediateField.mem_fixedField_iff _ _).1 hx τL (Subgroup.mem_zpowers _)
    have h3 : ∀ j : ℕ, (τ ^ j) (x : Qb) = x := fun j => by
      rw [← hτL j x]
      congr 1
      induction j with
      | zero => simp
      | succ j ih => rw [pow_succ, AlgEquiv.mul_apply, h1, ih]
    have h4 : tr τ n (x : Qb) = (n : ℚ) • (x : Qb) := by
      rw [tr_apply, Finset.sum_congr rfl fun j _ => h3 j]
      simp [Nat.cast_smul_eq_nsmul]
    have h5 : (x : Qb) ∈ DworkFamily.K0 N n u := by
      have h6 := tr_mem (n := n) hτ (span_cyc x.2)
      rw [h4] at h6
      have h7 := SMulMemClass.smul_mem ((n : ℚ)⁻¹) h6
      rwa [smul_smul, inv_mul_cancel₀ (by exact_mod_cast hn0), one_smul] at h7
    refine Subtype.ext ?_
    exact (AlgEquiv.restrictNormal_commutes g (AutomorphyLiftingStatement.cyc N) x).trans (mem_Gal.1 hg _ h5)
  rw [← mem_powers_iff_mem_zpowers] at hσ
  obtain ⟨m, hm⟩ := hσ
  refine ⟨(u : ZMod N) ^ (m % n), ⟨m % n, Nat.mod_lt _ hp.np.pos, rfl⟩, fun z hz => ?_⟩
  have hzL : z ∈ AutomorphyLiftingStatement.cyc N := IntermediateField.subset_adjoin _ _ hz
  have e : g z = z ^ (u ^ m) := by
    have h1 := hτL m ⟨z, hzL⟩
    have h2 : τL ^ m = σ := hm
    rw [h2] at h1
    have h3 : (τ ^ m) z = z ^ (u ^ m) := tau_pow hτ m hz
    exact (AlgEquiv.restrictNormal_commutes g (AutomorphyLiftingStatement.cyc N) ⟨z, hzL⟩).symm.trans (h1.trans h3)
  rw [e]
  have : NeZero N := ⟨h0.ne'⟩
  refine pow_congr hz ((ZMod.natCast_eq_natCast_iff _ _ N).1 ?_)
  have h8 := pow_mod_orderOf (u : ZMod N) m
  rw [hp.ord] at h8
  rw [ZMod.natCast_zmod_val, h8, Nat.cast_pow]

end CyclotomicTraceField
end DworkFamily.DworkGeometryAllRanks
end
end
section

noncomputable section
namespace DworkFamily.DworkGeometryAllRanks

theorem k0a : T.K0A := CyclotomicTraceField.k0a
theorem frk : T.CyclotomicFrobeniusPowerAnyRank := CyclotomicTraceField.frk

end DworkFamily.DworkGeometryAllRanks

end
end
section

open CharactersWithLocalConditions AutomorphyLiftingStatement Finset
open scoped Classical

set_option linter.unusedSectionVars false
noncomputable section
namespace DworkFamily.DworkMonodromyAllRanks.EigenspaceLabels
variable {N n u : ℕ}

def PowersWithZero (N n u : ℕ) : Finset (ZMod N) := insert 0 ((range n).image fun i => (u : ZMod N) ^ i)

lemma label_eq_ite_powersWithZero (k : ZMod N) : lab N n u k = if k ∈ PowersWithZero N n u then 0 else k := by
  have : (k = 0 ∨ MemPowersMod N n u k) ↔ k ∈ PowersWithZero N n u := by
    simp only [PowersWithZero, mem_insert, mem_image, mem_range, MemPowersMod]
    exact or_congr Iff.rfl ⟨fun ⟨i, hi, e⟩ => ⟨i, hi, e.symm⟩, fun ⟨i, hi, e⟩ => ⟨i, hi, e.symm⟩⟩
  simp only [lab, this]

section
variable (h : IsDworkParameterAnyRank N n u) [NeZero N]
include h

lemma par_pos : 0 < N := by have := h.three; omega
lemma rank_pos_of_parameter : 0 < n := h.np.pos

lemma nt : Nontrivial (ZMod N) := by
  have : Fact (1 < N) := ⟨by have := h.three; omega⟩
  infer_instance

lemma parameter_pow_rank_eq_one : (u : ZMod N) ^ n = 1 := by
  rw [← h.ord]; exact pow_orderOf_eq_one _

lemma zero_notin : (0 : ZMod N) ∉ (range n).image fun i => (u : ZMod N) ^ i := by
  have := nt h
  intro h0
  obtain ⟨i, hi, e⟩ := mem_image.1 h0
  have hi' : i < n := mem_range.1 hi
  have h1 : (u : ZMod N) ^ n = 0 := by
    rw [show n = i + (n - i) by omega, pow_add, e, zero_mul]
  rw [parameter_pow_rank_eq_one h] at h1
  exact one_ne_zero h1

lemma card_A : ((range n).image fun i => (u : ZMod N) ^ i).card = n := by
  rw [card_image_of_injOn, card_range]
  intro a ha b hb e
  have h1 := pow_injOn_Iio_orderOf (x := (u : ZMod N))
  rw [h.ord] at h1
  exact h1 (by simpa using ha) (by simpa using hb) e

lemma card_Sa : (PowersWithZero N n u).card = n + 1 := by
  rw [PowersWithZero, card_insert_of_notMem (zero_notin h), card_A h]

lemma sum_A : ∑ k ∈ (range n).image (fun i => (u : ZMod N) ^ i), k = 0 := by
  have hinj : Set.InjOn (fun i => (u : ZMod N) ^ i) (range n : Set ℕ) := by
    intro a ha b hb e
    have h1 := pow_injOn_Iio_orderOf (x := (u : ZMod N))
    rw [h.ord] at h1
    exact h1 (by simpa using ha) (by simpa using hb) e
  rw [sum_image hinj]
  have h1 := mul_neg_geom_sum (u : ZMod N) n
  rw [parameter_pow_rank_eq_one h, sub_self] at h1
  have hn1 : 1 < n := h.np.one_lt
  exact h.unit1.mul_right_eq_zero.1 (by simpa using h1)

lemma sum_all : ∑ k : ZMod N, k = 0 := by
  have h1 : ∑ k : ZMod N, k = - ∑ k : ZMod N, k := by
    rw [← sum_neg_distrib]
    exact (Equiv.sum_comp (Equiv.neg (ZMod N)) (fun k => k)).symm
  have h2 : (2 : ZMod N) * ∑ k : ZMod N, k = 0 := by
    rw [two_mul]; nth_rw 1 [h1]; simp
  have h3 : IsUnit (2 : ZMod N) := by
    have := (ZMod.isUnit_iff_coprime 2 N).2 (Nat.coprime_two_left.2 h.odd)
    simpa using this
  exact h3.mul_right_eq_zero.1 h2

lemma sum_label_eq_zero_of_parameter : ∑ k : ZMod N, lab N n u k = 0 := by
  simp only [label_eq_ite_powersWithZero]
  have h1 : ∑ k : ZMod N, (if k ∈ PowersWithZero N n u then (0 : ZMod N) else k) =
      ∑ k : ZMod N, k - ∑ k ∈ PowersWithZero N n u, k := by
    have e : ∀ k : ZMod N, (if k ∈ PowersWithZero N n u then (0 : ZMod N) else k) = k - (if k ∈ PowersWithZero N n u then k else 0) := by
      intro k; split_ifs <;> simp
    simp only [e]
    rw [sum_sub_distrib, sum_ite_mem, univ_inter]
  rw [h1, sum_all h, PowersWithZero, sum_insert (zero_notin h), sum_A h]; simp

lemma fin_bij : Function.Bijective fun k : Fin N => ((k.val : ℕ) : ZMod N) := by
  rw [Fintype.bijective_iff_injective_and_card]
  refine ⟨fun a b e => Fin.ext ?_, by simp [ZMod.card]⟩
  have := (ZMod.natCast_eq_natCast_iff' _ _ _).1 e
  rwa [Nat.mod_eq_of_lt a.2, Nat.mod_eq_of_lt b.2] at this

lemma sum_fin : ∑ k : Fin N, lab N n u ((k.val : ℕ) : ZMod N) = 0 := by
  rw [(fin_bij h).sum_comp (fun k => lab N n u k)]
  exact sum_label_eq_zero_of_parameter h

end
end DworkFamily.DworkMonodromyAllRanks.EigenspaceLabels
end
end
