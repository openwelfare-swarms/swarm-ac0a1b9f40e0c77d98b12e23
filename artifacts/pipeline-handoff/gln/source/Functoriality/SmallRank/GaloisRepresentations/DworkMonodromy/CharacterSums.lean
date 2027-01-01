import Mathlib
import Functoriality.SmallRank.GaloisRepresentations.TensorProductLifting.Defs
import Functoriality.SmallRank.Curves.MoretBailly.GaloisForm
import Functoriality.SmallRank.EtaleCohomology.DworkFamily.JacobiAndGaussSums
section

open Polynomial Finset
open scoped Classical

noncomputable section
namespace DworkFamily.M.FiniteSubfieldCharSum

def rt (k : Type*) [Field k] (n : ℕ) : Finset k := (nthRoots n (1 : k)).toFinset

variable {k L : Type*} [Field k] [Field L]

lemma mem_rootsFinset {n : ℕ} (hn : 0 < n) {x : k} : x ∈ rt k n ↔ x ^ n = 1 := by
  simp [rt, mem_nthRoots hn]

lemma ne_zero_of_mem_rootsFinset {n : ℕ} (hn : 0 < n) {x : k} (h : x ∈ rt k n) : x ≠ 0 := by
  rintro rfl
  have := (mem_rootsFinset hn).1 h
  simp [hn.ne'] at this

lemma sum_rootsFinset_eq_zero_of_ne_one {n : ℕ} (hn : 0 < n) (φ : k → L)
    (hφ : ∀ x ∈ rt k n, ∀ y ∈ rt k n, φ (x * y) = φ x * φ y)
    {g : k} (hg : g ∈ rt k n) (h1 : φ g ≠ 1) : ∑ x ∈ rt k n, φ x = 0 := by
  have hg0 := ne_zero_of_mem_rootsFinset hn hg
  have hgn := (mem_rootsFinset hn).1 hg
  have key : ∑ x ∈ rt k n, φ (g * x) = ∑ x ∈ rt k n, φ x := by
    refine Finset.sum_nbij' (fun x => g * x) (fun x => g⁻¹ * x) ?_ ?_ ?_ ?_ ?_
    · intro x hx
      rw [mem_rootsFinset hn] at hx ⊢
      rw [mul_pow, hgn, hx, one_mul]
    · intro x hx
      rw [mem_rootsFinset hn] at hx ⊢
      rw [mul_pow, inv_pow, hgn, hx]
      simp
    · intro x _
      field_simp
    · intro x _
      field_simp
    · intro x _
      rfl
  have h3 : φ g * ∑ x ∈ rt k n, φ x = ∑ x ∈ rt k n, φ x := by
    rw [Finset.mul_sum, ← key]
    exact Finset.sum_congr rfl (fun x hx => (hφ g hg x hx).symm)
  have h2 : (φ g - 1) * ∑ x ∈ rt k n, φ x = 0 := by
    rw [sub_mul, h3]
    ring
  exact (mul_eq_zero.1 h2).resolve_left (sub_ne_zero.2 h1)

lemma exists_pow_ne {n b : ℕ} (hc : (rt k n).card = n) (hb : 0 < b) (hbn : b < n) :
    ∃ g ∈ rt k n, g ^ b ≠ 1 := by
  by_contra! h
  have hsub : rt k n ⊆ rt k b := fun x hx => (mem_rootsFinset hb).2 (h x hx)
  have h1 := card_le_card hsub
  have h2 : (rt k b).card ≤ b :=
    (Multiset.toFinset_card_le _).trans (card_nthRoots b (1 : k))
  omega

structure Dat (m Q : ℕ) (t : k → L) : Prop where
  hm : 1 < m
  hQ : 1 < Q
  dvd : m ∣ Q - 1
  add : ∀ x y : k, (x + y) ^ Q = x ^ Q + y ^ Q
  cm : (rt k m).card = m
  cQ : (rt k (Q - 1)).card = Q - 1
  root : ∀ y ∈ rt k (Q - 1), ∃ x : k, x ^ m = y
  tmul : ∀ ξ ∈ rt k m, ∀ η ∈ rt k m, t (ξ * η) = t ξ * t η
  powEqOneOnRoots : ∀ ξ ∈ rt k m, t ξ ^ m = 1
  eqOneOfMapEqOne : ∀ ξ ∈ rt k m, t ξ = 1 → ξ = 1

def chi (m Q : ℕ) (t : k → L) (y : k) : L := t (y ^ ((Q - 1) / m))

namespace Dat
variable {m Q : ℕ} {t : k → L} (D : Dat m Q t)
include D

lemma m0 : 0 < m := by have := D.hm; omega
lemma Q0 : 0 < Q - 1 := by have := D.hQ; omega
lemma md : m * ((Q - 1) / m) = Q - 1 := Nat.mul_div_cancel' D.dvd

lemma one_mem : (1 : k) ∈ rt k m := (mem_rootsFinset D.m0).2 (one_pow _)
lemma mul_mem {ξ η : k} (h : ξ ∈ rt k m) (h' : η ∈ rt k m) : ξ * η ∈ rt k m := by
  rw [mem_rootsFinset D.m0] at h h' ⊢
  rw [mul_pow, h, h', one_mul]
lemma pow_mem {ξ : k} (h : ξ ∈ rt k m) (a : ℕ) : ξ ^ a ∈ rt k m := by
  rw [mem_rootsFinset D.m0] at h ⊢
  rw [← pow_mul, mul_comm, pow_mul, h, one_pow]

lemma t_ne {ξ : k} (h : ξ ∈ rt k m) : t ξ ≠ 0 := by
  intro h0
  have := D.powEqOneOnRoots ξ h
  rw [h0, zero_pow D.m0.ne'] at this
  exact zero_ne_one this

lemma t_one : t (1 : k) = 1 := by
  have h := D.tmul 1 D.one_mem 1 D.one_mem
  rw [mul_one] at h
  exact (mul_right_eq_self₀.1 h.symm).resolve_right (D.t_ne D.one_mem)

lemma t_pow {ξ : k} (h : ξ ∈ rt k m) (a : ℕ) : t (ξ ^ a) = t ξ ^ a := by
  induction a with
  | zero => simpa using D.t_one
  | succ a ih => rw [pow_succ, pow_succ, D.tmul _ (D.pow_mem h a) _ h, ih]

lemma d_mem {y : k} (h : y ∈ rt k (Q - 1)) : y ^ ((Q - 1) / m) ∈ rt k m := by
  rw [mem_rootsFinset D.Q0] at h
  rw [mem_rootsFinset D.m0, ← pow_mul, mul_comm, D.md, h]

lemma chi_mul {x y : k} (hx : x ∈ rt k (Q - 1)) (hy : y ∈ rt k (Q - 1)) :
    chi m Q t (x * y) = chi m Q t x * chi m Q t y := by
  unfold chi
  rw [mul_pow, D.tmul _ (D.d_mem hx) _ (D.d_mem hy)]

lemma chi_ne {x : k} (hx : x ∈ rt k (Q - 1)) : chi m Q t x ≠ 0 := D.t_ne (D.d_mem hx)
lemma chi_pow {x : k} (hx : x ∈ rt k (Q - 1)) : chi m Q t x ^ m = 1 := D.powEqOneOnRoots _ (D.d_mem hx)
lemma chi_one : chi m Q t (1 : k) = 1 := by simp [chi, D.t_one]

lemma S_one : (1 : k) ∈ rt k (Q - 1) := (mem_rootsFinset D.Q0).2 (one_pow _)
lemma S_mul {x y : k} (hx : x ∈ rt k (Q - 1)) (hy : y ∈ rt k (Q - 1)) : x * y ∈ rt k (Q - 1) := by
  rw [mem_rootsFinset D.Q0] at hx hy ⊢
  rw [mul_pow, hx, hy, one_mul]
lemma S_inv {x : k} (hx : x ∈ rt k (Q - 1)) : x⁻¹ ∈ rt k (Q - 1) := by
  rw [mem_rootsFinset D.Q0] at hx ⊢
  rw [inv_pow, hx, inv_one]
lemma S_of {x : k} (h : x ^ Q = x) (h0 : x ≠ 0) : x ∈ rt k (Q - 1) := by
  rw [mem_rootsFinset D.Q0]
  have hq : Q = (Q - 1) + 1 := by have := D.hQ; omega
  rw [hq, pow_succ] at h
  exact mul_right_cancel₀ h0 (by simpa using h)
lemma S_Q {x : k} (hx : x ∈ rt k (Q - 1)) : x ^ Q = x := by
  rw [mem_rootsFinset D.Q0] at hx
  have hq : Q = (Q - 1) + 1 := by have := D.hQ; omega
  rw [hq, pow_succ, hx, one_mul]

lemma neg_one_Q : (-1 : k) ^ Q = -1 := by
  have h := D.add (-1) 1
  rw [neg_add_cancel, zero_pow (by have := D.hQ; omega), one_pow] at h
  exact (eq_neg_of_add_eq_zero_left h.symm)
lemma S_neg_one : (-1 : k) ∈ rt k (Q - 1) := D.S_of D.neg_one_Q (by simp)
lemma S_neg {x : k} (hx : x ∈ rt k (Q - 1)) : -x ∈ rt k (Q - 1) := by
  have := D.S_mul D.S_neg_one hx
  simpa using this
lemma S_sub {s : k} (hs : s ∈ rt k (Q - 1)) (h1 : s ≠ 1) : 1 - s ∈ rt k (Q - 1) := by
  refine D.S_of ?_ (sub_ne_zero.2 (Ne.symm h1))
  rw [sub_eq_add_neg, D.add, one_pow, D.S_Q (D.S_neg hs)]

lemma sum_chi {a : ℕ} (h0 : 0 < a) (hm : a < m) : ∑ s ∈ rt k (Q - 1), chi m Q t s ^ a = 0 := by
  have hd : 0 < (Q - 1) / m := Nat.div_pos (Nat.le_of_dvd D.Q0 D.dvd) D.m0
  have hlt : (Q - 1) / m * a < Q - 1 := by
    calc (Q - 1) / m * a < (Q - 1) / m * m := Nat.mul_lt_mul_of_pos_left hm hd
      _ = Q - 1 := by rw [mul_comm, D.md]
  obtain ⟨g, hg, hga⟩ := exists_pow_ne (k := k) D.cQ (Nat.mul_pos hd h0) hlt
  refine sum_rootsFinset_eq_zero_of_ne_one D.Q0 _ (fun x hx y hy => ?_) hg ?_
  · rw [D.chi_mul hx hy, mul_pow]
  · intro h1
    apply hga
    have h2 : t ((g ^ ((Q - 1) / m)) ^ a) = 1 := by
      rw [D.t_pow (D.d_mem hg)]
      exact h1
    have := D.eqOneOfMapEqOne _ (D.pow_mem (D.d_mem hg) a) h2
    rwa [← pow_mul] at this

lemma sum_t {a : ℕ} (h0 : 0 < a) (hm : a < m) : ∑ ξ ∈ rt k m, (t ξ ^ a)⁻¹ = 0 := by
  obtain ⟨g, hg, hga⟩ := exists_pow_ne (k := k) D.cm h0 hm
  refine sum_rootsFinset_eq_zero_of_ne_one D.m0 _ (fun x hx y hy => ?_) hg ?_
  · rw [D.tmul x hx y hy, mul_pow, mul_inv]
  · intro h1
    apply hga
    have h2 : t (g ^ a) = 1 := by
      rw [D.t_pow hg]
      exact inv_eq_one.1 h1
    exact D.eqOneOfMapEqOne _ (D.pow_mem hg a) h2

lemma jacobiSum_pow_zero_eq_neg_one {a : ℕ} (h0 : 0 < a) (hm : a < m) :
    ∑ s ∈ (rt k (Q - 1)).erase 1, chi m Q t s ^ a * chi m Q t (1 - s) ^ 0 = -1 := by
  simp only [pow_zero, mul_one]
  rw [Finset.sum_erase_eq_sub D.S_one, D.sum_chi h0 hm, D.chi_one]
  simp

lemma sum_opp {a b : ℕ} (h0 : 0 < a) (hm : a < m) (hab : ∀ z : L, z ^ m = 1 → z ^ a * z ^ b = 1) :
    ∑ s ∈ (rt k (Q - 1)).erase 1, chi m Q t s ^ a * chi m Q t (1 - s) ^ b =
      -(chi m Q t (-1)) ^ a := by
  have hstep : ∑ s ∈ (rt k (Q - 1)).erase 1, chi m Q t s ^ a * chi m Q t (1 - s) ^ b =
      ∑ v ∈ (rt k (Q - 1)).erase (-1), chi m Q t v ^ a := by
    refine Finset.sum_nbij' (fun s => s * (1 - s)⁻¹) (fun v => v * (1 + v)⁻¹) ?_ ?_ ?_ ?_ ?_
    · intro s hs
      obtain ⟨hs1, hs⟩ := Finset.mem_erase.1 hs
      have h1s : 1 - s ≠ 0 := sub_ne_zero.2 (Ne.symm hs1)
      refine Finset.mem_erase.2 ⟨?_, D.S_mul hs (D.S_inv (D.S_sub hs hs1))⟩
      intro h
      field_simp at h
      have : (1 : k) = 0 := by linear_combination h
      exact one_ne_zero this
    · intro v hv
      obtain ⟨hv1, hv⟩ := Finset.mem_erase.1 hv
      have hnv : -v ≠ 1 := fun h => hv1 (by rw [← h, neg_neg])
      have hS : 1 + v ∈ rt k (Q - 1) := by
        have := D.S_sub (D.S_neg hv) hnv
        simpa using this
      have h1v := ne_zero_of_mem_rootsFinset D.Q0 hS
      refine Finset.mem_erase.2 ⟨?_, D.S_mul hv (D.S_inv hS)⟩
      intro h
      field_simp at h
      have : (1 : k) = 0 := by linear_combination -h
      exact one_ne_zero this
    · intro s hs
      obtain ⟨hs1, hs⟩ := Finset.mem_erase.1 hs
      have h1s : 1 - s ≠ 0 := sub_ne_zero.2 (Ne.symm hs1)
      show s * (1 - s)⁻¹ * (1 + s * (1 - s)⁻¹)⁻¹ = s
      have h2 : 1 + s * (1 - s)⁻¹ = (1 - s)⁻¹ := by field_simp; ring
      rw [h2]
      field_simp
    · intro v hv
      obtain ⟨hv1, hv⟩ := Finset.mem_erase.1 hv
      have h1v : 1 + v ≠ 0 := fun h => hv1 (by linear_combination h)
      show v * (1 + v)⁻¹ * (1 - v * (1 + v)⁻¹)⁻¹ = v
      have h2 : 1 - v * (1 + v)⁻¹ = (1 + v)⁻¹ := by field_simp; ring
      rw [h2]
      field_simp
    · intro s hs
      obtain ⟨hs1, hs⟩ := Finset.mem_erase.1 hs
      have hS := D.S_sub hs hs1
      have h1s := ne_zero_of_mem_rootsFinset D.Q0 hS
      have hv := D.S_mul hs (D.S_inv hS)
      have e : s = s * (1 - s)⁻¹ * (1 - s) := by field_simp
      have e2 : chi m Q t s = chi m Q t (s * (1 - s)⁻¹) * chi m Q t (1 - s) := by
        rw [← D.chi_mul hv hS, ← e]
      rw [e2, mul_pow, mul_assoc, hab _ (D.chi_pow hS), mul_one]
  rw [hstep, Finset.sum_erase_eq_sub D.S_neg_one, D.sum_chi h0 hm]
  simp
end Dat
end DworkFamily.M.FiniteSubfieldCharSum
end
end
section

open Polynomial Finset
open scoped Classical

noncomputable section
namespace DworkFamily.M.FiniteSubfieldCharSum

variable {k L : Type*} [Field k] [Field L]

def G (m Q : ℕ) (t : k → L) (a : ℕ) (x : k) : L :=
  ∑ ξ ∈ rt k m, if x ^ Q = ξ * x then (t ξ ^ a)⁻¹ else 0

def F (m Q : ℕ) (t : k → L) (a : Fin 3 → ℕ) (y : Fin 3 → k) : L := ∏ i, (chi m Q t (y i) ^ a i)⁻¹

namespace Dat
variable {m Q : ℕ} {t : k → L} (D : Dat m Q t)
include D

lemma R0 : 0 < (Q - 1) * m := Nat.mul_pos D.Q0 D.m0

lemma R_mem {x : k} (hx : x ∈ rt k ((Q - 1) * m)) : x ^ (Q - 1) ∈ rt k m := by
  rw [mem_rootsFinset D.R0] at hx
  rw [mem_rootsFinset D.m0, ← pow_mul]
  exact hx

lemma R_pow {x : k} (hx : x ∈ rt k ((Q - 1) * m)) : x ^ m ∈ rt k (Q - 1) := by
  rw [mem_rootsFinset D.R0] at hx
  rw [mem_rootsFinset D.Q0, ← pow_mul, mul_comm]
  exact hx

lemma G_zero {a : ℕ} (h0 : 0 < a) (hm : a < m) : G m Q t a (0 : k) = 0 := by
  unfold G
  have h : ∀ ξ ∈ rt k m, (if (0 : k) ^ Q = ξ * 0 then (t ξ ^ a)⁻¹ else 0) = (t ξ ^ a)⁻¹ := by
    intro ξ _
    rw [if_pos]
    rw [zero_pow (by have := D.hQ; omega), mul_zero]
  rw [Finset.sum_congr rfl h]
  exact D.sum_t h0 hm

lemma G_R {a : ℕ} {x : k} (hx : x ∈ rt k ((Q - 1) * m)) :
    G m Q t a x = (t (x ^ (Q - 1)) ^ a)⁻¹ := by
  have hx0 := ne_zero_of_mem_rootsFinset D.R0 hx
  have hq : x ^ Q = x ^ (Q - 1) * x := by
    rw [← pow_succ]
    congr 1
    have := D.hQ
    omega
  unfold G
  rw [Finset.sum_eq_single (x ^ (Q - 1))]
  · rw [if_pos hq]
  · intro ξ _ hne
    rw [if_neg]
    intro h
    apply hne
    rw [hq] at h
    exact (mul_right_cancel₀ hx0 h).symm
  · intro h
    exact absurd (D.R_mem hx) h

lemma sum_eq_sum_fermat_nonzero_points (a : Fin 3 → ℕ) (h0 : ∀ i, 0 < a i) (hm : ∀ i, a i < m) :
    ∑ ξ ∈ Fintype.piFinset (fun _ : Fin 3 => rt k m), (∏ i, t (ξ i) ^ a i)⁻¹ *
      ((((Fintype.piFinset (fun _ : Fin 3 => insert (0 : k) (rt k ((Q - 1) * m)))).filter
        (fun x => x ≠ 0 ∧ ∑ i, x i ^ m = 0 ∧ ∀ i, x i ^ Q = ξ i * x i)).card : ℕ) : L) =
    ∑ x ∈ (Fintype.piFinset (fun _ : Fin 3 => rt k ((Q - 1) * m))).filter
        (fun x => ∑ i, x i ^ m = 0), ∏ i, (t (x i ^ (Q - 1)) ^ a i)⁻¹ := by
  set X := (Fintype.piFinset (fun _ : Fin 3 => insert (0 : k) (rt k ((Q - 1) * m)))).filter
    (fun x => x ≠ 0 ∧ ∑ i, x i ^ m = 0) with hX
  have hcard : ∀ ξ : Fin 3 → k, ((((Fintype.piFinset (fun _ : Fin 3 => insert (0 : k) (rt k ((Q - 1) * m)))).filter
        (fun x => x ≠ 0 ∧ ∑ i, x i ^ m = 0 ∧ ∀ i, x i ^ Q = ξ i * x i)).card : ℕ) : L) =
      ∑ x ∈ X, if (∀ i, x i ^ Q = ξ i * x i) then (1 : L) else 0 := by
    intro ξ
    rw [Finset.sum_boole, hX, Finset.filter_filter]
    congr 2
    ext x
    simp only [Finset.mem_filter, and_assoc]
  have inner : ∀ x : Fin 3 → k,
      ∑ ξ ∈ Fintype.piFinset (fun _ : Fin 3 => rt k m), (∏ i, t (ξ i) ^ a i)⁻¹ *
        (if (∀ i, x i ^ Q = ξ i * x i) then (1 : L) else 0) = ∏ i, G m Q t (a i) (x i) := by
    intro x
    unfold G
    rw [Finset.prod_univ_sum]
    refine Finset.sum_congr rfl fun ξ _ => ?_
    rw [Finset.prod_ite_zero]
    by_cases h : ∀ i, x i ^ Q = ξ i * x i
    · rw [if_pos h, if_pos (fun i _ => h i), mul_one, Finset.prod_inv_distrib]
    · rw [if_neg h, if_neg (fun h' => h fun i => h' i (Finset.mem_univ i)), mul_zero]
  have hYX : (Fintype.piFinset (fun _ : Fin 3 => rt k ((Q - 1) * m))).filter
        (fun x => ∑ i, x i ^ m = 0) ⊆ X := by
    intro x hx
    obtain ⟨h1, h2⟩ := Finset.mem_filter.1 hx
    rw [Fintype.mem_piFinset] at h1
    refine Finset.mem_filter.2 ⟨Fintype.mem_piFinset.2 fun i => Finset.mem_insert_of_mem (h1 i), ?_, h2⟩
    intro h
    exact ne_zero_of_mem_rootsFinset D.R0 (h1 0) (by rw [h]; rfl)
  calc _ = ∑ ξ ∈ Fintype.piFinset (fun _ : Fin 3 => rt k m), ∑ x ∈ X, (∏ i, t (ξ i) ^ a i)⁻¹ *
        (if (∀ i, x i ^ Q = ξ i * x i) then (1 : L) else 0) := by
        refine Finset.sum_congr rfl fun ξ _ => ?_
        rw [hcard, Finset.mul_sum]
    _ = ∑ x ∈ X, ∏ i, G m Q t (a i) (x i) := by
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl fun x _ => inner x
    _ = ∑ x ∈ (Fintype.piFinset (fun _ : Fin 3 => rt k ((Q - 1) * m))).filter
        (fun x => ∑ i, x i ^ m = 0), ∏ i, G m Q t (a i) (x i) := by
        symm
        refine Finset.sum_subset hYX fun x hx hx' => ?_
        obtain ⟨h1, _, h3⟩ := Finset.mem_filter.1 hx
        rw [Fintype.mem_piFinset] at h1
        have : ∃ i, x i ∉ rt k ((Q - 1) * m) := by
          by_contra! h
          exact hx' (Finset.mem_filter.2 ⟨Fintype.mem_piFinset.2 h, h3⟩)
        obtain ⟨i, hi⟩ := this
        have hxi : x i = 0 := (Finset.mem_insert.1 (h1 i)).resolve_right hi
        refine Finset.prod_eq_zero (Finset.mem_univ i) ?_
        rw [hxi]
        exact D.G_zero (h0 i) (hm i)
    _ = _ := by
        refine Finset.sum_congr rfl fun x hx => Finset.prod_congr rfl fun i _ => ?_
        exact D.G_R (Fintype.mem_piFinset.1 (Finset.mem_filter.1 hx).1 i)

lemma fib {y : k} (hy : y ∈ rt k (Q - 1)) :
    ((rt k ((Q - 1) * m)).filter (fun x => x ^ m = y)).card = m := by
  obtain ⟨x0, h0⟩ := D.root y hy
  have hy0 := ne_zero_of_mem_rootsFinset D.Q0 hy
  have hx0 : x0 ≠ 0 := by
    rintro rfl
    rw [zero_pow D.m0.ne'] at h0
    exact hy0 h0.symm
  have hyQ := (mem_rootsFinset D.Q0).1 hy
  refine Eq.trans ?_ D.cm
  refine Finset.card_nbij' (fun x => x * x0⁻¹) (fun ξ => ξ * x0) ?_ ?_ ?_ ?_
  · intro x hx
    have hx2 := (Finset.mem_filter.1 hx).2
    show x * x0⁻¹ ∈ rt k m
    rw [mem_rootsFinset D.m0, mul_pow, inv_pow, hx2, h0, mul_inv_cancel₀ hy0]
  · intro ξ hξ
    have hξ2 : ξ ^ m = 1 := (mem_rootsFinset D.m0).1 hξ
    have e : (ξ * x0) ^ m = y := by rw [mul_pow, hξ2, one_mul, h0]
    refine Finset.mem_filter.2 ⟨?_, e⟩
    show ξ * x0 ∈ rt k ((Q - 1) * m)
    rw [mem_rootsFinset D.R0, mul_comm (Q - 1) m, pow_mul, e, hyQ]
  · intro x _
    show x * x0⁻¹ * x0 = x
    field_simp
  · intro ξ _
    show ξ * x0 * x0⁻¹ = ξ
    field_simp

lemma sum_fermat_points_eq_cube_mul_sum (a : Fin 3 → ℕ) :
    ∑ x ∈ (Fintype.piFinset (fun _ : Fin 3 => rt k ((Q - 1) * m))).filter
        (fun x => ∑ i, x i ^ m = 0), ∏ i, (t (x i ^ (Q - 1)) ^ a i)⁻¹ =
    (m : L) ^ 3 * ∑ y ∈ (Fintype.piFinset (fun _ : Fin 3 => rt k (Q - 1))).filter
        (fun y => ∑ i, y i = 0), F m Q t a y := by
  set A := (Fintype.piFinset (fun _ : Fin 3 => rt k ((Q - 1) * m))).filter
        (fun x => ∑ i, x i ^ m = 0) with hA
  set B := (Fintype.piFinset (fun _ : Fin 3 => rt k (Q - 1))).filter
        (fun y => ∑ i, y i = 0) with hB
  let pw : (Fin 3 → k) → (Fin 3 → k) := fun x i => x i ^ m
  have hmaps : ∀ x ∈ A, pw x ∈ B := by
    intro x hx
    obtain ⟨h1, h2⟩ := Finset.mem_filter.1 hx
    exact Finset.mem_filter.2 ⟨Fintype.mem_piFinset.2 fun i => D.R_pow (Fintype.mem_piFinset.1 h1 i), h2⟩
  have hterm : ∀ x ∈ A, ∏ i, (t (x i ^ (Q - 1)) ^ a i)⁻¹ = F m Q t a (pw x) := by
    intro x _
    unfold F chi
    refine Finset.prod_congr rfl fun i _ => ?_
    show _ = (t ((x i ^ m) ^ ((Q - 1) / m)) ^ a i)⁻¹
    rw [← pow_mul, D.md]
  rw [Finset.sum_congr rfl hterm, ← Finset.sum_fiberwise_of_maps_to hmaps, Finset.mul_sum]
  refine Finset.sum_congr rfl fun y hy => ?_
  have h1 : ∑ x ∈ A with pw x = y, F m Q t a (pw x) = ∑ x ∈ A with pw x = y, F m Q t a y :=
    Finset.sum_congr rfl fun x hx => by rw [(Finset.mem_filter.1 hx).2]
  have hy1 := Fintype.mem_piFinset.1 (Finset.mem_filter.1 hy).1
  have hy2 := (Finset.mem_filter.1 hy).2
  have hset : A.filter (fun x => pw x = y) = Fintype.piFinset
      (fun i => (rt k ((Q - 1) * m)).filter (fun x => x ^ m = y i)) := by
    ext x
    simp only [hA, Finset.mem_filter, Fintype.mem_piFinset]
    constructor
    · rintro ⟨⟨h1, _⟩, h3⟩ i
      exact ⟨h1 i, congrFun h3 i⟩
    · intro h
      refine ⟨⟨fun i => (h i).1, ?_⟩, funext fun i => (h i).2⟩
      rw [← hy2]
      exact Finset.sum_congr rfl fun i _ => (h i).2
  rw [h1, Finset.sum_const, nsmul_eq_mul, hset, Fintype.card_piFinset]
  simp [D.fib (hy1 _)]

lemma term {a0 a1 a2 A B : ℕ} (e0 : ∀ z : L, z ^ m = 1 → z ^ a0 * z ^ A = 1)
    (e1 : ∀ z : L, z ^ m = 1 → z ^ a1 * z ^ B = 1) (e2 : ∀ z : L, z ^ m = 1 → z ^ a2 = z ^ A * z ^ B)
    {u s : k} (hu : u ∈ rt k (Q - 1)) (hs : s ∈ rt k (Q - 1)) (hs1 : s ≠ 1) :
    F m Q t ![a0, a1, a2] ![s * u, (1 - s) * u, -u] =
      (chi m Q t (-1) ^ a2)⁻¹ * (chi m Q t s ^ A * chi m Q t (1 - s) ^ B) := by
  have h1s := D.S_sub hs hs1
  unfold F
  rw [Fin.prod_univ_three]
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
  have n1 : -u = (-1) * u := by ring
  rw [n1, D.chi_mul hs hu, D.chi_mul h1s hu, D.chi_mul D.S_neg_one hu]
  have pu := D.chi_pow (t := t) hu
  have ps := D.chi_pow (t := t) hs
  have p1 := D.chi_pow (t := t) h1s
  have pn := D.chi_pow (t := t) D.S_neg_one
  have hU := D.chi_ne (t := t) hu
  generalize chi m Q t u = U at *
  generalize chi m Q t s = X at *
  generalize chi m Q t (1 - s) = Y at *
  generalize chi m Q t (-1) = N at *
  have q0 : ((X * U) ^ a0)⁻¹ = (X * U) ^ A :=
    inv_eq_of_mul_eq_one_right (e0 _ (by rw [mul_pow, ps, pu, one_mul]))
  have q1 : ((Y * U) ^ a1)⁻¹ = (Y * U) ^ B :=
    inv_eq_of_mul_eq_one_right (e1 _ (by rw [mul_pow, p1, pu, one_mul]))
  rw [q0, q1, mul_pow N U, e2 U pu, mul_pow, mul_pow]
  have hA : U ^ A ≠ 0 := pow_ne_zero _ hU
  have hB : U ^ B ≠ 0 := pow_ne_zero _ hU
  field_simp

lemma sum_linear_eq_mul_jacobiSum {a0 a1 a2 A B : ℕ} (e0 : ∀ z : L, z ^ m = 1 → z ^ a0 * z ^ A = 1)
    (e1 : ∀ z : L, z ^ m = 1 → z ^ a1 * z ^ B = 1) (e2 : ∀ z : L, z ^ m = 1 → z ^ a2 = z ^ A * z ^ B) :
    ∑ y ∈ (Fintype.piFinset (fun _ : Fin 3 => rt k (Q - 1))).filter
        (fun y => ∑ i, y i = 0), F m Q t ![a0, a1, a2] y =
    ((Q - 1 : ℕ) : L) * ((chi m Q t (-1) ^ a2)⁻¹ *
      ∑ s ∈ (rt k (Q - 1)).erase 1, chi m Q t s ^ A * chi m Q t (1 - s) ^ B) := by
  have hbij : ∑ y ∈ (Fintype.piFinset (fun _ : Fin 3 => rt k (Q - 1))).filter
        (fun y => ∑ i, y i = 0), F m Q t ![a0, a1, a2] y =
      ∑ p ∈ (rt k (Q - 1)) ×ˢ ((rt k (Q - 1)).erase 1),
        F m Q t ![a0, a1, a2] ![p.2 * p.1, (1 - p.2) * p.1, -p.1] := by
    refine Finset.sum_nbij' (fun y => (-y 2, -y 0 * (y 2)⁻¹))
      (fun p => ![p.2 * p.1, (1 - p.2) * p.1, -p.1]) ?_ ?_ ?_ ?_ ?_
    · intro y hy
      obtain ⟨h1, h2⟩ := Finset.mem_filter.1 hy
      rw [Fintype.mem_piFinset] at h1
      rw [Fin.sum_univ_three] at h2
      have y2 := ne_zero_of_mem_rootsFinset D.Q0 (h1 2)
      have y1 := ne_zero_of_mem_rootsFinset D.Q0 (h1 1)
      refine Finset.mem_product.2 ⟨D.S_neg (h1 2), Finset.mem_erase.2 ⟨?_, D.S_mul (D.S_neg (h1 0)) (D.S_inv (h1 2))⟩⟩
      intro h
      apply y1
      field_simp at h
      linear_combination h2 + h
    · intro p hp
      obtain ⟨hu, hs⟩ := Finset.mem_product.1 hp
      obtain ⟨hs1, hs⟩ := Finset.mem_erase.1 hs
      refine Finset.mem_filter.2 ⟨Fintype.mem_piFinset.2 fun i => ?_, ?_⟩
      · fin_cases i
        · exact D.S_mul hs hu
        · exact D.S_mul (D.S_sub hs hs1) hu
        · exact D.S_neg hu
      · rw [Fin.sum_univ_three]
        simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
        ring
    · intro y hy
      obtain ⟨h1, h2⟩ := Finset.mem_filter.1 hy
      rw [Fintype.mem_piFinset] at h1
      rw [Fin.sum_univ_three] at h2
      have y2 := ne_zero_of_mem_rootsFinset D.Q0 (h1 2)
      funext i
      fin_cases i
      · show -y 0 * (y 2)⁻¹ * -y 2 = y 0
        field_simp
      · show (1 - -y 0 * (y 2)⁻¹) * -y 2 = y 1
        field_simp
        linear_combination -h2
      · show - -y 2 = y 2
        ring
    · intro p hp
      obtain ⟨hu, hs⟩ := Finset.mem_product.1 hp
      have hu0 := ne_zero_of_mem_rootsFinset D.Q0 hu
      ext
      · show - -p.1 = p.1
        ring
      · show -(p.2 * p.1) * (-p.1)⁻¹ = p.2
        field_simp
    · intro y hy
      obtain ⟨h1, h2⟩ := Finset.mem_filter.1 hy
      rw [Fintype.mem_piFinset] at h1
      rw [Fin.sum_univ_three] at h2
      have y2 := ne_zero_of_mem_rootsFinset D.Q0 (h1 2)
      congr 1
      funext i
      fin_cases i
      · show y 0 = -y 0 * (y 2)⁻¹ * -y 2
        field_simp
      · show y 1 = (1 - -y 0 * (y 2)⁻¹) * -y 2
        field_simp
        linear_combination h2
      · show y 2 = - -y 2
        ring
  rw [hbij, Finset.sum_product]
  have hin : ∀ u ∈ rt k (Q - 1), ∑ s ∈ (rt k (Q - 1)).erase 1,
      F m Q t ![a0, a1, a2] ![s * u, (1 - s) * u, -u] =
      (chi m Q t (-1) ^ a2)⁻¹ *
      ∑ s ∈ (rt k (Q - 1)).erase 1, chi m Q t s ^ A * chi m Q t (1 - s) ^ B := by
    intro u hu
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun s hs => ?_
    obtain ⟨hs1, hs⟩ := Finset.mem_erase.1 hs
    exact D.term e0 e1 e2 hu hs hs1
  rw [Finset.sum_congr rfl hin, Finset.sum_const, nsmul_eq_mul, D.cQ]

theorem count {a0 a1 a2 A B : ℕ} (p0 : 0 < a0) (p1 : 0 < a1) (p2 : 0 < a2)
    (l0 : a0 < m) (l1 : a1 < m) (l2 : a2 < m)
    (e0 : ∀ z : L, z ^ m = 1 → z ^ a0 * z ^ A = 1)
    (e1 : ∀ z : L, z ^ m = 1 → z ^ a1 * z ^ B = 1) (e2 : ∀ z : L, z ^ m = 1 → z ^ a2 = z ^ A * z ^ B) :
    ∑ ξ ∈ Fintype.piFinset (fun _ : Fin 3 => rt k m), (∏ i, t (ξ i) ^ (![a0, a1, a2] : Fin 3 → ℕ) i)⁻¹ *
      ((((Fintype.piFinset (fun _ : Fin 3 => insert (0 : k) (rt k ((Q - 1) * m)))).filter
        (fun x => x ≠ 0 ∧ ∑ i, x i ^ m = 0 ∧ ∀ i, x i ^ Q = ξ i * x i)).card : ℕ) : L) =
    (m : L) ^ 3 * (((Q - 1 : ℕ) : L) * ((chi m Q t (-1) ^ a2)⁻¹ *
      ∑ s ∈ (rt k (Q - 1)).erase 1, chi m Q t s ^ A * chi m Q t (1 - s) ^ B)) := by
  rw [D.sum_eq_sum_fermat_nonzero_points _ (fun i => by fin_cases i <;> simpa) (fun i => by fin_cases i <;> simpa), D.sum_fermat_points_eq_cube_mul_sum,
    D.sum_linear_eq_mul_jacobiSum e0 e1 e2]

end Dat
end DworkFamily.M.FiniteSubfieldCharSum
end
end
section

open Polynomial Finset
open scoped Classical

noncomputable section
namespace DworkFamily.M.FiniteSubfieldCharSum

variable {k L : Type*} [Field k] [Field L]

lemma pow_val_add_of_pow_eq_one₄ {m : ℕ} [NeZero m] {z : L} (hz : z ^ m = 1) (a b : ZMod m) :
    z ^ (a + b).val = z ^ a.val * z ^ b.val := by
  rw [ZMod.val_add, ← pow_add]
  exact (pow_eq_pow_mod _ hz).symm

lemma pow_val_neg_mul_pow_val {m : ℕ} [NeZero m] {z : L} (hz : z ^ m = 1) (a : ZMod m) :
    z ^ (-a).val * z ^ a.val = 1 := by
  rw [← pow_val_add_of_pow_eq_one₄ hz, neg_add_cancel, ZMod.val_zero, pow_zero]

lemma val_pos' {m : ℕ} [NeZero m] {a : ZMod m} (h : a ≠ 0) : 0 < a.val :=
  Nat.pos_of_ne_zero fun h0 => h ((ZMod.val_eq_zero a).1 h0)

namespace Dat
variable {m Q : ℕ} {t : k → L} (D : Dat m Q t)
include D

lemma sum_J (f : k → L) :
    ∑ᶠ (s : k) (_ : s ∈ {x : k | x ^ Q = x ∧ x ≠ 0}) (_ : s ≠ 1), f s =
      ∑ s ∈ (rt k (Q - 1)).erase 1, f s := by
  have h : ∀ s : k, ∑ᶠ (_ : s ∈ {x : k | x ^ Q = x ∧ x ≠ 0}) (_ : s ≠ 1), f s =
      ∑ᶠ (_ : s ∈ (((rt k (Q - 1)).erase 1 : Finset k) : Set k)), f s := by
    intro s
    by_cases h1 : s = 1
    · subst h1
      simp
    · by_cases h2 : s ∈ rt k (Q - 1)
      · have h3 : s ∈ {x : k | x ^ Q = x ∧ x ≠ 0} := ⟨D.S_Q h2, ne_zero_of_mem_rootsFinset D.Q0 h2⟩
        have h4 : s ∈ (((rt k (Q - 1)).erase 1 : Finset k) : Set k) :=
          Finset.mem_coe.2 (Finset.mem_erase.2 ⟨h1, h2⟩)
        rw [finsum_eq_if, if_pos h3, finsum_eq_if, if_pos h1, finsum_eq_if, if_pos h4]
      · have h3 : s ∉ {x : k | x ^ Q = x ∧ x ≠ 0} := fun h => h2 (D.S_of h.1 h.2)
        have h4 : s ∉ (((rt k (Q - 1)).erase 1 : Finset k) : Set k) :=
          fun h => h2 (Finset.mem_of_mem_erase (Finset.mem_coe.1 h))
        rw [finsum_eq_if, if_neg h3, finsum_eq_if, if_neg h4]
  simp_rw [h]
  exact finsum_mem_coe_finset _ _

lemma H_eq : {ξ : Fin 3 → k | ∀ i, ξ i ^ m = 1} =
    ((Fintype.piFinset (fun _ : Fin 3 => rt k m) : Finset (Fin 3 → k)) : Set (Fin 3 → k)) := by
  ext ξ
  simp [mem_rootsFinset D.m0]

lemma card_H : Nat.card ({ξ : Fin 3 → k | ∀ i, ξ i ^ m = 1} : Set (Fin 3 → k)) = m ^ 3 := by
  rw [D.H_eq, Nat.card_coe_set_eq, Set.ncard_coe_finset, Fintype.card_piFinset]
  simp [D.cm]

lemma card_X {ξ : Fin 3 → k} (hξ : ∀ i, ξ i ^ m = 1) :
    Nat.card {x : Fin 3 → k // x ≠ 0 ∧ ∑ i, x i ^ m = 0 ∧ ∀ i, x i ^ Q = ξ i * x i} =
      ((Fintype.piFinset (fun _ : Fin 3 => insert (0 : k) (rt k ((Q - 1) * m)))).filter
        (fun x => x ≠ 0 ∧ ∑ i, x i ^ m = 0 ∧ ∀ i, x i ^ Q = ξ i * x i)).card := by
  refine Nat.subtype_card _ fun x => ?_
  rw [Finset.mem_filter, and_iff_right_iff_imp]
  rintro ⟨_, _, h⟩
  refine Fintype.mem_piFinset.2 fun i => ?_
  by_cases h0 : x i = 0
  · rw [h0]
    exact Finset.mem_insert_self _ _
  · refine Finset.mem_insert_of_mem ((mem_rootsFinset D.R0).2 ?_)
    have hq : x i ^ Q = x i ^ (Q - 1) * x i := by
      rw [← pow_succ]
      congr 1
      have := D.hQ
      omega
    have h2 : x i ^ (Q - 1) = ξ i := mul_right_cancel₀ h0 (by rw [← hq]; exact h i)
    rw [pow_mul, h2, hξ]

theorem main_abs [CharZero L] (α β : ZMod m) (hα : α ≠ 0) :
    let J := ∑ᶠ (s : k) (_ : s ∈ {x : k | x ^ Q = x ∧ x ≠ 0}) (_ : s ≠ 1),
      chi m Q t s ^ α.val * chi m Q t (1 - s) ^ β.val
    (β ≠ 0 → α + β ≠ 0 → J = chi m Q t (-1) ^ (α + β).val *
      (((Nat.card ({ξ : Fin 3 → k | ∀ i, ξ i ^ m = 1} : Set (Fin 3 → k)) : L) * ((Q : L) - 1))⁻¹ *
        ∑ᶠ (ξ : Fin 3 → k) (_ : ξ ∈ ({ξ : Fin 3 → k | ∀ i, ξ i ^ m = 1} : Set (Fin 3 → k))),
          (∏ i, t (ξ i) ^ ((![-α, -β, α + β] : Fin 3 → ZMod m) i).val)⁻¹ *
            (Nat.card {x : Fin 3 → k // x ≠ 0 ∧ ∑ i, x i ^ m = 0 ∧ ∀ i, x i ^ Q = ξ i * x i} : L))) ∧
    (β = 0 → J = -1) ∧ (α + β = 0 → J = -(chi m Q t (-1)) ^ α.val) := by
  have : NeZero m := ⟨D.m0.ne'⟩
  intro J
  have hJ : J = ∑ s ∈ (rt k (Q - 1)).erase 1, chi m Q t s ^ α.val * chi m Q t (1 - s) ^ β.val :=
    D.sum_J _
  refine ⟨fun hβ hαβ => ?_, fun hβ => ?_, fun hαβ => ?_⟩
  · have hT := D.count (a0 := (-α).val) (a1 := (-β).val) (a2 := (α + β).val) (A := α.val) (B := β.val)
      (val_pos' (neg_ne_zero.2 hα)) (val_pos' (neg_ne_zero.2 hβ)) (val_pos' hαβ)
      (ZMod.val_lt _) (ZMod.val_lt _) (ZMod.val_lt _)
      (fun z hz => pow_val_neg_mul_pow_val hz α) (fun z hz => pow_val_neg_mul_pow_val hz β) (fun z hz => pow_val_add_of_pow_eq_one₄ hz α β)
    have ha : (fun i => ((![-α, -β, α + β] : Fin 3 → ZMod m) i).val) =
        (![(-α).val, (-β).val, (α + β).val] : Fin 3 → ℕ) := by
      funext i
      fin_cases i <;> rfl
    have hsum : ∑ᶠ (ξ : Fin 3 → k) (_ : ξ ∈ ({ξ : Fin 3 → k | ∀ i, ξ i ^ m = 1} : Set (Fin 3 → k))),
          (∏ i, t (ξ i) ^ ((![-α, -β, α + β] : Fin 3 → ZMod m) i).val)⁻¹ *
            (Nat.card {x : Fin 3 → k // x ≠ 0 ∧ ∑ i, x i ^ m = 0 ∧ ∀ i, x i ^ Q = ξ i * x i} : L) =
        (m : L) ^ 3 * (((Q - 1 : ℕ) : L) * ((chi m Q t (-1) ^ (α + β).val)⁻¹ * J)) := by
      rw [hJ, ← hT, D.H_eq, finsum_mem_coe_finset]
      refine Finset.sum_congr rfl fun ξ hξ => ?_
      have hξ' : ∀ i, ξ i ^ m = 1 := fun i => (mem_rootsFinset D.m0).1 (Fintype.mem_piFinset.1 hξ i)
      rw [D.card_X hξ']
      congr 2
    rw [hsum, D.card_H]
    have hc : chi m Q t (-1) ^ (α + β).val ≠ 0 := pow_ne_zero _ (D.chi_ne D.S_neg_one)
    have hq : ((Q - 1 : ℕ) : L) = (Q : L) - 1 := by
      rw [Nat.cast_sub D.hQ.le, Nat.cast_one]
    have hq0 : (Q : L) - 1 ≠ 0 := by
      rw [← hq]
      exact Nat.cast_ne_zero.2 D.Q0.ne'
    have hm0 : (m : L) ≠ 0 := Nat.cast_ne_zero.2 D.m0.ne'
    rw [hq, Nat.cast_pow]
    field_simp
  · subst hβ
    rw [hJ, ZMod.val_zero]
    exact D.jacobiSum_pow_zero_eq_neg_one (val_pos' hα) (ZMod.val_lt _)
  · rw [hJ]
    exact D.sum_opp (val_pos' hα) (ZMod.val_lt _) (fun z hz => by
      rw [← pow_val_add_of_pow_eq_one₄ hz, hαβ, ZMod.val_zero, pow_zero])

end Dat
end DworkFamily.M.FiniteSubfieldCharSum
end
end
section

open scoped Matrix Pointwise Classical
open CharactersWithLocalConditions AutomorphyLiftingStatement LocalLiftingRing Polynomial

noncomputable section
namespace DworkFamily

structure Par (N n u : ℕ) : Prop where
  odd : Odd N
  three : 3 ≤ N
  np : n.Prime
  n2 : n ≠ 2
  ord : orderOf (u : ZMod N) = n
  unit : ∀ j, 0 < j → j < n → IsUnit ((1 : ZMod N) - (u : ZMod N) ^ j)

def MemPowersMod (N n u : ℕ) (a : ZMod N) : Prop := ∃ j < n, a = (u : ZMod N) ^ j
def lab (N n u : ℕ) (k : ZMod N) : ZMod N := if k = 0 ∨ MemPowersMod N n u k then 0 else k
def labelNat (N n u : ℕ) (k : Fin N) : ℕ := (lab N n u (k.val : ZMod N)).val
def ActsOnRootsOfUnityByPow (N : ℕ) (g : G) (a : ZMod N) : Prop := ∀ z : Qb, z ^ N = 1 → g z = z ^ a.val
def K0 (N n u : ℕ) : Fld :=
  IntermediateField.adjoin ℚ {y | ∃ z : Qb, z ^ N = 1 ∧ y = ∑ j ∈ Finset.range n, z ^ (u ^ j)}

def dw {R : Type} [CommRing R] (N : ℕ) (c τ : R) (x : Fin N → R) : R :=
  ∑ k : Fin N, (if k.val = 0 then c else 1) * x k ^ N - (N : R) * τ * ∏ k : Fin N, x k
def fer {R : Type} [CommRing R] (m s : ℕ) (y : Fin s → R) : R := ∑ i : Fin s, y i ^ m

def tch (m : ℕ) (P : Ideal Zb) (x : Zb ⧸ P) : Qb :=
  if h : ∃ z : Zb, z ^ m = 1 ∧ Ideal.Quotient.mk P z = x then ((h.choose : Zb) : Qb) else 0

def twistedPointCount {s : ℕ} (m : ℕ) (P : Ideal Zb) (F : (Fin s → Zb ⧸ P) → Zb ⧸ P) (H : Set (Fin s → Zb ⧸ P))
    (a : Fin s → ℕ) (Q : ℕ) : Qb :=
  ((Nat.card H : Qb) * ((Q : Qb) - 1))⁻¹ * ∑ᶠ (ξ : Fin s → Zb ⧸ P) (_ : ξ ∈ H),
    (∏ i, tch m P (ξ i) ^ a i)⁻¹ *
      (Nat.card {x : Fin s → Zb ⧸ P // x ≠ 0 ∧ F x = 0 ∧ ∀ i, x i ^ Q = ξ i * x i} : Qb)
def cnt (N n u : ℕ) (P : Ideal Zb) (c τ : Zb ⧸ P) (Q : ℕ) : Qb :=
  twistedPointCount N P (dw N c τ) {ξ | (∀ k, ξ k ^ N = 1) ∧ ∏ k, ξ k = 1} (labelNat N n u) Q
def fermatJacobiTwistedCount (m s : ℕ) (a : Fin s → ZMod m) (P : Ideal Zb) (Q : ℕ) : Qb :=
  twistedPointCount m P (fer m s) {ξ | ∀ i, ξ i ^ m = 1} (fun i => (a i).val) Q

def Good (N : ℕ) (P : Ideal Zb) (c τ : Qb) (cb τb : Zb ⧸ P) : Prop :=
  ∃ c' τ' : Zb, (c' : Qb) = c ∧ (τ' : Qb) = τ ∧ c' ∉ P ∧ τ' ^ N - c' ∉ P ∧
    Ideal.Quotient.mk P c' = cb ∧ Ideal.Quotient.mk P τ' = τb

abbrev Kb : Type := MoretBaillyTheory.AlgClosureRatFunc Qb
abbrev GK : Type := Kb ≃+* Kb
def kc (x : Qb) : Kb := algebraMap Qb[X] Kb (C x)
def tt : Kb := algebraMap Qb[X] Kb X
def Over (g : GK) (σ : G) : Prop := ∀ x : Qb, g (kc x) = kc (σ x)
def ScalesParameterByRootOfUnity (N n u : ℕ) (g : GK) : Prop := ∃ (σ : G) (a : ZMod N) (z : Qb), Over g σ ∧ MemPowersMod N n u a ∧
  ActsOnRootsOfUnityByPow N σ a ∧ z ^ N = 1 ∧ g tt = kc z * tt
abbrev rd {l n : ℕ} [Fact l.Prime] (X : GL (Fin n) (Ol l)) : GL (Fin n) (kl l) :=
  Matrix.GeneralLinearGroup.map (IsLocalRing.residue (Ol l)) X
abbrev gn {l n : ℕ} [Fact l.Prime] (X : GL (Fin n) (Ol l)) : GL (Fin n) (Ql l) :=
  Matrix.GeneralLinearGroup.map (algebraMap (Ol l) (Ql l)) X

structure Jac (l : ℕ) [Fact l.Prime] (j : Qb →+* Ql l) where
  th : ∀ (m s : ℕ), (Fin s → ZMod m) → G → (Ol l)ˣ
  rep : ∀ m s a, 0 < m → ¬ l ∣ m → 2 ≤ s → (∀ i, a i ≠ 0) → ∑ i, a i = 0 →
    IsRep (Gal (cyc m)) (PolarisedDeformation.c1 (th m s a))
  unr : ∀ m s a (P : Ideal Zb), 0 < m → ¬ l ∣ m → 2 ≤ s → (∀ i, a i ≠ 0) → ∑ i, a i = 0 →
    P.IsMaximal → (l : Zb) ∉ P → (m : Zb) ∉ P → Unram (cyc m) P (PolarisedDeformation.c1 (th m s a))
  frob : ∀ m s a (P : Ideal Zb) (φ : G), 0 < m → ¬ l ∣ m → 2 ≤ s → (∀ i, a i ≠ 0) → ∑ i, a i = 0 →
    P.IsMaximal → (l : Zb) ∉ P → (m : Zb) ∉ P → IsFrob (cyc m) P φ →
    ((th m s a φ⁻¹ : Ol l) : Ql l) = (-1) ^ s * j (fermatJacobiTwistedCount m s a P (GaloisComparison.qq (cyc m) P))
  cris : ∀ m s a (P : Ideal Zb), 0 < m → ¬ l ∣ m → 2 ≤ s → (∀ i, a i ≠ 0) → ∑ i, a i = 0 →
    P.IsMaximal → (l : Zb) ∈ P → TameTaylorWilesSystems.Box 1 (s - 2) (cyc m) P (PolarisedDeformation.c1 (th m s a))
  dual : ∀ m s a, 0 < m → ¬ l ∣ m → 2 ≤ s → (∀ i, a i ≠ 0) → ∑ i, a i = 0 → ∀ g ∈ Gal (cyc m),
    ((th m s a g : Ol l) : Ql l) * ((th m s (-a) g : Ol l) : Ql l) * eps l g ^ (s - 2) = 1
  conj : ∀ m s a, 0 < m → ¬ l ∣ m → 2 ≤ s → (∀ i, a i ≠ 0) → ∑ i, a i = 0 → ∀ c : G, PolarisedDeformation.GreenbergWilesCohomology.Conj c →
    ∀ g ∈ Gal (cyc m), th m s (-a) g = th m s a (c * g * c⁻¹)

structure Fam (N n u l : ℕ) [Fact l.Prime] (j : Qb →+* Ql l) (J : Jac l j) where
  R : Qb → Qb → Rep n (Ol l)
  V0 : G → Qb → GL (Fin n) (Ol l)
  rhob : GK → GL (Fin n) (kl l)
  rep : ∀ (k : Fld) (c τ : Qb), FiniteDimensional ℚ k → K0 N n u ≤ k → c ∈ k → τ ∈ k → c ≠ 0 → τ ^ N ≠ c →
    IsRep (Gal k) (R c τ)
  unr : ∀ (k : Fld) (c τ : Qb) (P : Ideal Zb) cb τb, FiniteDimensional ℚ k → K0 N n u ≤ k → c ∈ k → τ ∈ k →
    P.IsMaximal → (l : Zb) ∉ P → (N : Zb) ∉ P → Good N P c τ cb τb → Unram k P (R c τ)
  frob : ∀ (k : Fld) (c τ : Qb) (P : Ideal Zb) cb τb (φ : G) (r : ℕ), FiniteDimensional ℚ k →
    K0 N n u ≤ k → c ∈ k → τ ∈ k → P.IsMaximal → (l : Zb) ∉ P → (N : Zb) ∉ P → Good N P c τ cb τb →
    IsFrob k P φ → 0 < r → GaloisComparison.qq k P ^ r ≡ 1 [MOD N] →
    (gen (R c τ) (φ⁻¹ ^ r)).val.trace = (-1) ^ (N - 2) * j (cnt N n u P cb τb (GaloisComparison.qq k P ^ r))
  cris : ∀ (k : Fld) (c τ : Qb) (P : Ideal Zb) cb τb, FiniteDimensional ℚ k → K0 N n u ≤ k → c ∈ k →
    τ ∈ k → P.IsMaximal → (l : Zb) ∈ P → (N : Zb) ∉ P → Good N P c τ cb τb → TameTaylorWilesSystems.Box n (N - 2) k P (R c τ)
  pol : ∀ (k : Fld) (c τ : Qb), FiniteDimensional ℚ k → K0 N n u ≤ k → PolarisedDeformation.CM (PolarisedDeformation.kp k) k →
    c ∈ PolarisedDeformation.kp k → τ ∈ PolarisedDeformation.kp k → c ≠ 0 → τ ^ N ≠ c →
    (∀ s ∈ Gal (PolarisedDeformation.kp k), s ∉ Gal k → ∃ a, MemPowersMod N n u a ∧ ActsOnRootsOfUnityByPow N s (-a)) →
    PolarisedDeformation.IsPolarisedOnTraces₂ (N - 2) (PolarisedDeformation.kp k) k (eps l) (gen (R c τ))
  ratR : ∀ (k : Fld) (c τ : Qb), FiniteDimensional ℚ k → K0 N n u ≤ k → c ∈ k → τ ∈ k → c ≠ 0 →
    τ ^ N ≠ c → ∀ g ∈ Gal k, ∀ f : ℕ, l ^ f ≡ 1 [MOD N] →
      (red (R c τ) g).val.trace ^ (l ^ f) = (red (R c τ) g).val.trace
  fer : ∀ (k : Fld) (c : Qb), FiniteDimensional ℚ k → K0 N n u ≤ k → c ∈ k → c ≠ 0 →
    ∃ (θ : G → (Ol l)ˣ) (b e : ZMod N), MemPowersMod N n u (-b) ∧ IsUnit e ∧
      IsRep (Gal (k ⊔ cyc N)) (PolarisedDeformation.c1 θ) ∧
      (∀ γ : Qb, γ ^ N = c → ∀ g ∈ Gal (k ⊔ cyc N), ((θ g : Ol l) : Ql l) =
        ((J.th N N (fun i => lab N n u (i.val : ZMod N) + b) g : Ol l) : Ql l) * j (g γ / γ) ^ e.val) ∧
      ∀ σ : Fin n → G, (∀ i, σ i ∈ Gal k ∧ ActsOnRootsOfUnityByPow N (σ i) ((u : ZMod N) ^ i.val)) →
        ∃ W : Rep n (Ol l), TensorProductLifting.IsInd k (k ⊔ cyc N) σ θ W ∧ Iso (Gal k) W (R c 0)
  scale₃ : ∀ (k : Fld) (c τ lam : Qb), FiniteDimensional ℚ k → K0 N n u ≤ k → c ∈ k → τ ∈ k → lam ∈ k → lam ≠ 0 →
    Iso (Gal k) (R c τ) (R (c * lam ^ N) (τ * lam))
  v0mul : ∀ σ σ' (z z' : Qb), σ ∈ Gal (K0 N n u) → σ' ∈ Gal (K0 N n u) → z ^ N = 1 → z' ^ N = 1 →
    V0 (σ * σ') (z * σ z') = V0 σ z * V0 σ' z'
  v0R : ∀ σ ∈ Gal (K0 N n u), V0 σ 1 = R 1 0 σ
  v0c : ∀ (k : Fld) (c γ : Qb), FiniteDimensional ℚ k → K0 N n u ≤ k → c ∈ k → γ ^ N = c → c ≠ 0 →
    Iso (Gal k) (fun σ => V0 σ (γ / σ γ)) (R c 0)
  v0z : ∃ e : ZMod N, IsUnit e ∧ ∀ z : Qb, z ^ N = 1 →
    (gn (V0 1 z)).val = Matrix.diagonal fun i : Fin n => j z ^ (e * (u : ZMod N) ^ i.val).val
  mul : ∀ g h, ScalesParameterByRootOfUnity N n u g → ScalesParameterByRootOfUnity N n u h → rhob (g * h) = rhob g * rhob h
  cont : ∃ S : Finset Kb, ∀ g h, ScalesParameterByRootOfUnity N n u g → ScalesParameterByRootOfUnity N n u h → (∀ y ∈ S, g y = h y) → rhob g = rhob h
  ratG : ∀ g, ScalesParameterByRootOfUnity N n u g → ∀ f : ℕ, l ^ f ≡ 1 [MOD N] → (rhob g).val.trace ^ (l ^ f) = (rhob g).val.trace
  spec : ∀ (t0 : Qb) (p : MoretBaillyTheory.PlaceOverPoint₂ t0), t0 ≠ 0 → t0 ^ N ≠ 1 → ∃ X : GL (Fin n) (kl l),
    ∀ g (σ : G), ScalesParameterByRootOfUnity N n u g → MoretBaillyTheory.DecOn p g Set.univ σ → rhob g = X * red (R (t0 ^ N)⁻¹ 1) σ * X⁻¹
  spec0 : ∀ p : MoretBaillyTheory.PlaceOverPoint₂ (0 : Qb), ∃ X : GL (Fin n) (kl l),
    ∀ g (σ : G) (z : Qb), ScalesParameterByRootOfUnity N n u g → MoretBaillyTheory.DecOn p g Set.univ σ → g tt = kc z * tt →
      rhob g = X * rd (V0 σ z) * X⁻¹
  polG : ∀ (h : GK) (σ : G) (a : ZMod N), Over h σ → MemPowersMod N n u a → ActsOnRootsOfUnityByPow N σ (-a) → h tt ^ N = tt ^ N →
    ∃ lam : GK → (kl l)ˣ,
      (∀ g g', ScalesParameterByRootOfUnity N n u g → ScalesParameterByRootOfUnity N n u g' → lam (g * g') = lam g * lam g') ∧
      (∀ g, ScalesParameterByRootOfUnity N n u g → lam (h * g * h⁻¹) = lam g) ∧
      (∀ (t0 : Qb) (p : MoretBaillyTheory.PlaceOverPoint₂ t0) g (σ' : G) (b : ZMod l), (t0 = 0 ∨ t0 ^ N ≠ 1) → ScalesParameterByRootOfUnity N n u g →
        MoretBaillyTheory.DecOn p g Set.univ σ' → ActsOnRootsOfUnityByPow l σ' b → (lam g : kl l) * ((b.val : ℕ) : kl l) ^ (N - 2) = 1) ∧
      ∀ g, ScalesParameterByRootOfUnity N n u g → (rhob (h * g * h⁻¹)).val.trace = (lam g : kl l) * (rhob g)⁻¹.val.trace

def DworkFamilyAndJacobiCharsExist : Prop := ∀ (l : ℕ) [Fact l.Prime] (j : Qb →+* Ql l), ∃ J : Jac l j,
  ∀ N n u : ℕ, Par N n u → ¬ l ∣ N → Nonempty (Fam N n u l j J)

end DworkFamily
end
end
section

open CharactersWithLocalConditions AutomorphyLiftingStatement
noncomputable section
namespace DworkFamily.G
namespace T
def K0A : Prop := ∀ N n u : ℕ, DworkFamily.Par N n u → ∀ g ∈ Gal (DworkFamily.K0 N n u), ∃ a, DworkFamily.MemPowersMod N n u a ∧ DworkFamily.ActsOnRootsOfUnityByPow N g a
def CyclotomicFrobeniusPower : Prop := ∀ (N : ℕ) (k : Fld) (P : Ideal Zb) (φ : G) (r : ℕ), 0 < N → FiniteDimensional ℚ k → P.IsMaximal →
  (N : Zb) ∉ P → IsFrob k P φ → 0 < r → GaloisComparison.qq k P ^ r ≡ 1 [MOD N] →
  ∃ s r' : ℕ, 0 < s ∧ 0 < r' ∧ r = s * r' ∧ IsFrob (k ⊔ cyc N) P (φ ^ s) ∧ GaloisComparison.qq (k ⊔ cyc N) P = GaloisComparison.qq k P ^ s
end T
end DworkFamily.G
end
end
section

open CharactersWithLocalConditions AutomorphyLiftingStatement Polynomial
open scoped NumberField
noncomputable section
namespace DworkFamily.G
namespace BaseFieldRootsOfUnity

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

theorem exists_residueCard_eq_pow₂ {k k' : Fld} [FiniteDimensional ℚ k] [FiniteDimensional ℚ k'] (h : k ≤ k')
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

theorem one_lt_residueCard₈ (k : Fld) [FiniteDimensional ℚ k] (P : Ideal Zb) [P.IsMaximal] : 1 < GaloisComparison.qq k P := by
  have := fin_res k P
  exact Finite.one_lt_card

theorem pow_residueCard_sub_mem (k : Fld) [FiniteDimensional ℚ k] (P : Ideal Zb) [P.IsMaximal] (x : 𝓞 k) :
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

theorem residueCard_le_of_smul_sub_pow_mem {k : Fld} [FiniteDimensional ℚ k] (P : Ideal Zb) [P.IsMaximal] {g : G} (hg : g ∈ Gal k)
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

theorem frk : T.CyclotomicFrobeniusPower := by
  intro N k P φ r h0 hk hP hNP hφ hr hQ
  have hc := fd_cyc h0
  have hk' : FiniteDimensional ℚ (k ⊔ cyc N : Fld) := inferInstance
  have hQ1 := one_lt_residueCard₈ k P
  obtain ⟨f, fpos, hf⟩ := exists_residueCard_eq_pow₂ (le_sup_left : k ≤ k ⊔ cyc N) P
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
  have hle : GaloisComparison.qq (k ⊔ cyc N) P ≤ Q ^ s := residueCard_le_of_smul_sub_pow_mem P hg (Nat.one_lt_pow spos.ne' hQ1) hpow
  have hdiv : s ∣ f := by
    have : NeZero N := ⟨h0.ne'⟩
    obtain ⟨ζ, hζ⟩ := HasEnoughRootsOfUnity.exists_primitiveRoot Qb N
    obtain ⟨w, rfl, hw⟩ := lift_root h0 hζ.pow_eq_one
    have hm : ((w : Zb) : Qb) ∈ (k ⊔ cyc N : Fld) :=
      (le_sup_right : AutomorphyLiftingStatement.cyc N ≤ k ⊔ AutomorphyLiftingStatement.cyc N) (IntermediateField.subset_adjoin _ _ hζ.pow_eq_one)
    obtain ⟨a, ha⟩ := exists_alg w hm
    have h1 := pow_residueCard_sub_mem (k ⊔ cyc N) P a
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

end BaseFieldRootsOfUnity
end DworkFamily.G
end
end
section

open CharactersWithLocalConditions AutomorphyLiftingStatement Polynomial
open scoped NumberField
noncomputable section
namespace DworkFamily.G
namespace BaseFieldRootsOfUnity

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

end BaseFieldRootsOfUnity
end DworkFamily.G
end
end
section

noncomputable section
namespace DworkFamily.G

theorem k0a : T.K0A := BaseFieldRootsOfUnity.k0a
theorem frk : T.CyclotomicFrobeniusPower := BaseFieldRootsOfUnity.frk

end DworkFamily.G

end
end
section

open scoped Classical
open CharactersWithLocalConditions AutomorphyLiftingStatement

noncomputable section
namespace DworkFamily.M
def FQx (P : Ideal Zb) (Q : ℕ) : Set (Zb ⧸ P) := {x | x ^ Q = x ∧ x ≠ 0}
def chr (m : ℕ) (P : Ideal Zb) (Q : ℕ) (x : Zb ⧸ P) : Qb := tch m P (x ^ ((Q - 1) / m))
def Std (m : ℕ) (P : Ideal Zb) (Q : ℕ) : Prop :=
  P.IsMaximal ∧ (m : Zb) ∉ P ∧ 1 < Q ∧ Q ≡ 1 [MOD m] ∧ ∃ (p f : ℕ), p.Prime ∧ (p : Zb) ∈ P ∧ Q = p ^ f
def ListsNonzeroLabels (N n u r : ℕ) (a : Fin r → ZMod N) : Prop :=
  (Finset.univ.val.map a) = ((Finset.univ : Finset (Fin N)).val.filter (fun k => lab N n u (k.val : ZMod N) ≠ 0)).map
    (fun k => lab N n u (k.val : ZMod N))

def FibreCountSumJacobi : Prop := ∀ (N n u r : ℕ) (a : Fin r → ZMod N), Par N n u → ListsNonzeroLabels N n u r a → ∃ (ε : ℤˣ) (w : ZMod N), (w = 1 ∨ w = -1) ∧
  ∀ (P : Ideal Zb) (Q : ℕ), Std (2 * N) P Q →
    ∑ᶠ (s : Zb ⧸ P) (_ : s ∈ FQx P Q), cnt N n u P (s ^ (Q - 2)) 1 Q =
      (ε : ℤ) * (Q : Qb) * fermatJacobiTwistedCount N r (fun i => w * a i) P Q

def QuadraticWeightedCountSumJacobi : Prop := ∀ (N n u : ℕ), Par N n u → ∃ (ε : ℤˣ) (c : ℤ) (w : ZMod (2 * N)), (w = 1 ∨ w = -1) ∧
  ∀ (P : Ideal Zb) (Q : ℕ), Std (2 * N) P Q →
    ∑ᶠ (s : Zb ⧸ P) (_ : s ∈ FQx P Q), chr 2 P Q s * cnt N n u P (s ^ (Q - 2)) 1 Q =
      (ε : ℤ) * chr 2 P Q (c : Zb ⧸ P) * fermatJacobiTwistedCount (2 * N) (N + 1)
        (fun i : Fin (N + 1) => w * if i.val < N then 2 * ((lab N n u (i.val : ZMod N)).val : ZMod (2 * N)) + N
          else -(N : ZMod (2 * N))) P Q

def PowerResidueJacobiSumChar : Prop := ∀ (m : ℕ) (α β : ZMod m), 1 < m → α ≠ 0 →
  ∀ (P : Ideal Zb) (Q : ℕ), Std m P Q →
    let J := ∑ᶠ (s : Zb ⧸ P) (_ : s ∈ FQx P Q) (_ : s ≠ 1), chr m P Q s ^ α.val * chr m P Q (1 - s) ^ β.val
    (β ≠ 0 → α + β ≠ 0 → J = chr m P Q (-1) ^ (α + β).val * fermatJacobiTwistedCount m 3 ![-α, -β, α + β] P Q) ∧
    (β = 0 → J = -1) ∧ (α + β = 0 → J = -(chr m P Q (-1)) ^ α.val)
end DworkFamily.M
end
end
section
noncomputable section
namespace DworkFamily.G
namespace T
def AlgebraicOverRatFuncField : Prop := Algebra.IsAlgebraic (IntermediateField.adjoin ℚ ({DworkFamily.tt} : Set DworkFamily.Kb)) DworkFamily.Kb
end T
end DworkFamily.G
end
end
section

open scoped Classical
noncomputable section
namespace DworkFamily.Q.FermatFibreDeterminant
open DworkFamily

variable {N n u : ℕ}

lemma u_pow (par : Par N n u) : (u : ZMod N) ^ n = 1 := par.ord ▸ pow_orderOf_eq_one _

lemma memPowersMod_mul₅ (par : Par N n u) {a b : ZMod N} (ha : MemPowersMod N n u a) (hb : MemPowersMod N n u b) : MemPowersMod N n u (a * b) := by
  obtain ⟨i, -, rfl⟩ := ha
  obtain ⟨j, -, rfl⟩ := hb
  exact ⟨(i + j) % n, Nat.mod_lt _ par.np.pos, by rw [← pow_add, pow_eq_pow_mod _ (u_pow par)]⟩

lemma exists_memPowersMod_mul_eq_one₂ (par : Par N n u) {a : ZMod N} (ha : MemPowersMod N n u a) : ∃ b, MemPowersMod N n u b ∧ b * a = 1 := by
  obtain ⟨i, hi, rfl⟩ := ha
  refine ⟨(u : ZMod N) ^ ((n - i) % n), ⟨_, Nat.mod_lt _ par.np.pos, rfl⟩, ?_⟩
  rw [← pow_eq_pow_mod _ (u_pow par), ← pow_add, Nat.sub_add_cancel hi.le, u_pow par]

lemma isUnit_of_memPowersMod₃ (par : Par N n u) {a : ZMod N} (ha : MemPowersMod N n u a) : IsUnit a := by
  obtain ⟨b, -, h⟩ := exists_memPowersMod_mul_eq_one₂ par ha
  exact IsUnit.of_mul_eq_one _ (by rw [mul_comm]; exact h)

lemma not_memPowersMod_zero (par : Par N n u) : ¬ MemPowersMod N n u (0 : ZMod N) := fun h => by
  haveI : Fact (1 < N) := ⟨by have := par.three; omega⟩
  exact not_isUnit_zero (isUnit_of_memPowersMod₃ par h)

lemma memPowersMod_mul_iff (par : Par N n u) {t x : ZMod N} (ht : MemPowersMod N n u t) : MemPowersMod N n u (t * x) ↔ MemPowersMod N n u x := by
  refine ⟨fun h => ?_, memPowersMod_mul₅ par ht⟩
  obtain ⟨b, hb, e⟩ := exists_memPowersMod_mul_eq_one₂ par ht
  have := memPowersMod_mul₅ par hb h
  rwa [← mul_assoc, e, one_mul] at this

lemma label_mul_of_memPowersMod₂ (par : Par N n u) {t : ZMod N} (ht : MemPowersMod N n u t) (x : ZMod N) :
    lab N n u (t * x) = t * lab N n u x := by
  have h0 : t * x = 0 ↔ x = 0 := (isUnit_of_memPowersMod₃ par ht).mul_right_eq_zero
  simp only [lab, h0, memPowersMod_mul_iff par ht]
  split_ifs <;> simp

def PowersModFinset (N n u : ℕ) : Finset (ZMod N) := (Finset.range n).image fun i => (u : ZMod N) ^ i

lemma mem_As {a : ZMod N} : a ∈ PowersModFinset N n u ↔ MemPowersMod N n u a := by
  simp only [PowersModFinset, Finset.mem_image, Finset.mem_range, MemPowersMod]
  exact ⟨fun ⟨i, h, e⟩ => ⟨i, h, e.symm⟩, fun ⟨i, h, e⟩ => ⟨i, h, e.symm⟩⟩

lemma card_As (par : Par N n u) : (PowersModFinset N n u).card = n := by
  rw [PowersModFinset, Finset.card_image_of_injOn, Finset.card_range]
  intro i hi j hj h
  have hi' : i < orderOf (u : ZMod N) := by rw [par.ord]; simpa using hi
  have hj' : j < orderOf (u : ZMod N) := by rw [par.ord]; simpa using hj
  exact pow_injOn_Iio_orderOf hi' hj' h

lemma prod_eq_sign_mul_pow_card {ι L : Type} [Field L] (S : Finset ι) (f : ι → L) (c : L) (h : ∀ a ∈ S, f a = c ∨ f a = -c) :
    ∃ η : L, (η = 1 ∨ η = -1) ∧ ∏ a ∈ S, f a = η * c ^ S.card := by
  induction S using Finset.induction_on with
  | empty => exact ⟨1, Or.inl rfl, by simp⟩
  | insert a S ha ih =>
    obtain ⟨η, hη, e⟩ := ih fun x hx => h x (Finset.mem_insert_of_mem hx)
    rw [Finset.prod_insert ha, e, Finset.card_insert_of_notMem ha]
    rcases h a (Finset.mem_insert_self _ _) with h1 | h1
    · exact ⟨η, hη, by rw [h1]; ring⟩
    · refine ⟨-η, ?_, by rw [h1]; ring⟩
      rcases hη with rfl | rfl
      · exact Or.inr rfl
      · exact Or.inl (neg_neg _)

section
variable {L : Type} [Field L] (Gs : ZMod N → L) (Qv : L)

lemma W_prod (hpair : ∀ x : ZMod N, x ≠ 0 → Gs x * Gs (-x) = Qv ∨ Gs x * Gs (-x) = -Qv) (S : Finset (ZMod N)) :
    ∃ (η : L) (M : ℕ), (η = 1 ∨ η = -1) ∧ 2 * M = S.card * (S.card - 1) ∧
      ∏ a' ∈ S, ∏ a ∈ S, Gs (a - a') = Gs 0 ^ S.card * (η * Qv ^ M) := by
  induction S using Finset.induction_on with
  | empty => exact ⟨1, 0, Or.inl rfl, by simp, by simp⟩
  | insert v S hv ih =>
    obtain ⟨η, M, hη, hM, e⟩ := ih
    obtain ⟨η', hη', e'⟩ := prod_eq_sign_mul_pow_card S (fun a => Gs (a - v) * Gs (v - a)) Qv fun a ha => by
      have hne : a - v ≠ 0 := sub_ne_zero.2 fun h => hv (h ▸ ha)
      have := hpair _ hne
      rwa [neg_sub] at this
    have step : ∏ a' ∈ insert v S, ∏ a ∈ insert v S, Gs (a - a') =
        Gs 0 * (∏ a ∈ S, Gs (a - v) * Gs (v - a)) * ∏ a' ∈ S, ∏ a ∈ S, Gs (a - a') := by
      rw [Finset.prod_insert hv, Finset.prod_insert hv, sub_self]
      have : ∏ a' ∈ S, ∏ a ∈ insert v S, Gs (a - a') =
          (∏ a' ∈ S, Gs (v - a')) * ∏ a' ∈ S, ∏ a ∈ S, Gs (a - a') := by
        rw [← Finset.prod_mul_distrib]
        exact Finset.prod_congr rfl fun a' _ => Finset.prod_insert hv
      rw [this, Finset.prod_mul_distrib]
      ring
    rw [Finset.card_insert_of_notMem hv]
    refine ⟨η * η', M + S.card, ?_, ?_, ?_⟩
    · rcases hη with rfl | rfl <;> rcases hη' with rfl | rfl <;> simp
    · rcases Nat.eq_zero_or_pos S.card with h0 | h0
      · rw [h0] at hM ⊢
        omega
      · obtain ⟨d, hd⟩ : ∃ d, S.card = d + 1 := ⟨S.card - 1, by omega⟩
        rw [hd] at hM ⊢
        simp only [Nat.add_sub_cancel] at hM ⊢
        nlinarith
    · rw [step, e', e]
      ring

variable [NeZero N]

lemma prod_fin (par : Par N n u) (f : ZMod N → L) : ∏ k : Fin N, f ((k.val : ℕ) : ZMod N) = ∏ x : ZMod N, f x := by
  have hb : Function.Bijective (fun k : Fin N => ((k.val : ℕ) : ZMod N)) := by
    rw [Fintype.bijective_iff_injective_and_card]
    refine ⟨fun a b h => ?_, by simp [ZMod.card]⟩
    have := congrArg ZMod.val h
    simp only [ZMod.val_natCast, Nat.mod_eq_of_lt a.2, Nat.mod_eq_of_lt b.2] at this
    exact Fin.ext this
  exact hb.prod_comp f

lemma prod_t (par : Par N n u) {t : ZMod N} (ht : MemPowersMod N n u t) (b : ZMod N) :
    ∏ k : Fin N, Gs (t * (lab N n u ((k.val : ℕ) : ZMod N) + b)) = ∏ x : ZMod N, Gs (lab N n u x + t * b) := by
  rw [prod_fin par (fun x => Gs (t * (lab N n u x + b)))]
  have hb : Function.Bijective (fun x : ZMod N => t * x) := by
    obtain ⟨w, rfl⟩ := isUnit_of_memPowersMod₃ par ht
    exact (Units.mulLeft_bijective w)
  rw [← hb.prod_comp (fun x => Gs (lab N n u x + t * b))]
  refine Finset.prod_congr rfl fun x _ => ?_
  rw [label_mul_of_memPowersMod₂ par ht, mul_add]

lemma prod_c (par : Par N n u) (hG : ∀ x, Gs x ≠ 0) (c : ZMod N) :
    (∏ x : ZMod N, Gs (lab N n u x + c)) * ∏ a ∈ PowersModFinset N n u, Gs (a + c) = (∏ x : ZMod N, Gs x) * Gs c ^ n := by
  have h0 : (0 : ZMod N) ∉ PowersModFinset N n u := fun h => not_memPowersMod_zero par (mem_As.1 h)
  set S := insert (0 : ZMod N) (PowersModFinset N n u) with hS
  have pt : ∀ x : ZMod N, Gs (lab N n u x + c) * (if x ∈ S then Gs (x + c) else 1) =
      Gs (x + c) * (if x ∈ S then Gs c else 1) := fun x => by
    by_cases hx : x ∈ S
    · have : x = 0 ∨ MemPowersMod N n u x := by simpa [hS, mem_As] using hx
      simp only [hx, if_true, lab, this, zero_add]
      ring
    · have : ¬ (x = 0 ∨ MemPowersMod N n u x) := by simpa [hS, mem_As] using hx
      simp [hx, lab, this]
  have e := Finset.prod_congr (rfl : (Finset.univ : Finset (ZMod N)) = Finset.univ) fun x _ => pt x
  rw [Finset.prod_mul_distrib, Finset.prod_mul_distrib, Finset.prod_ite_mem, Finset.prod_ite_mem,
    Finset.univ_inter, hS, Finset.prod_insert h0, Finset.prod_insert h0, zero_add, Finset.prod_const,
    card_As par] at e
  have hT : ∏ x : ZMod N, Gs (x + c) = ∏ x : ZMod N, Gs x := Fintype.prod_equiv (Equiv.addRight c) _ _ fun x => rfl
  rw [hT] at e
  apply mul_left_cancel₀ (hG c)
  calc _ = (∏ x : ZMod N, Gs (lab N n u x + c)) * (Gs c * ∏ a ∈ PowersModFinset N n u, Gs (a + c)) := by ring
    _ = _ := e
    _ = _ := by ring

theorem gauss_prod (par : Par N n u) (hG : ∀ x, Gs x ≠ 0)
    (hpair : ∀ x : ZMod N, x ≠ 0 → Gs x * Gs (-x) = Qv ∨ Gs x * Gs (-x) = -Qv) {b : ZMod N} (hb : MemPowersMod N n u (-b))
    (t : Fin n → ZMod N) (ht : ∀ i, MemPowersMod N n u (t i)) (hinj : Function.Injective t) (m : ℕ) (hm : n = 2 * m + 1) :
    ∃ η : L, (η = 1 ∨ η = -1) ∧
      (∏ i, ∏ k : Fin N, Gs (t i * (lab N n u ((k.val : ℕ) : ZMod N) + b))) * (Gs 0 ^ n * Qv ^ (n * m)) =
        η * ((∏ x : ZMod N, Gs x) * ∏ i, Gs (t i * b)) ^ n := by
  obtain ⟨η, M, hη, hM, e⟩ := W_prod Gs Qv hpair (PowersModFinset N n u)
  rw [card_As par] at hM e
  have hMe : M = n * m := by
    have : n - 1 = 2 * m := by omega
    rw [this] at hM
    nlinarith
  subst hMe
  have him : Finset.univ.image (fun i => t i * (-b)) = PowersModFinset N n u := by
    apply Finset.eq_of_subset_of_card_le
    · intro x hx
      obtain ⟨i, -, rfl⟩ := Finset.mem_image.1 hx
      exact mem_As.2 (memPowersMod_mul₅ par (ht i) hb)
    · have hinj' : Function.Injective (fun i => t i * (-b)) := fun i j h => by
        obtain ⟨w, hw⟩ := isUnit_of_memPowersMod₃ par hb
        apply hinj
        rw [← hw] at h
        exact (Units.mul_left_inj w).1 h
      rw [Finset.card_image_of_injective _ hinj', card_As par, Finset.card_univ, Fintype.card_fin]
  have hW : ∏ i, ∏ a ∈ PowersModFinset N n u, Gs (a + t i * b) = ∏ a' ∈ PowersModFinset N n u, ∏ a ∈ PowersModFinset N n u, Gs (a - a') := by
    rw [← him, Finset.prod_image]
    · refine Finset.prod_congr rfl fun i _ => Finset.prod_congr ?_ fun a _ => ?_
      · exact him.symm ▸ rfl
      · congr 1
        ring
    · intro i _ j _ h
      obtain ⟨w, hw⟩ := isUnit_of_memPowersMod₃ par hb
      apply hinj
      rw [← hw] at h
      exact (Units.mul_left_inj w).1 h
  have hp : (∏ i, ∏ x : ZMod N, Gs (lab N n u x + t i * b)) * ∏ i, ∏ a ∈ PowersModFinset N n u, Gs (a + t i * b) =
      ((∏ x : ZMod N, Gs x) * ∏ i, Gs (t i * b)) ^ n := by
    rw [← Finset.prod_mul_distrib]
    simp_rw [prod_c Gs par hG]
    rw [Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, Fintype.card_fin, mul_pow,
      Finset.prod_pow]
  rw [hW, e] at hp
  refine ⟨η, hη, ?_⟩
  have h1 : ∏ i, ∏ k : Fin N, Gs (t i * (lab N n u ((k.val : ℕ) : ZMod N) + b)) =
      ∏ i, ∏ x : ZMod N, Gs (lab N n u x + t i * b) :=
    Finset.prod_congr rfl fun i _ => prod_t Gs par (ht i) b
  rw [h1, ← hp]
  have h2 : η * η = 1 := by rcases hη with rfl | rfl <;> simp
  linear_combination (-(∏ i, ∏ x : ZMod N, Gs (lab N n u x + t i * b)) * (Gs 0 ^ n * Qv ^ (n * m))) * h2
end

end DworkFamily.Q.FermatFibreDeterminant
end
end
section

open Polynomial Finset CharactersWithLocalConditions AutomorphyLiftingStatement NumberField
open scoped Classical

noncomputable section
namespace DworkFamily.M.FiniteSubfieldCharSum

lemma int_of_pow {w : Qb} {m : ℕ} (hm : 0 < m) (h : w ^ m = 1) : IsIntegral ℤ w :=
  IsIntegral.of_pow hm (h ▸ isIntegral_one)

lemma card_rootsFinset {F : Type*} [Field F] [IsAlgClosed F] {n : ℕ} (hn : (n : F) ≠ 0) :
    (rt F n).card = n := by
  have sep := separable_X_pow_sub_C (1 : F) hn one_ne_zero
  have hnd : (nthRoots n (1 : F)).Nodup := nodup_roots sep
  unfold rt
  rw [Multiset.toFinset_card_of_nodup hnd]
  have hn0 : n ≠ 0 := by
    rintro rfl
    simp at hn
  have h := splits_iff_card_roots.1 (IsAlgClosed.splits (X ^ n - C (1 : F)))
  rw [natDegree_X_pow_sub_C] at h
  exact h

section
variable (P : Ideal Zb)

lemma mk_inj {m : ℕ} (hm : (m : Zb) ∉ P) {z w : Zb} (hz : z ^ m = 1) (hw : w ^ m = 1)
    (h : Ideal.Quotient.mk P z = Ideal.Quotient.mk P w) : z = w := by
  by_contra hne
  have hm0 : m ≠ 0 := by
    rintro rfl
    exact hm (by simp)
  have hw' : w ^ (m - 1) * w = 1 := by
    rw [← pow_succ, Nat.sub_add_cancel (Nat.pos_of_ne_zero hm0), hw]
  set u := z * w ^ (m - 1) with hu
  have hum : u ^ m = 1 := by
    rw [hu, mul_pow, hz, one_mul, ← pow_mul, mul_comm, pow_mul, hw, one_pow]
  have hu1 : u ≠ 1 := by
    intro h1
    apply hne
    calc z = z * (w ^ (m - 1) * w) := by rw [hw', mul_one]
      _ = u * w := by rw [hu, mul_assoc]
      _ = w := by rw [h1, one_mul]
  have hmk : Ideal.Quotient.mk P u = 1 := by
    rw [hu, map_mul, h, map_pow, ← map_pow, ← map_mul, mul_comm, hw', map_one]
  have hg : (∑ i ∈ Finset.range m, u ^ i) * (u - 1) = 0 := by
    rw [geom_sum_mul, hum, sub_self]
  have hg0 : ∑ i ∈ Finset.range m, u ^ i = 0 :=
    (mul_eq_zero.1 hg).resolve_right (sub_ne_zero.2 hu1)
  apply hm
  rw [← Ideal.Quotient.eq_zero_iff_mem]
  have := congrArg (Ideal.Quotient.mk P) hg0
  simpa [map_sum, map_pow, hmk] using this

variable [hP : P.IsMaximal]

attribute [local instance] Ideal.Quotient.field

lemma algClosed : IsAlgClosed (Zb ⧸ P) := by
  refine IsAlgClosed.of_exists_root _ fun p hp hirr => ?_
  obtain ⟨q0, hq0⟩ := Polynomial.map_surjective _ (Ideal.Quotient.mk_surjective (I := P)) p
  have hlift : p ∈ lifts (Ideal.Quotient.mk P) := (mem_lifts _).2 ⟨q0, hq0⟩
  obtain ⟨q, hq, hd, hm⟩ := lifts_and_natDegree_eq_and_monic hlift hp
  have hinj : Function.Injective (algebraMap Zb Qb) := RingOfIntegers.coe_injective
  have hdeg : (q.map (algebraMap Zb Qb)).degree ≠ 0 := by
    rw [degree_map_eq_of_injective hinj, degree_eq_natDegree hm.ne_zero, hd]
    have := hirr.natDegree_pos
    exact_mod_cast this.ne'
  obtain ⟨w, hw⟩ := IsAlgClosed.exists_root _ hdeg
  have hint : IsIntegral Zb w := ⟨q, hm, by simpa [IsRoot, eval_map] using hw⟩
  have hint2 : IsIntegral ℤ w := isIntegral_trans w hint
  let w' : Zb := ⟨w, hint2⟩
  have hww : algebraMap Zb Qb w' = w := rfl
  have h1 : q.eval w' = 0 := by
    apply hinj
    rw [map_zero, ← eval₂_at_apply, hww, ← eval_map]
    exact hw
  refine ⟨Ideal.Quotient.mk P w', ?_⟩
  rw [← hq, eval_map, eval₂_at_apply, h1, map_zero]

lemma lift {m : ℕ} (hm : (m : Zb) ∉ P) {ξ : Zb ⧸ P} (hξ : ξ ^ m = 1) :
    ∃ z : Zb, z ^ m = 1 ∧ Ideal.Quotient.mk P z = ξ := by
  have hm0 : m ≠ 0 := by
    rintro rfl
    exact hm (by simp)
  have : NeZero m := ⟨hm0⟩
  have : NeZero (m : Qb) := ⟨Nat.cast_ne_zero.2 hm0⟩
  obtain ⟨ζ, hζ⟩ := HasEnoughRootsOfUnity.exists_primitiveRoot Qb m
  let z : Zb := ⟨ζ, int_of_pow (Nat.pos_of_ne_zero hm0) hζ.pow_eq_one⟩
  have hinj : Function.Injective (algebraMap Zb Qb) := RingOfIntegers.coe_injective
  have hz : IsPrimitiveRoot z m := IsPrimitiveRoot.of_map_of_injective (f := algebraMap Zb Qb) (hf := hinj) hζ
  have hprim : IsPrimitiveRoot (Ideal.Quotient.mk P z) m := by
    refine IsPrimitiveRoot.mk_of_lt _ (Nat.pos_of_ne_zero hm0) ?_ fun l h0 hl h1 => ?_
    · rw [← map_pow, hz.pow_eq_one, map_one]
    · refine hz.pow_ne_one_of_pos_of_lt h0.ne' hl (mk_inj P hm ?_ (one_pow _) ?_)
      · rw [← pow_mul, mul_comm, pow_mul, hz.pow_eq_one, one_pow]
      · rw [map_pow, h1, map_one]
  obtain ⟨i, _, hi⟩ := hprim.eq_pow_of_pow_eq_one hξ
  refine ⟨z ^ i, ?_, by rw [map_pow, hi]⟩
  rw [← pow_mul, mul_comm, pow_mul, hz.pow_eq_one, one_pow]

omit hP in
lemma teichmuller_mk_eq {m : ℕ} (hm : (m : Zb) ∉ P) {z : Zb} (hz : z ^ m = 1) :
    tch m P (Ideal.Quotient.mk P z) = ((z : Zb) : Qb) := by
  have h : ∃ z' : Zb, z' ^ m = 1 ∧ Ideal.Quotient.mk P z' = Ideal.Quotient.mk P z := ⟨z, hz, rfl⟩
  unfold tch
  rw [dif_pos h]
  rw [mk_inj P hm h.choose_spec.1 hz h.choose_spec.2]

theorem dat {m Q : ℕ} (hm : 1 < m) (hs : DworkFamily.M.Std m P Q) :
    Dat (k := Zb ⧸ P) (L := Qb) m Q (tch m P) := by
  obtain ⟨_, hmP, hQ, hmod, p, f, hp, hpP, hQp⟩ := hs
  have : IsAlgClosed (Zb ⧸ P) := algClosed P
  have hp0 : (p : Zb ⧸ P) = 0 := by
    have := Ideal.Quotient.eq_zero_iff_mem.2 hpP
    simpa using this
  have : CharP (Zb ⧸ P) p := (CharP.charP_iff_prime_eq_zero hp).2 hp0
  have : Fact p.Prime := ⟨hp⟩
  have hf : f ≠ 0 := by
    rintro rfl
    simp [hQp] at hQ
  have hm' : (m : Zb ⧸ P) ≠ 0 := by
    intro h
    apply hmP
    rw [← Ideal.Quotient.eq_zero_iff_mem]
    simpa using h
  have hQ' : ((Q - 1 : ℕ) : Zb ⧸ P) ≠ 0 := by
    rw [Nat.cast_sub hQ.le, hQp, Nat.cast_pow, hp0, zero_pow hf]
    simp
  have liftm : ∀ ξ ∈ rt (Zb ⧸ P) m, ∃ z : Zb, z ^ m = 1 ∧ Ideal.Quotient.mk P z = ξ :=
    fun ξ hξ => lift P hmP ((mem_rootsFinset (by omega)).1 hξ)
  refine ⟨hm, hQ, (Nat.modEq_iff_dvd' hQ.le).1 hmod.symm, ?_, card_rootsFinset hm', card_rootsFinset hQ', ?_, ?_, ?_, ?_⟩
  · intro x y
    rw [hQp]
    exact add_pow_char_pow x y p f
  · intro y _
    exact IsAlgClosed.exists_pow_nat_eq y (by omega)
  · intro ξ hξ η hη
    obtain ⟨z, hz, rfl⟩ := liftm ξ hξ
    obtain ⟨w, hw, rfl⟩ := liftm η hη
    rw [← map_mul, teichmuller_mk_eq P hmP (by rw [mul_pow, hz, hw, one_mul]), teichmuller_mk_eq P hmP hz, teichmuller_mk_eq P hmP hw]
    rfl
  · intro ξ hξ
    obtain ⟨z, hz, rfl⟩ := liftm ξ hξ
    rw [teichmuller_mk_eq P hmP hz]
    have := congrArg (algebraMap Zb Qb) hz
    simpa using this
  · intro ξ hξ h1
    obtain ⟨z, hz, rfl⟩ := liftm ξ hξ
    rw [teichmuller_mk_eq P hmP hz] at h1
    have : z = 1 := RingOfIntegers.coe_injective (by simpa using h1)
    rw [this, map_one]
end
end DworkFamily.M.FiniteSubfieldCharSum
end
end
section

open CharactersWithLocalConditions AutomorphyLiftingStatement

noncomputable section
namespace DworkFamily.M

attribute [local instance] Ideal.Quotient.field

theorem powerResidueJacobiSumChar_holds : DworkFamily.M.PowerResidueJacobiSumChar := by
  intro m α β hm hα P Q hs
  have := hs.1
  exact (FiniteSubfieldCharSum.dat P hm hs).main_abs α β hα

end DworkFamily.M

end
end
section

open Polynomial CharactersWithLocalConditions AutomorphyLiftingStatement
noncomputable section
namespace DworkFamily.G.TeichmullerCharacterLift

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

end DworkFamily.G.TeichmullerCharacterLift
end
end
section
open Finset DworkFamily.M.FiniteSubfieldCharSum
open scoped Classical
noncomputable section
namespace TotallyRealModularity.D.l
variable {k L L' : Type*} [Field k] [Field L] [Field L'] {N Q : ℕ} {t : k → L'}

structure Ch (N Q : ℕ) (X : k → L) : Prop where
  two : (2 : k) ≠ 0
  mul : ∀ x ∈ rt k (Q - 1), ∀ y ∈ rt k (Q - 1), X (x * y) = X x * X y
  pow : ∀ x ∈ rt k (Q - 1), X x ^ (4 * N) = 1
  e1 : ∀ x ∈ rt k (Q - 1), x ^ ((Q - 1) / 2) = 1 → X x ^ (2 * N) = 1
  e2 : ∀ x ∈ rt k (Q - 1), x ^ ((Q - 1) / 2) = -1 → X x ^ (2 * N) = -1

variable (D : Dat (4 * N) Q t) {X : k → L} (C : Ch N Q X)
include D

lemma even_Q : 2 * ((Q - 1) / 2) = Q - 1 :=
  Nat.mul_div_cancel' (Dvd.dvd.trans ⟨2 * N, by ring⟩ D.dvd)

lemma S_sq {x : k} (hx : x ∈ rt k (Q - 1)) : x ^ 2 ∈ rt k (Q - 1) := by
  rw [sq]; exact D.S_mul hx hx

lemma S_add {x : k} (hx : x ∈ rt k (Q - 1)) (h : x ^ 2 ≠ 1) : 1 + x ∈ rt k (Q - 1) ∧ 1 - x ∈ rt k (Q - 1) := by
  refine ⟨?_, D.S_sub hx fun e => h (by rw [e, one_pow])⟩
  have := D.S_sub (D.S_neg hx) fun e => h (by rw [← neg_sq, e, one_pow])
  rwa [sub_neg_eq_add] at this

include C
lemma card_sq_roots_eq_one_add_char {y : k} (hy : y ∈ rt k (Q - 1)) :
    ((((rt k (Q - 1)).filter fun v => v ^ 2 = y).card : ℕ) : L) = 1 + X y ^ (2 * N) := by
  obtain ⟨x, hx⟩ := D.root y hy
  set a := x ^ (2 * N) with ha
  have ha2 : a ^ 2 = y := by rw [ha, ← pow_mul, ← hx]; congr 1; ring
  have hq := even_Q D
  have hpw : ∀ v : k, v ^ 2 = y → v ^ (Q - 1) = y ^ ((Q - 1) / 2) := fun v hv => by
    rw [← hv, ← pow_mul, hq]
  have hz : y ^ ((Q - 1) / 2) * y ^ ((Q - 1) / 2) = 1 := by
    rw [← pow_add, ← two_mul, hq]; exact (mem_rootsFinset D.Q0).1 hy
  have ha0 : a ≠ 0 := fun h => ne_zero_of_mem_rootsFinset D.Q0 hy (by rw [← ha2, h]; simp)
  rcases mul_self_eq_one_iff.1 hz with h | h
  · have e : ((rt k (Q - 1)).filter fun v => v ^ 2 = y) = {a, -a} := by
      ext v
      simp only [mem_filter, mem_insert, mem_singleton, mem_rootsFinset D.Q0]
      rw [← sq_eq_sq_iff_eq_or_eq_neg, ha2]
      exact ⟨fun h => h.2, fun h' => ⟨by rw [hpw v h', h], h'⟩⟩
    have hne : a ≠ -a := fun h' => mul_ne_zero C.two ha0 (by linear_combination h')
    rw [e, card_pair hne, C.e1 y hy h]; norm_num
  · have e : ((rt k (Q - 1)).filter fun v => v ^ 2 = y) = ∅ := by
      refine filter_eq_empty_iff.2 fun v hv h' => C.two ?_
      have := hpw v h'
      rw [(mem_rootsFinset D.Q0).1 hv, h] at this
      linear_combination this
    rw [e, C.e2 y hy h]; simp

lemma sum_sq (f : k → L) : ∑ v ∈ (rt k (Q - 1)).filter (fun v => v ^ 2 ≠ 1), f (v ^ 2) =
    ∑ y ∈ (rt k (Q - 1)).erase 1, (1 + X y ^ (2 * N)) * f y := by
  rw [← sum_fiberwise_of_maps_to (t := (rt k (Q - 1)).erase 1) (g := fun v => v ^ 2)
    fun v hv => mem_erase.2 ⟨(mem_filter.1 hv).2, S_sq D (mem_filter.1 hv).1⟩]
  refine sum_congr rfl fun y hy => ?_
  rw [← card_sq_roots_eq_one_add_char D C (mem_of_mem_erase hy), sum_congr rfl (g := fun _ => f y) fun v hv => by rw [(mem_filter.1 hv).2],
    sum_const, nsmul_eq_mul, filter_filter, filter_congr (q := fun v => v ^ 2 = y)
      fun v _ => ⟨fun h => h.2, fun h => ⟨h ▸ ne_of_mem_erase hy, h⟩⟩]

lemma eta_sq {a b : k} (ha : a ∈ rt k (Q - 1)) (hb : b ∈ rt k (Q - 1)) :
    X (a * b ^ 2) ^ (2 * N) = X a ^ (2 * N) := by
  rw [C.mul a ha _ (S_sq D hb), sq, C.mul b hb b hb, mul_pow, ← sq, ← pow_mul, ← mul_assoc]
  rw [show 2 * 2 * N = 4 * N by ring, C.pow b hb, mul_one]

lemma cay {v : k} (hv : v ∈ (rt k (Q - 1)).filter (fun v => v ^ 2 ≠ 1)) :
    (1 - v) * (1 + v)⁻¹ ∈ (rt k (Q - 1)).filter (fun v => v ^ 2 ≠ 1) ∧
      (1 - (1 - v) * (1 + v)⁻¹) * (1 + (1 - v) * (1 + v)⁻¹)⁻¹ = v := by
  obtain ⟨h1, h2⟩ := mem_filter.1 hv
  obtain ⟨h3, h4⟩ := S_add D h1 h2
  have h5 := ne_zero_of_mem_rootsFinset D.Q0 h3
  have h6 := ne_zero_of_mem_rootsFinset D.Q0 h1
  have h7 := C.two
  refine ⟨mem_filter.2 ⟨D.S_mul h4 (D.S_inv h3), fun h => ?_⟩, ?_⟩
  · field_simp at h
    exact mul_ne_zero (mul_ne_zero h7 h7) h6 (by linear_combination -h)
  · have e : 1 + (1 - v) * (1 + v)⁻¹ = 2 * (1 + v)⁻¹ := by field_simp; ring
    rw [e]; field_simp; ring

theorem tsum (e c : ℕ) :
    ∑ s ∈ (rt k (Q - 1)).erase 1, (1 - X s ^ (2 * N)) * ∑ w ∈ (rt k (Q - 1)).filter (fun w => w ^ 2 = 1 - s),
      X ((1 - w) * (1 + w)⁻¹) ^ (4 * e) * X w ^ (2 * N * c) =
    ∑ y ∈ (rt k (Q - 1)).erase 1,
      (1 + X y ^ (2 * N)) * ((1 - X y ^ N) * X y ^ (2 * e) * X (1 - y) ^ (2 * N * c)) := by
  set S := rt k (Q - 1) with hS
  let F : k → L := fun w => (1 - X (1 - w ^ 2) ^ (2 * N)) * (X ((1 - w) * (1 + w)⁻¹) ^ (4 * e) * X w ^ (2 * N * c))
  have h1 : ∑ w ∈ S.filter (fun v => v ^ 2 ≠ 1), F w = ∑ s ∈ S.erase 1, (1 - X s ^ (2 * N)) *
      ∑ w ∈ S.filter (fun w => w ^ 2 = 1 - s), X ((1 - w) * (1 + w)⁻¹) ^ (4 * e) * X w ^ (2 * N * c) := by
    rw [← sum_fiberwise_of_maps_to (t := S.erase 1) (g := fun v => 1 - v ^ 2) fun v hv => mem_erase.2
      ⟨fun h => ne_zero_of_mem_rootsFinset D.Q0 (S_sq D (mem_filter.1 hv).1) (by linear_combination -h),
        D.S_sub (S_sq D (mem_filter.1 hv).1) (mem_filter.1 hv).2⟩]
    refine sum_congr rfl fun s hs => ?_
    rw [mul_sum, filter_filter]
    refine sum_congr (filter_congr fun w _ => ⟨fun h => by linear_combination -h.2, fun h =>
      ⟨fun h' => ne_zero_of_mem_rootsFinset D.Q0 (mem_of_mem_erase hs) (by linear_combination h - h'), by linear_combination -h⟩⟩)
      fun w hw => ?_
    have : 1 - w ^ 2 = s := by linear_combination -(mem_filter.1 hw).2
    simp only [F, this]
  rw [← h1, ← sum_sq D C]
  symm
  refine sum_nbij' (fun v => (1 - v) * (1 + v)⁻¹) (fun v => (1 - v) * (1 + v)⁻¹) (fun v hv => (cay D C hv).1)
    (fun v hv => (cay D C hv).1) (fun v hv => (cay D C hv).2) (fun v hv => (cay D C hv).2) fun v hv => ?_
  obtain ⟨h1, h2⟩ := mem_filter.1 hv
  obtain ⟨h3, h4⟩ := S_add D h1 h2
  have h5 := ne_zero_of_mem_rootsFinset D.Q0 h3
  have h2S : (2 : k) ∈ S := D.S_of (by rw [← one_add_one_eq_two, D.add, one_pow]) C.two
  have e1 : 1 - ((1 - v) * (1 + v)⁻¹) ^ 2 = v * (2 * (1 + v)⁻¹) ^ 2 := by field_simp; ring
  have e2 : (1 - v) * (1 + v)⁻¹ = (1 - v ^ 2) * ((1 + v)⁻¹) ^ 2 := by field_simp; ring
  have e3 : X ((1 - v) * (1 + v)⁻¹) ^ (2 * N * c) = X (1 - v ^ 2) ^ (2 * N * c) := by
    rw [e2, pow_mul, eta_sq D C (D.S_sub (S_sq D h1) h2) (D.S_inv h3), ← pow_mul]
  have e4 : X (v ^ 2) = X v ^ 2 := by rw [sq, sq, C.mul v h1 v h1]
  simp only [F]
  rw [(cay D C hv).2, e1, eta_sq D C h1 (D.S_mul h2S (D.S_inv h3)), e3, e4, ← pow_mul, ← pow_mul]
  ring
end TotallyRealModularity.D.l
end
end
section
open CharactersWithLocalConditions AutomorphyLiftingStatement
namespace DworkFamily
structure Par₂ (N n u : ℕ) : Prop where
  odd : Odd N
  three : 3 ≤ N
  np : n.Prime
  big : n + 3 ≤ N
  ord : orderOf (u : ZMod N) = n
  unit : ∀ j, 0 < j → j < n → IsUnit ((1 : ZMod N) - (u : ZMod N) ^ j)
def DworkFamilyNonempty : Prop := ∀ (l : ℕ) [Fact l.Prime] (j : Qb →+* Ql l), ∃ J : Jac l j,
  ∀ N n u : ℕ, Par₂ N n u → ¬ l ∣ N → Nonempty (Fam N n u l j J)
end DworkFamily
end
