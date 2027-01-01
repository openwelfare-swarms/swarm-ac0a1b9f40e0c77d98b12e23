import GaussianModel.Ramanujan.HardFields.FarMatrices.NetworkComplexity
import GaussianModel.Ramanujan.HardFields.WireCrossingDiagonalArgument.Defs
import GaussianModel.Foundations.CostComplexityMeasures.SupportingFunctionalsPrice.MainTheorem

noncomputable section
namespace RamanujanBound.HardFields.Far
open Finset Filter GaussianFoundations.Seed
open GaussianFoundations.Cost.MonotoneAdditiveFunctionalsPrice (Tariff Affords affords isThin)

variable {K α β U V : Type} [Field K] [Fintype U] [Fintype V] {F : Set K} {x y : ℝ}

def net (m : Fin 4 → α → U → V → K) (x : Fin 4 → α) : K :=
  ∑ i, ∑ j, ∑ k, ∑ l, ∏ p, m p (x p) (![l, j, j, l] p) (![i, i, k, k] p)

def Cyc (F : Set K) (x : ℝ) (f : (Fin 4 → α) → K) : Prop :=
  ∃ (u v : ℕ) (m : Fin 4 → α → Fin (2 ^ u) → Fin (2 ^ v) → K), u + v ≤ x ∧ (∀ p a i j, m p a i j ∈ F) ∧ f = net m

variable (K) in
def cyc (u v : ℕ) : Stock K (Fin 4) := (oneBitWire K 0 3 * oneBitWire K 1 2) ^ u * (oneBitWire K 0 1 * oneBitWire K 3 2) ^ v

lemma Res.net [Fintype β] {f : (Fin 4 → α) → K} {m : Fin 4 → β → U → V → K} (h : Res f (net m)) :
    ∃ m : Fin 4 → α → U → V → K, f = net m := by
  obtain ⟨M, e⟩ := h
  refine ⟨fun p a i j => ∑ b, M p a b * m p b i j, funext fun x => ?_⟩
  simp only [e, contr, Far.net, ← Fintype.sum_prod_type']
  simp only [Fintype.prod_sum, prod_mul_distrib, mul_sum]
  exact sum_comm

lemma exists_net [Fintype α] {f : (Fin 4 → α) → K} {u v : ℕ} (h : st f ≤ cyc K u v) :
    ∃ m : Fin 4 → α → Fin (2 ^ u) → Fin (2 ^ v) → K, f = net m := by
  have k (a b : Fin 4) (n : ℕ) : oneBitWire K a b ^ n ≤ link K a b (Fin (2 ^ n)) := oneBitWire_pow_le_link _ _ (by simp)
  have z (a b c d : Fin 4) (n : ℕ) := tens_ne (link_ne (K := K) (X := Fin (2 ^ n)) a b) (link_ne (X := Fin (2 ^ n)) c d)
  grw [cyc, mul_pow, mul_pow, k, k, k, k] at h
  rw [link, link, link, link, ← st_tens (link_ne 0 3) (link_ne 1 2), ← st_tens (link_ne 0 1) (link_ne 3 2),
    ← st_tens (z 0 3 1 2 u) (z 0 1 3 2 v)] at h
  refine Res.net (m := fun _ a i j => ind (a = (i, j))) ((res_of_le h (tens_ne (z 0 3 1 2 u) (z 0 1 3 2 v))).trans (res_pull
    (fun p a => ![(a.1.1, a.2.1), (a.1.2, a.2.1), (a.1.2, a.2.2), (a.1.1, a.2.2)] p) fun x => ?_))
  simp only [tens, net, Fin.prod_univ_four, Matrix.cons_val, ← ind_and]
  simp [ind_eq, ite_and]
  grind

lemma Cyc.prod {F : Submonoid K} {n : ℕ} {f : Fin n → (Fin 4 → α) → K} (h : ∀ t, Cyc F x (f t)) (e : β → Fin n → α)
    (hy : n * x ≤ y) : Cyc F y fun z => ∏ t, f t fun p => e (z p) t := by
  choose u v m hx hm hf using h
  have (u : Fin n → ℕ) : Fin (2 ^ ∑ t, u t) ≃ ∀ t, Fin (2 ^ u t) := Fintype.equivOfCardEq (by simp [prod_pow_eq_pow_sum])
  refine ⟨_, _, fun p a i j => ∏ t, m t p (e a t) (this u i t) (this v j t), le_trans ?_ hy,
    fun _ _ _ _ => prod_mem fun _ _ => hm .., funext fun z => ?_⟩
  · simpa [sum_add_distrib] using sum_le_sum fun t (_ : t ∈ univ) => hx t
  · simp only [hf, net, Fin.prod_univ_four, Matrix.cons_val, Fintype.prod_sum, prod_mul_distrib, ← (this u).sum_comp,
      ← (this v).sum_comp]

lemma Cyc.squares [Fintype F] {k : ℕ} {δ : ℝ} {f : (Fin 4 → Fin (2 ^ k)) → K} (h : Cyc F ((1 + δ) * k) f) (hδ : 0 ≤ δ)
    (hk : 0 < k) : ∃ G : (Fin 4 → F) → _, (∀ c, IsThin δ k (G c)) ∧ ∀ x, f x = ∑ c, G c x • ∏ p, (c p).1 := by
  classical
  obtain ⟨u, v, m, hx, hm, rfl⟩ := h
  refine ⟨_, fun c => isThin ⟨fun x l i _ => m 0 x l i = c 0, fun x i j _ => m 1 x j i = c 1, fun x j k _ => m 2 x j k = c 2,
    fun x k l _ => m 3 x l k = c 3, fun _ => rfl⟩ hδ hk hx, fun x => ?_⟩
  simp only [Fin.sum_univ_one]
  simp only [net, ← Fintype.sum_prod_type']
  simp only [sum_smul]
  rw [sum_comm]
  refine sum_congr rfl fun ⟨i, j, k, l⟩ _ => ?_
  rw [Fintype.sum_eq_single fun p => ⟨_, hm p (x p) (![l, j, j, l] p) (![i, i, k, k] p)⟩]
  · simp
  · intro c hc
    simp only [ne_eq, funext_iff, Fin.forall_fin_succ, Subtype.ext_iff] at hc
    simp at hc ⊢; grind

def Thin (R : Stock K (Fin 4)) (x : ℝ) : Prop := ∃ u v : ℕ, R ≤ cyc K u v ∧ u + v ≤ x

lemma thin : Tariff (Thin (K := K)) := by
  refine ⟨⟨0, 0, by simp⟩, fun ⟨u, v, h, e⟩ ⟨u', v', k, f⟩ => ⟨u + u', v + v', ?_, by push_cast; linarith⟩,
    fun ⟨_, _, h, e⟩ k => ⟨_, _, h, e.trans k⟩, fun R => ?_⟩
  · grw [h, k]; simp only [cyc, pow_add]; exact (mul_mul_mul_comm ..).le
  obtain ⟨n, h⟩ := le_star 0 R
  refine ⟨_, 4 * n, 4 * n, h.trans ?_, le_rfl⟩
  rw [cyc, ← mul_pow, pow_mul]
  refine pow_le_pow_left' (prod_le_pow_card univ _ _ fun p _ => ?_) n
  fin_cases p
  · simp
  · exact le_mul_of_one_le_of_le (by simp) (le_mul_of_one_le_right' (by simp))
  · exact (link_le_link_mul_link 0 3 2).trans (mul_le_mul' (le_mul_of_one_le_right' (by simp)) (le_mul_of_one_le_left' (by simp)))
  · exact le_mul_of_le_of_one_le (le_mul_of_one_le_right' (by simp)) (by simp)

variable (p : ℕ) [Fact p.Prime] [Algebra (ZMod p) K] [Algebra.IsAlgebraic (ZMod p) K]

include p in
lemma one_size (h : Affords Builds Thin (oneBitWire K 0 2 * oneBitWire K 1 3) x) {δ : ℝ} (hδ : 0 < δ) :
    ∃ n > (0 : ℕ), ∃ (I : Type) (_ : Fintype I) (F : Submonoid K) (_ : Finite F) (g : I → (Fin 4 → Fin (2 ^ n)) → K),
      Fintype.card I ≤ (2 : ℝ) ^ (δ * n) ∧ (∀ i, Cyc F (n * x) (g i)) ∧ ∀ z, ind (z 0 = z 2 ∧ z 1 = z 3) = ∑ i, g i z := by
  obtain ⟨n, hn, I, _, r, hr, h⟩ := h
  choose u v hu hx using hr
  obtain ⟨k, hk, k0⟩ := (((tendsto_pow_atTop_atTop_of_one_lt (Real.one_lt_rpow one_lt_two (z := δ * n)
    (by positivity))).eventually_ge_atTop (Fintype.card I : ℝ)).and (eventually_gt_atTop 0)).exists
  obtain ⟨g, hg, e⟩ := h k (Fin (2 ^ (n * k))) (fun z => ind (z 0 = z 2 ∧ z 1 = z 3)) (by
    simp only [ind_and, ← pow_mul, mul_pow]
    exact st_mul (link_le_oneBitWire_pow _ _ (by simp)) (link_le_oneBitWire_pow _ _ (by simp)))
  choose m hm using fun i => exists_net (u := u i * k) (v := v i * k)
    ((hg i).trans ((pow_le_pow_left' (hu i) k).trans_eq (by simp only [cyc, pow_mul, mul_pow])))
  let S := ⋃ (i) (p) (a) (j) (k), {m i p a j k}
  have := Algebra.finite_adjoin_of_finite_of_isIntegral (R := ZMod p) (Set.toFinite S) fun x _ => Algebra.IsIntegral.isIntegral x
  refine ⟨n * k, by positivity, I, ‹_›, (Algebra.adjoin (ZMod p) S).toSubmonoid,
    Module.finite_of_finite (ZMod p) (M := Algebra.adjoin (ZMod p) S), g, ?_, fun i => ⟨_, _, m i, ?_,
      fun p a j k => Algebra.subset_adjoin (by simp only [S, Set.mem_iUnion]; exact ⟨i, p, a, j, k, rfl⟩), hm i⟩, e⟩
  · rwa [Nat.cast_mul, ← mul_assoc, Real.rpow_mul_natCast zero_le_two]
  · push_cast; linear_combination (k : ℝ) * hx i

theorem not_affords (h : ¬ HardFields.CrossingBuilt p) : ∃ γ > 0, ¬ Affords Builds Thin (oneBitWire K 0 2 * oneBitWire K 1 3) (1 + γ) := by
  classical
  contrapose! h
  intro δ hδ
  obtain ⟨n, hn, I, _, F, _, g, hI, hg, e⟩ := one_size p (h _ (half_pos hδ)) (half_pos hδ)
  have := Fintype.ofFinite (F : Set K)
  obtain ⟨D, hD⟩ := pow_unbounded_of_one_lt (Fintype.card (Fin 4 → (F : Set K)) : ℝ) one_lt_two
  filter_upwards [eventually_gt_atTop 0, ((tendsto_natCast_atTop_atTop (R := ℝ)).const_mul_atTop
    (half_pos hδ)).eventually_ge_atTop (n * (1 + δ / 2) + D)] with k hk hk'
  obtain ⟨j, j1, j2⟩ : ∃ j, k ≤ n * j ∧ n * j ≤ k + n :=
    ⟨_, (Nat.lt_mul_div_succ k hn).le, Nat.add_le_add_right (Nat.mul_div_le k n) n⟩
  rify at j2
  obtain ⟨ι⟩ : Nonempty (Fin (2 ^ k) ↪ Fin j → Fin (2 ^ n)) :=
    Function.Embedding.nonempty_of_card_le (by simpa [pow_mul] using Nat.pow_le_pow_right two_pos j1)
  choose G hG E using fun σ : Fin j → I => (Cyc.prod (y := (1 + δ) * k) (fun t => hg (σ t)) ι
    (by linear_combination (1 + δ / 2) * j2 + hk' + D.cast_nonneg (α := ℝ))).squares hδ.le hk
  refine ⟨univ.image G.uncurry, ?_, forall_mem_image.2 fun _ _ => hG _ _, ?_⟩
  · grw [card_image_le, card_univ, Fintype.card_prod, Nat.cast_mul, hD, Fintype.card_fun, Fintype.card_fin, Nat.cast_pow, hI]
    rw [← Real.rpow_mul_natCast zero_le_two, ← Real.rpow_add_natCast two_ne_zero]
    exact Real.rpow_le_rpow_of_exponent_le one_le_two (by linear_combination δ / 2 * j2 + hk' + n.cast_nonneg (α := ℝ))
  obtain ⟨φ, hφ⟩ := Module.Projective.exists_dual_eq_one (ZMod p) (one_ne_zero (α := K))
  have key (z : Fin 4 → Fin (2 ^ k)) : crossing (2 ^ k) z • (1 : K) = ∑ σ, ∑ c, G σ c z • ∏ p, (c p).1 := by
    simp only [← E, ← Fintype.prod_sum fun t i => g i fun p => ι (z p) t, ← e, ← ind_forall, forall_and, ← funext_iff]
    simp [crossing, ind_eq]
  have : ofInt (ZMod p) (crossing (2 ^ k)) = ∑ σ, ∑ c, φ (∏ p, (c p).1) • ofInt (ZMod p) (G σ c) := funext fun z => by
    have := congrArg φ (key z)
    simp only [map_sum, map_zsmul, hφ] at this
    simpa [mul_comm] using this
  exact this ▸ sum_mem fun σ _ => sum_mem fun c _ => Submodule.smul_mem _ _
    (Submodule.subset_span ⟨_, mem_image_of_mem G.uncurry (mem_univ (σ, c)), rfl⟩)

variable (K) in
theorem exists_square (h : ¬ HardFields.CrossingBuilt p) : ∃ d : Stock K (Fin 4) → ℝ, IsMonotoneAdditiveOnTensorsPrice d ∧
    d (oneBitWire K 0 3) + d (oneBitWire K 1 2) ≤ 1 ∧ d (oneBitWire K 0 1) + d (oneBitWire K 3 2) ≤ 1 ∧ 1 < d (oneBitWire K 0 2) + d (oneBitWire K 1 3) := by
  obtain ⟨γ, hγ, h⟩ := not_affords (K := K) p h
  contrapose! h
  simpa using affords rules thin (T := oneBitWire K 0 2 * oneBitWire K 1 3) (x := 1 + γ) (fun d hd k _ => by
    have := h d ⟨hd⟩
    simp only [← hd.mul] at this
    linarith [this (k _ _ zero_le_one ⟨1, 0, by simp [cyc]⟩) (k _ _ zero_le_one ⟨0, 1, by simp [cyc]⟩)]) le_rfl thin.one

end RamanujanBound.HardFields.Far
