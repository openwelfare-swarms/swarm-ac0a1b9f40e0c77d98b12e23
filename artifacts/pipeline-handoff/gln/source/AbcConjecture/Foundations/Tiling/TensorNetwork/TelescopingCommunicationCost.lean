module

public import AbcConjecture.Foundations.Tiling.TensorNetwork.HiddenVariables

@[expose] public section

open Finset
noncomputable section
namespace AbcFoundations.Tiling.NetworkSteps
variable {P H M B : Type} {X : P → Type} [Fintype P] [DecidableEq P] [∀ p, Fintype (X p)] [Fintype M]

omit [Fintype P] [DecidableEq P] [∀ p, Fintype (X p)] [Fintype M] in
def Agree (S : Finset P) (c : ∀ p, X p → M) (x : ∀ p, X p) : Prop := ∀ u ∈ S, ∀ v ∈ S, c u (x u) = c v (x v)

theorem tell_one (F : Flat) (y : P → E2) (T : (∀ p, X p) → ℚ) (c : ∀ p, X p → M) {S : Finset P} (hS : S.Nonempty)
    (hT : ∀ x, T x ≠ 0 → Agree S c x) (q : P) :
    F.val (at' (fun x => ind (Agree (insert q S) c x) * T x) y) ≤
      F.val (at' T y) + (HalfPerimeter (y '' (insert q S : Finset P)) - HalfPerimeter (y '' S)) * Real.log (Fintype.card M) := by
  classical
  rw [← g_eq_halfPerimeter_image F, ← g_eq_halfPerimeter_image F]
  refine le_trans (F.res (Res.sub' (fun v x => (x, c v x)) fun x => ?_) y) (F.party_val_label_extension_le T y S hS c hT q)
  by_cases h0 : T x = 0
  · simp [h0]
  have h : Agree (insert q S) c x ↔ ∀ u ∈ S, c u (x u) = c q (x q) := by
    refine ⟨fun h u hu => h u (mem_insert_of_mem hu) q (mem_insert_self ..), fun h u hu v hv => ?_⟩
    have key : ∀ w ∈ insert q S, c w (x w) = c q (x q) := fun w hw => by
      rcases mem_insert.1 hw with rfl | hw
      exacts [rfl, h w hw]
    rw [key u hu, key v hv]
  simp only [ind_congr h, ind_eq_ite, ite_mul, one_mul, zero_mul]

theorem tell_union (F : Flat) (y : P → E2) (T : (∀ p, X p) → ℚ) (c : ∀ p, X p → M) {S : Finset P}
    (hS : S.Nonempty) (hT : ∀ x, T x ≠ 0 → Agree S c x) (R : Finset P) :
    F.val (at' (fun x => ind (Agree (R ∪ S) c x) * T x) y) ≤
      F.val (at' T y) + (HalfPerimeter (y '' (R ∪ S : Finset P)) - HalfPerimeter (y '' S)) * Real.log (Fintype.card M) := by
  induction R using Finset.induction_on with
  | empty =>
    have e : (fun x => ind (Agree (∅ ∪ S) c x) * T x) = T := funext fun x => by
      by_cases h0 : T x = 0
      · simp [h0]
      · rw [empty_union, ind_pos (hT x h0), one_mul]
    rw [e, empty_union, sub_self, zero_mul, add_zero]
  | insert q R _ ih =>
    have h := tell_one F y (fun x => ind (Agree (R ∪ S) c x) * T x) c (hS.mono subset_union_right)
      (fun x hx => of_ind_ne_zero (left_ne_zero_of_mul hx)) q
    have e : (fun x => ind (Agree (insert q R ∪ S) c x) * T x) =
        fun x => ind (Agree (insert q (R ∪ S)) c x) * (ind (Agree (R ∪ S) c x) * T x) := funext fun x => by
      rw [← mul_assoc, ← ind_and, insert_union]
      congr 1
      exact ind_congr ⟨fun h => ⟨h, fun u hu v hv => h u (mem_insert_of_mem hu) v (mem_insert_of_mem hv)⟩, And.left⟩
    rw [e, insert_union]
    linarith

theorem tell_many (F : Flat) (y : P → E2) (T : (∀ p, X p) → ℚ) (c : B → ∀ p, X p → M) {S S' : B → Finset P}
    (hS : ∀ b, (S b).Nonempty) (hSS : ∀ b, S b ⊆ S' b) (hT : ∀ x, T x ≠ 0 → ∀ b, Agree (S b) (c b) x)
    (β : Finset B) :
    F.val (at' (fun x => ind (∀ b ∈ β, Agree (S' b) (c b) x) * T x) y) ≤
      F.val (at' T y) + (∑ b ∈ β, (HalfPerimeter (y '' S' b) - HalfPerimeter (y '' S b))) * Real.log (Fintype.card M) := by
  classical
  induction β using Finset.induction_on with
  | empty => simp
  | insert b β hb ih =>
    have h := tell_union F y (fun x => ind (∀ b ∈ β, Agree (S' b) (c b) x) * T x) (c b) (hS b)
      (fun x hx => hT x (right_ne_zero_of_mul hx) b) (S' b)
    rw [union_eq_left.2 (hSS b)] at h
    simp only [forall_mem_insert, ind_and, mul_assoc, sum_insert hb]
    linarith

omit [DecidableEq P] [∀ p, Fintype (X p)] [Fintype M] in
theorem agree_of_hs [Fintype H] {w : H → ℚ} {f : ∀ p, H → X p → ℚ} {c : ∀ p, X p → M} {S : Finset P} {ζ : H → M}
    (hf : ∀ u ∈ S, ∀ h x, f u h x ≠ 0 → c u x = ζ h) (x : ∀ p, X p) (hx : hs w f x ≠ 0) : Agree S c x := by
  obtain ⟨h, -, hh⟩ := exists_ne_zero_of_sum_ne_zero hx
  have key : ∀ u ∈ S, c u (x u) = ζ h := fun u hu =>
    hf u hu h _ (prod_ne_zero_iff.1 (right_ne_zero_of_mul hh) u (mem_univ u))
  exact fun u hu v hv => (key u hu).trans (key v hv).symm

omit [DecidableEq P] [∀ p, Fintype (X p)] [Fintype M] in
theorem labelExtension₂_hs [Fintype H] (w : H → ℚ) {f : ∀ p, H → X p → ℚ} {c : B → ∀ p, X p → M} {S S' : B → Finset P}
    {ζ : B → H → M} (hS : ∀ b, (S b).Nonempty) (hSS : ∀ b, S b ⊆ S' b)
    (hf : ∀ b, ∀ u ∈ S b, ∀ h x, f u h x ≠ 0 → c b u x = ζ b h) (x : ∀ p, X p) :
    hs w (fun p h x => f p h x * ind (∀ b, p ∈ S' b → c b p x = ζ b h)) x =
      ind (∀ b, Agree (S' b) (c b) x) * hs w f x := by
  simp only [hs, mul_sum, prod_mul_distrib, prod_ind]
  refine sum_congr rfl fun h _ => ?_
  by_cases h0 : ∏ p, f p h (x p) = 0
  · simp [h0]
  have key : (∀ p b, p ∈ S' b → c b p (x p) = ζ b h) ↔ ∀ b, Agree (S' b) (c b) x := by
    refine ⟨fun k b u hu v hv => (k u b hu).trans (k v b hv).symm, fun k p b hp => ?_⟩
    obtain ⟨u, hu⟩ := hS b
    exact (k b p hp u (hSS b hu)).trans (hf b u hu h _ (prod_ne_zero_iff.1 h0 u (mem_univ u)))
  rw [ind_congr key]
  ring

theorem tell_hs [Fintype H] [Fintype B] (F : Flat) (y : P → E2) (w : H → ℚ) {f : ∀ p, H → X p → ℚ}
    (c : B → ∀ p, X p → M) {S S' : B → Finset P} (ζ : B → H → M) (hS : ∀ b, (S b).Nonempty)
    (hSS : ∀ b, S b ⊆ S' b) (hf : ∀ b, ∀ u ∈ S b, ∀ h x, f u h x ≠ 0 → c b u x = ζ b h) :
    F.val (at' (hs w fun p h x => f p h x * ind (∀ b, p ∈ S' b → c b p x = ζ b h)) y) ≤
      F.val (at' (hs w f) y) + (∑ b, (HalfPerimeter (y '' S' b) - HalfPerimeter (y '' S b))) * Real.log (Fintype.card M) := by
  have h := tell_many F y (hs w f) c hS hSS (fun x hx b => agree_of_hs (hf b) x hx) univ
  simp only [mem_univ, forall_true_left] at h
  rwa [funext (labelExtension₂_hs w hS hSS hf)]

omit [DecidableEq P] [∀ p, Fintype (X p)] [Fintype M] in
theorem hiddenSum_ne_zero_of_indicator [Fintype H] {w : H → ℚ} {f : ∀ p, H → X p → ℚ} {c : B → ∀ p, X p → M}
    {S S' : B → Finset P} {ζ : B → H → M} (hS : ∀ b, (S b).Nonempty) (hSS : ∀ b, S b ⊆ S' b)
    (hf : ∀ b, ∀ u ∈ S b, ∀ h x, f u h x ≠ 0 → c b u x = ζ b h)
    (h0 : (hs w fun p h x => f p h x * ind (∀ b, p ∈ S' b → c b p x = ζ b h)) ≠ 0) : hs w f ≠ 0 := fun h =>
  h0 (funext fun x => by rw [labelExtension₂_hs w hS hSS hf, h]; simp)

end AbcFoundations.Tiling.NetworkSteps
