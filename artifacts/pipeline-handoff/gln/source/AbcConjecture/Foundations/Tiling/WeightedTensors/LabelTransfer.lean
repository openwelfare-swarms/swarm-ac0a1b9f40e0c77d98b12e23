module

public import AbcConjecture.Foundations.Tiling.WeightedTensors.Products
public import AbcConjecture.Foundations.Tiling.HolderIncrement
import AbcConjecture.Foundations.Tiling.PlacedValues.LabelTransfer

@[expose] public section

open Finset
noncomputable section
namespace AbcFoundations.Tiling.WeightedValue
open WeightedPlacedTensor PlacedValues
open Flat (V1)

theorem add_le_weightedValue_labelTransferAt {V : Type} {X : V → Type} [Fintype V] [DecidableEq V] [∀ v, Fintype (X v)] (F : Flat)
    {Γ I : Type} [Group Γ] [Fintype I] [DecidableEq I] [MulAction Γ I] [MulAction.IsPretransitive Γ I]
    (ρ : ∀ v, Γ →* Equiv.Perm (X v)) {T : (∀ v, X v) → ℚ} (h0 : T ≠ 0)
    (hT : ∀ g x, T (fun v => ρ v g (x v)) = T x) {wt : ∀ v, X v → ℝ} (hw : ∀ v g x, wt v (ρ v g x) = wt v x)
    (S : Finset V) (hS : ∀ v ∉ S, ∀ x a, T (Function.update x v a) = T x) (hS' : ∀ v ∉ S, ∀ a, wt v a = 0)
    {u : V} (hu : u ∈ S) (c : ∀ v, X v → I) (hc : ∀ g x, c u (ρ u g x) = g • c u x) (y : V → E2) (q : V) :
    (toIntegralFunctional F.toPFun y).letterWeightedValue T wt + ((V1 fun v : (insert q S : Finset V) => y v) - V1 fun v : S => y v) *
      Real.log (Fintype.card I) ≤ (toIntegralFunctional F.toPFun y).letterWeightedValue (toldAt {u} q c T) fun v a => wt v a.1 := by
  have hone {Y : V → Type} {J : Type} (R : (∀ v, Y v) → ℚ) (d : ∀ v, Y v → J) :
      ∀ x, R x ≠ 0 → ∀ v ∈ ({u} : Finset V), ∀ v' ∈ ({u} : Finset V), d v (x v) = d v' (x v') := by
    intro x _ v hv v' hv'
    rw [mem_singleton.1 hv, mem_singleton.1 hv']
  rw [← le_sub_iff_add_le]
  refine IntegralFunctional.letterWeightedValue_le_of_parts _ h0 _ fun n τ hτ => ?_
  set b : V → ℝ := fun v => ∑ a, wt v a * τ v a
  have hres : Res (part (fun _ a => a) T n τ) (cut T wt n b) := by
    refine res_of_proj (fun v a => HasType a (τ v)) (fun _ a => a) (fun z hz => ?_) fun z hz => (part_support hz).1
    rw [part_eq, ite_eq_left hz, cut, ite_eq_left fun v => (hz v).sum_eq (wt v)]
  have hcut := hres.ne_zero hτ
  have : MulAction.IsPretransitive (Fin n → Γ) (Fin n → I) := ⟨fun ω ω' =>
    ⟨fun i => (MulAction.exists_smul_eq Γ (ω i) (ω' i)).choose,
      funext fun i => (MulAction.exists_smul_eq Γ (ω i) (ω' i)).choose_spec⟩⟩
  let ρ' (v : V) : (Fin n → Γ) →* Equiv.Perm (Fin n → X v) :=
    MonoidHom.mk' (fun g => Equiv.piCongrRight fun i => ρ v (g i)) fun g g' => by ext x i; simp
  let c' (v : V) (a : Fin n → X v) (i : Fin n) : I := c v (a i)
  have h1 := holderGain F ρ' (cut T wt n b) hcut (fun g x => by simp [cut, pw, ρ', hT, hw]) S
    (fun v hv x a => ?_) hu c' (fun g x => funext fun i => hc (g i) (x i)) y q
  · have h2 := (toIntegralFunctional F.toPFun y).val_add_le_mul_weightedValue ((res_toldAt (singleton_nonempty u) (hone T c) q).ne_zero h0)
      (fun v a => wt v a.1)
      ((res_toldAt (c := c') (singleton_nonempty u) (hone _ c') q).ne_zero hcut)
      (fun v a => ∑ i, wt v (a.1 i) = b v) (fun _ a i => (a.1 i, a.2 i))
      (fun z hz => by
        rw [power_labelTransferAt_apply]
        simp only [toldAt, cut, hz, implies_true, ite_true, c'])
      (fun z hz => (ite_ne_right_iff.1 (ite_ne_right_iff.1 hz).2).1) (w := ∑ v, b v)
      fun z hz => (sum_congr rfl fun v _ => (ite_ne_right_iff.1 (ite_ne_right_iff.1 hz).2).1 v).ge
    have h3 := F.res hres y
    have h4 : typeWt wt τ = ∑ v, b v := rfl
    rw [Fintype.card_fun, Fintype.card_fin, Nat.cast_pow, Real.log_pow] at h1
    simp only [zfun_val_eq_val_at] at h2 ⊢
    linarith
  · have hwt (v' : V) : ∑ i, wt v' (Function.update x v a v' i) = ∑ i, wt v' (x v' i) := by
      by_cases h : v' = v
      · subst h
        simp only [hS' v' hv]
      · rw [Function.update_of_ne h]
    have hpw (i : Fin n) : T (fun v' => Function.update x v a v' i) = T fun v' => x v' i := by
      rw [← hS v hv (fun v' => x v' i) (a i)]
      exact congrArg T (funext fun v' => Function.apply_update (fun v' (w : Fin n → X v') => w i) x v a v')
    simp only [cut, pw, hwt, hpw]

variable (F : Flat) (a : WeightedPlacedTensor) {M Q : Type} [Fintype M] [Fintype Q] [DecidableEq Q] (v₀ : a.V) (c : a.X v₀ → M)
  (q : Q → E2)

open Classical in
def toldOn (D : Finset Q) (z : ∀ v, (a.addLabelLegs v₀ c q).X v) : ℚ :=
  if ∀ p ∈ D, z (.inr p) = c (z (.inl v₀)) then a.T fun v => z (.inl v) else 0

def holders (S : Finset a.V) (D : Finset Q) : Finset (a.addLabelLegs v₀ c q).V := S.disjSum D

theorem tot_labelExtension_eq (z : ∀ v, (a.addLabelLegs v₀ c q).X v) : (a.addLabelLegs v₀ c q).tot z = a.tot fun v => z (.inl v) := by
  have : (a.addLabelLegs v₀ c q).tot z = ∑ v : a.V ⊕ Q, (a.addLabelLegs v₀ c q).wt v (z v) + a.w0 := rfl
  rw [this, Fintype.sum_sum_type]
  exact congrArg (· + a.w0) ((congrArg _ sum_const_zero).trans (add_zero _))

theorem toldOn_univ : toldOn a v₀ c q univ = (a.addLabelLegs v₀ c q).T := by
  classical
  funext z
  exact if_congr ⟨fun h p => h p (mem_univ p), fun h p _ => h p⟩ rfl rfl

open Classical in
theorem toldOn_insert (D : Finset Q) (p : Q) (z : ∀ v, (a.addLabelLegs v₀ c q).X v) : toldOn a v₀ c q (insert p D) z =
    if z (.inr p) = c (z (.inl v₀)) then toldOn a v₀ c q D z else 0 :=
  (if_congr (forall_mem_insert ..) rfl rfl).trans (ite_and ..)

theorem holders_insert (S : Finset a.V) (D : Finset Q) (p : Q) :
    holders a v₀ c q S (insert p D) = insert (.inr p) (holders a v₀ c q S D) := by
  ext (v | v)
  · exact inl_mem_disjSum.trans ⟨fun h => mem_insert_of_mem (inl_mem_disjSum.2 h),
      fun h => (mem_insert.1 h).elim (fun h => nomatch h) inl_mem_disjSum.1⟩
  · exact inr_mem_disjSum.trans (mem_insert.trans <| Iff.symm <| mem_insert.trans <|
      or_congr Sum.inr_injective.eq_iff inr_mem_disjSum)

theorem V1_holders_empty (S : Finset a.V) :
    (V1 fun v : holders a v₀ c q S ∅ => (a.addLabelLegs v₀ c q).y v) = V1 fun v : S => a.y v := by
  refine V1_congr_range _ _ (Set.Subset.antisymm ?_ ?_)
  · rintro _ ⟨⟨v | v, hv⟩, rfl⟩
    · exact ⟨⟨v, inl_mem_disjSum.1 hv⟩, rfl⟩
    · exact absurd (inr_mem_disjSum.1 hv) (notMem_empty v)
  · rintro _ ⟨v, rfl⟩
    exact ⟨⟨.inl v, inl_mem_disjSum.2 v.2⟩, rfl⟩

theorem V1_holders_univ (S : Finset a.V) :
    (V1 fun v : holders a v₀ c q S univ => (a.addLabelLegs v₀ c q).y v) = V1 (Sum.elim (fun v : S => a.y v) q) := by
  refine V1_congr_range _ _ (Set.Subset.antisymm ?_ ?_)
  · rintro _ ⟨⟨v | v, hv⟩, rfl⟩
    · exact ⟨.inl ⟨v, inl_mem_disjSum.1 hv⟩, rfl⟩
    · exact ⟨.inr v, rfl⟩
  · rintro _ ⟨v | v, rfl⟩
    · exact ⟨⟨.inl v, inl_mem_disjSum.2 v.2⟩, rfl⟩
    · exact ⟨⟨.inr v, inr_mem_disjSum.2 (mem_univ v)⟩, rfl⟩

theorem step_toldOn (D : Finset Q) (m₀ : ∀ p ∉ D, M) :
    a.Step ((a.addLabelLegs v₀ c q).withTensor (toldOn a v₀ c q D)) := by
  classical
  refine Step.of_rel ⟨a.V ⊕ Q, Sum.elim a.y q, .inl, id, fun _ => rfl, fun _ => rfl,
    Sum.rec (fun v x x' => x' (.inl v) = x v) fun p _ x' => ∀ hp : p ∉ D, x' (.inr p) = m₀ p hp, ?_⟩
    (fun x x' hx' hA => ?_) (fun x x₁ x₂ h₁ h₂ hA₁ hA₂ => ?_) fun x hx => ?_
  · rintro (v | p) x₁ x₂ x₁' x₂' h h'
    · exact congrArg₂ Eq (h' _ rfl) (h _ rfl)
    · exact congrArg (fun m : M => ∀ hp : p ∉ D, m = m₀ p hp) (h' _ rfl)
  · obtain rfl : (fun v => x' (.inl v)) = x := funext fun v => hA (.inl v)
    exact ⟨(ite_eq_left (ite_ne_right_iff.1 hx').1).symm, (tot_labelExtension_eq a v₀ c q x').ge⟩
  · funext o
    rcases o with v | p
    · exact (hA₁ (.inl v)).trans (hA₂ (.inl v)).symm
    · by_cases hp : p ∈ D
      · exact ((ite_ne_right_iff.1 h₁).1 p hp).trans <| Eq.trans
          (congrArg c ((hA₁ (.inl v₀)).trans (hA₂ (.inl v₀)).symm)) ((ite_ne_right_iff.1 h₂).1 p hp).symm
      · exact (hA₁ (.inr p) hp).trans (hA₂ (.inr p) hp).symm
  · refine ⟨Sum.rec x fun p => if hp : p ∈ D then c (x v₀) else m₀ p hp,
      ite_ne_right_iff.2 ⟨fun p hp => dite_eq_left hp, hx⟩, ?_⟩
    rintro (v | p)
    · exact rfl
    · exact fun hp => dite_eq_right hp

theorem toldOn_ne_zero (h0 : a.T ≠ 0) (D : Finset Q) : toldOn a v₀ c q D ≠ 0 :=
  let ⟨x, _⟩ := Function.ne_iff.1 h0
  Step.ne_zero (step_toldOn a v₀ c q D fun _ _ => c (x v₀)) h0

theorem step_labelTransfer : a.Step (a.addLabelLegs v₀ c q) := by
  have := step_toldOn a v₀ c q univ fun p hp => absurd (mem_univ p) hp
  rwa [toldOn_univ] at this

theorem step_toldOn_empty : ((a.addLabelLegs v₀ c q).withTensor (toldOn a v₀ c q ∅)).Step a :=
  Step.of_cases (a := (a.addLabelLegs v₀ c q).withTensor (toldOn a v₀ c q ∅)) Sum.inl (fun _ => rfl) (fun _ _ => True)
    (fun _ x => x) (fun _ _ => ite_eq_left (by simp)) (fun _ _ _ => trivial) fun z _ => (tot_labelExtension_eq a v₀ c q z).le

def weightedValueOn (D : Finset Q) : ℝ := ((a.addLabelLegs v₀ c q).withTensor (toldOn a v₀ c q D)).rv F

theorem valueOn_empty (h0 : a.T ≠ 0) : weightedValueOn F a v₀ c q ∅ = a.rv F :=
  let ⟨x, _⟩ := Function.ne_iff.1 h0
  le_antisymm (Step.rv_le_of_step F (step_toldOn_empty a v₀ c q) (toldOn_ne_zero a v₀ c q h0 ∅))
    (Step.rv_le_of_step F (step_toldOn a v₀ c q ∅ fun _ _ => c (x v₀)) h0)

theorem valueOn_univ_eq_value_labelTransfer : weightedValueOn F a v₀ c q univ = (a.addLabelLegs v₀ c q).rv F := by
  rw [weightedValueOn, toldOn_univ]
  rfl

variable (c : ∀ v, a.X v → M)

def label : ∀ v, (a.addLabelLegs v₀ (c v₀) q).X v → M := Sum.rec c fun _ m => m

theorem valueOn_insert_le (h0 : a.T ≠ 0) (S : Finset a.V) (hc : ∀ x, a.T x ≠ 0 → ∀ u ∈ S, ∀ v ∈ S, c u (x u) = c v (x v))
    (h₀ : v₀ ∈ S) (D : Finset Q) (p : Q) : weightedValueOn F a v₀ (c v₀) q (insert p D) ≤ weightedValueOn F a v₀ (c v₀) q D +
      ((V1 fun v : holders a v₀ (c v₀) q S (insert p D) => (a.addLabelLegs v₀ (c v₀) q).y v) -
        V1 fun v : holders a v₀ (c v₀) q S D => (a.addLabelLegs v₀ (c v₀) q).y v) * Real.log (Fintype.card M) := by
  classical
  have hv₀ : Sum.inl v₀ ∈ holders a v₀ (c v₀) q S D := inl_mem_disjSum.2 h₀
  have hlab (z) (hz : toldOn a v₀ (c v₀) q D z ≠ 0) :
      ∀ u ∈ holders a v₀ (c v₀) q S D, label a v₀ q c u (z u) = c v₀ (z (.inl v₀)) := by
    rintro (u | u) hu
    · exact hc _ (ite_ne_right_iff.1 hz).2 u (inl_mem_disjSum.1 hu) v₀ h₀
    · exact (ite_ne_right_iff.1 hz).1 u (inr_mem_disjSum.1 hu)
  have h1 := weightedValue_insert_label_le F.toPFun (toldOn_ne_zero a v₀ (c v₀) q h0 D) (a.addLabelLegs v₀ (c v₀) q).y (a.addLabelLegs v₀ (c v₀) q).wt
    _ ⟨_, hv₀⟩ (label a v₀ q c) (fun z hz u hu v hv => (hlab z hz u hu).trans (hlab z hz v hv).symm) (.inr p)
  have h2 := (toIntegralFunctional F.toPFun (a.addLabelLegs v₀ (c v₀) q).y).weightedValue_comap_le
    (T := toldAt (holders a v₀ (c v₀) q S D) (.inr p) (label a v₀ q c) (toldOn a v₀ (c v₀) q D))
    (fun v x => (x, label a v₀ q c v x)) (fun z => ?_) (toldOn_ne_zero a v₀ (c v₀) q h0 (insert p D))
    (ws := (a.addLabelLegs v₀ (c v₀) q).wt) (wt := fun v x => (a.addLabelLegs v₀ (c v₀) q).wt v x.1) fun _ _ => le_rfl
  · rw [g_eq_V1, g_eq_V1, ← holders_insert] at h1
    exact (add_le_add_left (h2.trans h1) a.w0).trans_eq (add_right_comm ..)
  · rw [toldOn_insert]
    by_cases hz : toldOn a v₀ (c v₀) q D z = 0
    · simp only [toldAt, hz, ite_self]
    · exact if_congr ⟨fun h u hu => (hlab z hz u hu).trans h.symm, fun h => (h _ hv₀).symm⟩ rfl rfl

theorem value_labelTransfer_le (h0 : a.T ≠ 0) (S : Finset a.V) (hc : ∀ x, a.T x ≠ 0 → ∀ u ∈ S, ∀ v ∈ S, c u (x u) = c v (x v))
    (h₀ : v₀ ∈ S) : (a.addLabelLegs v₀ (c v₀) q).rv F ≤ a.rv F +
      (V1 (Sum.elim (fun v : S => a.y v) q) - V1 fun v : S => a.y v) * Real.log (Fintype.card M) := by
  have key (D : Finset Q) : weightedValueOn F a v₀ (c v₀) q D ≤ a.rv F +
      ((V1 fun v : holders a v₀ (c v₀) q S D => (a.addLabelLegs v₀ (c v₀) q).y v) - V1 fun v : S => a.y v) *
        Real.log (Fintype.card M) := by
    induction D using Finset.induction_on with
    | empty => rw [valueOn_empty F a v₀ _ q h0, V1_holders_empty, sub_self, zero_mul, add_zero]
    | insert p D _ ih => linarith [valueOn_insert_le F a v₀ q c h0 S hc h₀ D p]
  simpa only [valueOn_univ_eq_value_labelTransfer, V1_holders_univ] using key univ

section
variable {Γ : Type} [Group Γ] [MulAction Γ M] [MulAction.IsPretransitive Γ M] (ρ : ∀ v, Γ →* Equiv.Perm (a.X v))
  (h0 : a.T ≠ 0) (hT : ∀ g x, a.T (fun v => ρ v g (x v)) = a.T x) (hw : ∀ v g x, a.wt v (ρ v g x) = a.wt v x)
  (hc : ∀ g x, c v₀ (ρ v₀ g x) = g • c v₀ x)
include h0 hT hw hc

theorem le_valueOn_insert (D : Finset Q) {p : Q} (hp : p ∉ D) : weightedValueOn F a v₀ (c v₀) q D +
    ((V1 fun v : holders a v₀ (c v₀) q univ (insert p D) => (a.addLabelLegs v₀ (c v₀) q).y v) -
      V1 fun v : holders a v₀ (c v₀) q univ D => (a.addLabelLegs v₀ (c v₀) q).y v) * Real.log (Fintype.card M) ≤
    weightedValueOn F a v₀ (c v₀) q (insert p D) := by
  classical
  have hoff : ∀ v ∉ holders a v₀ (c v₀) q univ D, ∃ p' ∉ D, v = .inr p' := by
    rintro (v | v) hv
    · exact absurd (inl_mem_disjSum.2 (mem_univ v)) hv
    · exact ⟨v, fun h => hv (inr_mem_disjSum.2 h), rfl⟩
  have hD := toldOn_ne_zero a v₀ (c v₀) q h0 D
  let ρ' : ∀ v, Γ →* Equiv.Perm ((a.addLabelLegs v₀ (c v₀) q).X v) := Sum.rec ρ fun _ => MulAction.toPermHom Γ M
  have h1 := add_le_weightedValue_labelTransferAt F ρ' hD (fun g z => ?_) (wt := (a.addLabelLegs v₀ (c v₀) q).wt)
    (Sum.rec hw fun _ _ _ => rfl) (holders a v₀ (c v₀) q univ D) (fun v hv z m => ?_) (fun v hv m => ?_)
    (inl_mem_disjSum.2 (mem_univ v₀)) (label a v₀ q c) hc (a.addLabelLegs v₀ (c v₀) q).y (.inr p)
  · have h2 := (toIntegralFunctional F.toPFun (a.addLabelLegs v₀ (c v₀) q).y).weightedValue_comap_le (X := fun v => (a.addLabelLegs v₀ (c v₀) q).X v × M)
      (S := toldAt {.inl v₀} (.inr p) (label a v₀ q c) (toldOn a v₀ (c v₀) q D))
      (T := toldOn a v₀ (c v₀) q (insert p D))
      (Sum.rec (fun _ x => x.1) fun p' x => if p' = p then x.2 else x.1) (fun z => ?_)
      ((res_toldAt (singleton_nonempty _) (fun x _ v hv v' hv' => by
        rw [mem_singleton.1 hv, mem_singleton.1 hv']) _).ne_zero hD)
      (ws := fun v x => (a.addLabelLegs v₀ (c v₀) q).wt v x.1) (wt := (a.addLabelLegs v₀ (c v₀) q).wt)
      (Sum.rec (fun _ _ => le_rfl) fun _ _ => le_rfl)
    · rw [← holders_insert] at h1
      exact (add_right_comm ..).trans_le (add_le_add_left (h1.trans h2) a.w0)
    · rw [toldOn_insert]
      refine if_congr ?_ (if_congr (forall₂_congr fun p' hp' => Eq.congr_left ?_) rfl rfl) rfl
      · exact (forall_congr' fun u => imp_congr_left mem_singleton).trans <| forall_eq.trans <|
          eq_comm.trans (Eq.congr_left (ite_eq_left rfl).symm)
      · exact (ite_eq_right (ne_of_mem_of_not_mem hp' hp)).symm
  · refine if_congr (forall₂_congr fun p' _ => ?_) (hT g _) rfl
    exact (Eq.congr_right (hc g _)).trans (smul_left_cancel_iff g)
  · obtain ⟨p', hp', rfl⟩ := hoff v hv
    refine if_congr (forall₂_congr fun p'' hp'' => Eq.congr ?_ ?_) (congrArg a.T (funext fun v => ?_)) rfl
    · exact Function.update_of_ne (Sum.inr_injective.ne (ne_of_mem_of_not_mem hp'' hp')) ..
    · exact congrArg _ (Function.update_of_ne Sum.inl_ne_inr ..)
    · exact Function.update_of_ne Sum.inl_ne_inr ..
  · obtain ⟨p', -, rfl⟩ := hoff v hv
    rfl

theorem le_value_labelTransfer : a.rv F + (V1 (Sum.elim a.y q) - V1 a.y) * Real.log (Fintype.card M) ≤
    (a.addLabelLegs v₀ (c v₀) q).rv F := by
  have e₀ : (V1 fun v : (univ : Finset a.V) => a.y v) = V1 a.y :=
    V1_congr_range _ _ (by ext; simp)
  have e₁ : V1 (Sum.elim (fun v : (univ : Finset a.V) => a.y v) q) = V1 (Sum.elim a.y q) :=
    V1_congr_range _ _ (by ext; simp)
  have key (D : Finset Q) : a.rv F +
      ((V1 fun v : holders a v₀ (c v₀) q univ D => (a.addLabelLegs v₀ (c v₀) q).y v) - V1 a.y) *
        Real.log (Fintype.card M) ≤ weightedValueOn F a v₀ (c v₀) q D := by
    induction D using Finset.induction_on with
    | empty => rw [valueOn_empty F a v₀ _ q h0, V1_holders_empty, e₀, sub_self, zero_mul, add_zero]
    | insert p D hp ih => linarith [le_valueOn_insert F a v₀ q c ρ h0 hT hw hc D hp]
  simpa only [valueOn_univ_eq_value_labelTransfer, V1_holders_univ, e₁] using key univ
end

end AbcFoundations.Tiling.WeightedValue
