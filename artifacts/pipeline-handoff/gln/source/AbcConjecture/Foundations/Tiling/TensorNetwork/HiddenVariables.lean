module

public import AbcConjecture.Foundations.Tiling.Plane

@[expose] public section

open Finset
noncomputable section
namespace AbcFoundations.Tiling.NetworkSteps

open Classical in
def ind (p : Prop) : ℚ := if p then 1 else 0

section ind
variable {p q : Prop}

theorem ind_pos (h : p) : ind p = 1 := ite_eq_left h
theorem ind_neg (h : ¬p) : ind p = 0 := ite_eq_right h
@[simp] theorem ind_true : ind True = 1 := ind_pos trivial
@[simp] theorem ind_false : ind False = 0 := ind_neg id
theorem ind_congr (h : p ↔ q) : ind p = ind q := by rw [propext h]
theorem ind_eq_ite [Decidable p] : ind p = if p then 1 else 0 := by
  split_ifs with h
  exacts [ind_pos h, ind_neg h]
theorem of_ind_ne_zero (h : ind p ≠ 0) : p := by_contra fun hp => h (ind_neg hp)

theorem ind_and : ind (p ∧ q) = ind p * ind q := by
  by_cases hp : p <;> by_cases hq : q <;> simp [hp, hq]

theorem prod_ind {ι : Type} [Fintype ι] (r : ι → Prop) : ∏ i, ind (r i) = ind (∀ i, r i) := by
  by_cases h : ∀ i, r i
  · rw [ind_pos h, prod_eq_one fun i _ => ind_pos (h i)]
  · obtain ⟨i, hi⟩ := not_forall.1 h
    rw [ind_neg h, prod_eq_zero (mem_univ i) (ind_neg hi)]

theorem sum_ind_mul {ι : Type} [Fintype ι] (a : ι) (g : ι → ℚ) : ∑ i, ind (i = a) * g i = g a := by
  rw [Fintype.sum_eq_single a fun i hi => by rw [ind_neg hi, zero_mul], ind_pos rfl, one_mul]

theorem sum_ind_mul' {ι : Type} [Fintype ι] (a : ι) (g : ι → ℚ) : ∑ i, ind (a = i) * g i = g a := by
  simp only [eq_comm (a := a), sum_ind_mul]

end ind

variable {P H H' Y Y' Y'' : Type} {X X' : P → Type} [Fintype P] [DecidableEq P] [Fintype H] [Fintype H']

def hs (c : H → ℚ) (f : ∀ p, H → X p → ℚ) (x : ∀ p, X p) : ℚ := ∑ h, c h * ∏ p, f p h (x p)

omit [Fintype H] in
def Loc [Fintype Y] (S : H → Prop) (f' : H → Y' → ℚ) (f : H → Y → ℚ) : Prop :=
  ∃ L : Y' → Y → ℚ, ∀ h, S h → ∀ y', f' h y' = ∑ y, L y' y * f h y

section loc
omit [Fintype H]
variable [Fintype Y] {S : H → Prop} {f' : H → Y' → ℚ} {f : H → Y → ℚ}

theorem Loc.sum {τ : Type} [Fintype τ] (a : Y' → τ → ℚ) (r : Y' → τ → Y)
    (h : ∀ h, S h → ∀ y', f' h y' = ∑ i, a y' i * f h (r y' i)) : Loc S f' f := by
  refine ⟨fun y' y => ∑ i, ind (y = r y' i) * a y' i, fun k hk y' => ?_⟩
  simp only [h k hk, sum_mul, mul_assoc]
  rw [sum_comm]
  exact sum_congr rfl fun i _ => (sum_ind_mul (r y' i) fun y => a y' i * f k y).symm

theorem Loc.subst (a : Y' → ℚ) (r : Y' → Y) (h : ∀ h, S h → ∀ y', f' h y' = a y' * f h (r y')) : Loc S f' f :=
  Loc.sum (τ := Unit) (fun y' _ => a y') (fun y' _ => r y') fun k hk y' => by simp [h k hk]

theorem Loc.subst' (r : Y' → Y) (h : ∀ h, S h → ∀ y', f' h y' = f h (r y')) : Loc S f' f :=
  Loc.subst (fun _ => 1) r fun k hk y' => by rw [h k hk, one_mul]

theorem Loc.known {Φ : Type} [Fintype Φ] (φ : H → Φ) (σ : Φ → Y) (G : Y' → Φ → ℚ)
    (hf : ∀ h, S h → ∀ k, f h (σ k) = ind (k = φ h)) (hf' : ∀ h, S h → ∀ y', f' h y' = G y' (φ h)) : Loc S f' f :=
  Loc.sum G (fun _ => σ) fun h hh y' => by
    simp only [hf h hh, hf' h hh, mul_comm (G y' _), sum_ind_mul]

theorem Loc.ofRel {R : Y → Y → Prop} (hR : Equivalence R) (φ : H → Y) (G : Y → Y' → ℚ)
    (hG : ∀ a b, R a b → G a = G b) (hf : ∀ h, S h → ∀ y, f h y = ind (R y (φ h)))
    (hf' : ∀ h, S h → ∀ y', f' h y' = G (φ h) y') : Loc S f' f := by
  let rep : Y → Y := fun y => (Quotient.mk ⟨R, hR⟩ y).out
  have hrep : ∀ y, R (rep y) y := fun y => Quotient.mk_out (s := ⟨R, hR⟩) y
  have hcongr : ∀ a b, R a b → rep a = rep b := fun a b h => congrArg Quotient.out (Quotient.sound (s := ⟨R, hR⟩) h)
  refine ⟨fun y' y => G y y' * ind (y = rep y), fun h hh y' => ?_⟩
  rw [hf' h hh, ← hG _ _ (hrep (φ h)), ← sum_ind_mul (rep (φ h)) fun y => G y y']
  refine sum_congr rfl fun y _ => ?_
  rw [hf h hh, mul_assoc, ← ind_and, mul_comm]
  congr 1
  refine ind_congr ⟨fun e => ?_, fun ⟨e, r⟩ => e.trans (hcongr _ _ r)⟩
  rw [e]
  exact ⟨(hcongr _ _ (hrep _)).symm, hrep _⟩

end loc

theorem res_hs [∀ p, Fintype (X p)] {c' : H' → ℚ} {f' : ∀ p, H' → X' p → ℚ} {c : H → ℚ} {f : ∀ p, H → X p → ℚ}
    (e : H' ≃ H) (hc : ∀ h, c' h = c (e h)) (hf : ∀ p, Loc (fun h => c' h ≠ 0) (f' p) fun h => f p (e h)) :
    Res (hs c' f') (hs c f) := by
  choose L hL using hf
  refine ⟨L, fun x => ?_⟩
  simp only [tensorImage, hs, mul_sum]
  rw [sum_comm, ← e.sum_comp]
  refine sum_congr rfl fun h _ => ?_
  rw [← hc]
  by_cases h0 : c' h = 0
  · simp [h0]
  simp only [hL _ h h0]
  rw [prod_univ_sum, Fintype.piFinset_univ, mul_sum]
  exact sum_congr rfl fun y _ => by rw [prod_mul_distrib]; ring

omit [DecidableEq P] in
theorem kronecker_hiddenSum (c : H → ℚ) (f : ∀ p, H → X p → ℚ) (c' : H' → ℚ) (f' : ∀ p, H' → X' p → ℚ) :
    kr (hs c f) (hs c' f') =
      hs (fun h : H × H' => c h.1 * c' h.2) fun p h x => f p h.1 x.1 * f' p h.2 x.2 := by
  funext x
  simp only [kr, hs, Fintype.sum_prod_type, sum_mul_sum, prod_mul_distrib]
  exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring

omit [DecidableEq P] in
theorem kroneckerPi_hiddenSum {ι : Type} [Fintype ι] [DecidableEq ι] {H : ι → Type} [∀ i, Fintype (H i)] {X : ι → P → Type}
    (f : ∀ i p, H i → X i p → ℚ) :
    tensorProdFamily (fun i => hs (fun _ => 1) (f i)) =
      hs (fun _ : ∀ i, H i => 1) fun p h (x : ∀ i, X i p) => ∏ i, f i p (h i) (x i) := by
  funext x
  simp only [tensorProdFamily, hs, one_mul]
  rw [prod_univ_sum, Fintype.piFinset_univ]
  exact sum_congr rfl fun _ _ => prod_comm

omit [Fintype P] in
theorem g_eq_halfPerimeter_image (F : Flat) (y : P → E2) (S : Finset P) : F.g (fun v : S => y v) = HalfPerimeter (y '' S) := by
  rcases S.eq_empty_or_nonempty with rfl | hS
  · have h0 : HalfPerimeter ∅ = 0 := le_antisymm (firstIntrinsicVolume_singleton 0 ▸ firstIntrinsicVolume_mono (Set.empty_subset _) Bornology.isBounded_singleton)
      (firstIntrinsicVolume_nonneg Bornology.isBounded_empty)
    rw [PFun.g, F.onePlace _ _ fun u => absurd u.2 (notMem_empty _)]
    simp [h0]
  · have := hS.to_subtype
    rw [F.g_eq_V1, V1_eq_halfPerimeter, Set.image_eq_range]
    rfl

def label (A : Type) [Fintype A] (S : Finset P) : (P → A) → ℚ :=
  hs (fun _ : A => 1) fun p l x => ind (p ∈ S → x = l)

omit [DecidableEq P] in
theorem label_eq {A : Type} [Fintype A] [DecidableEq A] [Nonempty A] (S : Finset P) :
    ∃ c : ℚ, c ≠ 0 ∧ label A S = c • unitOn S := by
  rcases S.eq_empty_or_nonempty with rfl | ⟨u, hu⟩
  · exact ⟨Fintype.card A, by simp, funext fun x => by simp [label, hs, unitOn]⟩
  refine ⟨1, one_ne_zero, funext fun x => ?_⟩
  simp only [label, hs, one_mul, prod_ind, one_smul, unitOn, ← ind_eq_ite]
  rw [Fintype.sum_eq_single (x u) fun l hl => ind_neg fun h => hl (h u hu).symm]
  exact ind_congr ⟨fun h a ha b hb => (h a ha).trans (h b hb).symm, fun h p hp => h p hp u hu⟩

theorem label_ne_zero {A : Type} [Fintype A] [Nonempty A] (S : Finset P) : label A S ≠ 0 := by
  classical
  obtain ⟨c, hc, h⟩ := label_eq (A := A) S
  rw [h]
  exact smul_ne_zero hc (unitOn_ne_zero S)

theorem val_label (F : Flat) {A : Type} [Fintype A] [Nonempty A] (S : Finset P) (y : P → E2) :
    F.val (at' (label A S) y) = HalfPerimeter (y '' S) * Real.log (Fintype.card A) := by
  classical
  obtain ⟨c, hc, h⟩ := label_eq (A := A) S
  rw [h, F.smul hc, F.unitOn_eq, g_eq_halfPerimeter_image]

omit [Fintype P] [DecidableEq P] in
def Sees {N : Type} {L : N → Type} (S : N → Finset P) (p : P) (x l : ∀ n, L n) : Prop := ∀ n, p ∈ S n → x n = l n

omit [Fintype P] [DecidableEq P] in
theorem sees_equivalence {N : Type} {L : N → Type} (S : N → Finset P) (p : P) :
    Equivalence (Sees (L := L) S p) :=
  ⟨fun _ _ _ => rfl, fun h n m => (h n m).symm, fun h k n m => (h n m).trans (k n m)⟩

theorem equivalence_prod {R : Y → Y → Prop} {R' : Y' → Y' → Prop} (h : Equivalence R) (h' : Equivalence R') :
    Equivalence fun a b : Y × Y' => R a.1 b.1 ∧ R' a.2 b.2 :=
  ⟨fun _ => ⟨h.refl _, h'.refl _⟩, fun k => ⟨h.symm k.1, h'.symm k.2⟩,
    fun k l => ⟨h.trans k.1 l.1, h'.trans k.2 l.2⟩⟩

section net
variable {N : Type} [Fintype N] [DecidableEq N] (L : N → Type) [∀ n, Fintype (L n)] (S : N → Finset P)

def net : (P → ∀ n, L n) → ℚ := hs (fun _ : ∀ n, L n => 1) fun p l x => ind (Sees S p x l)

omit [DecidableEq P] in
theorem net_eq : net L S = tensorProdFamily (X := fun n (_ : P) => L n) fun n => label (L n) (S n) := by
  simp only [label, kroneckerPi_hiddenSum, prod_ind, net, Sees]

variable [∀ n, Nonempty (L n)]

theorem net_ne_zero : net L S ≠ 0 := net_eq L S ▸ kroneckerPi_ne_zero fun n => label_ne_zero (S n)

theorem val_net (F : Flat) (y : P → E2) :
    F.val (at' (net L S) y) = ∑ n, HalfPerimeter (y '' S n) * Real.log (Fintype.card (L n)) := by
  rw [net_eq, F.val_kroneckerPi _ fun n => label_ne_zero (S n)]
  simp only [val_label]

end net

end AbcFoundations.Tiling.NetworkSteps
