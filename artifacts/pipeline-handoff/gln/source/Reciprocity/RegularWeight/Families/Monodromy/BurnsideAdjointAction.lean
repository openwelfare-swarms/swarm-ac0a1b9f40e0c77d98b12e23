import Reciprocity.RegularWeight.Families.Monodromy.Statement
import Functoriality.SmallRank.GaloisRepresentations.AutomorphyLifting.AuxiliaryPrimeChoice
section

open scoped Matrix

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage
namespace TraceZeroBurnside
open AdjointIrreducibility

theorem span_top {K V : Type} [Field K] [IsAlgClosed K] [AddCommGroup V] [Module K V]
    [FiniteDimensional K V] [Nontrivial V] (P : Submonoid (Module.End K V))
    (hP : ∀ W : Submodule K V, (∀ f ∈ P, ∀ v ∈ W, f v ∈ W) → W = ⊥ ∨ W = ⊤) :
    Submodule.span K (P : Set (Module.End K V)) = ⊤ := by
  let S : Subalgebra K (Module.End K V) := Algebra.adjoin K (P : Set (Module.End K V))
  have hS : ∀ f ∈ P, f ∈ S := fun f hf => Algebra.subset_adjoin hf
  have : IsSimpleModule S V := by
    refine (isSimpleModule_iff _ _).2 ⟨fun W => ?_⟩
    rcases hP (W.restrictScalars K) (fun f hf v hv => W.smul_mem ⟨f, hS f hf⟩ hv) with h1 | h1
    · left; simpa using h1
    · right; simpa using h1
  have : Module.Finite (Module.End S V) V := Module.Finite.of_restrictScalars_finite K _ _
  have schur : ∀ c : Module.End S V, ∃ a : K, ∀ v, c v = a • v := fun c => by
    obtain ⟨a, ha⟩ := Module.End.exists_eigenvalue (c.restrictScalars K)
    refine ⟨a, fun v => ?_⟩
    let E : Submodule K V := LinearMap.ker (c.restrictScalars K - a • LinearMap.id)
    have hE : E ≠ ⊥ := by
      obtain ⟨w, hw⟩ := ha.exists_hasEigenvector
      intro h0
      have : w ∈ E := by
        simp only [E, LinearMap.mem_ker, LinearMap.sub_apply, LinearMap.smul_apply, LinearMap.id_apply]
        rw [hw.apply_eq_smul, sub_self]
      rw [h0] at this
      exact hw.2 ((Submodule.mem_bot K).1 this)
    have inv : ∀ f ∈ P, ∀ u ∈ E, f u ∈ E := fun f hf u hu => by
      simp only [E, LinearMap.mem_ker, LinearMap.sub_apply, LinearMap.smul_apply,
        LinearMap.id_apply, LinearMap.coe_restrictScalars] at hu ⊢
      have h1 : c (f u) = f (c u) := c.map_smul ⟨f, hS f hf⟩ u
      rw [h1, sub_eq_zero.1 hu, f.map_smul, sub_self]
    rcases hP E inv with h | h
    · exact absurd h hE
    · have : v ∈ E := h ▸ Submodule.mem_top
      simp only [E, LinearMap.mem_ker, LinearMap.sub_apply, LinearMap.smul_apply,
        LinearMap.id_apply, LinearMap.coe_restrictScalars] at this
      exact sub_eq_zero.1 this
  have key : ∀ f : Module.End K V, f ∈ S := fun f => by
    obtain ⟨s, hs⟩ := Module.Finite.toModuleEnd_moduleEnd_surjective (R := S) (M := V)
      { toFun := f, map_add' := f.map_add, map_smul' := fun c v => by
          obtain ⟨a, ha⟩ := schur c
          simp [ha] }
    have : f = s := LinearMap.ext fun v => (LinearMap.congr_fun hs v).symm
    exact this ▸ s.2
  refine eq_top_iff.2 fun f _ => ?_
  have h1 := key f
  have h2 := congrArg (fun A : Subalgebra K (Module.End K V) => f ∈ Subalgebra.toSubmodule A)
    (rfl : S = Algebra.adjoin K (P : Set (Module.End K V)))
  rw [← SetLike.mem_coe] at h1
  have h3 : f ∈ Subalgebra.toSubmodule S := h1
  rw [Algebra.adjoin_eq_span, Submonoid.closure_eq] at h3
  exact h3

abbrev slMat (K : Type) [Field K] (n : ℕ) : Submodule K (Matrix (Fin n) (Fin n) K) :=
  LinearMap.ker (Matrix.traceLinearMap (Fin n) K K)

lemma mem_slMat {K : Type} [Field K] {n : ℕ} {X : Matrix (Fin n) (Fin n) K} : X ∈ slMat K n ↔ X.trace = 0 := by
  simp [slMat]

lemma trace_conj {K : Type} [Field K] {n : ℕ} (A : GL (Fin n) K) (X : Matrix (Fin n) (Fin n) K) :
    (A.val * X * A⁻¹.val).trace = X.trace := by
  rw [Matrix.trace_mul_comm, ← mul_assoc]; simp

def conjLinearMap {K : Type} [Field K] {n : ℕ} (A : GL (Fin n) K) :
    Matrix (Fin n) (Fin n) K →ₗ[K] Matrix (Fin n) (Fin n) K where
  toFun X := A.val * X * A⁻¹.val
  map_add' X Y := by simp [mul_add, add_mul]
  map_smul' c X := by simp

def adjointTraceZero₃ {K : Type} [Field K] {n : ℕ} (A : GL (Fin n) K) : Module.End K (slMat K n) :=
  (conjLinearMap A).restrict (fun X hX => by
    rw [mem_slMat] at hX ⊢; show (A.val * X * A⁻¹.val).trace = 0; rw [trace_conj]; exact hX)

lemma adjointTraceZero_val {K : Type} [Field K] {n : ℕ} (A : GL (Fin n) K) (X : slMat K n) :
    (adjointTraceZero₃ A X).val = A.val * X.val * A⁻¹.val := rfl

def adjHom {K : Type} [Field K] {n : ℕ} {Γ : Type} [Group Γ] (σ : Γ →* GL (Fin n) K) :
    Γ →* Module.End K (slMat K n) where
  toFun g := adjointTraceZero₃ (σ g)
  map_one' := by ext X : 1; apply Subtype.ext; simp [adjointTraceZero_val]
  map_mul' a b := by ext X : 1; apply Subtype.ext; simp [adjointTraceZero_val, mul_assoc]

lemma fin_span {K M Γ : Type} [Field K] [AddCommGroup M] [Module K M] [FiniteDimensional K M]
    (φ : Γ → M) (H : Set Γ) (h : Submodule.span K (φ '' H) = ⊤) :
    ∃ T : Finset Γ, (↑T ⊆ H) ∧ Submodule.span K (φ '' ↑T) = ⊤ := by
  classical
  obtain ⟨b, hb, hsp, hli⟩ := exists_linearIndependent K (φ '' H)
  have hf : b.Finite := hli.setFinite
  obtain ⟨T, hT, he⟩ := (Finset.subset_set_image_iff (t := hf.toFinset) (f := φ) (s := H)).1
    (by simpa using hb)
  refine ⟨T, hT, ?_⟩
  have : φ '' ↑T = b := by rw [← Finset.coe_image, he, Set.Finite.coe_toFinset]
  rw [this, hsp, h]

theorem burnside_adjoint_traceZero : AdjointBurnside := by
  intro K _ _ n Γ _ σ H hirr
  classical
  by_cases hV : Nontrivial (slMat K n)
  swap
  · rw [not_nontrivial_iff_subsingleton] at hV
    refine ⟨∅, by simp, fun L hL => ⟨0, fun X hX => ?_⟩⟩
    have h1 : (⟨L X, mem_slMat.2 (hL X hX)⟩ : slMat K n) = 0 := Subsingleton.elim _ _
    simpa using congrArg Subtype.val h1
  let P : Submonoid (Module.End K (slMat K n)) := H.toSubmonoid.map (adjHom σ)
  have hP : ∀ W : Submodule K (slMat K n), (∀ f ∈ P, ∀ v ∈ W, f v ∈ W) → W = ⊥ ∨ W = ⊤ := by
    intro W hW
    rcases hirr (W.map (slMat K n).subtype) (fun X hX => by
        obtain ⟨x, -, rfl⟩ := hX; exact mem_slMat.1 x.2)
      (fun A hA X hX => by
        obtain ⟨g, hg, rfl⟩ := hA
        obtain ⟨x, hx, rfl⟩ := hX
        refine ⟨adjHom σ g x, hW _ ⟨g, hg, rfl⟩ x hx, ?_⟩
        simp [adjHom, adjointTraceZero_val, Matrix.coe_units_inv]) with h | h
    · left
      refine (Submodule.eq_bot_iff _).2 fun x hx => ?_
      have : x.val ∈ W.map (slMat K n).subtype := ⟨x, hx, rfl⟩
      rw [h] at this
      exact Subtype.ext (by simpa using this)
    · right
      refine eq_top_iff.2 fun x _ => ?_
      obtain ⟨y, hy, e⟩ := h x.val (mem_slMat.1 x.2)
      exact (Subtype.ext e : y = x) ▸ hy
  have hsp := span_top P hP
  have hsp' : Submodule.span K ((adjHom σ) '' (H : Set Γ)) = ⊤ := by
    simpa [P, Submonoid.coe_map] using hsp
  obtain ⟨T, hT, hTs⟩ := fin_span (adjHom σ) (H : Set Γ) hsp'
  refine ⟨T, fun t ht => hT ht, fun L hL => ?_⟩
  let Lr : Module.End K (slMat K n) := L.restrict (fun X hX => mem_slMat.2 (hL X (mem_slMat.1 hX)))
  have hm : Lr ∈ Submodule.span K ((adjHom σ) '' ↑T) := hTs ▸ Submodule.mem_top
  obtain ⟨l, hl, e⟩ := (Finsupp.mem_span_image_iff_linearCombination K).1 hm
  refine ⟨l, fun X hX => ?_⟩
  have h2 : L X = ((Finsupp.linearCombination K (adjHom σ) l) ⟨X, mem_slMat.2 hX⟩).val := by rw [e]; rfl
  have hs : l.support ⊆ T := by exact_mod_cast (Finsupp.mem_supported K l).1 hl
  rw [h2, Finsupp.linearCombination_apply, Finsupp.sum_of_support_subset l hs _ (by simp)]
  simp [adjHom, adjointTraceZero_val, Matrix.coe_units_inv, LinearMap.sum_apply]

end TraceZeroBurnside
end DeRhamReciprocity.MonodromyResidualImage
end
end
section

open scoped Matrix

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage
namespace PadicPerturbation
open AutomorphyLiftingStatement

variable {p : ℕ} [Fact p.Prime]

lemma norm_p_lt : ‖(p : Ql p)‖ < 1 := by
  have : (p : Ql p) = ((p : ℚ_[p]) : Ql p) := by simp
  rw [this, PadicAlgCl.norm_extends]; exact Padic.norm_p_lt_one

lemma p_ne : (p : Ql p) ≠ 0 := by
  have : (p : Ql p) = ((p : ℚ_[p]) : Ql p) := by simp
  rw [this, ← norm_ne_zero_iff, PadicAlgCl.norm_extends, Padic.norm_p]
  exact inv_ne_zero (by exact_mod_cast (Fact.out : p.Prime).ne_zero)

lemma bound {ι : Type} (s : Finset ι) (f : ι → Ql p) : ∃ m : ℕ, ∀ i ∈ s, (p : Ql p) ^ m * f i ∈ Ol p := by
  set M : ℝ := ∑ i ∈ s, ‖f i‖ + 1
  have hM : 0 < M := by positivity
  have hp0 : 0 ≤ ‖(p : Ql p)‖ := norm_nonneg _
  obtain ⟨m, hm⟩ := exists_pow_lt_of_lt_one (inv_pos.2 hM) (norm_p_lt (p := p))
  refine ⟨m, fun i hi => mem_padicClosureIntegers_iff_norm_le_one₂.2 ?_⟩
  have h1 : ‖f i‖ ≤ M := by
    have := Finset.single_le_sum (f := fun j => ‖f j‖) (fun j _ => norm_nonneg _) hi
    simp only [M]; linarith
  rw [norm_mul, norm_pow]
  calc ‖(p : Ql p)‖ ^ m * ‖f i‖ ≤ M⁻¹ * M := by
        apply mul_le_mul hm.le h1 (norm_nonneg _) (inv_pos.2 hM).le
    _ = 1 := inv_mul_cancel₀ hM.ne'

lemma prim {n : ℕ} (W : Submodule (Ql p) (Matrix (Fin n) (Fin n) (Ql p))) (hW : W ≠ ⊥) :
    ∃ (w : Matrix (Fin n) (Fin n) (Ol p)) (a b : Fin n), w a b = 1 ∧
      (algebraMap (Ol p) (Ql p)).mapMatrix w ∈ W := by
  obtain ⟨x, hx, hx0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hW
  obtain ⟨⟨a0, b0⟩, hne⟩ : ∃ ij : Fin n × Fin n, x ij.1 ij.2 ≠ 0 := by
    by_contra! h; exact hx0 (Matrix.ext fun i j => h (i, j))
  obtain ⟨⟨a, b⟩, -, hmax⟩ := Finset.exists_max_image (Finset.univ : Finset (Fin n × Fin n))
    (fun ij => ‖x ij.1 ij.2‖) ⟨(a0, b0), Finset.mem_univ _⟩
  have hab : x a b ≠ 0 := by
    intro h0
    have := hmax (a0, b0) (Finset.mem_univ _)
    simp only [h0, norm_zero] at this
    exact hne (norm_le_zero_iff.1 this)
  have hint : ∀ i j, (x a b)⁻¹ * x i j ∈ Ol p := fun i j => mem_padicClosureIntegers_iff_norm_le_one₂.2 (by
    rw [norm_mul, norm_inv]
    have := hmax (i, j) (Finset.mem_univ _)
    have h2 : 0 < ‖x a b‖ := norm_pos_iff.2 hab
    rw [inv_mul_le_iff₀ h2, mul_one]; exact this)
  refine ⟨fun i j => ⟨_, hint i j⟩, a, b, ?_, ?_⟩
  · apply Subtype.ext; simp [hab]
  · have : (algebraMap (Ol p) (Ql p)).mapMatrix (fun i j => (⟨_, hint i j⟩ : Ol p)) = (x a b)⁻¹ • x := by
      ext i j; simp only [Matrix.smul_apply, smul_eq_mul]; rfl
    rw [this]; exact W.smul_mem _ hx

def traceZeroGenerator {R : Type} [CommRing R] {n : ℕ} (a i j : Fin n) : Matrix (Fin n) (Fin n) R :=
  Matrix.single i j 1 - if i = j then Matrix.single a a 1 else 0

lemma trace_traceZeroGenerator {R : Type} [CommRing R] {n : ℕ} (a i j : Fin n) : (traceZeroGenerator (R := R) a i j).trace = 0 := by
  by_cases h : i = j
  · subst h; simp [traceZeroGenerator]
  · simp [traceZeroGenerator, h, Matrix.trace_single_eq_of_ne _ _ _ h]

lemma sum_smul_traceZeroGenerator {R : Type} [CommRing R] {n : ℕ} (a : Fin n) (Z : Matrix (Fin n) (Fin n) R)
    (hZ : Z.trace = 0) : ∑ i, ∑ j, Z i j • traceZeroGenerator a i j = Z := by
  have h2 : ∑ i, ∑ j, Z i j • (if i = j then Matrix.single a a (1 : R) else 0) = 0 := by
    simp only [smul_ite, smul_zero, Finset.sum_ite_eq, Finset.mem_univ, if_true]
    rw [← Finset.sum_smul, show ∑ i, Z i i = Z.trace from rfl, hZ, zero_smul]
  simp only [traceZeroGenerator, smul_sub, Finset.sum_sub_distrib, h2, sub_zero]
  conv_rhs => rw [Matrix.matrix_eq_sum_single Z]
  simp [Matrix.smul_single]

lemma pert {R : Type} [CommRing R] {n : ℕ} (A B : GL (Fin n) R) (q : R) (D w : Matrix (Fin n) (Fin n) R)
    (hD : A.val - B.val = q • D) :
    A.val * w * A⁻¹.val - B.val * w * B⁻¹.val =
      q • (D * w * A⁻¹.val - B.val * w * (A⁻¹.val * D * B⁻¹.val)) := by
  have hA : A.val = B.val + q • D := by rw [← hD]; abel
  have e1 : A⁻¹.val * (A.val - B.val) * B⁻¹.val = B⁻¹.val - A⁻¹.val := by
    simp [mul_sub, sub_mul, mul_assoc]
  have hB : B⁻¹.val = A⁻¹.val + q • (A⁻¹.val * D * B⁻¹.val) := by
    rw [← sub_eq_iff_eq_add', ← e1, hD]
    simp
  calc A.val * w * A⁻¹.val - B.val * w * B⁻¹.val
      = (B.val + q • D) * w * A⁻¹.val - B.val * w * (A⁻¹.val + q • (A⁻¹.val * D * B⁻¹.val)) := by
        rw [← hA, ← hB]
    _ = _ := by
        simp only [add_mul, mul_add, Matrix.smul_mul, Matrix.mul_smul, smul_sub]
        abel

end PadicPerturbation
end DeRhamReciprocity.MonodromyResidualImage
end
end
section

open scoped Matrix

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage
namespace IntegralMatrixMap
open AutomorphyLiftingStatement PadicPerturbation

variable {p : ℕ} [Fact p.Prime] {n : ℕ}

abbrev intMap (p n : ℕ) [Fact p.Prime] : Matrix (Fin n) (Fin n) (Ol p) →+* Matrix (Fin n) (Fin n) (Ql p) :=
  (algebraMap (Ol p) (Ql p)).mapMatrix

lemma iM_smul (x : Ol p) (M : Matrix (Fin n) (Fin n) (Ol p)) : intMap p n (x • M) = (x : Ql p) • intMap p n M := by
  ext i j; simp

lemma gn_val_eq_intMap (Y : GL (Fin n) (Ol p)) : (DworkFamily.gn Y).val = intMap p n Y.val := rfl

lemma gn_inv_val_eq_intMap (Y : GL (Fin n) (Ol p)) : (DworkFamily.gn Y)⁻¹.val = intMap p n Y⁻¹.val := by
  rw [← map_inv]; rfl

lemma inv_gn_val_eq_intMap (Y : GL (Fin n) (Ol p)) : (DworkFamily.gn Y).val⁻¹ = intMap p n Y⁻¹.val := by
  rw [← Matrix.coe_units_inv, gn_inv_val_eq_intMap]

lemma trace_iM (M : Matrix (Fin n) (Fin n) (Ol p)) : (intMap p n M).trace = (M.trace : Ql p) := by
  simp [Matrix.trace]

lemma p_max : (p : Ol p) ∈ IsLocalRing.maximalIdeal (Ol p) := by
  rw [← IsLocalRing.residue_eq_zero_iff]
  exact res_zero (by simpa using norm_p_lt (p := p))

lemma p_ne' : (p : Ol p) ≠ 0 := fun h => p_ne (p := p) (by simpa using congrArg Subtype.val h)

def entryL (a b : Fin n) (M : Matrix (Fin n) (Fin n) (Ql p)) :
    Matrix (Fin n) (Fin n) (Ql p) →ₗ[Ql p] Matrix (Fin n) (Fin n) (Ql p) where
  toFun X := X a b • M
  map_add' X Y := by simp [add_smul]
  map_smul' c X := by simp [smul_smul]

def Spans {Γ : Type} (ρ : Γ → GL (Fin n) (Ol p)) (T : Finset Γ) : Prop :=
  ∀ L : Matrix (Fin n) (Fin n) (Ql p) →ₗ[Ql p] Matrix (Fin n) (Fin n) (Ql p),
    (∀ X, X.trace = 0 → (L X).trace = 0) → ∃ c : Γ → Ql p, ∀ X, X.trace = 0 →
      L X = ∑ t ∈ T, c t • ((DworkFamily.gn (ρ t)).val * X * (DworkFamily.gn (ρ t)).val⁻¹)

lemma all_of_int (W : Submodule (Ql p) (Matrix (Fin n) (Fin n) (Ql p)))
    (h : ∀ Z : Matrix (Fin n) (Fin n) (Ol p), Z.trace = 0 → intMap p n Z ∈ W) :
    ∀ X, X.trace = 0 → X ∈ W := by
  intro X hX
  obtain ⟨m, hm⟩ := bound (Finset.univ : Finset (Fin n × Fin n)) (fun ij => X ij.1 ij.2)
  let Z : Matrix (Fin n) (Fin n) (Ol p) := fun i j => ⟨_, hm (i, j) (Finset.mem_univ _)⟩
  have hZ : intMap p n Z = ((p : Ql p) ^ m) • X := by ext i j; rfl
  have hZt : Z.trace = 0 := by
    apply Subtype.ext
    have := trace_iM Z
    rw [hZ, Matrix.trace_smul, hX, smul_zero] at this
    simpa using this.symm
  have h1 := W.smul_mem ((p : Ql p) ^ m)⁻¹ (h Z hZt)
  rwa [hZ, smul_smul, inv_mul_cancel₀ (pow_ne_zero _ p_ne), one_smul] at h1

theorem core {Γ : Type} (ρ : Γ → GL (Fin n) (Ol p)) (T : Finset Γ) (hsp : Spans ρ T) :
    ∃ k : ℕ, ∀ (Y : Γ → GL (Fin n) (Ol p)) (W : Submodule (Ql p) (Matrix (Fin n) (Fin n) (Ql p))),
      (∀ X ∈ W, X.trace = 0) → (∀ t ∈ T, ∀ Z ∈ W, (DworkFamily.gn (Y t)).val * Z * (DworkFamily.gn (Y t))⁻¹.val ∈ W) →
      (∀ t ∈ T, ∀ a b, (p : Ol p) ^ k ∣ (Y t).val a b - (ρ t).val a b) →
      W = ⊥ ∨ ∀ X, X.trace = 0 → X ∈ W := by
  classical
  have htrL : ∀ q : Fin n × Fin n × Fin n × Fin n, ∀ X : Matrix (Fin n) (Fin n) (Ql p), X.trace = 0 →
      (entryL q.1 q.2.1 (intMap p n (traceZeroGenerator q.1 q.2.2.1 q.2.2.2)) X).trace = 0 := fun q X _ => by
    show (X _ _ • intMap p n _).trace = 0
    rw [Matrix.trace_smul, trace_iM, trace_traceZeroGenerator]; simp
  choose c hc using fun q => hsp _ (htrL q)
  obtain ⟨m, hm⟩ := bound (Finset.univ ×ˢ T) (fun x => c x.1 x.2)
  have hx : ∀ q, ∀ t ∈ T, ∃ x : Ol p, (x : Ql p) = (p : Ql p) ^ m * c q t :=
    fun q t ht => ⟨⟨_, hm (q, t) (by simp [ht])⟩, rfl⟩
  choose! x hxe using hx
  refine ⟨m + 1, fun Y W htr hinv hcong => ?_⟩
  by_cases hW : W = ⊥
  · exact Or.inl hW
  right
  obtain ⟨w, a, b, hab, hw⟩ := prim W hW
  let Λ : Submodule (Ol p) (Matrix (Fin n) (Fin n) (Ol p)) :=
    { carrier := {Z | intMap p n Z ∈ W}
      add_mem' := fun {x y} hx hy => by
        show intMap p n (x + y) ∈ W; rw [map_add]; exact W.add_mem hx hy
      zero_mem' := by show intMap p n 0 ∈ W; rw [map_zero]; exact W.zero_mem
      smul_mem' := fun x Z hZ => by
        show intMap p n (x • Z) ∈ W; rw [iM_smul]; exact W.smul_mem _ hZ }
  let N : Submodule (Ol p) (Matrix (Fin n) (Fin n) (Ol p)) :=
    Submodule.span (Ol p) (Set.range fun ij : Fin n × Fin n => traceZeroGenerator a ij.1 ij.2)
  have hN : ∀ Z : Matrix (Fin n) (Fin n) (Ol p), Z.trace = 0 → Z ∈ N := fun Z hZ => by
    rw [← sum_smul_traceZeroGenerator a Z hZ]
    exact Submodule.sum_mem _ fun i _ => Submodule.sum_mem _ fun j _ =>
      Submodule.smul_mem _ _ (Submodule.subset_span ⟨(i, j), rfl⟩)
  have hD : ∀ t ∈ T, ∃ D : Matrix (Fin n) (Fin n) (Ol p),
      (Y t).val - (ρ t).val = (p : Ol p) ^ (m + 1) • D := by
    intro t ht
    choose D hD using hcong t ht
    exact ⟨fun i j => D i j, Matrix.ext fun i j => by rw [Matrix.sub_apply, hD i j]; rfl⟩
  choose! D hDe using hD
  let E : Γ → Matrix (Fin n) (Fin n) (Ol p) := fun t =>
    D t * w * (Y t)⁻¹.val - (ρ t).val * w * ((Y t)⁻¹.val * D t * (ρ t)⁻¹.val)
  have hE : ∀ t ∈ T, intMap p n (Y t).val * intMap p n w * intMap p n (Y t)⁻¹.val =
      intMap p n (ρ t).val * intMap p n w * intMap p n (ρ t)⁻¹.val + (p : Ql p) ^ (m + 1) • intMap p n (E t) := by
    intro t ht
    have h1 := congrArg (intMap p n) (pert (Y t) (ρ t) _ (D t) w (hDe t ht))
    simp only [map_sub, map_mul, iM_smul] at h1
    rw [← sub_eq_iff_eq_add', h1]
    simp only [E, map_sub, map_mul]
    congr 1
  have hw1 : (intMap p n w) a b = 1 := by simp [hab]
  have key : ∀ i j, traceZeroGenerator a i j ∈ Λ ⊔ IsLocalRing.maximalIdeal (Ol p) • N := by
    intro i j
    have h1 : intMap p n (traceZeroGenerator a i j) = ∑ t ∈ T, c (a, b, i, j) t •
        (intMap p n (ρ t).val * intMap p n w * intMap p n (ρ t)⁻¹.val) := by
      have := hc (a, b, i, j) (intMap p n w) (htr _ hw)
      change (intMap p n w) a b • intMap p n (traceZeroGenerator a i j) = _ at this
      rw [hw1, one_smul] at this
      rw [this]; refine Finset.sum_congr rfl fun t _ => ?_; rw [inv_gn_val_eq_intMap, gn_val_eq_intMap]
    let e : Matrix (Fin n) (Fin n) (Ol p) := ∑ t ∈ T, x (a, b, i, j) t • E t
    let v : Matrix (Fin n) (Fin n) (Ol p) := traceZeroGenerator a i j + (p : Ol p) • e
    have hv : intMap p n v = ∑ t ∈ T, c (a, b, i, j) t •
        ((DworkFamily.gn (Y t)).val * intMap p n w * (DworkFamily.gn (Y t))⁻¹.val) := by
      simp only [v, e, map_add, iM_smul, map_sum, h1, gn_val_eq_intMap, gn_inv_val_eq_intMap, Finset.smul_sum, smul_smul,
        ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun t ht => ?_
      rw [hE t ht, smul_add, smul_smul]
      congr 2
      push_cast
      rw [hxe _ t ht]; ring
    have hvL : v ∈ Λ := by
      show intMap p n v ∈ W
      rw [hv]; exact W.sum_mem fun t ht => W.smul_mem _ (hinv t ht _ hw)
    have hvt : v.trace = 0 := by
      apply Subtype.ext
      have := htr _ hvL; rw [trace_iM] at this; simpa using this
    have het : e.trace = 0 := by
      have : v.trace = (p : Ol p) * e.trace := by simp [v, Matrix.trace_add, Matrix.trace_smul, trace_traceZeroGenerator]
      rw [hvt] at this
      exact (mul_eq_zero.1 this.symm).resolve_left p_ne'
    have hg : traceZeroGenerator a i j = v - (p : Ol p) • e := by simp [v]
    rw [hg]
    exact Submodule.sub_mem _ (Submodule.mem_sup_left hvL)
      (Submodule.mem_sup_right (Submodule.smul_mem_smul p_max (hN e het)))
  have hle : N ≤ Λ := Submodule.le_of_le_smul_of_le_jacobson_bot (Submodule.fg_span (Set.finite_range _))
    (IsLocalRing.maximalIdeal_le_jacobson ⊥)
    (Submodule.span_le.2 (by rintro _ ⟨⟨i, j⟩, rfl⟩; exact key i j))
  exact all_of_int W fun Z hZ => hle (hN Z hZ)

end IntegralMatrixMap
end DeRhamReciprocity.MonodromyResidualImage
end
end
section

open scoped Matrix

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage
namespace AdjointConjugation

lemma conj_inj {K : Type} [Field K] {n : ℕ} (M : GL (Fin n) K) {w Y : Matrix (Fin n) (Fin n) K}
    (h : M.val * w * M⁻¹.val = M.val * Y * M⁻¹.val) : w = Y := by
  have := congrArg (fun Z => M⁻¹.val * Z * M.val) h
  simpa [mul_assoc] using this

lemma conj_comp {K : Type} [Field K] {n : ℕ} (M G : GL (Fin n) K) (w : Matrix (Fin n) (Fin n) K) :
    (M * G * M⁻¹).val * (M.val * w * M⁻¹.val) * (M * G * M⁻¹)⁻¹.val =
      M.val * (G.val * w * G⁻¹.val) * M⁻¹.val := by
  simp only [mul_inv_rev, inv_inv, Units.val_mul, mul_assoc, Units.inv_mul_cancel_left]

end AdjointConjugation
open AdjointConjugation

theorem adjointBurnside_holds : AdjointBurnside := TraceZeroBurnside.burnside_adjoint_traceZero

theorem spanningOpenCondition_holds : SpanningOpenCondition := by
  intro p n _ Γ ρ T hsp
  classical
  obtain ⟨k, hk⟩ := IntegralMatrixMap.core ρ T hsp
  refine ⟨k, fun S r X _ hT => ?_⟩
  choose! s hsS hs using hT
  refine fun W htr hinvW => ?_
  set M : GL (Fin n) (AutomorphyLiftingStatement.Ql p) := DworkFamily.gn X
  rcases hk (fun t => X * r (s t) * X⁻¹) (W.map (TraceZeroBurnside.conjLinearMap M))
    (fun Z hZ => by
      obtain ⟨w, hw, rfl⟩ := hZ
      show (M.val * w * M⁻¹.val).trace = 0
      rw [TraceZeroBurnside.trace_conj]; exact htr w hw)
    (fun t ht Z hZ => by
      obtain ⟨w, hw, rfl⟩ := hZ
      refine ⟨(AutomorphyLiftingStatement.gen r (s t)).val * w * (AutomorphyLiftingStatement.gen r (s t))⁻¹.val, hinvW _ (hsS t ht) w hw, ?_⟩
      have e : DworkFamily.gn (X * r (s t) * X⁻¹) = M * AutomorphyLiftingStatement.gen r (s t) * M⁻¹ := by
        simp only [M, map_mul, map_inv]; rfl
      simp only [TraceZeroBurnside.conjLinearMap, LinearMap.coe_mk, AddHom.coe_mk]
      rw [e, conj_comp])
    (fun t ht a b => hs t ht a b) with h | h
  · left
    refine (Submodule.eq_bot_iff _).2 fun w hw => ?_
    have h1 : TraceZeroBurnside.conjLinearMap M w ∈ W.map (TraceZeroBurnside.conjLinearMap M) := ⟨w, hw, rfl⟩
    rw [h, Submodule.mem_bot] at h1
    have h2 : M.val * w * M⁻¹.val = M.val * 0 * M⁻¹.val := by rw [mul_zero, zero_mul]; exact h1
    exact conj_inj M h2
  · right
    intro Y hY
    obtain ⟨w, hw, e⟩ := h (M.val * Y * M⁻¹.val) (by rw [TraceZeroBurnside.trace_conj]; exact hY)
    rwa [← conj_inj M e]

end DeRhamReciprocity.MonodromyResidualImage

end
end
section

open scoped Classical

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
open DworkFamily

def TwNz : Prop := ∀ N n u : ℕ, IsDworkParameterAnyRank N n u → Squarefree N → ¬ N.Prime → (∀ e : ℕ, e.Prime → e ∣ N → n + 2 < e) →
  ∃ (e : ℕ) (j : ZMod N), e.Prime ∧ e ∣ N ∧ e ≠ 2 ∧ IsAdmissibleShift₂ N n u j ∧ phi N e (N - 1) (shiftedLabels N n u j) ≠ 0

end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
end
end
section

open scoped Classical

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
namespace OddSumVanishing
open DworkFamily

theorem sum_zmod_odd (M : ℕ) (ho : Odd (M + 1)) : ∑ k : ZMod (M + 1), k = 0 := by
  have h1 : ∑ k : ZMod (M + 1), k = ∑ k : ZMod (M + 1), (-k) :=
    (Equiv.sum_comp (Equiv.neg (ZMod (M + 1))) (fun k => k)).symm
  rw [Finset.sum_neg_distrib] at h1
  have h2 : (2 : ZMod (M + 1)) * ∑ k : ZMod (M + 1), k = 0 := by rw [two_mul]; nth_rewrite 1 [h1]; ring
  have hu : IsUnit (2 : ZMod (M + 1)) := by
    have : Nat.Coprime 2 (M + 1) := (Nat.coprime_two_left).mpr ho
    simpa using (ZMod.unitOfCoprime 2 this).isUnit
  exact (hu.mul_right_eq_zero).mp h2

theorem sum_geom_zero {N n u : ℕ} (h : IsDworkParameterAnyRank N n u) : ∑ i ∈ Finset.range n, (u : ZMod N) ^ i = 0 := by
  have hg := geom_sum_mul (u : ZMod N) (orderOf (u : ZMod N))
  rw [pow_orderOf_eq_one, sub_self, h.ord] at hg
  have : (∑ i ∈ Finset.range n, (u : ZMod N) ^ i) * (1 - (u : ZMod N)) = 0 := by
    rw [show (1 - (u : ZMod N)) = -((u : ZMod N) - 1) by ring, mul_neg, hg, neg_zero]
  exact (h.unit1.mul_left_eq_zero).mp this

theorem sum_filter_inA_eq_zero {N n u : ℕ} (h : IsDworkParameterAnyRank N n u) [Fintype (ZMod N)] :
    ∑ k ∈ Finset.univ.filter (fun k : ZMod N => MemPowersMod N n u k), k = 0 := by
  have himg : Finset.univ.filter (fun k : ZMod N => MemPowersMod N n u k) =
      (Finset.range n).image (fun i => (u : ZMod N) ^ i) := by
    ext k
    rw [Finset.mem_filter, Finset.mem_image]
    simp only [Finset.mem_univ, true_and, Finset.mem_range]
    unfold MemPowersMod
    constructor
    · rintro ⟨i, hi, rfl⟩; exact ⟨i, hi, rfl⟩
    · rintro ⟨i, hi, rfl⟩; exact ⟨i, hi, rfl⟩
  rw [himg, Finset.sum_image]
  · exact sum_geom_zero h
  · intro a ha b hb hab
    simp only [Finset.coe_range, Set.mem_Iio] at ha hb
    have := pow_injOn_Iio_orderOf (x := (u : ZMod N))
    rw [h.ord] at this
    exact this ha hb hab

theorem label_eq_sub_ite (N n u : ℕ) (k : ZMod N) : lab N n u k = k - if MemPowersMod N n u k then k else 0 := by
  unfold lab
  by_cases h0 : k = 0
  · subst h0; simp
  · by_cases hA : MemPowersMod N n u k <;> simp [h0, hA]

theorem sum_label_eq_zero {M n u : ℕ} (h : IsDworkParameterAnyRank (M + 1) n u) : ∑ k : ZMod (M + 1), lab (M + 1) n u k = 0 := by
  simp only [label_eq_sub_ite, Finset.sum_sub_distrib, Finset.sum_ite, Finset.sum_const_zero, add_zero]
  rw [sum_zmod_odd M h.odd, sum_filter_inA_eq_zero h, sub_zero]

theorem sum_shift {M : ℕ} (f : ZMod (M + 1) → ZMod (M + 1)) (c : ZMod (M + 1)) :
    ∑ i ∈ Finset.range (M + 1), f (c + (i : ZMod (M + 1))) = ∑ k : ZMod (M + 1), f k := by
  have e1 := Fin.sum_univ_eq_sum_range (fun i => f (c + (i : ZMod (M + 1)))) (M + 1)
  rw [← e1, ← Equiv.sum_comp (Equiv.addLeft c) f]
  apply Finset.sum_congr rfl
  intro i _
  simp only [Equiv.coe_addLeft]
  congr 2
  exact ZMod.natCast_zmod_val (n := M + 1) i

theorem label_neg {N n u : ℕ} {j : ZMod N} (hj : IsAdmissibleShift₂ N n u j) : lab N n u (-j) = -j := by
  unfold lab
  rw [if_neg]
  rintro (h | h)
  · exact hj.1 (neg_eq_zero.mp h)
  · exact hj.2 h

theorem twist_statement_holds : TwV := by
  intro N n u h j hj
  obtain ⟨M, rfl⟩ : ∃ M, N = M + 1 := ⟨N - 1, by have := h.three; omega⟩
  constructor
  · intro i hi
    simp only [shiftedLabels] at hi
    have hk : -j + 1 + ((i.val : ℕ) : ZMod (M + 1)) ≠ -j := by
      intro e
      have h0 : ((i.val + 1 : ℕ) : ZMod (M + 1)) = 0 := by push_cast; linear_combination e
      rw [ZMod.natCast_eq_zero_iff] at h0
      have := Nat.le_of_dvd (by omega) h0
      have := i.isLt
      omega
    unfold lab at hi
    split_ifs at hi with hc
    · exact hj.1 (by simpa using hi)
    · exact hk (by linear_combination hi)
  · have e1 := Fin.sum_univ_eq_sum_range (fun i => lab (M + 1) n u (-j + 1 + (i : ZMod (M + 1))) + j) (M + 1 - 1)
    have e2 := Finset.sum_range_succ (fun i => lab (M + 1) n u (-j + 1 + (i : ZMod (M + 1))) + j) M
    have e3 := sum_shift (lab (M + 1) n u) (-j + 1)
    rw [sum_label_eq_zero h] at e3
    rw [Finset.sum_add_distrib, e3, Finset.sum_const, Finset.card_range] at e2
    have hM : ((M : ℕ) : ZMod (M + 1)) = -1 := by
      rw [eq_neg_iff_add_eq_zero]; exact_mod_cast ZMod.natCast_self (M + 1)
    rw [hM, show -j + 1 + -1 = -j by ring, label_neg hj] at e2
    have hs : (M + 1) • j = 0 := by rw [nsmul_eq_mul]; push_cast; rw [hM]; ring
    show ∑ i, shiftedLabels (M + 1) n u j i = 0
    simp only [shiftedLabels]
    rw [e1, show M + 1 - 1 = M by omega]
    linear_combination e2.symm + hs

end OddSumVanishing
end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
end
end
section

open scoped Classical

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
namespace UnitMultiplication
open DworkFamily

theorem unit_u {N n u : ℕ} (h : IsDworkParameterAnyRank N n u) : IsUnit (u : ZMod N) := by
  have hn : n ≠ 0 := by have := h.n3; omega
  have : (u : ZMod N) ^ n = 1 := by rw [← h.ord]; exact pow_orderOf_eq_one _
  exact IsUnit.of_pow_eq_one this hn

theorem inA_mul_iff {N n u : ℕ} (h : IsDworkParameterAnyRank N n u) (k : ZMod N) : MemPowersMod N n u ((u : ZMod N) * k) ↔ MemPowersMod N n u k := by
  have hn : 0 < n := by have := h.n3; omega
  have hp : (u : ZMod N) ^ n = 1 := by rw [← h.ord]; exact pow_orderOf_eq_one _
  have hU := unit_u h
  constructor
  · rintro ⟨i, hi, hk⟩
    refine ⟨(i + n - 1) % n, Nat.mod_lt _ hn, ?_⟩
    apply hU.mul_left_cancel
    rw [hk]
    have e1 : (u : ZMod N) ^ ((i + n - 1) % n) = (u : ZMod N) ^ (i + n - 1) := by
      rw [← h.ord, pow_mod_orderOf]
    rw [e1, ← pow_succ', show i + n - 1 + 1 = i + n by omega, pow_add, hp, mul_one]
  · rintro ⟨i, hi, rfl⟩
    refine ⟨(i + 1) % n, Nat.mod_lt _ hn, ?_⟩
    have e1 : (u : ZMod N) ^ ((i + 1) % n) = (u : ZMod N) ^ (i + 1) := by
      rw [← h.ord, pow_mod_orderOf]
    rw [e1, pow_succ']

theorem label_mul₂ {N n u : ℕ} (h : IsDworkParameterAnyRank N n u) (k : ZMod N) : lab N n u ((u : ZMod N) * k) = (u : ZMod N) * lab N n u k := by
  have hU := unit_u h
  unfold lab
  by_cases hk0 : k = 0
  · subst hk0; simp
  by_cases hA : MemPowersMod N n u k
  · rw [if_pos (Or.inr ((inA_mul_iff h k).mpr hA)), if_pos (Or.inr hA), mul_zero]
  · have h1 : ¬ ((u : ZMod N) * k = 0 ∨ MemPowersMod N n u ((u : ZMod N) * k)) := by
      rintro (e | e)
      · exact hk0 ((hU.mul_right_eq_zero).mp e)
      · exact hA ((inA_mul_iff h k).mp e)
    rw [if_neg h1, if_neg (by tauto)]

theorem sum_shiftN {M : ℕ} {β : Type} [AddCommMonoid β] (f : ZMod (M + 1) → β) (c : ZMod (M + 1)) :
    ∑ i ∈ Finset.range (M + 1), f (c + (i : ZMod (M + 1))) = ∑ k : ZMod (M + 1), f k := by
  have e1 := Fin.sum_univ_eq_sum_range (fun i => f (c + (i : ZMod (M + 1)))) (M + 1)
  rw [← e1, ← Equiv.sum_comp (Equiv.addLeft c) f]
  apply Finset.sum_congr rfl
  intro i _
  simp only [Equiv.coe_addLeft]
  congr 2
  exact ZMod.natCast_zmod_val (n := M + 1) i

theorem sum_val_mul_eq_sum_val_shift {M n u : ℕ} {j : ZMod (M + 1)} (hj : IsAdmissibleShift₂ (M + 1) n u j) (t : ZMod (M + 1)) :
    ∑ i, (t * shiftedLabels (M + 1) n u j i).val = ∑ k : ZMod (M + 1), (t * (lab (M + 1) n u k + j)).val := by
  have e1 := Fin.sum_univ_eq_sum_range (fun i => (t * (lab (M + 1) n u (-j + 1 + (i : ZMod (M + 1))) + j)).val) (M + 1 - 1)
  have e2 := Finset.sum_range_succ (fun i => (t * (lab (M + 1) n u (-j + 1 + (i : ZMod (M + 1))) + j)).val) M
  have e3 := sum_shiftN (fun k => (t * (lab (M + 1) n u k + j)).val) (-j + 1)
  have hM : ((M : ℕ) : ZMod (M + 1)) = -1 := by
    rw [eq_neg_iff_add_eq_zero]; exact_mod_cast ZMod.natCast_self (M + 1)
  rw [hM, show -j + 1 + -1 = -j by ring, OddSumVanishing.label_neg hj, neg_add_cancel, mul_zero, ZMod.val_zero,
    add_zero] at e2
  simp only [shiftedLabels]
  rw [e1, show M + 1 - 1 = M by omega, ← e2, e3]

theorem admissibleResidue_mul {M n u : ℕ} (h : IsDworkParameterAnyRank (M + 1) n u) {j : ZMod (M + 1)} (hj : IsAdmissibleShift₂ (M + 1) n u j) :
    IsAdmissibleShift₂ (M + 1) n u ((u : ZMod (M + 1)) * j) := by
  have hU := unit_u h
  refine ⟨fun e => hj.1 ((hU.mul_right_eq_zero).mp e), fun e => hj.2 ?_⟩
  rw [← inA_mul_iff h, show (u : ZMod (M + 1)) * -j = -((u : ZMod (M + 1)) * j) by ring]
  exact e

theorem wt_mul {M n u : ℕ} (h : IsDworkParameterAnyRank (M + 1) n u) {j : ZMod (M + 1)} (hj : IsAdmissibleShift₂ (M + 1) n u j) (t : ZMod (M + 1)) :
    wt (M + 1) (M + 1 - 1) (shiftedLabels (M + 1) n u ((u : ZMod (M + 1)) * j)) t =
      wt (M + 1) (M + 1 - 1) (shiftedLabels (M + 1) n u j) (t * u) := by
  unfold wt
  congr 1
  rw [sum_val_mul_eq_sum_val_shift (admissibleResidue_mul h hj), sum_val_mul_eq_sum_val_shift hj]
  have hU := unit_u h
  rw [← Equiv.sum_comp (Units.mulLeft hU.unit)]
  apply Finset.sum_congr rfl
  intro k _
  simp only [Units.mulLeft_apply, IsUnit.unit_spec]
  rw [label_mul₂ h]
  congr 1
  ring

theorem phi_eq {M e s : ℕ} (he : e ∣ M + 1) (a : Fin s → ZMod (M + 1)) :
    phi (M + 1) e s a = ∑ t : ZMod (M + 1),
      if IsUnit t then (wt (M + 1) s a t : ZMod e) * (ZMod.castHom he (ZMod e) t)⁻¹ else 0 := by
  unfold phi
  rw [Finset.sum_filter, ← sum_shiftN _ 0]
  apply Finset.sum_congr rfl
  intro i _
  rw [zero_add, map_natCast]
  exact if_congr (ZMod.isUnit_iff_coprime i (M + 1)).symm rfl rfl

theorem phi_mul {M e s : ℕ} (he : e ∣ M + 1) (a a' : Fin s → ZMod (M + 1)) (v : ZMod (M + 1)) (hv : IsUnit v)
    (hw : ∀ t, wt (M + 1) s a' t = wt (M + 1) s a (t * v)) [Fact e.Prime] :
    phi (M + 1) e s a' = ZMod.castHom he (ZMod e) v * phi (M + 1) e s a := by
  have hc : IsUnit (ZMod.castHom he (ZMod e) v) := hv.map _
  rw [phi_eq he a', phi_eq he a]
  conv_rhs => rw [← Equiv.sum_comp (Units.mulRight hv.unit), Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro t _
  simp only [Units.mulRight_apply, IsUnit.unit_spec, hw]
  by_cases ht : IsUnit t
  · rw [if_pos ht, if_pos (ht.mul hv), map_mul, mul_inv]
    field_simp [hc.ne_zero]
    rw [mul_div_mul_right _ _ hc.ne_zero]
  · have : ¬ IsUnit (t * v) := fun h' => ht (isUnit_of_mul_isUnit_left h')
    rw [if_neg ht, if_neg this, mul_zero]

theorem phiNonconstantOnShifts_of_twNz (hz : TwNz) : PhiNonconstantOnShifts := by
  intro N n u h hsq hnp norms_le_uniformBound
  obtain ⟨e, j, he, heN, he2, hj, hne⟩ := hz N n u h hsq hnp norms_le_uniformBound
  obtain ⟨M, rfl⟩ : ∃ M, N = M + 1 := ⟨N - 1, by have := h.three; omega⟩
  haveI : Fact e.Prime := ⟨he⟩
  refine ⟨e, j, (u : ZMod (M + 1)) * j, he, heN, he2, hj, admissibleResidue_mul h hj, ?_⟩
  rw [phi_mul heN (shiftedLabels (M + 1) n u j) _ (u : ZMod (M + 1)) (unit_u h) (fun t => wt_mul h hj t)]
  intro heq
  have hu1 : ZMod.castHom heN (ZMod e) (u : ZMod (M + 1)) - 1 ≠ 0 := by
    have := (h.unit1.map (ZMod.castHom heN (ZMod e))).ne_zero
    rw [map_sub, map_one] at this
    intro h0; apply this; linear_combination -h0
  have h1 : (ZMod.castHom heN (ZMod e) (u : ZMod (M + 1)) - 1) * phi (M + 1) e (M + 1 - 1) (shiftedLabels (M + 1) n u j) = 0 := by
    linear_combination -heq
  rcases mul_eq_zero.mp h1 with h2 | h2
  · exact hu1 h2
  · exact hne h2

end UnitMultiplication
end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
end
end
section

open scoped Classical

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
open DworkFamily

def qd (N N' t : ℕ) (a : ZMod N) : ℕ := ((t : ZMod N) * a).val / N'
def UnitWeightedCarryCount (N N' e n u y : ℕ) : ZMod e :=
  ∑ t ∈ (Finset.range N).filter (fun t => Nat.Coprime t N),
    (t : ZMod e)⁻¹ * ((((Finset.range n).filter (fun i => e ≤ qd N N' t ((u : ZMod N) ^ i) + t * y % e)).card : ℕ) : ZMod e)

def CarryFormula : Prop := ∀ N n u e N' : ℕ, IsDworkParameterAnyRank N n u → e.Prime → e ≠ 2 → N = e * N' → Nat.Coprime e N' → 1 < N' →
  ∃ K : ZMod e, ∀ y : ℕ, 0 < y → y < e → phi N e (N - 1) (shiftedLabels N n u ((N' * y : ℕ) : ZMod N)) = K + UnitWeightedCarryCount N N' e n u y

def NzPow : Prop := ∀ (e a b : ℕ), e.Prime →
  (a + b + 1 < e - 1 → ∑ i ∈ Finset.range e, (i : ZMod e) ^ a * ∑ q ∈ Finset.range i, (q : ZMod e) ^ b = 0) ∧
  (a + b + 1 = e - 1 → ∑ i ∈ Finset.range e, (i : ZMod e) ^ a * ∑ q ∈ Finset.range i, (q : ZMod e) ^ b =
    -((b + 1 : ℕ) : ZMod e)⁻¹)

def MomentNonzero : Prop := ∀ N n u e N' : ℕ, IsDworkParameterAnyRank N n u → e.Prime → e ≠ 2 → N = e * N' → Nat.Coprime e N' → 1 < N' →
  (∀ p : ℕ, p.Prime → p ∣ N' → p < e) → orderOf (u : ZMod e) + 2 < e →
  ∑ y ∈ (Finset.range e).filter (fun y => 0 < y),
    (y : ZMod e) ^ (e - 2 - orderOf (u : ZMod e)) * UnitWeightedCarryCount N N' e n u y ≠ 0

end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
end
end
section

open scoped Classical

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
namespace TwistNonzeroFromCarryMoment
open DworkFamily

theorem sum_pow_range (E m : ℕ) [Fact (E + 1).Prime] (h0 : 0 < m) (hm : m < E) :
    ∑ y ∈ (Finset.range (E + 1)).filter (fun y => 0 < y), (y : ZMod (E + 1)) ^ m = 0 := by
  have e1 : ∑ y ∈ (Finset.range (E + 1)).filter (fun y => 0 < y), (y : ZMod (E + 1)) ^ m =
      ∑ y ∈ Finset.range (E + 1), (y : ZMod (E + 1)) ^ m := by
    rw [Finset.sum_filter]
    apply Finset.sum_congr rfl
    intro y _
    split_ifs with hy
    · rfl
    · have : y = 0 := by omega
      subst this; simp [h0.ne']
  rw [e1]
  have e2 := UnitMultiplication.sum_shiftN (fun x : ZMod (E + 1) => x ^ m) 0
  simp only [zero_add] at e2
  rw [e2]
  apply FiniteField.sum_pow_lt_card_sub_one
  rw [ZMod.card]; omega

theorem pick {N n u : ℕ} (h : IsDworkParameterAnyRank N n u) (hsq : Squarefree N) (hnp : ¬ N.Prime)
    (norms_le_uniformBound : ∀ e : ℕ, e.Prime → e ∣ N → n + 2 < e) :
    ∃ e N' : ℕ, e.Prime ∧ e ≠ 2 ∧ N = e * N' ∧ Nat.Coprime e N' ∧ 1 < N' ∧ (∀ p : ℕ, p.Prime → p ∣ N' → p < e) ∧
      orderOf (u : ZMod e) + 2 < e := by
  have hN : N ≠ 0 := by have := h.three; omega
  have hne : N.primeFactors.Nonempty := by
    rw [Nat.nonempty_primeFactors]; have := h.three; omega
  set e := N.primeFactors.max' hne with he_def
  have hmem : e ∈ N.primeFactors := Finset.max'_mem _ _
  have he : e.Prime := Nat.prime_of_mem_primeFactors hmem
  have heN : e ∣ N := Nat.dvd_of_mem_primeFactors hmem
  have hmax : ∀ p : ℕ, p.Prime → p ∣ N → p ≤ e := fun p hp hpN =>
    Finset.le_max' _ _ (Nat.mem_primeFactors.mpr ⟨hp, hpN, hN⟩)
  clear_value e
  clear hmem he_def
  obtain ⟨N', hN'⟩ := heN
  have hcop : Nat.Coprime e N' := by
    rw [Nat.Prime.coprime_iff_not_dvd he]
    rintro ⟨c, rfl⟩
    have := hsq e ⟨c, by rw [hN']; ring⟩
    exact he.one_lt.ne' (Nat.isUnit_iff.mp this)
  have h1 : 1 < N' := by
    rcases Nat.lt_or_ge 1 N' with h1 | h1
    · exact h1
    · interval_cases N'
      · simp at hN'; exact absurd hN' hN
      · rw [mul_one] at hN'; exact absurd (hN' ▸ he) hnp
  refine ⟨e, N', he, ?_, hN', hcop, h1, ?_, ?_⟩
  · rintro rfl
    exact (Nat.not_even_iff_odd.mpr h.odd) (even_iff_two_dvd.mpr ⟨N', hN'⟩)
  · intro p hp hpN
    have hle := hmax p hp (hN' ▸ Dvd.dvd.mul_left hpN e)
    rcases hle.lt_or_eq with h2 | h2
    · exact h2
    · subst h2
      exact absurd (Nat.Coprime.eq_one_of_dvd hcop hpN) he.one_lt.ne'
  · have hpow : (u : ZMod e) ^ n = 1 := by
      have h0 : (u : ZMod N) ^ n = 1 := by rw [← h.ord]; exact pow_orderOf_eq_one _
      have := congrArg (ZMod.castHom ⟨N', hN'⟩ (ZMod e)) h0
      rwa [map_pow, map_natCast, map_one] at this
    have hd : orderOf (u : ZMod e) ∣ n := orderOf_dvd_of_pow_eq_one hpow
    have hn : 0 < n := by have := h.n3; omega
    have := Nat.le_of_dvd hn hd
    have := norms_le_uniformBound e he ⟨N', hN'⟩
    omega

theorem vj_natCast_mul_of_parX {N n u N' e y : ℕ} (h : IsDworkParameterAnyRank N n u) (hNe : N = e * N') (h1 : 1 < N') (hy0 : 0 < y) (hye : y < e) :
    IsAdmissibleShift₂ N n u ((N' * y : ℕ) : ZMod N) := by
  constructor
  · intro h0
    rw [ZMod.natCast_eq_zero_iff, hNe, mul_comm e N'] at h0
    have := Nat.le_of_dvd hy0 (Nat.dvd_of_mul_dvd_mul_left (by omega) h0)
    omega
  · rintro ⟨i, _, hiu⟩
    have hU : IsUnit ((N' * y : ℕ) : ZMod N) := by
      have : ((N' * y : ℕ) : ZMod N) = -((u : ZMod N) ^ i) := by rw [← hiu]; ring
      rw [this]; exact ((UnitMultiplication.unit_u h).pow i).neg
    rw [ZMod.isUnit_iff_coprime] at hU
    have hc : Nat.Coprime N' N := Nat.Coprime.coprime_dvd_left (Dvd.intro y rfl) hU
    have := Nat.Coprime.eq_one_of_dvd hc ⟨e, by rw [hNe]; ring⟩
    omega

theorem nonvanishing_of_carry_of_moment (hc : CarryFormula) (hm : MomentNonzero) : TwNz := by
  intro N n u h hsq hnp norms_le_uniformBound
  obtain ⟨e, N', he, he2, hNe, hcop, h1, hlt, hd⟩ := pick h hsq hnp norms_le_uniformBound
  by_contra hall
  push Not at hall
  obtain ⟨K, hK⟩ := hc N n u e N' h he he2 hNe hcop h1
  apply hm N n u e N' h he he2 hNe hcop h1 hlt hd
  have hG : ∀ y ∈ (Finset.range e).filter (fun y => 0 < y), UnitWeightedCarryCount N N' e n u y = -K := by
    intro y hy
    rw [Finset.mem_filter, Finset.mem_range] at hy
    have h0 := hall e _ he ⟨N', hNe⟩ he2 (vj_natCast_mul_of_parX h hNe h1 hy.2 hy.1)
    rw [hK y hy.2 hy.1] at h0
    linear_combination h0
  have hs : ∑ y ∈ (Finset.range e).filter (fun y => 0 < y), (y : ZMod e) ^ (e - 2 - orderOf (u : ZMod e)) *
      UnitWeightedCarryCount N N' e n u y = ∑ y ∈ (Finset.range e).filter (fun y => 0 < y),
        (y : ZMod e) ^ (e - 2 - orderOf (u : ZMod e)) * -K :=
    Finset.sum_congr rfl (fun y hy => by rw [hG y hy])
  rw [hs, ← Finset.sum_mul]
  obtain ⟨E, rfl⟩ : ∃ E, e = E + 1 := ⟨e - 1, by have := he.two_le; omega⟩
  haveI : Fact (E + 1).Prime := ⟨he⟩
  rw [sum_pow_range E _ (by omega) (by omega), zero_mul]

end TwistNonzeroFromCarryMoment
end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
end
end
section

open scoped Classical

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
namespace NonzeroPower

def sb {R : Type} [CommRing R] (b i : ℕ) : R := ∑ q ∈ Finset.range i, (q : R) ^ b
def mm (e a b : ℕ) : ZMod e := ∑ i ∈ Finset.range e, (i : ZMod e) ^ a * sb b i

theorem sum_choose_mul_eq_pow_succ {R : Type} [CommRing R] (b i : ℕ) :
    ∑ c ∈ Finset.range (b + 1), ((b + 1).choose c : R) * sb c i = (i : R) ^ (b + 1) := by
  unfold sb
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  have hq : ∀ q : ℕ, ∑ c ∈ Finset.range (b + 1), ((b + 1).choose c : R) * (q : R) ^ c =
      ((q + 1 : ℕ) : R) ^ (b + 1) - (q : R) ^ (b + 1) := by
    intro q
    rw [Nat.cast_add, Nat.cast_one, add_pow]
    conv_rhs => rw [Finset.sum_range_succ, Nat.choose_self]
    simp only [one_pow, mul_one, Nat.cast_one, add_sub_cancel_right]
    apply Finset.sum_congr rfl
    intro c _
    ring
  simp only [hq]
  rw [Finset.sum_range_sub (fun q => ((q : ℕ) : R) ^ (b + 1))]
  simp

theorem expand (e a b : ℕ) : mm e a b * ((b + 1 : ℕ) : ZMod e) = ∑ i ∈ Finset.range e, (i : ZMod e) ^ (a + b + 1) -
    ∑ c ∈ Finset.range b, ((b + 1).choose c : ZMod e) * mm e a c := by
  have hS : ∀ i : ℕ, sb b i * ((b + 1 : ℕ) : ZMod e) = (i : ZMod e) ^ (b + 1) -
      ∑ c ∈ Finset.range b, ((b + 1).choose c : ZMod e) * sb c i := by
    intro i
    have := sum_choose_mul_eq_pow_succ (R := ZMod e) b i
    rw [Finset.sum_range_succ, Nat.choose_succ_self_right] at this
    rw [← this]; ring
  unfold mm
  rw [Finset.sum_mul]
  simp only [mul_assoc, hS, mul_sub, Finset.mul_sum]
  rw [Finset.sum_sub_distrib, Finset.sum_comm (s := Finset.range e)]
  congr 1
  · apply Finset.sum_congr rfl; intro i _; ring
  · apply Finset.sum_congr rfl; intro c _; apply Finset.sum_congr rfl; intro i _; ring

theorem psum_lt (E m : ℕ) [Fact (E + 1).Prime] (hm : m < E) :
    ∑ i ∈ Finset.range (E + 1), (i : ZMod (E + 1)) ^ m = 0 := by
  have e2 := UnitMultiplication.sum_shiftN (fun x : ZMod (E + 1) => x ^ m) 0
  simp only [zero_add] at e2
  rw [e2]
  apply FiniteField.sum_pow_lt_card_sub_one
  rw [ZMod.card]; omega

theorem psum_eq (E : ℕ) [Fact (E + 1).Prime] : ∑ i ∈ Finset.range (E + 1), (i : ZMod (E + 1)) ^ E = -1 := by
  have e2 := UnitMultiplication.sum_shiftN (fun x : ZMod (E + 1) => x ^ E) 0
  simp only [zero_add] at e2
  rw [e2]
  have hE : ∀ x : ZMod (E + 1), x ^ E = 1 - if x = 0 then 1 else 0 := by
    intro x
    by_cases hx : x = 0
    · subst hx
      have : E ≠ 0 := by have := (Fact.out : (E + 1).Prime).two_le; omega
      simp [this]
    · rw [if_neg hx, sub_zero]
      have := ZMod.pow_card_sub_one_eq_one hx
      simpa using this
  simp only [hE, Finset.sum_sub_distrib, Finset.sum_ite_eq', Finset.mem_univ, if_true, Finset.sum_const,
    Finset.card_univ, ZMod.card, nsmul_eq_mul, mul_one, ZMod.natCast_self, zero_sub]

theorem bne (E b : ℕ) (hb : b + 1 < E + 1) : ((b + 1 : ℕ) : ZMod (E + 1)) ≠ 0 := by
  rw [Ne, ZMod.natCast_eq_zero_iff]
  intro h
  have := Nat.le_of_dvd (by omega) h
  omega

theorem mm_eq_zero_of_lt (E : ℕ) [Fact (E + 1).Prime] : ∀ b a : ℕ, a + b + 1 < E → mm (E + 1) a b = 0 := by
  intro b
  induction b using Nat.strong_induction_on with
  | _ b ih =>
    intro a hab
    have h := expand (E + 1) a b
    rw [psum_lt E _ hab, Finset.sum_eq_zero (fun c hc => by
      rw [ih c (Finset.mem_range.mp hc) a (by have := Finset.mem_range.mp hc; omega), mul_zero]), sub_zero] at h
    exact (mul_eq_zero.mp h).resolve_right (bne E b (by omega))

theorem mm_eq_neg_inv_of_add_add_one_eq (E : ℕ) [Fact (E + 1).Prime] (a b : ℕ) (hab : a + b + 1 = E) :
    mm (E + 1) a b = -((b + 1 : ℕ) : ZMod (E + 1))⁻¹ := by
  have h := expand (E + 1) a b
  rw [hab, psum_eq E, Finset.sum_eq_zero (fun c hc => by
    rw [mm_eq_zero_of_lt E c a (by have := Finset.mem_range.mp hc; omega), mul_zero]), sub_zero] at h
  have hb := bne E b (by omega)
  rw [← neg_one_mul, ← h, mul_inv_cancel_right₀ hb]

theorem nzpow : NzPow := by
  intro e a b he
  obtain ⟨E, rfl⟩ : ∃ E, e = E + 1 := ⟨e - 1, by have := he.two_le; omega⟩
  have : Fact (E + 1).Prime := ⟨he⟩
  refine ⟨fun hab => mm_eq_zero_of_lt E b a (by omega), fun hab => mm_eq_neg_inv_of_add_add_one_eq E a b (by omega)⟩

end NonzeroPower
end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
end
end
