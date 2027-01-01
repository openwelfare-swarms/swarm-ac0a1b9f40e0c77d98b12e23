import PCurvature.TraceFormula.Nuclear.Compress
import PCurvature.TraceFormula.Nuclear.Formal
import PCurvature.TraceFormula.PoleReduction.Main

namespace PCurvatureTheory.Trace
open Nuclear Filter
open scoped PowerSeries
variable {K ι : Type*} [NormedField K] [IsUltrametricDist K] [CharZero K] [CompleteSpace K] [Fintype ι] [DecidableEq ι] {S : Sys K ι}
  {Q : ℕ} {g : Matrix ι ι K⟦X⟧}

theorem Nuclear.exists_homotopy (hq : Unital S.q) (apart : Apart S.q) (tame : S.Tame) (solvable : Solvable S) :
    ∃ (H : Module.End K (ι → K⟦X⟧)) (c : ℕ), Slope S.q (3 / 2) H ∧ (∀ n f, (∀ i, f i ∈ poles S.q n) → ∀ i, H f i ∈ poles S.q (n + c)) ∧
      ∀ f ∈ rows S.q ι, ∀ i, f i - nabla S (H f) i ∈ poles S.q c ∧ f i - H (nabla S f) i ∈ poles S.q c := by
  obtain ⟨u, c, hu, h⟩ := exists_parametrix hq apart tame solvable
  obtain ⟨H, eq, hH⟩ := exists_extension hq hu
  obtain ⟨d, hd⟩ := hu.1
  specialize hH (3 / 2) (by norm_num)
  refine ⟨H, c + d, hH, fun n f hf i => eq n f hf ▸ poles_mono _ (by omega) (hd n f hf i), fun f hf i => ?_⟩
  have mem (n i) : cut S.q n f i ∈ poles S.q n := hq.proj_mem _ _
  constructor <;> apply poles_mono _ (c.le_add_right d)
  · refine ((slope_one (by norm_num)).sub ((slope_nabla hq).mul hH)).mem_poles hq hf fun n => ?_
    simpa [eq n _ (mem n)] using (h n _ (mem n) i).1
  · refine ((slope_one (by norm_num)).sub (hH.mul (slope_nabla hq))).mem_poles hq hf fun n => ?_
    have up (j : ι) : nabla S (cut S.q n f) j ∈ poles S.q (n + (S.deg + 1)) :=
      add_mem (poles_mono _ (by omega) (derivative_mem_poles (mem n j))) (sum_mem fun i _ => mul_mem_poles (mem n i)
        (by simpa [mul_comm] using coe_mul_mem_poles (S.natDegree_A_lt i j).le hq.inv_mem_poles))
    simpa [eq _ _ up] using (h n _ (mem n) i).2

theorem comparison (hq : Unital S.q) (apart : Apart S.q) (tame : S.Tame) (solvable : Solvable S) : ∃ c, ∀ f ∈ rows S.q ι,
    (∃ h ∈ rows S.q ι, ∀ i, f i - nabla S h i ∈ poles S.q c) ∧ ∀ n, (∀ i, nabla S f i ∈ poles S.q n) → ∀ i, f i ∈ poles S.q (n + c) := by
  obtain ⟨H, c, hH, band, h⟩ := exists_homotopy hq apart tame solvable
  refine ⟨c, fun f hf => ⟨⟨H f, hH.mem_rows hf, fun i => (h f hf i).1⟩, fun n hn i => ?_⟩⟩
  simpa using add_mem (poles_mono _ (c.le_add_left n) (h f hf i).2) (band n _ hn i)

theorem IsCrystal.lefschetz [IsAlgClosed K] (h : IsCrystal S Q g) {κ₀ κ₁ : Type*} [Fintype κ₀] [Fintype κ₁] {v₀ v₁} {B₀ : Matrix κ₀ κ₀ K}
    {B₁ : Matrix κ₁ κ₁ K} (h₀ : Represents (dwork Q 0 g) ⊥ (rows S.q ι ⊓ LinearMap.ker (nabla S)) v₀ B₀)
    (h₁ : Represents (dwork Q (Q - 1) g) ((rows S.q ι).map (nabla S)) (rows S.q ι) v₁ B₁) :
    ∑ α ∈ points S.q Q, (g.map (value S.q α)).trace = Q * B₀.trace - B₁.trace := by
  have hq := h.stable.toUnital
  have hQ := h.stable.one_lt
  obtain ⟨H, c, hH, -, hc⟩ := exists_homotopy hq h.apart h.tame h.solvable
  have s₁ := slope_dwork h.stable (Nat.sub_lt hQ.pos one_pos) h.isOver
  have m₀ {f} (hf : f ∈ rows S.q ι) := Submodule.smul_mem _ (Q : K) (dwork_mem_rows h.stable hQ.pos h.isOver hf)
  have key (n) (hn : c ≤ n) := euler (D := nabla S) (T₀ := (1 - H * nabla S) * (Q : K) • dwork Q 0 g)
    (T₁ := (1 - nabla S * H) * dwork Q (Q - 1) g) (B₀ := (Q : K) • B₀) (B₁ := B₁) (covec S.q n) (vec_mem_rows hq)
    (fun f hf => (sum_covec hq _).trans (funext fun i => hq.proj_eq_self (poles_mono _ hn (hc _ (m₀ hf) i).2)))
    (fun f hf => (sum_covec hq _).trans (funext fun i => hq.proj_eq_self (poles_mono _ hn (hc _ (s₁.mem_rows hf) i).1)))
    (fun f => by simp [h.dwork_nabla])
    ⟨h₀.span, h₀.free, fun a => by
      rw [Module.End.mul_apply, LinearMap.sub_apply, Module.End.mul_apply, LinearMap.smul_apply, (nabla S).map_smul, ← h.dwork_nabla,
        show nabla S (v₀ a) = 0 from (mem_of_represents h₀ a).2, sub_eq_zero.1 (h₀.eq a)]
      simp [Finset.smul_sum, mul_smul]⟩
    ⟨h₁.span, h₁.free, fun a => by
      rw [Module.End.mul_apply, LinearMap.sub_apply, sub_right_comm]
      exact sub_mem (h₁.eq a) ⟨_, hH.mem_rows (s₁.mem_rows (mem_of_represents h₁ a)), rfl⟩⟩
  have big := tendsto_pow_atTop_atTop_of_one_lt hQ
  have small := (tendsto_commutator hq (hH.mul s₁) (slope_nabla hq) (by
    have : (2 : ℝ) ≤ Q := by exact_mod_cast hQ
    rw [mul_one, inv_mul_lt_one₀] <;> linarith)).comp big
  have lim := (tendsto_finsetSum .univ fun i _ => tendsto_cartierTrace h.stable (h.isOver i i)).sub small
  rw [sub_zero, Finset.sum_comm] at lim
  refine tendsto_nhds_unique lim (tendsto_const_nhds.congr' ((big.eventually_ge_atTop c).mono fun j hj => ?_))
  have := key _ hj
  simp only [Function.comp, Finset.sum_sub_distrib, ← Finset.mul_sum, ← tr_dwork hq, tr, Module.End.mul_apply, LinearMap.sub_apply,
    LinearMap.smul_apply, Module.End.one_apply, h.dwork_nabla, map_sub, map_smul, Matrix.trace_smul, smul_eq_mul] at this ⊢
  linear_combination -this

end PCurvatureTheory.Trace
