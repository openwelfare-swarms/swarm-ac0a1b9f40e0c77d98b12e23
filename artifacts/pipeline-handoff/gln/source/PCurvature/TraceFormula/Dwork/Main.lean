import PCurvature.TraceFormula.Dwork.TeichmullerPoints

namespace PCurvatureTheory.Trace
open Polynomial Filter Topology
open scoped PowerSeries
variable {K : Type*} [NormedField K]

noncomputable def cartierTrace (q : K[X]) (Q a : ℕ) (g : K⟦X⟧) (n : ℕ) : K :=
  ∑ k ∈ Finset.range ((q.natDegree + 1) * n),
    PowerSeries.coeff k ((q : K⟦X⟧) ^ n * cartier Q a (PowerSeries.X ^ k * (q : K⟦X⟧)⁻¹ ^ n * g))

theorem Series.cartierTrace_eq {M a : ℕ} (ha : a < M + 1) (q : K[X]) (g : K⟦X⟧) (n : ℕ) : cartierTrace q (M + 1) a g n =
    ∑ k ∈ Finset.range ((q.natDegree + 1) * n),
      PowerSeries.coeff (M * k + a) ((expand K (M + 1) q : K⟦X⟧) ^ n * ((q : K⟦X⟧)⁻¹ ^ n * g)) :=
  Finset.sum_congr rfl fun k _ => by
    rw [← coe_pow, ← Series.cartier_stretch_mul ha, coeff_cartier, mul_assoc, mul_left_comm, add_one_mul, add_right_comm,
      PowerSeries.coeff_X_pow_mul, map_pow, coe_pow]

theorem Series.tendsto_cartierTrace_sub [IsUltrametricDist K] {q : K[X]} {M a : ℕ} {g : K⟦X⟧} {b : ℝ} (h : Stable q (M + 1))
    (hg : Bd b g) (ha : a < M + 1) :
    Tendsto (fun j => ∑ k ∈ Finset.range ((q.natDegree + 1) * (M + 1) ^ j),
      PowerSeries.coeff (M * k + a) ((q : K⟦X⟧) ^ (M * (M + 1) ^ j) * g) - cartierTrace q (M + 1) a g ((M + 1) ^ j)) atTop (𝓝 0) := by
  obtain ⟨δ, hδ, d⟩ := Series.exists_bd_pow h
  refine squeeze_zero_norm (a := (δ · * b)) (fun j => ?_) (by simpa using hδ.mul_const b)
  have := (d j).mul ((h.bd_inv_pow ((M + 1) ^ j)).unit_mul hg)
  simp only [coe_sub, coe_pow] at this
  rw [sub_mul, ← pow_mul, add_one_mul, pow_add, mul_assoc, h.cancel] at this
  rw [Series.cartierTrace_eq ha, ← Finset.sum_sub_distrib]
  exact IsUltrametricDist.norm_sum_le_of_forall_le_of_nonneg this.nonneg fun k _ => by rw [← map_sub]; exact this _

theorem tendsto_cartierTrace [IsUltrametricDist K] [CompleteSpace K] [CharZero K] [IsAlgClosed K] {q : K[X]} {Q : ℕ} {g : K⟦X⟧}
    (h : Stable q Q) (hg : Over q g) :
    Tendsto (fun j => Q * cartierTrace q Q 0 g (Q ^ j) - cartierTrace q Q (Q - 1) g (Q ^ j)) atTop (𝓝 (∑ α ∈ points q Q, value q α g)) := by
  obtain ⟨M, rfl⟩ := Nat.exists_eq_add_one.2 h.one_lt.pos
  have hM : 0 < M := by simpa using h.one_lt
  have ⟨ε, hε, b, w⟩ := hg
  obtain ⟨Z, hZ, sum⟩ := Series.exists_sum_roots (K := K) hM
  have top : Tendsto (fun j => M * (M + 1) ^ j) atTop atTop := (tendsto_pow_atTop_atTop_of_one_lt h.one_lt).const_mul_atTop' hM
  have main : Tendsto (fun j => ∑ α ∈ Z, (numer q (M * (M + 1) ^ j) g).eval α) atTop (𝓝 (∑ α ∈ points q (M + 1), value q α g)) := by
    rw [show points q (M + 1) = Z.filter (‖q.eval ·‖ = 1) by ext; simp [mem_points h.one_lt, hZ], Finset.sum_filter]
    refine tendsto_finsetSum _ fun α e => ?_
    rw [hZ] at e
    have hα : ‖α‖ ≤ 1 := not_lt.1 fun lt => (lt_self_pow₀ lt h.one_lt).ne (by rw [← norm_pow, e])
    split_ifs with hu
    · have : q.eval α ≠ 0 := norm_ne_zero_iff.1 (by simp [hu])
      simpa [this] using ((Series.tendsto_value h.toUnital hα hu hg).comp top).mul (Series.tendsto_eval_pow h hα e hu)
    · exact (Series.tendsto_numer_zero h.toUnital hα hu hg).comp top
  have last := (squeeze_zero_norm (fun n => w n _ le_rfl) (Series.tendsto_decay hε b)).comp top
  have := ((main.sub last).sub ((Series.tendsto_cartierTrace_sub h w.bd M.succ_pos).const_mul (M + 1 : K))).add
    (Series.tendsto_cartierTrace_sub h w.bd M.lt_add_one)
  simp only [mul_zero, sub_zero, add_zero, Function.comp] at this
  refine this.congr fun j => ?_
  have shift := Finset.sum_range_sub (fun k => PowerSeries.coeff (M * k) ((q : K⟦X⟧) ^ (M * (M + 1) ^ j) * g))
    ((q.natDegree + 1) * (M + 1) ^ j)
  simp only [Finset.sum_sub_distrib, mul_add_one M, mul_zero] at shift
  rw [numer, mul_left_comm _ M, sum _ _ (by positivity), Nat.add_sub_cancel, Nat.cast_succ]
  linear_combination shift

end PCurvatureTheory.Trace
