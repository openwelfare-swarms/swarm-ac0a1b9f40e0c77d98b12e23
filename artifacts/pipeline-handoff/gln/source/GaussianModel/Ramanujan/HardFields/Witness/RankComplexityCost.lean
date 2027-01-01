import GaussianModel.Ramanujan.HardFields.Witness.ZariskiClosure
import GaussianModel.Ramanujan.HardFields.Witness.Duality

set_option maxSynthPendingDepth 3

noncomputable section

namespace RamanujanBound.HardFields.Witness

open Matrix GaussianFoundations.Cost

variable {K N ι κ ι' κ' : Type} [Field K] [Fintype N] [Fintype κ] [Fintype κ']

def flatRank (X : Matrix ι κ (Matrix N N K)) : ℕ := (comp ι κ N N K X).rank

theorem comp_mul {ν : Type} (X : Matrix ι κ (Matrix N N K)) (Y : Matrix κ ν (Matrix N N K)) :
    comp ι ν N N K (X * Y) = comp ι κ N N K X * comp κ ν N N K Y := by
  ext; simp [mul_apply, Matrix.sum_apply, Fintype.sum_prod_type]

theorem flatRank_mul_le_left (X : Matrix ι κ (Matrix N N K)) (Y : Matrix κ κ' (Matrix N N K)) : flatRank (X * Y) ≤ flatRank X := by
  rw [flatRank, comp_mul]; exact rank_mul_le_left ..

theorem flatRank_mul_le_right (X : Matrix ι κ (Matrix N N K)) (Y : Matrix κ κ' (Matrix N N K)) : flatRank (X * Y) ≤ flatRank Y := by
  rw [flatRank, comp_mul]; exact rank_mul_le_right ..

theorem flatRank_add_le (X Y : Matrix ι κ (Matrix N N K)) : flatRank (X + Y) ≤ flatRank X + flatRank Y := by
  refine le_trans (Submodule.finrank_mono ?_) (Submodule.finrank_add_le_finrank_add_finrank ..)
  rw [show comp ι κ N N K (X + Y) = comp ι κ N N K X + comp ι κ N N K Y from rfl, mulVecLin_add]
  exact LinearMap.range_add_le ..

variable (𝓜 : Submodule K (Matrix N N K))

def near (k : ℕ) : Set (Matrix ι κ (Matrix N N K)) := {X | ∃ E, flatRank E ≤ k ∧ ∀ i j, X i j - E i j ∈ 𝓜}

variable {𝓜} {k l : ℕ}

theorem near_of_rank {X : Matrix ι κ (Matrix N N K)} (h : flatRank X ≤ k) : X ∈ near 𝓜 k := ⟨X, h, by simp⟩

theorem near_of_mem {X : Matrix ι κ (Matrix N N K)} (h : ∀ i j, X i j ∈ 𝓜) : X ∈ near 𝓜 0 := ⟨0, rank_zero.le, by simpa⟩

variable [DecidableEq N]

variable (K N) in
abbrev Alg := TrivSqZeroExt K (Matrix N N K)

def tau (X : Matrix ι κ (Matrix N N K)) : Matrix ι κ (Alg K N) := X.map .inr

def first (X : Matrix ι κ (Alg K N)) : Matrix ι κ (Matrix N N K) := X.map fun x => x.fst • 1

def second : Matrix ι κ (Alg K N) →ₗ[K] Matrix ι κ (Matrix N N K) := (TrivSqZeroExt.sndHom K _).mapMatrix

theorem second_mul {ν : Type} (X : Matrix ι κ (Alg K N)) (Y : Matrix κ ν (Alg K N)) :
    second (X * Y) = first X * second Y + second X * first Y := by
  ext1 i j; simp [second, first, mul_apply, TrivSqZeroExt.snd_sum, Finset.sum_add_distrib]

variable [Fintype ι] [Fintype ι']

variable (𝓜) in
def Bounded (k : ℕ) (X : Matrix ι κ (Alg K N)) : Prop :=
  ∀ (μ ν : Type) [Fintype ν] (Y : Matrix μ ι (Alg K N)) (Y' : Matrix κ ν (Alg K N)), second (Y * X * Y') ∈ zariskiClosure₂ K (near 𝓜 k)

theorem Bounded.self {X : Matrix ι κ (Alg K N)} (h : Bounded 𝓜 k X) : second X ∈ zariskiClosure₂ K (near 𝓜 k) := by
  classical
  exact (congrArg (second · ∈ zariskiClosure₂ K (near 𝓜 k)) ((Matrix.mul_one _).trans (Matrix.one_mul X))).mp (h ι κ 1 1)

theorem exists_bounded (X : Matrix ι κ (Alg K N)) : ∃ k, Bounded 𝓜 k X :=
  ⟨Fintype.card (κ × N) + Fintype.card (κ × N), fun _ _ _ Y Y' => subset_zariskiClosure <| near_of_rank <| by
    rw [second_mul]
    exact (flatRank_add_le ..).trans
      (add_le_add ((flatRank_mul_le_left ..).trans (rank_le_card_width _)) ((flatRank_mul_le_left ..).trans (rank_le_card_width _)))⟩

theorem bounded_tau {X : Matrix ι κ (Matrix N N K)} (h : X ∈ near 𝓜 k) : Bounded 𝓜 k (tau X) := by
  obtain ⟨E, r, h⟩ := h
  refine fun μ ν _ Y Y' => subset_zariskiClosure ⟨first Y * E * first Y', (flatRank_mul_le_left ..).trans ((flatRank_mul_le_right ..).trans r), fun i j => ?_⟩
  have : ∑ b, (Y' b j).fst • ∑ a, (Y i a).fst • (X a b - E a b) ∈ 𝓜 :=
    sum_mem fun b _ => 𝓜.smul_mem _ (sum_mem fun a _ => 𝓜.smul_mem _ (h a b))
  simpa [second, first, tau, mul_apply, TrivSqZeroExt.snd_sum, TrivSqZeroExt.fst_sum, smul_sub] using this

variable (𝓜) in
def cost : MatFun (Alg K N) := fun _ _ _ _ X => (sInf {k | Bounded 𝓜 k X} : ℕ)

theorem cost_auxiliaryRank_le_of_bounded {X : Matrix ι κ (Alg K N)} (h : Bounded 𝓜 k X) : cost 𝓜 X ≤ k := Nat.cast_le.2 (Nat.sInf_le h)

variable (𝓜)

theorem cost_exists_bounded_eq_leastBound (X : Matrix ι κ (Alg K N)) : ∃ k, Bounded 𝓜 k X ∧ cost 𝓜 X = k := ⟨_, Nat.sInf_mem (exists_bounded X), rfl⟩

theorem cost_leastBound_mono {X : Matrix ι κ (Alg K N)} {X' : Matrix ι' κ' (Alg K N)} (h : ∀ k, Bounded 𝓜 k X' → Bounded 𝓜 k X) :
    cost 𝓜 X ≤ cost 𝓜 X' :=
  let ⟨k, b, e⟩ := cost_exists_bounded_eq_leastBound 𝓜 X'; e ▸ cost_auxiliaryRank_le_of_bounded (h k b)

theorem isMono_auxiliaryRank_for_cost [Infinite K] : IsMono (cost 𝓜) where
  left f m := cost_leastBound_mono 𝓜 fun k h μ ν _ Y Y' => by simpa only [Matrix.mul_assoc] using h μ ν (Y * f) Y'
  right m a := cost_leastBound_mono 𝓜 fun k h μ ν _ Y Y' => by simpa only [Matrix.mul_assoc] using h μ ν Y (a * Y')
  tri {ι ι' κ κ'} _ _ _ _ a x b := cost_leastBound_mono 𝓜 fun k h μ ν _ Y Y' => by
    classical
    refine mem_zariskiClosure_of_line (y := second (Y * fromBlocks (0 : Matrix ι κ _) x 0 (0 : Matrix ι' κ' _) * Y')) fun t ht => ?_
    let P : Matrix (ι ⊕ ι') (ι ⊕ ι') (Alg K N) := fromBlocks (t • 1) 0 0 1
    let Q : Matrix (κ ⊕ κ') (κ ⊕ κ') (Alg K N) := fromBlocks (t⁻¹ • 1) 0 0 1
    have e : P * fromBlocks a x 0 b * Q = fromBlocks a 0 0 b + t • fromBlocks 0 x 0 0 := by
      simp [P, Q, fromBlocks_multiply, fromBlocks_smul, fromBlocks_add, ht]
    have : second (Y * (P * fromBlocks a x 0 b * Q) * Y') ∈ zariskiClosure₂ K (near 𝓜 k) := by
      simpa only [Matrix.mul_assoc] using h μ ν (Y * P) (Q * Y')
    rwa [e, Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul, LinearMap.map_add, LinearMap.map_smul] at this

theorem cost_leastBound_fromBlocks_le (a : Matrix ι κ (Alg K N)) (b : Matrix ι' κ' (Alg K N)) : cost 𝓜 (fromBlocks a 0 0 b) ≤ cost 𝓜 a + cost 𝓜 b := by
  obtain ⟨k, h, e⟩ := cost_exists_bounded_eq_leastBound 𝓜 a
  obtain ⟨l, h', e'⟩ := cost_exists_bounded_eq_leastBound 𝓜 b
  rw [e, e', ← Nat.cast_add]
  refine cost_auxiliaryRank_le_of_bounded fun μ ν _ Y Y' => ?_
  rw [show Y * fromBlocks a 0 0 b * Y' = Y.toCols₁ * a * Y'.toRows₁ + Y.toCols₂ * b * Y'.toRows₂ by ext1; simp [mul_apply],
    LinearMap.map_add]
  refine add_mem_zariskiClosure ?_ (h _ _ _ _) (h' _ _ _ _)
  rintro X ⟨E, r, m⟩ X' ⟨E', r', m'⟩
  exact ⟨E + E', (flatRank_add_le ..).trans (add_le_add r r'), fun i j => by simpa [add_sub_add_comm] using add_mem (m i j) (m' i j)⟩

theorem exists_rankFun [Infinite K] (σ : Matrix ι κ (Matrix N N K)) {δ : ℝ}
    (h : ∀ n k : ℕ, 0 < n → (blockDiagonal fun _ : Fin n => σ) ∈ zariskiClosure₂ K (near 𝓜 k) → δ * n ≤ k) :
    ∃ r : MatFun (Alg K N), IsRankFun r ∧ δ ≤ r (tau σ) ∧
      ∀ {μ ν : Type} [Fintype μ] [Fintype ν] {X : Matrix μ ν (Matrix N N K)} {k}, X ∈ near 𝓜 k → r (tau X) ≤ k := by
  obtain ⟨r, a, b, c⟩ := (isMono_auxiliaryRank_for_cost 𝓜).exists_rankFun (cost_leastBound_fromBlocks_le 𝓜) (tau σ) (ε := δ) fun n hn => by
    classical
    obtain ⟨k, b, e⟩ := cost_exists_bounded_eq_leastBound 𝓜 (blockDiagonal fun _ : Fin n => tau σ)
    refine e ▸ h n k hn ?_
    convert b.self
    ext1; simp [second, tau, blockDiagonal_apply, apply_ite TrivSqZeroExt.snd]
  exact ⟨r, a, b, fun h => (c _).trans (cost_auxiliaryRank_le_of_bounded (bounded_tau h))⟩

end RamanujanBound.HardFields.Witness
