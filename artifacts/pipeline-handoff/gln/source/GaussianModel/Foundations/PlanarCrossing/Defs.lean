import Mathlib

namespace GaussianFoundations.Seed

variable {ι : Type*}

def ofInt (K : Type*) [IntCast K] (Z : ι → ℤ) : ι → K := fun i => Z i

@[simp] lemma ofInt_apply (K : Type*) [IntCast K] (Z : ι → ℤ) (i : ι) : ofInt K Z i = Z i := rfl

def Near (ε : ℝ) (𝓕 : Finset (ι → ℤ)) (v : ι → ℝ) : Prop :=
  ∃ u ∈ Submodule.span ℝ (ofInt ℝ '' (𝓕 : Set (ι → ℤ))), ∀ i, |v i - u i| ≤ ε

def nearSpan (K : Type*) [Field K] (ε : ℝ) (𝓕 : Finset (ι → ℤ)) : Submodule K (ι → K) :=
  Submodule.span K (ofInt K '' {Z | Near ε 𝓕 (ofInt ℝ Z)})

def Rounds (ε : ℝ) (𝓕 : Finset (ι → ℤ)) (v : ι → ℝ) : Prop :=
  ∀ μ : ℝ, ∃ Z : ι → ℤ, Near ε 𝓕 (μ • v - ofInt ℝ Z)

def crossing (N : ℕ) (x : Fin 4 → Fin N) : ℤ := if x 0 = x 2 ∧ x 1 = x 3 then 1 else 0

def IsSquare {N : ℕ} (ab bc cd da ac bd : ℕ) (F : (Fin 4 → Fin N) → ℤ) : Prop :=
  ∃ (A : Fin N → Fin da → Fin ab → Fin ac → Bool) (B : Fin N → Fin ab → Fin bc → Fin bd → Bool)
    (C : Fin N → Fin bc → Fin cd → Fin ac → Bool) (D : Fin N → Fin cd → Fin da → Fin bd → Bool),
    ∀ x, F x = ∑ i, ∑ j, ∑ k, ∑ l, ∑ p, ∑ q,
      if A (x 0) l i p ∧ B (x 1) i j q ∧ C (x 2) j k p ∧ D (x 3) k l q then 1 else 0

def IsThin (δ : ℝ) (k : ℕ) (F : (Fin 4 → Fin (2 ^ k)) → ℤ) : Prop :=
  ∃ (θ : ℝ) (ab bc cd da ac bd : ℕ), 0 ≤ θ ∧ θ ≤ 1 ∧ IsSquare ab bc cd da ac bd F ∧
    (ab : ℝ) ≤ 2 ^ ((θ + δ) * k) ∧ (cd : ℝ) ≤ 2 ^ ((θ + δ) * k) ∧
    (bc : ℝ) ≤ 2 ^ ((1 - θ + δ) * k) ∧ (da : ℝ) ≤ 2 ^ ((1 - θ + δ) * k) ∧
    (ac : ℝ) ≤ 2 ^ (δ * k) ∧ (bd : ℝ) ≤ 2 ^ (δ * k)

def CrossingBuilt : Prop :=
  ∀ δ : ℝ, 0 < δ → ∀ C : ℝ, ∀ᶠ k : ℕ in Filter.atTop, ∃ 𝓕 : Finset ((Fin 4 → Fin (2 ^ k)) → ℤ),
    (𝓕.card : ℝ) ≤ 2 ^ (δ * k) ∧ (∀ F ∈ 𝓕, IsThin δ k F) ∧
    ofInt ℚ (crossing (2 ^ k)) ∈ nearSpan ℚ (2 ^ (-(C * k))) 𝓕

def Claim : Prop := ¬ CrossingBuilt

end GaussianFoundations.Seed
