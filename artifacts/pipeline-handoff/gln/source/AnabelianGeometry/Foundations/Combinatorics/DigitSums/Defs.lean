import Mathlib

noncomputable section

namespace PadicSections
namespace G
namespace DigitNearestInteger

open Finset

def bg (q : ℕ) : Finset (Fin 3 → ℤ) :=
  (range q).biUnion fun d =>
    {![(d : ℤ), 0, (q : ℤ) - 1], ![(d : ℤ), (q : ℤ) - 1, 0], ![(d : ℤ), (q : ℤ) - 1, (q : ℤ) - 1]}

def nd (t : ℝ) : ℝ := |t - round t|

def sh (q : ℕ) (θ : Fin 3 → ℝ) : ℂ :=
  ((bg q).card : ℂ)⁻¹ * ∑ d ∈ bg q,
    Complex.exp (2 * Real.pi * Complex.I * ((∑ w, (d w : ℝ) * θ w : ℝ) : ℂ))

def D1 : Prop :=
  ∀ q : ℕ, 2 ≤ q → ∀ θ : Fin 3 → ℝ,
    ‖sh q θ‖ ^ 2 ≤ 1 - 8 / (9 * (q : ℝ) ^ 2) * ∑ w, nd (((q : ℝ) - 1) * θ w) ^ 2

def D2 : Prop :=
  ∀ q n : ℕ, 2 ≤ q → 1 ≤ n → ∀ (x : ℤ) (θ : ℕ → ℝ) (c : ℕ → ℤ),
    (∀ i, θ (i + n) = θ i) →
    (∀ i, ∃ z : ℤ, θ i = (q : ℝ) ^ i * x / ((q : ℝ) ^ n - 1) + z) →
    (∀ i, (c i : ℝ) = q * θ i - θ (i + 1)) →
    ((q : ℤ) ^ n - 1) ∣ x - ∑ i ∈ range n, c i * (q : ℤ) ^ (n - 1 - i)

def D3 : Prop :=
  ∀ (q n : ℕ) (C : ℝ), 1 ≤ q → ∀ (θ : ℕ → ℝ) (c : ℕ → ℤ),
    (∀ i, -1/2 ≤ θ i ∧ θ i < 1/2) →
    (∀ i, (c i : ℝ) = q * θ i - θ (i + 1)) →
    ∑ i ∈ range n, θ i ^ 2 ≤ C →
    (∀ i, |c i| ≤ q) ∧ (((range n).filter fun i => c i ≠ 0).card : ℝ) ≤ 4 * (q : ℝ) ^ 2 * C

end DigitNearestInteger
end G
end PadicSections
