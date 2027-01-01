import Mathlib

namespace PadicSections
namespace G

open Finset

noncomputable def MultiJacobiSum {F R : Type} [Field F] [Fintype F] [DecidableEq F] [CommRing R] {c : ℕ}
    (χ : Fin c → MulChar F R) : R :=
  ∑ x ∈ (univ : Finset (Fin c → F)).filter (fun x => ∑ i, x i = 1), ∏ i, χ i (x i)

def JacobiSumDropVariable : Prop :=
  ∀ (F R : Type) [Field F] [Fintype F] [DecidableEq F] [CommRing R] [IsDomain R] (c : ℕ)
    (χ : Fin (c + 1) → MulChar F R), ∏ i, χ i = 1 → χ (Fin.last c) ≠ 1 →
    MultiJacobiSum χ = -(χ (Fin.last c) (-1)) * MultiJacobiSum (fun i : Fin c => χ i.castSucc)

def JacobiSumGaussTrivialProduct : Prop :=
  ∀ (F R : Type) [Field F] [Fintype F] [DecidableEq F] [CommRing R] [IsDomain R] (c : ℕ)
    (χ : Fin c → MulChar F R) (ψ : AddChar F R), ψ.IsPrimitive → ∏ i, χ i = 1 → (∃ i, χ i ≠ 1) →
    MultiJacobiSum χ * (Fintype.card F : R) = -∏ i, gaussSum (χ i) ψ

def JacobiSumAllTrivial : Prop :=
  ∀ (F R : Type) [Field F] [Fintype F] [DecidableEq F] [CommRing R] (c : ℕ),
    MultiJacobiSum (fun _ : Fin c => (1 : MulChar F R)) * (Fintype.card F : R) =
      ((Fintype.card F : R) - 1) ^ c - (-1) ^ c

def JacobiSumGaussForm : Prop :=
  ∀ (F R : Type) [Field F] [Fintype F] [DecidableEq F] [CommRing R] [IsDomain R] (c : ℕ)
    (χ : Fin c → MulChar F R) (ψ : AddChar F R), ψ.IsPrimitive → ∏ i, χ i ≠ 1 →
    MultiJacobiSum χ * gaussSum (∏ i, χ i) ψ = ∏ i, gaussSum (χ i) ψ

def HasseDavenportLifting : Prop :=
  ∀ (F F' R : Type) [Field F] [Fintype F] [Field F'] [Fintype F'] [Algebra F F']
    [CommRing R] [IsDomain R] (χ : MulChar F R) (ψ : AddChar F R), ψ ≠ 1 →
    -gaussSum (MulChar.ofUnitHom (χ.toUnitHom.comp (Units.map (Algebra.norm F (S := F')))))
        (ψ.compAddMonoidHom (Algebra.trace F F').toAddMonoidHom) =
      (-gaussSum χ ψ) ^ Module.finrank F F'

def AddsWithoutCarry (p : ℕ) (t : List ℕ) : Prop := ∀ j : ℕ, (t.map (fun x => x / p ^ j % p)).sum < p

def JacobiSumModPrime : Prop :=
  ∀ (F R : Type) [Field F] [Fintype F] [DecidableEq F] [CommRing R] (π : R →+* F)
    (ω : MulChar F R), (∀ x : F, x ≠ 0 → π (ω x) = x) →
    ∀ (c : ℕ) (t : Fin c → ℕ), 1 ≤ c → (∀ i, 1 ≤ t i ∧ t i ≤ Fintype.card F - 2) →
      ((∑ i, t i ≤ Fintype.card F - 1 →
        ∃ ε : F, (ε = 1 ∨ ε = -1) ∧
          π (MultiJacobiSum (fun i => ω ^ (Fintype.card F - 1 - t i))) =
            ε * ((Nat.multinomial univ (Fin.snoc t (Fintype.card F - 1 - ∑ i, t i) :
              Fin (c + 1) → ℕ) : ℕ) : F)) ∧
       (Fintype.card F - 1 < ∑ i, t i →
          π (MultiJacobiSum (fun i => ω ^ (Fintype.card F - 1 - t i))) = 0))

def LucasMultinomialNoCarry : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (c : ℕ) (a : Fin c → ℕ),
    ((Nat.multinomial univ a : ℕ) : ZMod p) ≠ 0 ↔ AddsWithoutCarry p (List.ofFn a)

def DigitComplementNoCarry : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (n c : ℕ) (t : Fin c → ℕ), (∀ i, t i < p ^ n) →
    (AddsWithoutCarry p (List.ofFn t) → ∑ i, t i ≤ p ^ n - 1) ∧
    (∑ i, t i ≤ p ^ n - 1 →
      (AddsWithoutCarry p (List.ofFn (Fin.snoc t (p ^ n - 1 - ∑ i, t i) : Fin (c + 1) → ℕ)) ↔
        AddsWithoutCarry p (List.ofFn t)))

def FrobeniusOrbitExponentList (p a k : ℕ) : List ℕ :=
  (List.range a).flatMap (fun i => List.replicate (p - 1) (k * p ^ i % (p ^ a - 1)))

def ReplicatedExponentList (p a k t : ℕ) : List ℕ :=
  List.replicate (p - 1 - t % p) (k % (p ^ a - 1)) ++ [t]

def NoCarryOnlyExponentOne : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (a n : ℕ), 1 ≤ a → 1 < n → n ∣ p ^ a - 1 →
    (∀ i, 0 < i → i < a → ¬ n ∣ p ^ i - 1) →
    ∀ k, 1 ≤ k → k ≤ p ^ a - 2 →
      ((AddsWithoutCarry p (FrobeniusOrbitExponentList p a k) ∧
        ∀ j, 1 ≤ j → j < n → AddsWithoutCarry p (ReplicatedExponentList p a k (j * ((p ^ a - 1) / n)))) ↔ k = 1)

def PowerRootCountCharSum : Prop :=
  ∀ (F R : Type) [Field F] [Fintype F] [DecidableEq F] [CommRing R] [IsDomain R]
    (d : ℕ) (χ : MulChar F R), d ∣ Fintype.card F - 1 → χ ^ d = 1 →
    (∀ k, 0 < k → k < d → χ ^ k ≠ 1) → ∀ y : F, y ≠ 0 →
      (((univ : Finset F).filter (fun w => w ^ d = y)).card : R) =
        ∑ k ∈ range d, (χ ^ k) y

theorem jacobiSum_residue_ne_zero_iff_addsWithoutCarry (hM : JacobiSumModPrime) (hL : LucasMultinomialNoCarry) (hD : DigitComplementNoCarry)
    {F R : Type} [Field F] [Fintype F] [DecidableEq F] [CommRing R] (π : R →+* F)
    (ω : MulChar F R) (hω : ∀ x : F, x ≠ 0 → π (ω x) = x)
    (p n : ℕ) [Fact p.Prime] [CharP F p] (hQ : Fintype.card F = p ^ n)
    (c : ℕ) (t : Fin c → ℕ) (hc : 1 ≤ c) (ht : ∀ i, 1 ≤ t i ∧ t i ≤ Fintype.card F - 2) :
    π (MultiJacobiSum (fun i => ω ^ (Fintype.card F - 1 - t i))) ≠ 0 ↔ AddsWithoutCarry p (List.ofFn t) := by
  have hcast : ∀ m : ℕ, ((m : F) = 0 ↔ (m : ZMod p) = 0) := fun m => by
    rw [CharP.cast_eq_zero_iff F p, CharP.cast_eq_zero_iff (ZMod p) p]
  obtain ⟨h1, h2⟩ := hM F R π ω hω c t hc ht
  have hlt : ∀ i, t i < p ^ n := fun i => by
    have := (ht i).2; have : 2 ≤ Fintype.card F := Fintype.one_lt_card; omega
  obtain ⟨hD1, hD2⟩ := hD p n c t hlt
  constructor
  · intro hJ
    by_cases hle : ∑ i, t i ≤ Fintype.card F - 1
    · obtain ⟨ε, hε, hE⟩ := h1 hle
      have hle' : ∑ i, t i ≤ p ^ n - 1 := hQ ▸ hle
      rw [← hD2 hle', ← hL p]
      intro h0
      apply hJ
      rw [hE, hQ, (hcast _).mpr h0, mul_zero]
    · exact absurd (h2 (by omega)) hJ
  · intro hnc
    have hle' := hD1 hnc
    have hle : ∑ i, t i ≤ Fintype.card F - 1 := hQ ▸ hle'
    obtain ⟨ε, hε, hE⟩ := h1 hle
    rw [hE]
    have hm := (hL p (c + 1) _).mpr ((hD2 hle').mpr hnc)
    have hm' : ((Nat.multinomial univ (Fin.snoc t (Fintype.card F - 1 - ∑ i, t i) :
        Fin (c + 1) → ℕ) : ℕ) : F) ≠ 0 := by
      rw [Ne, hcast, hQ]; exact hm
    have hεz : ε ≠ 0 := by rcases hε with h | h <;> simp [h]
    exact mul_ne_zero hεz hm'

end G
end PadicSections
