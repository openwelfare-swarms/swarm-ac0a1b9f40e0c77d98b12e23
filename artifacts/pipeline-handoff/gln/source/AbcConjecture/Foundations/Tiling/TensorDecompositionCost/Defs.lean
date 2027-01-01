module

public import AbcConjecture.Foundations.Tiling.WeightedValues

@[expose] public section

open Finset Filter Topology
noncomputable section
namespace AbcFoundations.Tiling
variable {V P : Type} {X Y : V → Type} [Fintype V] [DecidableEq V] [∀ v, Fintype (X v)] [∀ v, Fintype (Y v)]

def PowDvdEntries (ℓ : ℕ) (m : ℤ) (T : (∀ v, X v) → ℚ) : Prop := ∀ x, padicNorm ℓ (T x) ≤ (ℓ : ℚ) ^ (-m)

def minimalDecompositionCostValue (F : PFun P) (ℓ : ℕ) (G : ℝ) (T : (∀ v, X v) → ℚ) (y : V → P) : ℝ :=
  sInf {r | ∃ (J : ℕ) (t : Fin J → (∀ v, X v) → ℚ) (m : Fin J → ℤ), (∀ j, t j ≠ 0 ∧ PowDvdEntries ℓ (m j) (t j)) ∧
    T = ∑ j, t j ∧ r = G * Real.log (∑ j, Real.exp ((F.val (at' (t j) y) - m j) / G))}

def cl (F : PFun P) (ℓ : ℕ) (G : ℝ) (T : (∀ v, X v) → ℚ) (y : V → P) : ℝ :=
  sInf {r | ∃ n : ℕ, 0 < n ∧ r = minimalDecompositionCostValue F ℓ G (pw n T) y / n}

structure Cat (V : Type) where
  m : ℕ
  S : Fin m → Finset V
  n : Fin m → ℕ

def Cat.unitTensorProduct (z : Cat V) : (V → ∀ i, Fin (z.n i + 1)) → ℚ :=
  tensorProdFamily (X := fun i _ => Fin (z.n i + 1)) fun i => unitOn (z.S i)

def decompositionValueHat (F : PFun P) (ℓ : ℕ) (G : ℝ) (T : (∀ v, X v) → ℚ) (y : V → P) : ℝ :=
  sInf {r | ∃ z : Cat V, r = cl F ℓ G (kr T z.unitTensorProduct) y - F.val (at' z.unitTensorProduct y)}

def Tame (F : PFun P) (ℓ : ℕ) (G : ℝ) (y : V → P) : Prop := ∀ z : Cat V, F.val (at' z.unitTensorProduct y) ≤ cl F ℓ G z.unitTensorProduct y

theorem Cat.unitTensorProduct_ne_zero (z : Cat V) : z.unitTensorProduct ≠ 0 := kroneckerPi_ne_zero fun _ => unitOn_ne_zero _
theorem Cat.integral (z : Cat V) : Integral z.unitTensorProduct := Integral.integral_kroneckerPi fun _ => integral_unitOn _

end AbcFoundations.Tiling
