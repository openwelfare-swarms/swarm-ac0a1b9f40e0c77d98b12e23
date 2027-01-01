import Mathlib
import AnabelianGeometry.Foundations.Statements.ProLReconstruction.AbsoluteGaloisGroup

noncomputable section

namespace PadicSections
namespace G
namespace KummerReductionSourceData

open HE

abbrev Idx (J t : ℕ) : Type := (Fin J × Fin 3) ⊕ Fin t

structure Src (K : Type) [Field K] where
  k : Type
  [fk : Field k]
  [ak : Algebra k K]
  c : k
  S : Set (ValuationSubring K)
  J : ℕ
  t : ℕ
  h : Idx J t → K
  cw : Fin 3 → k
  la : Fin J → (n : ℕ) → ZMod n
  s : Fin t → Fin 3 → (n : ℕ) → ZMod (Nat.card k ^ n - 1)

attribute [instance] Src.fk Src.ak

variable {K : Type} [Field K]

def PlacesOverSubfield (k : Type) [Field k] [Algebra k K] : Set (ValuationSubring K) :=
  {v | v ≠ ⊤ ∧ ∀ x : k, algebraMap k K x ∈ v}

def SrcAx (p : ℕ) (X : Src K) : Prop :=
  Finite X.k ∧ CharP X.k p ∧ B.IsFunField X.k K ∧ X.c ≠ 0 ∧ X.c ≠ 1 ∧
  X.S.Finite ∧ X.S.Nonempty ∧ X.S ⊆ PlacesOverSubfield (K := K) X.k ∧
  (∀ i, X.h i ≠ 0 ∧ ∀ v ∈ PlacesOverSubfield (K := K) X.k, v ∉ X.S → v.valuation (X.h i) = 1) ∧
  (∀ w, X.cw w ≠ 0) ∧
  (∀ j m n, 1 ≤ n → m ∣ n → ZMod.cast (X.la j n) = X.la j m) ∧
  (∀ i w m n, 1 ≤ n → m ∣ n → ZMod.cast (X.s i w n) = X.s i w m)

abbrev qq (X : Src K) : ℕ := Nat.card X.k

def xa (X : Src K) (n : ℕ) (a : Fin 3 → ZMod (qq X ^ n - 1)) : Idx X.J X.t → ZMod (qq X ^ n - 1)
  | Sum.inl (j, w) => (qq X : ZMod (qq X ^ n - 1)) ^ (X.la j n).val * a w
  | Sum.inr i => ∑ w, X.s i w n * a w

def ba (X : Src K) (n : ℕ) (a : Fin 3 → ZMod (qq X ^ n - 1)) : K :=
  (∏ w, algebraMap X.k K (X.cw w) ^ (a w).val) * ∏ i, X.h i ^ (xa X n a i).val

def Far (X : Src K) : Prop :=
  ∀ j j', j ≠ j' → ¬ ∃ m : ℤ, ∀ n, 1 ≤ n → X.la j n - X.la j' n = (m : ZMod n)

def Ind (X : Src K) : Prop :=
  ∀ (kk : Fin X.t → ℤ), kk ≠ 0 → ∀ N₁ : ℕ, 1 ≤ N₁ → ∀ (M : ℕ) (cc : Fin M → Fin 3 → ℤ)
    (mu : Fin M → (n : ℕ) → ZMod n), (∀ m a b, 1 ≤ b → a ∣ b → ZMod.cast (mu m b) = mu m a) →
    ¬ ∀ n, 1 ≤ n → ∀ w,
      (N₁ : ZMod (qq X ^ n - 1)) * ∑ i, (kk i : ZMod (qq X ^ n - 1)) * X.s i w n =
        ∑ m, (cc m w : ZMod (qq X ^ n - 1)) * (qq X : ZMod (qq X ^ n - 1)) ^ (mu m n).val

def Free (X : Src K) : Prop :=
  (∃ i, X.h (Sum.inr i) ∉ Set.range (algebraMap X.k K)) ∨ ∃ j j', j ≠ j' ∧ X.h (Sum.inl (j, 0)) ∉ Set.range (algebraMap X.k K) ∧
    X.h (Sum.inl (j', 0)) ∉ Set.range (algebraMap X.k K)

open Classical in
def resid (v : ValuationSubring K) (b : K) : IsLocalRing.ResidueField v :=
  if hb : b ∈ v then IsLocalRing.residue v ⟨b, hb⟩ else 0

def Pts (k : Type) [Field k] [Algebra k K] (S : Set (ValuationSubring K)) (Qm : ℕ) :
    Set (Σ v : ValuationSubring K, IsLocalRing.ResidueField v →+* AlgebraicClosure k) :=
  {x | x.1 ∈ PlacesOverSubfield (K := K) k ∧ x.1 ∉ S ∧
    (∀ a : k, x.2 (resid x.1 (algebraMap k K a)) = algebraMap k (AlgebraicClosure k) a) ∧
    ∀ y, x.2 y ^ Qm = x.2 y}

structure TeichmullerMapData (k : Type) [Field k] (p : ℕ) [Fact p.Prime] where
  om : AlgebraicClosure k → PadicAlgCl p
  mul : ∀ x y, om (x * y) = om x * om y
  zero : om 0 = 0
  root : ∀ x, x ≠ 0 → ∃ n, 1 ≤ n ∧ om x ^ (p ^ n - 1) = 1
  sep : ∀ x y, ‖om x - om y‖ < 1 → x = y

variable {p : ℕ} [Fact p.Prime]

def sm (k : Type) [Field k] [Algebra k K] (om : TeichmullerMapData k p) (S : Set (ValuationSubring K))
    (Q m : ℕ) (b : K) : PadicAlgCl p :=
  ∑ᶠ x ∈ Pts (K := K) k S (Q ^ m), om.om (x.2 (resid x.1 b) ^ ((Q ^ m - 1) / (Q - 1)))

def TeichmullerWittSubring (k : Type) [Field k] (om : TeichmullerMapData k p) (Q : ℕ) : Subring (PadicAlgCl p) :=
  Subring.closure ((fun x : ℤ_[p] => ((x : ℚ_[p]) : PadicAlgCl p)) '' Set.univ ∪
    om.om '' {x | x ^ Q = x})

def Belongs (k : Type) [Field k] [Algebra k K] (om : TeichmullerMapData k p) (S : Set (ValuationSubring K))
    (Q : ℕ) (b : K) (L : Polynomial (PadicAlgCl p)) : Prop :=
  (∀ i, L.coeff i ∈ TeichmullerWittSubring k om Q) ∧ L.coeff 0 = 1 ∧
  ∀ N : ℕ, 1 ≤ N → (N : PadicAlgCl p) * L.coeff N =
    ∑ m ∈ Finset.Icc 1 N, sm (K := K) k om S Q m b * L.coeff (N - m)

def fz (k : Type) [Field k] (c : k) (a : Fin 3 → ℕ) : RatFunc k :=
  RatFunc.X ^ a 0 * (RatFunc.X - 1) ^ a 1 * (RatFunc.X - RatFunc.C c) ^ a 2

def FourPuncturePlaces (k : Type) [Field k] (c : k) : Set (ValuationSubring (RatFunc k)) :=
  {v | v.valuation RatFunc.X ≠ 1 ∨ v.valuation (RatFunc.X - 1) ≠ 1 ∨
    v.valuation (RatFunc.X - RatFunc.C c) ≠ 1}

def HypR (X : Src K) (om : TeichmullerMapData X.k p) : Prop :=
  ∃ r b₀ : ℕ, ∀ n, 1 ≤ n → ∃ Ex : Finset (Fin 3 → ZMod (qq X ^ n - 1)), Ex.card ≤ b₀ ∧
    ∀ a, a ∉ Ex →
    ∃ LV LU : Polynomial (PadicAlgCl p), LV.natDegree ≤ 2 ∧
      Belongs (K := RatFunc X.k) X.k om (FourPuncturePlaces X.k X.c) (qq X ^ n) (fz X.k X.c fun w => (a w).val) LV ∧
      LU.natDegree ≤ r ∧ Belongs (K := K) X.k om X.S (qq X ^ n) (ba X n a) LU ∧
      ∀ al : PadicAlgCl p, ‖((qq X ^ n : ℕ) : PadicAlgCl p)‖ < ‖al‖ → ‖al‖ < 1 →
        LV.eval al⁻¹ = 0 → LU.eval al⁻¹ = 0

def Alg : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (K : Type) [Field K] (X : Src K), SrcAx p X → Far X → Ind X → Free X →
    (∀ om : TeichmullerMapData X.k p, HypR X om) → False

section H0

variable {p : ℕ} {F : Type} [Field F] {ka K' : Type} [Field ka] [Field K'] [Algebra ka K']
  [Algebra F K'] {c : F}

def KummerReductionHypotheses (p : ℕ) (c : F) (th : GK K' →* (MaximalSolvablePrimeToPExtension₂ p c ≃ₐ[RatFunc F] MaximalSolvablePrimeToPExtension₂ p c))
    (j : Cl (RatFunc F) → Cl K') : Prop :=
  Continuous th ∧ ConstIso p j ∧
    (∀ a : F, j (algebraMap F _ a) = algebraMap K' _ (algebraMap F K' a)) ∧
    (∀ g (x : MaximalSolvablePrimeToPExtension₂ p c), (x : Cl (RatFunc F)) ∈ kSet (K := RatFunc F) p → j (th g x) = g (j x)) ∧
    (∃ U : Set (MaximalSolvablePrimeToPExtension₂ p c ≃ₐ[RatFunc F] MaximalSolvablePrimeToPExtension₂ p c), IsOpen U ∧ 1 ∈ U ∧
      ∀ s ∈ U, (∀ x : MaximalSolvablePrimeToPExtension₂ p c, (x : Cl (RatFunc F)) ∈ kSet (K := RatFunc F) p → s x = x) →
        ∃ g ∈ barPart (K := K') p ⊤, th g = s) ∧
    (∃ S : Set (ValuationSubring K'), S.Finite ∧ ∀ w : ValuationSubring (Cl K'), w ≠ ⊤ →
      below w ∉ S → ∀ g, InertAt g w → th g = 1)

def Concl (p : ℕ) (c : F) (th : GK K' →* (MaximalSolvablePrimeToPExtension₂ p c ≃ₐ[RatFunc F] MaximalSolvablePrimeToPExtension₂ p c)) : Prop :=
  ∃ (j' : Cl (RatFunc F) → Cl K') (N : ℕ) (f : Cl K'), ConstIso p j' ∧ 1 ≤ N ∧
    f ≠ 0 ∧ f ∈ IntermediateField.adjoin K' (kSet (K := K') p) ∧
    ∀ n : ℕ, ¬ p ∣ n → ∀ y : MaximalSolvablePrimeToPExtension₂ p c, (y : Cl (RatFunc F)) ^ n = ratFuncVariableInClosure →
      ∀ w : Cl K', w ^ n = f → ∀ g ∈ barPart (K := K') p ⊤,
        j' ((th g y : Cl (RatFunc F)) / y) ^ N = g w / w

def fF (c : F) : Fin 3 → Cl (RatFunc F)
  | 0 => ratFuncVariableInClosure
  | 1 => ratFuncVariableInClosure - 1
  | 2 => ratFuncVariableInClosure - algebraMap F (Cl (RatFunc F)) c

def KummerClassPullback (th : GK K' →* (MaximalSolvablePrimeToPExtension₂ p c ≃ₐ[RatFunc F] MaximalSolvablePrimeToPExtension₂ p c)) (j : Cl (RatFunc F) → Cl K')
    (K'' : IntermediateField K' (Cl K')) (X : Src K'') : Prop :=
  FiniteDimensional K' K'' ∧
  j (algebraMap F _ c) = ((algebraMap X.k K'' X.c : K'') : Cl K') ∧
  (∀ w : ValuationSubring (Cl K'), w ≠ ⊤ → w.comap K''.val.toRingHom ∉ X.S →
    ∀ g ∈ K''.fixingSubgroup, InertAt g w → th g = 1) ∧
  ∀ n, 1 ≤ n → ∀ (w : Fin 3) (y : MaximalSolvablePrimeToPExtension₂ p c), (y : Cl (RatFunc F)) ^ (qq X ^ n - 1) = fF c w →
    ∀ y' : Cl K', y' ^ (qq X ^ n - 1) =
      (((algebraMap X.k K'' (X.cw w) * (∏ jj : Fin X.J, X.h (Sum.inl (jj, w)) ^ (qq X ^ (X.la jj n).val)) *
        ∏ i : Fin X.t, X.h (Sum.inr i) ^ (X.s i w n).val) : K'') : Cl K') →
    ∃ ze : Cl K', ze ^ (qq X ^ n - 1) = 1 ∧ ∀ g ∈ K''.fixingSubgroup,
      j ((th g y : Cl (RatFunc F)) / y) = g (ze * y') / (ze * y')

end H0

def KummerSourceDichotomy : Prop :=
  ∀ (p : ℕ), p.Prime → ∀ (F : Type) [Field F] [Finite F] [CharP F p] (c : F),
    (∀ i, 1 ≤ i → i < p → c ^ (p ^ i) ≠ c) →
  ∀ (ka K' : Type) [Field ka] [Finite ka] [Field K'] [Algebra ka K'] [Algebra F K'],
    B.IsFunField ka K' → ∀ (th : GK K' →* (MaximalSolvablePrimeToPExtension₂ p c ≃ₐ[RatFunc F] MaximalSolvablePrimeToPExtension₂ p c)) j, KummerReductionHypotheses p c th j →
    Concl p c th ∨ ∃ (K'' : IntermediateField K' (Cl K')) (X : Src K''),
      SrcAx p X ∧ Far X ∧ Ind X ∧ Free X ∧ KummerClassPullback th j K'' X

def ReductionHypothesisOfKummer : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (F : Type) [Field F] [Finite F] [CharP F p] (c : F),
    (∀ i, 1 ≤ i → i < p → c ^ (p ^ i) ≠ c) →
  ∀ (ka K' : Type) [Field ka] [Finite ka] [Field K'] [Algebra ka K'] [Algebra F K'],
    B.IsFunField ka K' → ∀ (th : GK K' →* (MaximalSolvablePrimeToPExtension₂ p c ≃ₐ[RatFunc F] MaximalSolvablePrimeToPExtension₂ p c)) j, KummerReductionHypotheses p c th j →
    ∀ (K'' : IntermediateField K' (Cl K')) (X : Src K''), SrcAx p X → KummerClassPullback th j K'' X →
      ∀ om : TeichmullerMapData X.k p, HypR X om

theorem top (hZ : KummerSourceDichotomy) (hY : ReductionHypothesisOfKummer) (hA : Alg) : FiniteFieldElementStatement := by
  intro p hp F _ _ _ c hc ka K' _ _ _ _ _ hK th hth hj hU hS
  obtain ⟨j, hj1, hj2, hj3⟩ := hj
  have hI : KummerReductionHypotheses p c th j := ⟨hth, hj1, hj2, hj3, hU, hS⟩
  rcases hZ p hp F c hc ka K' hK th j hI with h | ⟨K'', X, hX, hF, hN, hR, hk⟩
  · exact h
  · have : Fact p.Prime := ⟨hp⟩
    exact (hA p K'' X hX hF hN hR fun om => hY p F c hc ka K' hK th j hI K'' X hX hk om).elim

end KummerReductionSourceData
end G
end PadicSections
