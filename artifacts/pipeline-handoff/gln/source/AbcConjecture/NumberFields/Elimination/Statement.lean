import AbcConjecture.NumberFields.Elimination.Algebra
import AbcConjecture.NumberFields.Elimination.Bounds

open MvPolynomial Finsupp
noncomputable section
namespace AbcNumberFields.Elimination
open AbcFoundations.WittJets.WittPolynomials

def IsBase {r n : ℕ} (S : Set (Var (constDepth r n))) : Prop :=
  ∀ v ∈ S, ∀ u : Var (constDepth r n), u.1.1 = v.1.1 → u.1.2 ≤ v.1.2 → u ∈ S

def Meets {K : Type} [Field K] {r n : ℕ} (J : Ideal (O K (constDepth r n))) (S : Set (Var (constDepth r n))) : Prop :=
  ∃ R ∈ J, R ≠ 0 ∧ R ∈ supported K S

def IndexGt (p : ℕ) [Fact p.Prime] {K : Type} [Field K] {r n : ℕ} (q : Ideal (O K (constDepth r n))) (θ : ℝ)
    (F : O K (constDepth r n)) : Prop := ∀ I, deg p 1 I ≤ θ → D p K I F ∈ q

def DerivSupported : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (K : Type) [Field K] (r n : ℕ) (S : Set (Var (constDepth r n))), IsBase S →
    ∀ I, ∀ F ∈ supported K S, D p K I F ∈ supported K S

def WittShift : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (K : Type) [Field K] (r n : ℕ) (S : Set (Var (constDepth r n))), IsBase S →
    ∃ τ : O K (constDepth r n) →ₐ[K] MvPolynomial {v // v ∉ S} (O K (constDepth r n)),
      IsShift (fun v => p ^ v.1.2) (Function.Embedding.subtype (· ∉ S)) τ ∧
      ∀ Q β, (τ Q).coeff β = D p K (β.mapDomain Subtype.val) Q

def PowerInBase : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (K : Type) [Field K] [Infinite K] (r m : ℕ) (S : Set (Var (constDepth r (m + 1))))
    (Q : O K (constDepth r (m + 1))) (c : ℝ) (γ δ e : ℕ), IsBase S → Q ∈ weightedDegreeLE p _ K 1 γ → 0 < δ → δ ≤ γ → γ + 1 ≤ e * δ →
    Meets (DerivativeIdeal₂ p c Q) S → ∃ (ρ : ℕ) (R : O K (constDepth r (m + 1))), 0 < ρ ∧ R ≠ 0 ∧ R ∈ supported K S ∧
      R ∈ DerivativeIdeal₂ p (c + δ) Q ^ ρ ∧ R ∈ weightedDegreeLE p _ K 1 (γ * Sᶜ.ncard.factorial * e ^ Sᶜ.ncard * ρ : ℕ)

def IndexOfPower : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (K : Type) [Field K] (r n : ℕ) (q : Ideal (O K (constDepth r n))) (Q R : O K (constDepth r n))
    (c δ : ℝ) (ρ : ℕ), 0 < ρ → DerivativeIdeal₂ p (c + δ) Q ≤ q → R ∈ DerivativeIdeal₂ p c Q ^ ρ → IndexGt p q (ρ * δ) R

def ExtremeWeights : Prop :=
  ∀ (σ A : Type) [CommRing A] [IsDomain A] (w : σ → ℝ) (F G : MvPolynomial σ A), ∀ a ∈ F.support, ∀ b ∈ G.support,
    (∃ c ∈ (F * G).support, weight w c ≤ weight w a + weight w b) ∧
      ∃ c ∈ (F * G).support, weight w a + weight w b ≤ weight w c

def IndexOfFactor : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (K : Type) [Field K] (r n : ℕ) (q : Ideal (O K (constDepth r n))) (R : O K (constDepth r n)) (θ : ℝ),
    q.IsPrime → R ≠ 0 → R ∈ weightedDegreeLE p _ K 1 (p * θ) → IndexGt p q θ R →
    ∃ F, Irreducible F ∧ F ∣ R ∧ ∀ a ∈ F.support, IndexGt p q (deg p 1 a / p) F

def NotKilled : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (K : Type) [Field K] [IsAlgClosed K] [CharP K p] (r n : ℕ) (F : O K (constDepth r n)),
    Irreducible F → ∃ v : Var (constDepth r n), v.1.2 = 0 ∧ D p K (single v 1) F ≠ 0

def DropCoordinate : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (K : Type) [Field K] [IsAlgClosed K] [CharP K p] (r m : ℕ)
    (S : Set (Var (constDepth r (m + 1)))) (y : Var (constDepth r (m + 1))) (Q : O K (constDepth r (m + 1))) (c : ℝ) (γ δ e : ℕ),
    IsBase S → y.1.2 ≠ 0 → Q ∈ weightedDegreeLE p _ K 1 γ → 0 < δ → δ ≤ γ → γ + 1 ≤ e * δ →
    Sᶜ.ncard.factorial * e ^ (Sᶜ.ncard + 1) ≤ p → Meets (DerivativeIdeal₂ p c Q) S → Meets (DerivativeIdeal₂ p (c + 2 * δ) Q) (S \ {y})

def ZeroEstimate : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (K : Type) [Field K] [IsAlgClosed K] [CharP K p] (r m : ℕ) (Q : O K (constDepth r (m + 1)))
    (γ δ e : ℕ), Q ≠ 0 → Q ∈ weightedDegreeLE p _ K 1 γ → 0 < δ → δ ≤ γ → γ + 1 ≤ e * δ → (r * m).factorial * e ^ (r * m) ≤ p →
    ∃ (ρ : ℕ) (R : O K (constDepth r (m + 1))), 0 < ρ ∧ R ≠ 0 ∧ R ∈ supported K {v | v.1.2 = 0} ∧
      R ∈ DerivativeIdeal₂ p ((2 * (r * m) + 1) * δ) Q ^ ρ ∧ R ∈ weightedDegreeLE p _ K 1 (γ * (r * m).factorial * e ^ (r * m) * ρ : ℕ)

def LowestForm : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (K : Type) [Field K] [CharP K p] (r m : ℕ) (G : O K (constDepth r (m + 1))) (γ : ℝ), G ≠ 0 →
    G ∈ supported K {v | v.1.2 = 0} → G ∈ dEq p _ K 1 γ →
    ∃ (I : Mon (constDepth r (m + 1))) (h : MvPolynomial (Fin r) K) (δ : ℕ), deg p 1 I ≤ r ∧ h ≠ 0 ∧ h.IsHomogeneous δ ∧
      (δ : ℝ) ≤ γ ∧ bar p _ K h = D p K I G

def LowestZeros : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (K : Type) [Field K] [CharP K p] (m B : ℕ) (θ : ℝ) (R : O K (constDepth 1 (m + 1))), B < p →
    0 ≤ θ → R ∈ supported K {v | v.1.2 = 0} → R ∈ weightedDegreeLE p _ K 1 (B * θ) →
    (∀ ω : Fin 1 → ℤ, (∀ i, 0 ≤ ω i ∧ ω i ≤ B) → R ∈ indGt _ K (auxiliaryPoint p K ω) 1 θ) → R = 0

def towerVar {d n : ℕ} (l : Fin d) (v : Var (constDepth 1 n)) : Var (constDepth d n) := ⟨(l, v.1.2), v.2⟩

def TowerCoefficient : Prop :=
  ∀ (p : ℕ) [Fact p.Prime] (K : Type) [Field K] (d n : ℕ) (l : Fin d) (b : Mon (constDepth d n)),
    (∀ v ∈ b.support, v.1.1 ≠ l) → ∃ c : O K (constDepth d n) →ₗ[K] O K (constDepth 1 n),
      (∀ Q I, (c Q).coeff I = Q.coeff (b + Finsupp.mapDomain (towerVar l) I)) ∧
      ∀ (Q : O K (constDepth d n)) (z : ℤ), c (tr _ K (auxiliaryPoint p K (Pi.single l z)) Q) = tr _ K (auxiliaryPoint p K fun _ => z) (c Q)

def ElimClosed : Prop := ∀ (p : ℕ) [Fact p.Prime] (K : Type) [Field K] [IsAlgClosed K] [CharP K p], ElimOver p K

def PowerInBaseOf : Prop := Determinant → WittShift → PowerInBase
def IndexOfFactorOf : Prop := ExtremeWeights → IndexOfFactor
def DropCoordinateOf : Prop := DerivSupported → DivisorSupported → TwoPolynomials → ExtremeWeights → PowerInBase →
  IndexOfPower → IndexOfFactor → NotKilled → DropCoordinate
def ZeroEstimateOf : Prop := PowerInBase → DropCoordinate → ZeroEstimate
def GridOneOf : Prop := ZeroEstimate → IndexOfPower → LowestZeros → GridAt 1
def GridAllOf : Prop := TowerCoefficient → GridAt 1 → ∀ d, GridAt d
def SpanOf : Prop := (∀ d, GridAt d) → SpanWith gridBound
def ElimClosedOf : Prop := ZeroEstimate → FrobeniusDescent → LowestForm → ElimClosed
def ElimOf : Prop := ElimClosed → Elim
def ClassCertificateOfElimination : Prop := Elim → CertificateOfClassNonzero
def CertificateOfElimination : Prop := CertificateOfClassNonzero → CertificateWith E.Cert.s0 E.Cert.mOf certificateDegree

theorem results_of (dep : PolynomialDependent) (nor : Normalisation) (rem : UniqueRemainder) (wt : RemainderWeight)
    (dvd : DivisorSupported) (two : TwoPolynomials) (mon : MonicRelationOf) (det : DeterminantOf) (red : ReductionOf)
    (fro : FrobeniusDescentOf) (der : DerivSupported) (shi : WittShift) (pow : PowerInBaseOf) (ipw : IndexOfPower)
    (ext : ExtremeWeights) (ifa : IndexOfFactorOf) (nk : NotKilled) (dro : DropCoordinateOf) (zer : ZeroEstimateOf)
    (low : LowestForm) (lz : LowestZeros) (tc : TowerCoefficient) (g₁ : GridOneOf) (gd : GridAllOf) (spa : SpanOf)
    (ec : ElimClosedOf) (el : ElimOf) (cc : ClassCertificateOfElimination) (cw : CertificateOfElimination) :
    SpanWith gridBound ∧ Elim ∧ CertificateOfClassNonzero ∧ CertificateWith E.Cert.s0 E.Cert.mOf certificateDegree ∧ ∀ d, GridAt d :=
  have hp := pow (det rem wt dvd (mon dep nor)) shi
  have hz := zer hp (dro der dvd two ext hp ipw (ifa ext) nk)
  have he := el (ec hz (fro (red dep nor)) low)
  ⟨spa (gd tc (g₁ hz ipw lz)), he, cc he, cw (cc he), gd tc (g₁ hz ipw lz)⟩

end AbcNumberFields.Elimination
