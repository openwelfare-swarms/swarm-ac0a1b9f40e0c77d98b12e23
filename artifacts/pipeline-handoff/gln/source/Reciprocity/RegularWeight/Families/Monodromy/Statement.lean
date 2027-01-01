import Reciprocity.RegularWeight.GaloisRepresentations.PolarisedPair.Defs
import Functoriality.SmallRank.GaloisRepresentations.FontaineMazurAllRanks.CyclotomicHypotheses
import Functoriality.SmallRank.GaloisRepresentations.FontaineMazurSmallPrimes.BrauerNesbitt
import Functoriality.SmallRank.GaloisRepresentations.ResidualMatchingAllRanks.Hypotheses
import Functoriality.SmallRank.GaloisRepresentations.DworkResidualMatching.Defs
import Functoriality.SmallRank.GaloisRepresentations.FontaineMazurPrimeRank.HilbertIrreducibility
import Reciprocity.RegularWeight.NumberFields.CyclicTowers.PrimesOfGivenOrder
import Functoriality.SmallRank.GaloisRepresentations.DworkMonodromyAllRanks.TraceIdentity
import Reciprocity.RegularWeight.GaloisRepresentations.JacobiSums.OddTraceStatements
import Functoriality.SmallRank.AutomorphicForms.DefiniteUnitaryGroups.EmbeddingsAndPlaces
import Functoriality.SmallRank.GaloisRepresentations.FontaineMazurCompatibleSystems.PadicRootsOfUnity
import Functoriality.SmallRank.GaloisRepresentations.HarrisTrick.WildCharacters
section

open scoped Matrix Pointwise Classical
open CharactersWithLocalConditions AutomorphyLiftingStatement LocalLiftingRing IsLocalRing NumberField Polynomial
open AutomorphicRepresentationsGL (Cusp)

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage
open PolarisedDeformation hiding IsAttachedIntegerExponent hp hf Rg Known Out Res HasCongruentHeckePolynomials
open DworkFamily DworkFamily.F DworkFamily.R

structure IntegralFamilyMonodromy {N n u l : ℕ} [Fact l.Prime] {j : Qb →+* Ql l} {J : Jac l j} (F : Fam N n u l j J) where
  ro : GK → GL (Fin n) (Ol l)
  red : ∀ g, ScalesParameterByRootOfUnity N n u g → rd (ro g) = F.rhob g
  mul : ∀ g h, ScalesParameterByRootOfUnity N n u g → ScalesParameterByRootOfUnity N n u h → ro (g * h) = ro g * ro h
  cont : ∀ k : ℕ, ∃ S : Finset Kb, ∀ g h, ScalesParameterByRootOfUnity N n u g → ScalesParameterByRootOfUnity N n u h → (∀ y ∈ S, g y = h y) →
    ∀ a b, (l : Ol l) ^ k ∣ (ro g).val a b - (ro h).val a b
  spec : ∀ (t0 : Qb) (p : MoretBaillyTheory.PlaceOverPoint₂ t0), t0 ≠ 0 → t0 ^ N ≠ 1 → ∃ X : GL (Fin n) (Ol l),
    ∀ g (σ : G), ScalesParameterByRootOfUnity N n u g → MoretBaillyTheory.DecOn p g Set.univ σ → ro g = X * F.R (t0 ^ N)⁻¹ 1 σ * X⁻¹
  spec0 : ∀ p : MoretBaillyTheory.PlaceOverPoint₂ (0 : Qb), ∃ X : GL (Fin n) (Ol l),
    ∀ g (σ : G) (z : Qb), ScalesParameterByRootOfUnity N n u g → MoretBaillyTheory.DecOn p g Set.univ σ → g tt = kc z * tt → ro g = X * F.V0 σ z * X⁻¹
  pol : ∀ (h : GK) (σ : G) (a : ZMod N), Over h σ → MemPowersMod N n u a → ActsOnRootsOfUnityByPow N σ (-a) → h tt ^ N = tt ^ N →
    ∀ g (σ' : G), ScalesParameterByRootOfUnity N n u g → Over g σ' →
      eps l σ' ^ (N - 2) * (gn (ro (h * g * h⁻¹))).val.trace = (gn (ro g)⁻¹).val.trace
  unip : ∀ (t0 : Qb) (p : MoretBaillyTheory.PlaceOverPoint₂ t0) (g : GK), t0 ^ N = 1 → MoretBaillyTheory.DecOn p g Set.univ id → g tt = tt →
    ((gn (ro g)).val - 1) ^ 2 = 0
def IntegralFamilyExists : Prop := ∀ (l : ℕ) [Fact l.Prime] (j : Qb →+* Ql l), ∃ J : Jac l j, ∀ N n u : ℕ, IsDworkParameterAnyRank N n u → ¬ l ∣ N →
  ∃ F : Fam N n u l j J, Nonempty (IntegralFamilyMonodromy F) ∧ DworkPicardLefschetz.PicardLefschetzUnipotent₂ N n l F.rhob

def Pty (p n : ℕ) : Prop := ¬ p ∣ n ∧ (p = 2 ↔ Odd n)
structure MonodromyParameterChoice (N n u p f B : ℕ) : Prop where
  par : IsDworkParameterAnyRank N n u
  pN : ¬ p ∣ N
  sqf : Squarefree N
  np : ¬ N.Prime
  cop : Nat.Coprime n N
  lg : ∀ e : ℕ, e.Prime → e ∣ N → B < e
  ed : ∀ d : ℕ, d ∣ n → 1 < d → ∃ e : ℕ, e.Prime ∧ e ∣ N ∧ orderOf (u : ZMod e) = d
  f0 : 0 < f
  fo : f = orderOf (p : ZMod N)
  dv : n ∣ p ^ f - 1
  pw : Even n → 4 * n ^ 2 * (p - 1) ∣ p ^ f - 1
  neg : ∀ i j : ℕ, (p : ZMod N) ^ i * (u : ZMod N) ^ j ≠ -1
  triv : ∀ i j : ℕ, (p : ZMod N) ^ i = (u : ZMod N) ^ j → (p : ZMod N) ^ i = 1
def MonodromyParameterChoiceExists : Prop := ∀ n p B : ℕ, 3 ≤ n → p.Prime → Pty p n → ∃ N u f : ℕ, MonodromyParameterChoice N n u p f B

section
variable {p n : ℕ} [Fact p.Prime]
structure IsResidualTarget (K M : Fld) (q : ℕ) (ρ : Rep n (kl p)) (c₀ : G) (J₀ : GL (Fin n) (kl p)) : Prop where
  hom : IsHom (Gal K) ρ
  ker : ∀ g ∈ Gal K, g ∈ Gal M → ρ g = 1
  fix : ∀ g ∈ Gal K, C.Fix q (ρ g).val ∧ (ρ g).val.det = 1
  form_fixed₂ : C.Fix q J₀.val
  sym : J₀.valᵀ = J₀.val
  pol : ∀ g ∈ Gal K, (ρ (c₀ * g * c₀⁻¹)).val = J₀.val * ((ρ g)⁻¹.val)ᵀ * J₀⁻¹.val
def TensorAbsorbsRepresentations (K M : Fld) (ρ : Rep n (kl p)) : Prop := ∀ (m : ℕ) (σ : Rep m (kl p)), IsHom (Gal K) σ →
  (∀ g ∈ Gal M, σ g = 1) → ∀ g ∈ Gal K, (tn σ ρ g).val.charpoly = (ρ g).val.charpoly ^ m
def Tgs (K M : Fld) (q : ℕ) (Z : Rep n (kl p) → Prop) : Prop := ∀ c₀, GreenbergWilesCohomology.Conj c₀ → ∀ x : kl p, x ≠ 0 → x ^ q = x →
  ∃ (ρ : Rep n (kl p)) (J₀ : GL (Fin n) (kl p)), IsResidualTarget K M q ρ c₀ J₀ ∧ J₀.val.det = x ∧ Z ρ
end
def SylowPermutationTargets : Prop := ∀ (p : ℕ) [Fact p.Prime] (K M : Fld) (m₀ : ℕ), Fd K → IsAvoidField K M →
  ∃ n, m₀ < n ∧ Pty p n ∧ ∀ f, 0 < f → Tgs (p := p) (n := n) K M (p ^ f) (TensorAbsorbsRepresentations K M)

def SymmetricFormDiscriminantPower : Prop := ∀ (p n f : ℕ) [Fact p.Prime] (J J' : Matrix (Fin n) (Fin n) (kl p)) (a : kl p), 0 < n → 0 < f →
  Pty p n → n ∣ p ^ f - 1 → C.Fix (p ^ f) J → C.Fix (p ^ f) J' → Jᵀ = J → J'ᵀ = J' → J.det ≠ 0 → a ≠ 0 →
  a ^ (p ^ f) = a → J'.det = a ^ n * J.det → ∃ (Z : GL (Fin n) (kl p)) (ν b : kl p), C.Fix (p ^ f) Z.val ∧ ν ≠ 0 ∧
    Z.val * J * Z.valᵀ = ν • J' ∧ b ^ (p ^ f) = b ∧ b ^ n = Z.val.det

def MoretBaillyHilbertIrreducibility : Prop := ∀ (F : Fld) (S : Sg F) (Q : Type) [Group Q] (Ad B : FunctionFieldGaloisGroup F →* Q) (K : Subgroup (FunctionFieldGaloisGroup F))
  (p0 : MoretBaillyTheory.PlaceOverPoint₂ (0 : Qb)) (Ss : Finset (Ideal Zb)) (d : F[X]) (k₀ : Ideal Zb → FunctionFieldGaloisGroup F), TR F →
  (∀ P ∈ Ss, P.IsMaximal) → (∀ P ∈ Ss, ∀ P' ∈ Ss, Same F P P' → P = P') → d.eval 0 ≠ 0 → K.Normal → IsOpenGaloisSubgroup K →
  (∀ h, MemPlaceDecompositionGroup p0 h → S.σ h = 1 → h ∈ K) → (∀ h ∈ K, Ad h = 1 ∧ B h = 1) → (∀ k, S.σ k = 1 → B k = 1) →
  (∀ h, ∃ k, S.σ k = 1 ∧ Ad h = Ad k * B h) →
  (∀ P ∈ Ss, S.σ (k₀ P) = 1 ∧ ∀ g, MemPlaceDecompositionGroup p0 g → S.σ g ∈ loc F P → Ad g * Ad (k₀ P) = Ad (k₀ P) * B g) →
  (∀ s, EllipticTateModule.IsComplexConjugation₄ s → ∃ k, S.σ k = 1 ∧ ∀ g, MemPlaceDecompositionGroup p0 g → S.σ g = s → Ad g * Ad k = Ad k * B g) →
  (∀ (t0 : F) (pa : MoretBaillyTheory.PlaceOverPoint₂ (algebraMap F Qb t0)), d.eval t0 ≠ 0 → (∀ h, MemPlaceDecompositionGroup pa h → S.σ h = 1 → h ∈ K) → ∃ W : Fld,
    FiniteDimensional ℚ W ∧ F ≤ W ∧ ∀ h, MemPlaceDecompositionGroup pa h → S.σ h ∈ Gal W → h ∈ K) →
  ∃ (M : Fld) (a : Qb) (pb : MoretBaillyTheory.PlaceOverPoint₂ a), GalOver F M ∧ TR M ∧ a ∈ M ∧ aeval a d ≠ 0 ∧
    (∀ g, MemPlaceDecompositionGroup pb g → S.σ g ∈ Gal M → Ad g = B g) ∧
    (∀ P ∈ Ss, ∀ s ∈ Gal F, loc F (s • P) ≤ Gal M ∧ (∀ O, EllipticTateModule.IsValuationRingOf O P → O.valuation (s a) < 1) ∧
      ∃ w, S.σ w = s ∧ Ad w * Ad (k₀ P) = B w ∧ ∀ g g₂, MemPlaceDecompositionGroup pb g → MemPlaceDecompositionGroup p0 g₂ → S.σ g₂ ∈ loc F P →
        S.σ g = s * S.σ g₂ * s⁻¹ → g⁻¹ * (w * g₂ * w⁻¹) ∈ K) ∧
    ∀ h, Ad h = B h → ∃ g, MemPlaceDecompositionGroup pb g ∧ S.σ g ∈ Gal M ∧ g⁻¹ * h ∈ K

def AdjointIrreducibleFiniteWitness : Prop := ∀ (p n f : ℕ) [Fact p.Prime] (Γ : Type) [Group Γ] (ρ : Γ →* GL (Fin n) (Ol p)) (Γ' : Subgroup Γ)
  (Y : GL (Fin n) (kl p)) (γ : Γ), 2 ≤ n → ¬ p ∣ n → 4 ≤ p ^ f → Γ'.Normal → Γ'.FiniteIndex →
  (∀ A : GL (Fin n) (kl p), C.Fix (p ^ f) A.val → A.val.det = 1 → ∃ g,
    C.inn (rd (ρ g)).val = C.inn (Y.val * A.val * Y⁻¹.val)) →
  ρ γ ≠ 1 → ((gn (ρ γ)).val - 1) ^ 2 = 0 →
  ∃ (k : ℕ) (T : Finset Γ), (∀ t ∈ T, t ∈ Γ') ∧ ∀ (S : Subgroup G) (r : Rep n (Ol p)) (X : GL (Fin n) (Ol p)),
    IsHom S r → (∀ t ∈ T, ∃ s ∈ S, ∀ a b, (p : Ol p) ^ k ∣ (X * r s * X⁻¹).val a b - (ρ t).val a b) → AdIrr S (gen r)

def GeometricMonodromyNontrivial {N n u p : ℕ} [Fact p.Prime] {j : Qb →+* Ql p} {J : Jac p j} (F : Fam N n u p j J) : Prop :=
  ¬ ∀ g, Geo g → F.rhob g = 1
def MonodromyNontrivialOdd : Prop := ∀ (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (J : Jac p j) (F : Fam N n u p j J),
  IsDworkParameterAnyRank N n u → ¬ p ∣ N → p ≠ 2 → GeometricMonodromyNontrivial F
def MonodromyNontrivialSquarefree : Prop := ∀ (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (J : Jac p j) (F : Fam N n u p j J),
  IsDworkParameterAnyRank N n u → ¬ p ∣ N → Squarefree N → ¬ N.Prime → (∀ e : ℕ, e.Prime → e ∣ N → n + 2 < e) → p = 2 → GeometricMonodromyNontrivial F
def SingularInertiaNontrivial : Prop := ∀ (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (J : Jac p j) (F : Fam N n u p j J),
  IsDworkParameterAnyRank N n u → ¬ p ∣ N → GeometricMonodromyNontrivial F → ∃ (t0 : Qb) (q : MoretBaillyTheory.PlaceOverPoint₂ t0) (g : GK), t0 ^ N = 1 ∧ DworkMonodromyAllRanks.IsGeometricInertiaAt q g ∧ F.rhob g ≠ 1
def BigMonodromy : Prop := ∀ n : ℕ, 3 ≤ n → ∃ C : ℕ, ∀ (N u p f l : ℕ) [Fact p.Prime] [Fact l.Prime]
  (jp : Qb →+* Ql p) (jl : Qb →+* Ql l) (Jp : Jac p jp) (Jl : Jac l jl) (Fp : Fam N n u p jp Jp)
  (Fl : Fam N n u l jl Jl), MonodromyParameterChoice N n u p f C → ¬ p ∣ n → ¬ l ∣ N → l ≡ 1 [MOD N] → p ^ (f * n ^ 2) < l → C < l →
  DworkPicardLefschetz.PicardLefschetzUnipotent₂ N n p Fp.rhob → DworkPicardLefschetz.PicardLefschetzUnipotent₂ N n l Fl.rhob → GeometricMonodromyNontrivial Fp → BigMonodromyGoursatFq Fp Fl (p ^ f)
def AllSq {N n u p : ℕ} [Fact p.Prime] {jp : Qb →+* Ql p} {Jp : Jac p jp} (Fp : Fam N n u p jp Jp) (q : ℕ)
    (L : Fld) : Prop := ∃ Y : GL (Fin n) (kl p),
  (∀ g, ScalesParameterByRootOfUnity N n u g → ∃ μ : (kl p)ˣ, C.Fix q ((μ : kl p) • (Y⁻¹.val * (Fp.rhob g).val * Y.val))) ∧
  (∀ A : GL (Fin n) (kl p), C.Fix q A.val → A.val.det = 1 → ∃ g, Geo g ∧
    C.inn (Fp.rhob g).val = C.inn (Y.val * A.val * Y⁻¹.val)) ∧
  ∀ g σ, Over g σ → σ ∈ Gal L → ScalesParameterByRootOfUnity N n u g → DworkFamily.Q.PSq q (Y⁻¹ * Fp.rhob g * Y)
def PrimeSwitchJacobiStatement : Prop := ∀ (N n u p f l B : ℕ) [Fact p.Prime] [Fact l.Prime] (jp : Qb →+* Ql p) (jl : Qb →+* Ql l)
  (Jp : Jac p jp) (Jl : Jac l jl) (Fp : Fam N n u p jp Jp) (Fl : Fam N n u l jl Jl) (L : Fld),
  MonodromyParameterChoice N n u p f B → Pty p n → DworkPicardLefschetz.PicardLefschetzUnipotent₂ N n p Fp.rhob → BigMonodromyGoursatFq Fp Fl (p ^ f) → Fd L → K0 N n u ≤ L → AllSq Fp (p ^ f) L

structure CurveStepData (N n u p f l B : ℕ) [Fact p.Prime] [Fact l.Prime] {jp : Qb →+* Ql p} {jl : Qb →+* Ql l}
    {Jp : Jac p jp} {Jl : Jac l jl} (Fp : Fam N n u p jp Jp) (Fl : Fam N n u l jl Jl) (L : Fld) (c : Qb)
    (M Y : Fld) : Prop where
  ch : MonodromyParameterChoice N n u p f B
  pointProperty : Pty p n
  pl : p ≠ l
  lN : ¬ l ∣ N
  l1 : l ≡ 1 [MOD N]
  fd : Fd L
  k0 : K0 N n u ≤ L
  mu : ContainsTwoPRootsOfUnity p L
  const_mem_plusField : c ∈ kp L
  c0 : c ≠ 0
  atl : ∀ P : Ideal Zb, P.IsMaximal → (l : Zb) ∈ P → UnitAt P c ∧ Dec P ≤ Gal L ∧ Dec P ≤ Gal M ∧
    ∀ g ∈ Dec P, red (Fp.R c 0) g = 1
  kum : ∃ (γ z : Qb) (e : ℕ) (τ' : G), γ ^ N = c ∧ (∃ c', GreenbergWilesCohomology.Conj c' ∧ c' γ = γ) ∧ e.Prime ∧ e ∣ N ∧
    orderOf (u : ZMod e) = n ∧ z ^ e = 1 ∧ z ≠ 1 ∧ τ' ∈ Gal (L ⊔ cyc N) ∧ (∀ s ∈ Gal (kp L), red (Fp.R 1 0) (s * τ' * s⁻¹) = 1) ∧ τ' γ = z * γ
  fY : FiniteDimensional ℚ Y
  gY : GalOver ⊥ Y
  lY : L ≤ Y
  mY : M ≤ Y
def HasSymmetricPairing {p n : ℕ} [Fact p.Prime] (K : Fld) (e : ℕ) (r : Rep n (Ol p)) : Prop := ∀ c, GreenbergWilesCohomology.Conj c →
  ∃ X : Matrix (Fin n) (Fin n) (Ql p), X.IsSymm ∧ X.det ≠ 0 ∧
    ∀ g ∈ Gal K, eps p g ^ e • ((gen r g).valᵀ * X * (gen r (c * g * c)).val) = X
def PolarisedTargetOverFunctionField : Prop := ∀ (N n p q : ℕ) [Fact p.Prime] (L M : Fld) (S : Sg (kp L)) (om : G →* (kl p)ˣ) (ρ : Rep n (kl p))
  (c₀ : G) (J₀ : GL (Fin n) (kl p)), 0 < n → Fd L → ContainsTwoPRootsOfUnity p L → FiniteDimensional ℚ M → IsCyclotomicCharacterPower p N om → GreenbergWilesCohomology.Conj c₀ →
  IsResidualTarget L M q ρ c₀ J₀ → ∃ B : PolarisedRepWithAdjoint S L n (kl p), IsTargetRep B ρ om ∧
    (∀ h, S.σ h ∉ Gal L → B.J h = ρ (S.σ h * c₀⁻¹) * J₀) ∧
    ∀ h, GreenbergWilesCohomology.Conj (S.σ h) → (B.J h).valᵀ = (B.J h).val
def SymmetricFormAtRealPoint : Prop := ∀ (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (J : Jac p j) (F : Fam N n u p j J) (L : Fld)
  (c : Qb) (S : Sg (kp L)) (Θ : ConjugationTransport N n u L c S) (Y : GL (Fin n) (kl p)) (A : PolarisedRepWithAdjoint S L n (kl p)) (p0 : MoretBaillyTheory.PlaceOverPoint₂ (0 : Qb))
  (h : FunctionFieldGaloisGroup (kp L)), IsDworkParameterAnyRank N n u → ¬ p ∣ N → Fd L → K0 N n u ≤ L → c ∈ kp L → c ≠ 0 → MatrixPolarisation F → IrG F →
  (∀ g, A.ρ g = Y⁻¹ * F.rhob (Θ.g g) * Y) → (∀ g, S.σ g = 1 → A.lam g = 1) → MemPlaceDecompositionGroup p0 h → GreenbergWilesCohomology.Conj (S.σ h) →
  (A.J h).valᵀ = (A.J h).val
def IntegralSpecialisationAfterTransport : Prop := ∀ (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (J : Jac p j) (F : Fam N n u p j J) (O : IntegralFamilyMonodromy F)
  (L : Fld) (c : Qb) (S : Sg (kp L)) (Θ : ConjugationTransport N n u L c S), IsDworkParameterAnyRank N n u → K0 N n u ≤ L → c ∈ kp L → c ≠ 0 →
  ∀ (a : Qb) (pl : MoretBaillyTheory.PlaceOverPoint₂ a) (k : Fld), a ^ N ≠ c → FiniteDimensional ℚ k → L ≤ k → a ∈ k →
    ∃ X : GL (Fin n) (Ol p), ∀ g, MemPlaceDecompositionGroup pl g → S.σ g ∈ Gal k → O.ro (Θ.g g) = X * F.R c a (S.σ g) * X⁻¹
def FibreSymmetricPairings : Prop := IntegralSpecialisationAfterTransport → ∀ (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (J : Jac p j) (F : Fam N n u p j J)
  (_ : IntegralFamilyMonodromy F) (L Lp : Fld) (c a : Qb) (S : Sg (kp L)) (Θ : ConjugationTransport N n u L c S) (Y : GL (Fin n) (kl p))
  (A : PolarisedRepWithAdjoint S L n (kl p)) (pb : MoretBaillyTheory.PlaceOverPoint₂ a), IsDworkParameterAnyRank N n u → ¬ p ∣ N → Pty p n → Fd L → K0 N n u ≤ L → c ∈ kp L → c ≠ 0 →
  IrG F → TR Lp → kp L ≤ Lp → a ∈ Lp → a ^ N ≠ c → (∀ g, A.ρ g = Y⁻¹ * F.rhob (Θ.g g) * Y) →
  (∀ g, S.σ g = 1 → A.lam g = 1) → (∀ h, MemPlaceDecompositionGroup pb h → GreenbergWilesCohomology.Conj (S.σ h) → (A.J h).valᵀ = (A.J h).val) →
  HasSymmetricPairing (Lp ⊔ L) (N - 2) (F.R c a)
def CurveStepStatement : Prop := ∀ (N n u p f l B : ℕ) [Fact p.Prime] [Fact l.Prime] (jp : Qb →+* Ql p) (jl : Qb →+* Ql l)
  (Jp : Jac p jp) (Jl : Jac l jl) (Fp : Fam N n u p jp Jp) (Fl : Fam N n u l jl Jl) (L : Fld) (c : Qb) (M Y : Fld)
  (Z : Rep n (kl p) → Prop), CurveStepData N n u p f l B Fp Fl L c M Y → Nonempty (IntegralFamilyMonodromy Fp) → GeometricMonodromyNontrivial Fp → BigMonodromyGoursatFq Fp Fl (p ^ f) →
  AllSq Fp (p ^ f) L → Tgs L M (p ^ f) Z →
  ∃ (ρ : Rep n (kl p)) (Lp : Fld) (τ : Qb) (η : G → (kl p)ˣ) (η' : G → (kl l)ˣ), Z ρ ∧
    ResOut N L ∅ p l c Fp.R Fl.R ρ Lp τ η η' ∧ LinearlyDisjointFromGalois L (Lp ⊔ L) Y ∧
    AdIrr (Gal (Lp ⊔ Y)) (gen (Fp.R c τ)) ∧ Scal (Gal (Lp ⊔ Y)) (Fp.R c τ) ∧ HasSymmetricPairing (Lp ⊔ L) (N - 2) (Fp.R c τ)
def CurveStepImplication : Prop := SymmetricFormDiscriminantPower → MoretBaillyHilbertIrreducibility → AdjointIrreducibleFiniteWitness → SingularInertiaNontrivial → PolarisedTargetOverFunctionField → IntegralSpecialisationAfterTransport → FibreSymmetricPairings → CurveStepStatement

structure PrimeSwitchData (N n u p l : ℕ) [Fact p.Prime] [Fact l.Prime] (jp : Qb →+* Ql p) (jl : Qb →+* Ql l)
    (ιp : Ql p ≃+* ℂ) (ιl : Ql l ≃+* ℂ) {Jl : Jac l jl} (Fl : Fam N n u l jl Jl) (C : ℕ) (L : Fld) [NumberField L]
    (c : Qb) (ψp : G → (Ol p)ˣ) (ψl : G → (Ol l)ˣ) (D₀ : Set (Ideal Zb)) (e : ℕ) : Prop where
  par : IsDworkParameterAnyRank N n u
  comp : ∀ x : Qb, ιl (jl x) = ιp (jp x)
  fd : Fd L
  k0 : K0 N n u ≤ L
  c0 : c ≠ 0
  const_mem_plusField : c ∈ kp L
  ψrp : IsRep (Gal L) (c1 ψp)
  ψrl : IsRep (Gal L) (c1 ψl)
  ψcd : ∀ s ∈ Gal (kp L), s ∉ Gal L → ∀ g ∈ Gal L,
    eps l g ^ (N - n - 1) * (((ψl g : Ol l) : Ql l) * ((ψl (s * g * s⁻¹) : Ol l) : Ql l)) = 1
  psiConjugateDual : ∀ s ∈ Gal (kp L), s ∉ Gal L → ∀ g ∈ Gal L,
    eps p g ^ (N - n - 1) * (((ψp g : Ol p) : Ql p) * ((ψp (s * g * s⁻¹) : Ol p) : Ql p)) = 1
  ψcmp : ∃ B : Finset ℕ, ∀ P : Ideal Zb, P.IsMaximal → Off B P → (p : Zb) ∉ P → (l : Zb) ∉ P →
    Unram L P (c1 ψp) ∧ Unram L P (c1 ψl) ∧ ∀ φ, IsFrob L P φ →
      ιp ((ψp φ⁻¹ : Ol p) : Ql p) = ιl ((ψl φ⁻¹ : Ol l) : Ql l)
  ψl1 : ∀ P : Ideal Zb, P.IsMaximal → (l : Zb) ∈ P → PadicHodge.D.cris 1 l L P (c1 ψl)
  wtW : ∀ P : Ideal Zb, P.IsMaximal → (l : Zb) ∈ P →
    PadicHodge.D.dR n l L P (TensorProductLifting.tw (Fl.R c 0) fun g => (ψl g)⁻¹) (eta l n)
  lC : C < l
  pl : p ≠ l
  lN : ¬ l ∣ N
  l1N : l ≡ 1 [MOD N]
  pN : ¬ p ∣ N
  lsplit : ∀ P : Ideal Zb, P.IsMaximal → (l : Zb) ∈ P → Dec P ≤ Gal L
  cl : ∀ P : Ideal Zb, P.IsMaximal → (l : Zb) ∈ P → UnitAt P c
  ep : e.Prime
  eN : e ∣ N
  dv0 : IsSplitPlaceSetAwayFromEll l L D₀
  two0 : Two D₀ ∅
  tyW : ∀ P ∈ D₀, TyG ιl L P (TensorProductLifting.tw (Fl.R c 0) fun g => (ψl g)⁻¹) e
  unrW : ∀ P : Ideal Zb, P.IsMaximal → P ∉ D₀ → (l : Zb) ∉ P → Unram L P (TensorProductLifting.tw (Fl.R c 0) fun g => (ψl g)⁻¹)
def S0 : Prop := ∀ (n p : ℕ) [Fact p.Prime] (K X : Fld) (ιp : Ql p ≃+* ℂ)
  (J : ∀ (l : ℕ) [Fact l.Prime] (j : Qb →+* Ql l), Jac l j)
  (Fm : ∀ (l : ℕ) [Fact l.Prime] (j : Qb →+* Ql l) (N u : ℕ), IsDworkParameterAnyRank N n u → ¬ l ∣ N → Fam N n u l j (J l j))
  (φ₀ : Qb →+* ℂ), 3 ≤ n → Pty p n → Fd K → ContainsTwoPRootsOfUnity p K → FiniteDimensional ℚ X → GalOver ⊥ X → K ≤ X →
  ∃ B₀ : ℕ, ∀ (N u f B C : ℕ) (ch : MonodromyParameterChoice N n u p f B), B₀ ≤ B →
    ∃ (L : Fld) (_ : NumberField L) (l e : ℕ) (_ : Fact l.Prime) (ιl : Ql l ≃+* ℂ) (hl : ¬ l ∣ N) (c : Qb)
      (ψp : G → (Ol p)ˣ) (ψl : G → (Ol l)ˣ) (D₀ : Set (Ideal Zb)) (Y : Fld), Chain K L ∧
      CurveStepData N n u p f l B (Fm p (jOf ιp φ₀) N u ch.par ch.pN) (Fm l (jOf ιl φ₀) N u ch.par hl) L c X Y ∧
      PrimeSwitchData N n u p l (jOf ιp φ₀) (jOf ιl φ₀) ιp ιl (Fm l (jOf ιl φ₀) N u ch.par hl) C L c ψp ψl D₀ e ∧
      cyc N ≤ Y ∧ LinearlyDisjointFromGalois K (L ⊔ cyc N) X ∧ ∀ K', L ≤ K' → LinearlyDisjointFromGalois L K' Y →
        Big K' (red (TensorProductLifting.tw ((Fm l (jOf ιl φ₀) N u ch.par hl).R c 0) fun g => (ψl g)⁻¹))
def FibreAutomorphic : Prop := ∀ n N : ℕ, 3 ≤ n → ∃ C : ℕ, ∀ (u p l : ℕ) [Fact p.Prime] [Fact l.Prime]
  (jp : Qb →+* Ql p) (jl : Qb →+* Ql l) (ιp : Ql p ≃+* ℂ) (ιl : Ql l ≃+* ℂ) (Jp : Jac p jp) (Jl : Jac l jl)
  (Fp : Fam N n u p jp Jp) (Fl : Fam N n u l jl Jl) (L : Fld) [NumberField L] (c : Qb) (ρ : Rep n (kl p))
  (ψp : G → (Ol p)ˣ) (ψl : G → (Ol l)ˣ) (Lp : Fld) (τ : Qb) (η : G → (kl p)ˣ) (η' : G → (kl l)ˣ)
  (D₀ : Set (Ideal Zb)) (e : ℕ), PrimeSwitchData N n u p l jp jl ιp ιl Fl C L c ψp ψl D₀ e →
  ResOut N L ∅ p l c Fp.R Fl.R ρ Lp τ η η' →
  Big (Lp ⊔ L) (red (TensorProductLifting.tw (Fl.R c 0) fun g => (ψl g)⁻¹)) →
  Irr (Gal ((Lp ⊔ L : Fld) ⊔ cyc N)) (gen (TensorProductLifting.tw (Fp.R c τ) fun g => (ψp g)⁻¹)) →
  ∃ (_ : NumberField (Lp ⊔ L : Fld)) (π : Cusp (Lp ⊔ L : Fld) (Fin n)), Fd (Lp ⊔ L) ∧ τ ^ N ≠ c ∧
    Aut (Lp ⊔ L) ιp (AutomorphyLifting.E.hf n) (eta p n) (TensorProductLifting.tw (Fp.R c τ) fun g => (ψp g)⁻¹) π
def BaseCaseAssemblyAllPrimes : Prop := IntegralFamilyExists → MonodromyParameterChoiceExists → SylowPermutationTargets → MonodromyNontrivialOdd → MonodromyNontrivialSquarefree → BigMonodromy → PrimeSwitchJacobiStatement → CurveStepStatement → S0 → FibreAutomorphic → Seed0
def Seed0o : Prop := ∀ (p : ℕ) [Fact p.Prime] (ι : Ql p ≃+* ℂ) (K M Y : Fld) (m₀ : ℕ), p ≠ 2 → Fd K → ContainsTwoPRootsOfUnity p K → IsAvoidField K M →
  IsAvoidField K Y → ∃ (m : ℕ) (L : Fld) (_ : NumberField L) (π : Cusp L (Fin m)) (V : Rep m (Ol p)) (μ : HodgeTateWeightFamily p), m₀ < m ∧
    Ext K L Y ∧ Aut L ι (AutomorphyLifting.E.hf m) μ V π ∧ IsSymmetricallyPolarised L (AutomorphyLifting.E.hf m) V ∧ HasBigAdjointImage L V ∧ AbsorbsResidualReps K M L V
def BaseCaseAssemblyOdd : Prop := IntegralFamilyExists → MonodromyParameterChoiceExists → SylowPermutationTargets → MonodromyNontrivialOdd → BigMonodromy → PrimeSwitchJacobiStatement → CurveStepStatement → S0 → FibreAutomorphic → Seed0o
end DeRhamReciprocity.MonodromyResidualImage
end
end
section

open scoped Matrix Pointwise Classical
open CharactersWithLocalConditions AutomorphyLiftingStatement Polynomial

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.FiniteGaloisQuotientRepresentation

def permutationActionMatrix {Γ Ω : Type} [Group Γ] [MulAction Γ Ω] (k : Type) [Field k] (γ : Γ) : Matrix Ω Ω k :=
  Matrix.of fun a b => if a = γ • b then 1 else 0

def GalQ : Prop := ∀ F M : Fld, FiniteDimensional ℚ M → F ≤ M → GalOver F M →
  ∃ (Γ : Type) (_ : Group Γ) (_ : Finite Γ) (π : Gal F →* Γ), ∀ g : Gal F, π g = 1 ↔ (g : G) ∈ Gal M

def AbsPerm : Prop := ∀ (p : ℕ) [Fact p.Prime] (Γ Ω : Type) [Group Γ] [Finite Γ] [Fintype Ω] [DecidableEq Ω]
  [MulAction Γ Ω] (m : ℕ) (σ : Γ →* GL (Fin m) (kl p)) (γ : Γ), (∀ ω : Ω, IsPGroup p (MulAction.stabilizer Γ ω)) →
  (Matrix.kroneckerMap (· * ·) (σ γ).val (permutationActionMatrix (kl p) γ : Matrix Ω Ω (kl p))).charpoly =
    (permutationActionMatrix (kl p) γ : Matrix Ω Ω (kl p)).charpoly ^ m

def FiniteSylowPermutationTargets : Prop := ∀ (p : ℕ) [Fact p.Prime] (Γ : Type) [Group Γ] [Finite Γ] (m₀ : ℕ), ∃ n, m₀ < n ∧ Pty p n ∧
  ∃ ρ : Γ →* GL (Fin n) (kl p), (∀ γ i j, (ρ γ).val i j = 0 ∨ (ρ γ).val i j = 1) ∧ (∀ γ, (ρ γ).val.det = 1) ∧
  (∀ c : Γ, c * c = 1 → ∀ (f : ℕ) (x : kl p), 0 < f → x ≠ 0 → x ^ (p ^ f) = x →
    ∃ J₀ : GL (Fin n) (kl p), DworkFamily.C.Fix (p ^ f) J₀.val ∧ J₀.valᵀ = J₀.val ∧ J₀.val.det = x ∧
      ∀ γ, (ρ (c * γ * c⁻¹)).val = J₀.val * ((ρ γ)⁻¹.val)ᵀ * J₀⁻¹.val) ∧
  ∀ (H : Subgroup Γ) (m : ℕ) (σ : H →* GL (Fin m) (kl p)) (γ : H),
    (Matrix.kroneckerMap (· * ·) (σ γ).val (ρ γ).val).charpoly = (ρ γ).val.charpoly ^ m

def SylowPermutationTargetsOfFinite : Prop := GalQ → FiniteSylowPermutationTargets → SylowPermutationTargets
def FiniteSylowTargetsOfPermutation : Prop := AbsPerm → FiniteSylowPermutationTargets

def SymOdd2 : Prop := ∀ (n f : ℕ) (J : Matrix (Fin n) (Fin n) (kl 2)), Odd n → 0 < f → DworkFamily.C.Fix (2 ^ f) J → Jᵀ = J →
  J.det ≠ 0 → ∃ A : Matrix (Fin n) (Fin n) (kl 2), DworkFamily.C.Fix (2 ^ f) A ∧ A * J * Aᵀ = 1

theorem sylowPermutationTargets_of (h1 : GalQ) (h2 : AbsPerm) (h3 : SylowPermutationTargetsOfFinite) (h4 : FiniteSylowTargetsOfPermutation) : SylowPermutationTargets := h3 h1 (h4 h2)

end DeRhamReciprocity.MonodromyResidualImage.FiniteGaloisQuotientRepresentation
end
end
section

open DeRhamReciprocity.MonodromyResidualImage.SquarefreePrimeProduct DeRhamReciprocity.MonodromyResidualImage.PrimeOrderIndexing

namespace DeRhamReciprocity.MonodromyResidualImage.MinusOnePowerModulo

def ParityDependentModulus (n p : ℕ) : ℕ := if Even n then 4 * n ^ 2 * (p - 1) else n

theorem castHom_pow_mul_pow {N q p u : ℕ} (h : q ∣ N) (i j a : ℕ) (hu : (u : ZMod q) = (p : ZMod q) ^ a) :
    ZMod.castHom h (ZMod q) ((p : ZMod N) ^ i * (u : ZMod N) ^ j) = (p : ZMod q) ^ (i + a * j) := by
  rw [map_mul, map_pow, map_pow, map_natCast, map_natCast, hu, ← pow_mul, ← pow_add]

theorem odd_K {t d : ℕ} (ht : t.Prime) (ht2 : 2 < t) (hd : Odd d) : Odd (t * d) :=
  (ht.odd_of_ne_two (by omega)).mul hd

theorem neg_core {n : ℕ} (hn : 3 ≤ n) (t : ℕ → ℕ) (hto : ∀ s, Odd (t s)) (ht0 : ∀ s, 0 < t s) (i j : ℕ)
    (y : ℕ → ℕ) (hy : ∀ s ∈ DivisorIndexFinset n, s ≠ 0 → s ≠ 1 → y s = i + t s * j)
    (hK : ∀ s ∈ DivisorIndexFinset n, s ≠ 0 → s ≠ 1 → t s * s ∣ 2 * y s ∧ ¬ t s * s ∣ y s) : False := by
  have hn0 : n ≠ 0 := by omega
  have memd : ∀ d, d ∣ n → 1 < d → d ∈ DivisorIndexFinset n := fun d hd h1 => (mem_divisorIndexFinset_iff hn0).2 (Or.inr (Or.inr ⟨hd, by omega⟩))
  by_cases hA : ∃ d, d ∣ n ∧ 1 < d ∧ Odd d
  · obtain ⟨d, hd, h1, hod⟩ := hA
    obtain ⟨h2, h3⟩ := hK d (memd d hd h1) (by omega) (by omega)
    have hc : Nat.Coprime (t d * d) 2 := Nat.Coprime.symm ((Nat.coprime_two_left).2 ((hto d).mul hod))
    exact h3 (hc.dvd_of_dvd_mul_left h2)
  · have h4 : 4 ∣ n := by
      obtain ⟨k, m, hm, hnk⟩ := Nat.exists_eq_two_pow_mul_odd hn0
      have m1 : m = 1 := by
        by_contra hm1
        exact hA ⟨m, ⟨2 ^ k, by rw [hnk, mul_comm]⟩, lt_of_le_of_ne hm.pos (Ne.symm hm1), hm⟩
      subst m1
      have hk : 2 ≤ k := by
        by_contra hk
        interval_cases k <;> simp at hnk <;> omega
      rw [hnk, mul_one]
      exact (pow_dvd_pow 2 hk).trans (by norm_num)
    have h2n : (2 : ℕ) ∣ n := (by norm_num : (2 : ℕ) ∣ 4).trans h4
    obtain ⟨a2, b2⟩ := hK 2 (memd 2 h2n (by norm_num)) (by norm_num) (by norm_num)
    obtain ⟨an, bn⟩ := hK n (memd n dvd_rfl (by omega)) hn0 (by omega)
    have e2 := hy 2 (memd 2 h2n (by norm_num)) (by norm_num) (by norm_num)
    have en := hy n (memd n dvd_rfl (by omega)) hn0 (by omega)
    obtain ⟨w, hw⟩ : t 2 ∣ y 2 := by
      rw [mul_comm] at a2
      exact Nat.dvd_of_mul_dvd_mul_left (by norm_num) a2
    have wodd : Odd w := by
      rcases Nat.even_or_odd w with ⟨c, hc⟩ | h
      · exact absurd ⟨c, by rw [hw, hc]; ring⟩ b2
      · exact h
    obtain ⟨c, hc⟩ := h4
    obtain ⟨v, hv⟩ := an
    have yev : y n = 2 * (t n * c * v) := by
      have : 2 * y n = 2 * (2 * (t n * c * v)) := by rw [hv, hc]; ring
      omega
    have t2 : ((t 2 : ℕ) : ZMod 2) = 1 := (ZMod.natCast_eq_one_iff_odd).2 (hto 2)
    have tn : ((t n : ℕ) : ZMod 2) = 1 := (ZMod.natCast_eq_one_iff_odd).2 (hto n)
    have w1 : ((w : ℕ) : ZMod 2) = 1 := (ZMod.natCast_eq_one_iff_odd).2 wodd
    have c2 : ((y 2 : ℕ) : ZMod 2) = ((i + j : ℕ) : ZMod 2) := by rw [e2]; push_cast; rw [t2, one_mul]
    have cn : ((y n : ℕ) : ZMod 2) = ((i + j : ℕ) : ZMod 2) := by rw [en]; push_cast; rw [tn, one_mul]
    have d2 : ((y 2 : ℕ) : ZMod 2) = 1 := by rw [hw]; push_cast; rw [t2, w1, one_mul]
    have dn : ((y n : ℕ) : ZMod 2) = 0 := by
      rw [yev]; push_cast; rw [show (2 : ZMod 2) = 0 from rfl, zero_mul]
    rw [c2] at d2
    rw [cn, d2] at dn
    exact one_ne_zero dn

end DeRhamReciprocity.MonodromyResidualImage.MinusOnePowerModulo
end
section

open DeRhamReciprocity.MonodromyResidualImage.SquarefreePrimeProduct DeRhamReciprocity.MonodromyResidualImage.PrimeOrderIndexing DeRhamReciprocity.MonodromyResidualImage.MinusOnePowerModulo

namespace DeRhamReciprocity.MonodromyResidualImage.ParameterChoiceAssembly

theorem monodromyParameterChoice_of_prod {n p B : ℕ} (hn : 3 ≤ n) (hp : p.Prime) (hpn : ¬ p ∣ n) (hpty : p = 2 ↔ Odd n)
    (t e : ℕ → ℕ) (u : ℕ)
    (ht : ∀ s, (t s).Prime ∧ p ^ (n * (ParityDependentModulus n p).totient) + B + n + 2 < t s ∧ t s ≡ 1 [MOD n])
    (htm : StrictMono t)
    (he : ∀ s ∈ DivisorIndexFinset n, (e s).Prime ∧ orderOf (p : ZMod (e s)) = t s * PrescribedOrderFactor n (ParityDependentModulus n p).totient s)
    (hu : ∀ s ∈ DivisorIndexFinset n, (u : ZMod (e s)) = (p : ZMod (e s)) ^ CongruenceExponent n (ParityDependentModulus n p).totient t s)
    (N : ℕ) (hN : N = ∏ q ∈ (DivisorIndexFinset n).image e, q) : MonodromyParameterChoice N n u p (orderOf (p : ZMod N)) B := by
  set φ := (ParityDependentModulus n p).totient with hφdef
  set P := (DivisorIndexFinset n).image e with hPdef
  have hn0 : n ≠ 0 := by omega
  have hPp : ∀ q ∈ P, q.Prime := fun q hq => by
    obtain ⟨s, hs, rfl⟩ := Finset.mem_image.1 hq; exact (he s hs).1
  have hM : 0 < ParityDependentModulus n p := M_pos hn hp
  have hφ : 0 < φ := Nat.totient_pos.2 hM
  have ht0 : ∀ s, 0 < t s := fun s => (ht s).1.pos
  have hK : ∀ s ∈ DivisorIndexFinset n, 0 < t s * PrescribedOrderFactor n φ s := fun s hs => Nat.mul_pos (ht0 s) (Dd_pos_and_le_mul hn hφ hs).1
  have hlt : ∀ s ∈ DivisorIndexFinset n, p ^ (n * φ) + B + n + 2 < e s := fun s hs => by
    haveI := Fact.mk (he s hs).1
    have h1 := e_gt (hK s hs) (he s hs).2
    have h2 : t s ≤ t s * PrescribedOrderFactor n φ s := Nat.le_mul_of_pos_right _ (Dd_pos_and_le_mul hn hφ hs).1
    have := (ht s).2.1
    omega
  have hpp : p ≤ p ^ (n * φ) := Nat.le_self_pow (Nat.mul_pos (by omega) hφ).ne' p
  have hinj : ∀ s ∈ DivisorIndexFinset n, ∀ s' ∈ DivisorIndexFinset n, e s = e s' → s = s' := fun s hs s' hs' h => by
    have hK' : t s * PrescribedOrderFactor n φ s = t s' * PrescribedOrderFactor n φ s' := by rw [← (he s hs).2, ← (he s' hs').2, h]
    have hdv : t s ∣ t s' * PrescribedOrderFactor n φ s' := hK' ▸ Dvd.intro _ rfl
    rcases (Nat.Prime.dvd_mul (ht s).1).1 hdv with h1 | h1
    · exact htm.injective ((Nat.prime_dvd_prime_iff_eq (ht s).1 (ht s').1).1 h1)
    · exfalso
      have a1 := Nat.le_of_dvd (Dd_pos_and_le_mul hn hφ hs').1 h1
      have a2 := (Dd_pos_and_le_mul hn hφ hs').2
      have a3 : n * φ < p ^ (n * φ) := Nat.lt_pow_self hp.one_lt
      have := (ht s).2.1
      omega
  have memP : ∀ s ∈ DivisorIndexFinset n, e s ∈ P := fun s hs => Finset.mem_image_of_mem e hs
  have hNpos : 0 < N := Nat.pos_of_ne_zero (N_ne' hN hPp)
  haveI : NeZero N := ⟨N_ne' hN hPp⟩
  have mem0 : 0 ∈ DivisorIndexFinset n := (mem_divisorIndexFinset_iff hn0).2 (Or.inl rfl)
  have mem1 : 1 ∈ DivisorIndexFinset n := (mem_divisorIndexFinset_iff hn0).2 (Or.inr (Or.inl rfl))
  have memd : ∀ d, d ∣ n → 1 < d → d ∈ DivisorIndexFinset n := fun d hd h1 => (mem_divisorIndexFinset_iff hn0).2 (Or.inr (Or.inr ⟨hd, by omega⟩))
  have Dd_d : ∀ d, 1 < d → PrescribedOrderFactor n φ d = d := fun d h1 => by simp [PrescribedOrderFactor, show d ≠ 0 by omega, show d ≠ 1 by omega]
  have Aa_d : ∀ d, 1 < d → CongruenceExponent n φ t d = t d := fun d h1 => by simp [CongruenceExponent, show d ≠ 0 by omega, show d ≠ 1 by omega]
  have loc : ∀ (x y : ZMod N), (∀ s (hs : s ∈ DivisorIndexFinset n), ZMod.castHom (dvd_of_eq_prod_of_mem hN (memP s hs)) (ZMod (e s)) x =
      ZMod.castHom (dvd_of_eq_prod_of_mem hN (memP s hs)) (ZMod (e s)) y) → x = y := fun x y h => zmod_ext_of_eq_prod_primes hN hPp x y fun q hq => by
    obtain ⟨s, hs, rfl⟩ := Finset.mem_image.1 hq; exact h s hs
  have cpu : ∀ s (hs : s ∈ DivisorIndexFinset n) (i j : ℕ), ZMod.castHom (dvd_of_eq_prod_of_mem hN (memP s hs)) (ZMod (e s))
      ((p : ZMod N) ^ i * (u : ZMod N) ^ j) = (p : ZMod (e s)) ^ (i + CongruenceExponent n φ t s * j) :=
    fun s hs i j => castHom_pow_mul_pow _ i j _ (hu s hs)
  have ordK : ∀ s (hs : s ∈ DivisorIndexFinset n) (y : ℕ), (p : ZMod (e s)) ^ y = 1 ↔ t s * PrescribedOrderFactor n φ s ∣ y := fun s hs y => by
    rw [← (he s hs).2]; exact orderOf_dvd_iff_pow_eq_one.symm
  have hcopN : Nat.Coprime p N := coprime_of_eq_prod_primes hN hPp fun q hq hd => by
    obtain ⟨s, hs, rfl⟩ := Finset.mem_image.1 hq
    have := Nat.le_of_dvd hp.pos hd; have := hlt s hs; omega
  have ne0 : ∀ s (hs : s ∈ DivisorIndexFinset n), (p : ZMod (e s)) ≠ 0 := fun s hs h0 => by
    haveI := Fact.mk (he s hs).1
    have := pow_orderOf_eq_one (p : ZMod (e s))
    rw [(he s hs).2, h0, zero_pow (hK s hs).ne'] at this
    exact zero_ne_one this
  have pmod : ∀ s (hs : s ∈ DivisorIndexFinset n) (a b : ℕ), (p : ZMod (e s)) ^ a = (p : ZMod (e s)) ^ b →
      a ≡ b [MOD t s * PrescribedOrderFactor n φ s] := fun s hs a b h => by
    haveI := Fact.mk (he s hs).1
    have := (pow_eq_pow_iff_modEq (x := Units.mk0 _ (ne0 s hs))).1 (Units.ext (by simpa using h))
    rwa [← orderOf_units, Units.val_mk0, (he s hs).2] at this
  have cast1 : ∀ s (hs : s ∈ DivisorIndexFinset n), ZMod.castHom (dvd_of_eq_prod_of_mem hN (memP s hs)) (ZMod (e s)) (1 : ZMod N) = 1 :=
    fun s hs => map_one _
  have triv : ∀ i j : ℕ, (p : ZMod N) ^ i = (u : ZMod N) ^ j → (p : ZMod N) ^ i = 1 := fun i j h => by
    have hc : ∀ s (hs : s ∈ DivisorIndexFinset n), (p : ZMod (e s)) ^ i = (p : ZMod (e s)) ^ (CongruenceExponent n φ t s * j) := fun s hs => by
      have := congrArg (ZMod.castHom (dvd_of_eq_prod_of_mem hN (memP s hs)) (ZMod (e s))) h
      rw [map_pow, map_pow, map_natCast, map_natCast, hu s hs, ← pow_mul] at this
      exact this
    have memn := memd n dvd_rfl (by omega)
    have cn := pmod n memn _ _ (hc n memn)
    rw [Dd_d n (by omega), Aa_d n (by omega)] at cn
    have c0 := pmod 0 mem0 _ _ (hc 0 mem0)
    simp only [PrescribedOrderFactor, CongruenceExponent, if_true] at c0
    have m1 : i ≡ j [MOD n] := (Nat.ModEq.of_mul_left _ cn).trans (by simpa using Nat.ModEq.mul_right j (ht n).2.2)
    have m2 : i ≡ j + j [MOD n] := (Nat.ModEq.of_mul_left _ c0).trans
      (by have := Nat.ModEq.mul_right j (Nat.ModEq.mul_left 2 (ht 0).2.2); simpa [two_mul, add_mul, mul_assoc] using this)
    have m3 : j + 0 ≡ j + j [MOD n] := by simpa using m1.symm.trans m2
    have hnj : n ∣ j := (Nat.modEq_zero_iff_dvd).1 (Nat.ModEq.add_left_cancel' j m3).symm
    refine loc _ _ fun s hs => ?_
    rw [cast1 s hs, map_pow, map_natCast, hc s hs]
    exact (ordK s hs _).2 ((K_dvd t hn hs).trans (Nat.mul_dvd_mul_left _ hnj))
  have negC : ∀ i j : ℕ, (p : ZMod N) ^ i * (u : ZMod N) ^ j ≠ -1 := fun i j h => by
    have hy : ∀ s (hs : s ∈ DivisorIndexFinset n), (p : ZMod (e s)) ^ (i + CongruenceExponent n φ t s * j) = -1 := fun s hs => by
      rw [← cpu s hs i j, h, map_neg, map_one]
    refine neg_core hn t (fun s => (ht s).1.odd_of_ne_two (by have := (ht s).2.1; omega)) ht0 i j
      (fun s => i + t s * j) (fun s _ _ _ => rfl) fun s hs h0 h1 => ?_
    haveI := Fact.mk (he s hs).1
    have := orderOf_dvd_two_mul_of_pow_eq_neg_one (by have := hlt s hs; omega) (hy s hs)
    rwa [(he s hs).2, Dd_d s (by omega), Aa_d s (by omega)] at this
  have hordu : orderOf (u : ZMod N) = n := by
    refine (orderOf_eq_iff (by omega)).2 ⟨?_, fun m hm hm0 h => ?_⟩
    · refine loc _ _ fun s hs => ?_
      have := cpu s hs 0 n
      rw [pow_zero, one_mul, zero_add] at this
      rw [this, cast1 s hs]
      exact (ordK s hs _).2 (K_dvd t hn hs)
    · have memn := memd n dvd_rfl (by omega)
      have := cpu n memn 0 m
      rw [pow_zero, one_mul, zero_add, h, cast1 n memn, eq_comm, ordK n memn, Dd_d n (by omega),
        Aa_d n (by omega)] at this
      have := Nat.le_of_dvd hm0 (Nat.dvd_of_mul_dvd_mul_left (ht0 n) this)
      omega
  have hunit : IsUnit ((1 : ZMod N) - (u : ZMod N)) := isUnit_zmod_of_eq_prod_primes hN hPp _ fun q hq => by
    obtain ⟨s, hs, rfl⟩ := Finset.mem_image.1 hq
    rw [map_sub, map_one, map_natCast, hu s hs, sub_ne_zero]
    intro h1
    exact not_mul_dvd_of_mem_index t hn hφ (ht0 s) hs ((ordK s hs _).1 h1.symm)
  have powN : ∀ s (hs : s ∈ DivisorIndexFinset n) (i : ℕ), (p : ZMod N) ^ i = 1 → t s * PrescribedOrderFactor n φ s ∣ i := fun s hs i h => by
    have := congrArg (ZMod.castHom (dvd_of_eq_prod_of_mem hN (memP s hs)) (ZMod (e s))) h
    rw [map_pow, map_natCast, cast1 s hs] at this
    exact (ordK s hs i).1 this
  have hcopM : Nat.Coprime p (ParityDependentModulus n p) := prime_coprime_ite_even_modulus hp hpn hpty
  have hMf' : ∀ f, (p : ZMod N) ^ f = 1 → ParityDependentModulus n p ∣ p ^ f - 1 := by
    intro f hpf
    have hf1 := powN 1 mem1 f hpf
    have hD1 : PrescribedOrderFactor n φ 1 = n * φ := by simp [PrescribedOrderFactor]
    rw [hD1] at hf1
    obtain ⟨c, hc⟩ : φ ∣ f := (Dvd.intro_left _ rfl).trans ((Dvd.intro_left _ rfl).trans hf1)
    have h1 : p ^ f ≡ 1 [MOD ParityDependentModulus n p] := by
      rw [hc, pow_mul]; simpa using Nat.ModEq.pow c (Nat.ModEq.pow_totient hcopM)
    exact (Nat.modEq_iff_dvd' (Nat.one_le_pow _ _ hp.pos)).1 h1.symm
  have hMf : ParityDependentModulus n p ∣ p ^ orderOf (p : ZMod N) - 1 := hMf' (orderOf (p : ZMod N)) (pow_orderOf_eq_one _)
  have e0N : e 0 ∣ N := dvd_of_eq_prod_of_mem hN (memP 0 mem0)
  exact {
    par := {
      odd := odd_of_eq_prod_primes hN hPp fun q hq => by
        obtain ⟨s, hs, rfl⟩ := Finset.mem_image.1 hq; have := hlt s hs; omega
      three := by have := Nat.le_of_dvd hNpos e0N; have := hlt 0 mem0; omega
      np := ⟨by omega, by omega, by omega⟩
      n3 := hn
      ord := hordu
      unit1 := hunit
      neg := by
        rintro ⟨j, -, hj⟩
        exact negC 0 j (by rw [pow_zero, one_mul, ← hj]) }
    pN := fun h => by
      obtain ⟨s, hs, hse⟩ := Finset.mem_image.1 (primeDvd' hN hPp hp h)
      have := hlt s hs; omega
    sqf := squarefree_of_eq_prod_primes hN hPp
    np := fun hNp => by
      have d0 := (Nat.Prime.eq_one_or_self_of_dvd hNp _ e0N).resolve_left (he 0 mem0).1.ne_one
      have d1 := (Nat.Prime.eq_one_or_self_of_dvd hNp _ (dvd_of_eq_prod_of_mem hN (memP 1 mem1))).resolve_left (he 1 mem1).1.ne_one
      exact zero_ne_one (hinj 0 mem0 1 mem1 (d0.trans d1.symm))
    cop := coprime_of_eq_prod_primes hN hPp fun q hq hd => by
      obtain ⟨s, hs, rfl⟩ := Finset.mem_image.1 hq
      have := Nat.le_of_dvd (by omega) hd; have := hlt s hs; omega
    lg := fun q hq hd => by
      obtain ⟨s, hs, rfl⟩ := Finset.mem_image.1 (primeDvd' hN hPp hq hd)
      have := hlt s hs; omega
    ed := fun d hd h1 => by
      have hs := memd d hd h1
      refine ⟨e d, (he d hs).1, dvd_of_eq_prod_of_mem hN (memP d hs), ?_⟩
      rw [hu d hs, orderOf_pow' _ (by rw [Aa_d d h1]; exact (ht0 d).ne'), (he d hs).2, Dd_d d h1, Aa_d d h1,
        Nat.gcd_eq_right (Dvd.intro _ rfl), Nat.mul_div_cancel_left d (ht0 d)]
    f0 := by
      refine orderOf_pos_iff.2 (isOfFinOrder_iff_pow_eq_one.2 ⟨N.totient, Nat.totient_pos.2 hNpos, ?_⟩)
      have := congrArg Units.val (ZMod.pow_totient (ZMod.unitOfCoprime p hcopN))
      rw [Units.val_pow_eq_pow_val, ZMod.coe_unitOfCoprime, Units.val_one] at this
      exact this
    fo := rfl
    dv := n_dvd_M.trans hMf
    pw := fun hev => by
      have := hMf
      simp only [ParityDependentModulus, hev, if_true] at this
      exact this
    neg := negC
    triv := triv }

end DeRhamReciprocity.MonodromyResidualImage.ParameterChoiceAssembly
end
section

open DeRhamReciprocity.MonodromyResidualImage.CyclotomicPrimeOrder DeRhamReciprocity.MonodromyResidualImage.PrimeOrderIndexing DeRhamReciprocity.MonodromyResidualImage.MinusOnePowerModulo DeRhamReciprocity.MonodromyResidualImage.ParameterChoiceAssembly

namespace DeRhamReciprocity.MonodromyResidualImage.ParameterChoiceExistence

theorem monodromyParameterChoiceExists_holds : MonodromyParameterChoiceExists := by
  intro n p B hn hp hpty
  have hn0 : n ≠ 0 := by omega
  set φ := (ParityDependentModulus n p).totient with hφdef
  have hφ : 0 < φ := Nat.totient_pos.2 (M_pos hn hp)
  obtain ⟨t, htm, ht⟩ := tseq n (p ^ (n * φ) + B + n + 2) hn0
  have hex : ∀ s ∈ DivisorIndexFinset n, ∃ e : ℕ, e.Prime ∧ orderOf (p : ZMod e) = t s * PrescribedOrderFactor n φ s := fun s hs =>
    ord_cyc hp (Dd_pos_and_le_mul hn hφ hs).1 (ht s).1 (lt_of_le_of_lt (Nat.pow_le_pow_right hp.pos (Dd_pos_and_le_mul hn hφ hs).2)
      (by have := (ht s).2.1; omega))
  choose! e he using hex
  have hinj : ∀ s ∈ DivisorIndexFinset n, ∀ s' ∈ DivisorIndexFinset n, e s = e s' → s = s' := fun s hs s' hs' h => by
    have hK' : t s * PrescribedOrderFactor n φ s = t s' * PrescribedOrderFactor n φ s' := by rw [← (he s hs).2, ← (he s' hs').2, h]
    have hdv : t s ∣ t s' * PrescribedOrderFactor n φ s' := hK' ▸ Dvd.intro _ rfl
    rcases (Nat.Prime.dvd_mul (ht s).1).1 hdv with h1 | h1
    · exact htm.injective ((Nat.prime_dvd_prime_iff_eq (ht s).1 (ht s').1).1 h1)
    · exfalso
      have a1 := Nat.le_of_dvd (Dd_pos_and_le_mul hn hφ hs').1 h1
      have a2 := (Dd_pos_and_le_mul hn hφ hs').2
      have a3 : n * φ < p ^ (n * φ) := Nat.lt_pow_self hp.one_lt
      have := (ht s).2.1
      omega
  obtain ⟨u, hu⟩ := Nat.chineseRemainderOfFinset (fun s => p ^ CongruenceExponent n φ t s) e (DivisorIndexFinset n)
    (fun s hs => (he s hs).1.ne_zero)
    (fun s hs s' hs' hne => (Nat.coprime_primes (he s hs).1 (he s' hs').1).2 fun h => hne (hinj s hs s' hs' h))
  have hu' : ∀ s ∈ DivisorIndexFinset n, (u : ZMod (e s)) = (p : ZMod (e s)) ^ CongruenceExponent n φ t s := fun s hs => by
    have := (ZMod.natCast_eq_natCast_iff _ _ _).2 (hu s hs)
    rw [this]; push_cast; rfl
  exact ⟨_, u, _, monodromyParameterChoice_of_prod hn hp hpty.1 hpty.2 t e u ht htm he hu' _ rfl⟩

end DeRhamReciprocity.MonodromyResidualImage.ParameterChoiceExistence
end
section

open scoped Matrix Pointwise Classical
open CharactersWithLocalConditions AutomorphyLiftingStatement LocalLiftingRing IsLocalRing NumberField Polynomial

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TraceNontriviality
open PolarisedDeformation hiding IsAttachedIntegerExponent hp hf Rg Known Out Res HasCongruentHeckePolynomials
open DworkFamily DworkFamily.F DworkFamily.R DworkFamily.M

def Cong (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (B : Finset ℕ) : Prop :=
  ∀ P : Ideal Zb, P.IsMaximal → AutomorphyLiftingStatement.Off B P → (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P).Prime →
    ∀ c τ : Zb ⧸ P, c ∈ FQx P (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P) → c ^ ((GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P - 1) / N) ≠ 1 →
      τ ^ GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P = τ →
        rs p (j (cnt N n u P c τ (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P))) = rs p (j (cnt N n u P c 0 (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P)))

def FibreCountsIntegral (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (B : Finset ℕ) : Prop :=
  ∀ P : Ideal Zb, P.IsMaximal → AutomorphyLiftingStatement.Off B P → (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P).Prime →
    ∀ c τ : Zb ⧸ P, c ∈ FQx P (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P) → c ^ ((GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P - 1) / N) ≠ 1 →
      τ ^ GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P = τ → j (cnt N n u P c τ (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P)) ∈ Ol p

def TrC : Prop := ∀ (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (J : Jac p j) (F : Fam N n u p j J),
  IsDworkParameterAnyRank N n u → ¬ p ∣ N → (∀ g, Geo g → F.rhob g = 1) → ∃ B : Finset ℕ, Cong N n u p j B ∧ FibreCountsIntegral N n u p j B

def TrOdd : Prop := ∀ (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (B : Finset ℕ), IsDworkParameterAnyRank N n u → ¬ p ∣ N →
  p ≠ 2 → Cong N n u p j B → ∀ P : Ideal Zb, P.IsMaximal → AutomorphyLiftingStatement.Off B P → (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P).Prime →
    (p : Zb) ∉ P → (N : Zb) ∉ P → ((GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P : ℕ) : ZMod p) = 1

def TrDir : Prop := ∀ (N p : ℕ) (B : Finset ℕ), p.Prime → 0 < N → ¬ p ∣ N → ∃ P : Ideal Zb, P.IsMaximal ∧
  AutomorphyLiftingStatement.Off B P ∧ (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P).Prime ∧ (p : Zb) ∉ P ∧ (N : Zb) ∉ P ∧
    ((GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P : ℕ) : ZMod p) = -1

def TrTwo : Prop := ∀ (N n u : ℕ) [Fact (2 : ℕ).Prime] (j : Qb →+* Ql 2) (J : Jac 2 j) (B : Finset ℕ),
  IsDworkParameterAnyRank N n u → Squarefree N → ¬ N.Prime → (∀ e : ℕ, e.Prime → e ∣ N → n + 2 < e) → Cong N n u 2 j B →
  FibreCountsIntegral N n u 2 j B → False

theorem neg_one_ne_one_of {p : ℕ} (hp : p.Prime) (h2 : p ≠ 2) : (-1 : ZMod p) ≠ 1 := by
  have : Fact p.Prime := ⟨hp⟩
  have : 2 < p := lt_of_le_of_ne hp.two_le (Ne.symm h2)
  have : Fact (2 < p) := ⟨this⟩
  exact ZMod.neg_one_ne_one

theorem monodromyNontrivialOdd_of_traces (hc : TrC) (ho : TrOdd) (hd : TrDir) : MonodromyNontrivialOdd := by
  intro N n u p _ j J F hpar hpN hp2 htr
  obtain ⟨B, hB⟩ := hc N n u p j J F hpar hpN htr
  obtain ⟨P, hPm, hoff, hq, hpP, hNP, hm1⟩ := hd N p B (Fact.out) hpar.odd.pos hpN
  have h1 := ho N n u p j B hpar hpN hp2 hB.1 P hPm hoff hq hpP hNP
  rw [hm1] at h1
  exact neg_one_ne_one_of (Fact.out) hp2 h1

theorem monodromyNontrivialSquarefree_of (hc : TrC) (ht : TrTwo) : MonodromyNontrivialSquarefree := by
  intro N n u p _ j J F hpar hpN hsq hnp norms_le_uniformBound hp2 htr
  subst hp2
  obtain ⟨B, hB⟩ := hc N n u 2 j J F hpar hpN htr
  exact ht N n u j J B hpar hsq hnp norms_le_uniformBound hB.1 hB.2

end DeRhamReciprocity.MonodromyResidualImage.TraceNontriviality
end
end
section

open scoped Matrix Pointwise Classical
open CharactersWithLocalConditions AutomorphyLiftingStatement LocalLiftingRing Polynomial IntermediateField

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TraceNontriviality
namespace TraceCongruence₂
open DworkFamily DworkFamily.M DworkFamily.DworkMonodromyAllRanks DworkFamily.DworkMonodromyAllRanks.TraceIdentityAnyRank

theorem tr_conj {n : ℕ} {R : Type} [CommRing R] (A B : GL (Fin n) R) :
    (A * B * A⁻¹).val.trace = B.val.trace := by
  rw [Units.val_mul, Units.val_mul]
  exact Matrix.trace_units_conj A B.val

theorem rs_map_neg {p : ℕ} [Fact p.Prime] (x : Ql p) : DworkFamily.M.rs p (-x) = -DworkFamily.M.rs p x := by
  unfold DworkFamily.M.rs
  by_cases hx : x ∈ Ol p
  · have hx' : -x ∈ Ol p := neg_mem hx
    rw [dif_pos hx', dif_pos hx, ← map_neg]
    rfl
  · have hx' : -x ∉ Ol p := fun h => hx (by simpa using neg_mem h)
    rw [dif_neg hx', dif_neg hx, neg_zero]

theorem trace_reduction_conj {n p : ℕ} [Fact p.Prime] (A B : GL (Fin n) (Ol p)) :
    (rd (A * B * A⁻¹)).val.trace = (rd B).val.trace := by
  have e : rd (A * B * A⁻¹) = rd A * rd B * (rd A)⁻¹ := by
    simp only [rd, map_mul, map_inv]
  rw [e, tr_conj]

theorem tr_eq {N n u p : ℕ} [Fact p.Prime] {j : Qb →+* Ql p} {J : Jac p j} (F : Fam N n u p j J)
    (hpar : IsDworkParameterAnyRank N n u) (htr : ∀ g, Geo g → F.rhob g = 1) {c τ : Qb} (hc : c ≠ 0) (hτ : τ ≠ 0)
    (hτc : τ ^ N ≠ c) (hck : c ∈ cyc N) (hτk : τ ∈ cyc N) {σ : G} (hσ : σ ∈ Gal (cyc N)) :
    (red (F.R c τ) σ).val.trace = (red (F.R c 0) σ).val.trace := by
  have hN0 : 0 < N := hpar.odd.pos
  have fd := TraceIdentityAnyRank.fd_cyc hN0
  have k0 := K0_le N n u
  obtain ⟨γ, hγ⟩ := IsAlgClosed.exists_pow_nat_eq c hN0
  have hγ0 : γ ≠ 0 := by
    rintro rfl
    exact hc (by rw [← hγ, zero_pow hN0.ne'])
  obtain ⟨t0, ht0⟩ : ∃ t0, t0 = τ / γ := ⟨_, rfl⟩
  have ht00 : t0 ≠ 0 := by rw [ht0]; exact div_ne_zero hτ hγ0
  have ht0N : (t0 ^ N)⁻¹ = c * τ⁻¹ ^ N := by
    rw [ht0, div_pow, hγ, inv_div, inv_pow, div_eq_mul_inv]
  have ht01 : t0 ^ N ≠ 1 := by
    rw [ht0, div_pow, hγ]
    intro h
    exact hτc ((div_eq_one_iff_eq hc).1 h)
  have hστ : σ τ = τ := (mem_Gal.1 hσ) τ hτk
  have hσc : σ c = c := (mem_Gal.1 hσ) c hck
  obtain ⟨z, hzd⟩ : ∃ z, z = γ / σ γ := ⟨_, rfl⟩
  have hσγ0 : σ γ ≠ 0 := (map_ne_zero σ).2 hγ0
  have hz0 : z ≠ 0 := by rw [hzd]; exact div_ne_zero hγ0 hσγ0
  have hzN : z ^ N = 1 := by
    rw [hzd, div_pow, ← map_pow, hγ, hσc, div_self hc]
  have hzt : z * t0 = σ t0 := by
    rw [hzd, ht0, map_div₀, hστ]
    field_simp
  obtain ⟨p1⟩ := (MoretBaillyTheory.placeExtension_holds Qb).1 t0
  obtain ⟨p0⟩ := (MoretBaillyTheory.placeExtension_holds Qb).1 (0 : Qb)
  obtain ⟨g, ho, ht, hd, -⟩ := exists_decomposition_element_over p1 σ z hz0 hzt
  obtain ⟨g', ho', ht', hd', -⟩ := exists_decomposition_element_over p0 σ z hz0 (by simp)
  have hg : IsOverCyclotomicGaloisAnyRank N g := ⟨σ, hσ, ho, z, hzN, ht⟩
  have hg' : IsOverCyclotomicGaloisAnyRank N g' := ⟨σ, hσ, ho', z, hzN, ht'⟩
  have hgeo : Geo (g'⁻¹ * g) := by
    refine ⟨fun x => ?_, ?_⟩
    · show g'.symm (g (kc x)) = kc ((1 : G) x)
      rw [ho x, ← ho' x, RingEquiv.symm_apply_apply]
      rfl
    · show g'.symm (g tt) = tt
      rw [ht, ← ht', RingEquiv.symm_apply_apply]
  have hh : IsOverCyclotomicGaloisAnyRank N (g'⁻¹ * g) :=
    ⟨1, one_mem _, hgeo.1, 1, one_pow _, by rw [constEmbedding_one₂, one_mul]; exact hgeo.2⟩
  have e1 : F.rhob g = F.rhob g' := by
    have hgg : g = g' * (g'⁻¹ * g) := by group
    rw [hgg, F.mul _ _ (Gm_G0 hpar hg') (Gm_G0 hpar hh), htr _ hgeo, mul_one]
  obtain ⟨X, hX⟩ := F.spec t0 p1 ht00 ht01
  obtain ⟨X', hX'⟩ := F.spec0 p0
  have e2 := hX g σ (Gm_G0 hpar hg) hd
  have e3 := hX' g' σ z (Gm_G0 hpar hg') hd' ht'
  obtain ⟨Y, hY⟩ := F.scale₃ (cyc N) c τ τ⁻¹ fd k0 hck hτk (inv_mem hτk) (inv_ne_zero hτ)
  obtain ⟨Y', hY'⟩ := F.v0c (cyc N) c γ fd k0 hck hγ hc
  have e4 := hY σ hσ
  have e5 := hY' σ hσ
  rw [mul_inv_cancel₀ hτ, ← ht0N] at e4
  have t1 : (red (F.R c τ) σ).val.trace = (red (F.R (t0 ^ N)⁻¹ 1) σ).val.trace := by
    show (rd (F.R c τ σ)).val.trace = (rd (F.R (t0 ^ N)⁻¹ 1 σ)).val.trace
    rw [e4, trace_reduction_conj]
  have t2 : (red (F.R c 0) σ).val.trace = (rd (F.V0 σ z)).val.trace := by
    show (rd (F.R c 0 σ)).val.trace = _
    beta_reduce at e5
    rw [e5, trace_reduction_conj, hzd]
  have t3 : (F.rhob g).val.trace = (red (F.R (t0 ^ N)⁻¹ 1) σ).val.trace := by
    rw [e2, tr_conj]
  have t4 : (F.rhob g').val.trace = (rd (F.V0 σ z)).val.trace := by
    rw [e3, tr_conj]
  rw [t1, t2, ← t3, ← t4, e1]

theorem frob_cnt {N n u p : ℕ} [Fact p.Prime] {j : Qb →+* Ql p} {J : Jac p j} (F : Fam N n u p j J)
    (hpar : IsDworkParameterAnyRank N n u) {P : Ideal Zb} (hP : P.IsMaximal) (hpP : (p : Zb) ∉ P) (hNP : (N : Zb) ∉ P)
    {φ : G} (hF : IsFrob (cyc N) P φ) (hQ1 : GaloisComparison.qq (cyc N) P ≡ 1 [MOD N]) {c τ : Zb ⧸ P} {c₀ τ₀ : ℕ}
    (hc₀ : Ideal.Quotient.mk P (c₀ : Zb) = c) (hτ₀ : Ideal.Quotient.mk P (τ₀ : Zb) = τ) (hcP : (c₀ : Zb) ∉ P)
    (hgood : (τ₀ : Zb) ^ N - (c₀ : Zb) ∉ P) :
    j (cnt N n u P c τ (GaloisComparison.qq (cyc N) P)) = -(gen (F.R (c₀ : Qb) (τ₀ : Qb)) φ⁻¹).val.trace := by
  have hN0 : 0 < N := hpar.odd.pos
  have hfr := F.frob (cyc N) (c₀ : Qb) (τ₀ : Qb) P c τ φ 1 (TraceIdentityAnyRank.fd_cyc hN0) (K0_le N n u)
    (_root_.natCast_mem _ _) (_root_.natCast_mem _ _) hP hpP hNP
    ⟨(c₀ : Zb), (τ₀ : Zb), algebraicInteger_coe_natCast₂ c₀, algebraicInteger_coe_natCast₂ τ₀, hcP, hgood, hc₀, hτ₀⟩ hF one_pos (by rwa [pow_one])
  rw [pow_one, pow_one] at hfr
  have hodd : Odd (N - 2) := by
    obtain ⟨k, hk⟩ := hpar.odd
    have := hpar.three
    exact ⟨k - 1, by omega⟩
  rw [hodd.neg_one_pow, neg_one_mul] at hfr
  rw [hfr, neg_neg]

theorem trace_mem {n p : ℕ} [Fact p.Prime] (ρ : GL (Fin n) (Ol p)) :
    (Matrix.GeneralLinearGroup.map (algebraMap (Ol p) (Ql p)) ρ).val.trace ∈ Ol p := by
  have h1 : (Matrix.GeneralLinearGroup.map (algebraMap (Ol p) (Ql p)) ρ).val.trace =
      ((ρ.val.trace : Ol p) : Ql p) := by
    simp only [Matrix.trace]
    exact (map_sum (algebraMap (Ol p) (Ql p)) _ _).symm
  rw [h1]
  exact (ρ.val.trace).2

theorem cong_of {N n u p : ℕ} [Fact p.Prime] {j : Qb →+* Ql p} {J : Jac p j} (F : Fam N n u p j J)
    (hpar : IsDworkParameterAnyRank N n u) (htr : ∀ g, Geo g → F.rhob g = 1) :
    Cong N n u p j ({2, p} ∪ N.primeFactors) ∧ FibreCountsIntegral N n u p j ({2, p} ∪ N.primeFactors) := by
  have hN0 : 0 < N := hpar.odd.pos
  have main : ∀ P : Ideal Zb, P.IsMaximal → AutomorphyLiftingStatement.Off ({2, p} ∪ N.primeFactors) P →
      (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P).Prime → ∀ c τ : Zb ⧸ P, c ∈ FQx P (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P) →
      c ^ ((GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P - 1) / N) ≠ 1 → τ ^ GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P = τ →
      j (cnt N n u P c τ (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P)) ∈ Ol p ∧
      rs p (j (cnt N n u P c τ (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P))) = rs p (j (cnt N n u P c 0 (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P))) := by
    intro P hP hOff hQ c τ hc hcN hτ
    have h2 : ((2 : ℕ) : Zb) ∉ P := hOff 2 (by simp) Nat.prime_two
    have hpP : (p : Zb) ∉ P := hOff p (by simp) Fact.out
    have hNP : (N : Zb) ∉ P := off_nat hP hN0 fun q hq hd =>
      hOff q (Finset.mem_union_right _ (Nat.mem_primeFactors.2 ⟨hq, hd, hN0.ne'⟩)) hq
    have := TraceIdentityAnyRank.fd_cyc hN0
    have := nf (cyc N)
    have := hP
    let _ : Field (Zb ⧸ P) := Ideal.Quotient.field P
    obtain ⟨φ, hF⟩ := exists_frob (cyc N) P
    have hmod := Q_mod hpar.odd hP hF hQ h2 hNP
    have hq := q_mem (P := P) (cyc N)
    obtain ⟨c₀, hc₀⟩ := lift_F hP hQ hq hc.1
    obtain ⟨τ₀, hτ₀⟩ := lift_F hP hQ hq hτ
    have hcP : (c₀ : Zb) ∉ P := fun h => hc.2 (by rw [← hc₀]; exact Ideal.Quotient.eq_zero_iff_mem.2 h)
    have hNQ : N ∣ GaloisComparison.qq (cyc N) P - 1 := (Dvd.intro_left _ rfl : N ∣ 2 * N).trans hmod
    have hQ1 : GaloisComparison.qq (cyc N) P ≡ 1 [MOD N] :=
      ((Nat.modEq_iff_dvd' hQ.one_le).2 hNQ).symm
    have hgood : (τ₀ : Zb) ^ N - (c₀ : Zb) ∉ P := fun h => hcN (by
      have e : τ ^ N = c := by
        rw [← hτ₀, ← hc₀, ← map_pow, ← sub_eq_zero, ← map_sub]
        exact Ideal.Quotient.eq_zero_iff_mem.2 h
      by_cases hτ0 : τ = 0
      · exact absurd (e.symm.trans (by rw [hτ0, zero_pow hN0.ne'])) hc.2
      have hτQ : τ ^ (GaloisComparison.qq (cyc N) P - 1) = 1 := by
        have h3 : τ ^ (GaloisComparison.qq (cyc N) P - 1) * τ = 1 * τ := by
          rw [← pow_succ, Nat.sub_add_cancel hQ.one_le, one_mul, hτ]
        exact mul_right_cancel₀ hτ0 h3
      rw [← e, ← pow_mul, Nat.mul_div_cancel' hNQ, hτQ])
    have hgood0 : ((0 : ℕ) : Zb) ^ N - (c₀ : Zb) ∉ P := by
      rw [Nat.cast_zero, zero_pow hN0.ne', zero_sub]
      exact fun h => hcP (P.neg_mem_iff.1 h)
    have a1 := frob_cnt F hpar hP hpP hNP hF hQ1 hc₀ hτ₀ hcP hgood
    have a0 := frob_cnt F hpar hP hpP hNP hF hQ1 hc₀ (by rw [Nat.cast_zero, map_zero]) hcP hgood0
    refine ⟨by rw [a1]; exact neg_mem (trace_mem _), ?_⟩
    by_cases hτ0 : τ = 0
    · rw [hτ0]
    have hτP : (τ₀ : Zb) ∉ P := fun h => hτ0 (by rw [← hτ₀]; exact Ideal.Quotient.eq_zero_iff_mem.2 h)
    have hc0 : (c₀ : Qb) ≠ 0 := fun h => hcP (by rw [Nat.cast_eq_zero.1 h, Nat.cast_zero]; exact P.zero_mem)
    have hτ0' : (τ₀ : Qb) ≠ 0 := fun h => hτP (by rw [Nat.cast_eq_zero.1 h, Nat.cast_zero]; exact P.zero_mem)
    have hτc : (τ₀ : Qb) ^ N ≠ (c₀ : Qb) := fun h => hgood (by
      have h' : τ₀ ^ N = c₀ := by exact_mod_cast h
      rw [← Nat.cast_pow, h', sub_self]
      exact P.zero_mem)
    have key := tr_eq F hpar htr hc0 hτ0' hτc (_root_.natCast_mem _ _) (_root_.natCast_mem _ _) (inv_mem hF.1)
    rw [a1, a0, rs_map_neg, rs_map_neg, Nat.cast_zero]
    congr 1
    show DworkFamily.M.rs p (Matrix.GeneralLinearGroup.map (algebraMap (Ol p) (Ql p)) _).val.trace =
      DworkFamily.M.rs p (Matrix.GeneralLinearGroup.map (algebraMap (Ol p) (Ql p)) _).val.trace
    rw [trace_red, trace_red]
    exact key
  exact ⟨fun P a b c' x y z w v => (main P a b c' x y z w v).2, fun P a b c' x y z w v => (main P a b c' x y z w v).1⟩

end TraceCongruence₂

theorem trC : TrC := fun _ _ _ _ _ _ _ F hpar _ htr => ⟨_, TraceCongruence₂.cong_of F hpar htr⟩

end DeRhamReciprocity.MonodromyResidualImage.TraceNontriviality
end
end
section

open scoped Classical Pointwise
open CharactersWithLocalConditions AutomorphyLiftingStatement

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.JacobiSumTraceEstimate
open DworkFamily DworkFamily.M DeRhamReciprocity.MonodromyResidualImage.TorusJacobiSums

variable {p : ℕ} [Fact p.Prime]

lemma norm_map_integer_le_one (j : Qb →+* Ql p) (z : Zb) : ‖j (z : Qb)‖ ≤ 1 := DefiniteUnitaryGroup.int_norm j z

lemma norm_sub_lt_one_of_residue_eq₂ {x y : Ql p} (hx : ‖x‖ ≤ 1) (hy : ‖y‖ ≤ 1) (h : rs p x = rs p y) : ‖x - y‖ < 1 := by
  have hx' : x ∈ Ol p := AutomorphyLiftingStatement.mem_padicClosureIntegers_iff_norm_le_one₂.2 hx
  have hy' : y ∈ Ol p := AutomorphyLiftingStatement.mem_padicClosureIntegers_iff_norm_le_one₂.2 hy
  unfold rs at h
  rw [dif_pos hx', dif_pos hy', ← sub_eq_zero, ← map_sub, IsLocalRing.residue_eq_zero_iff,
    Valuation.mem_maximalIdeal_iff] at h
  have e : ((⟨x, hx'⟩ - ⟨y, hy'⟩ : Ol p) : Ql p) = x - y := rfl
  rw [← e, ← PadicAlgCl.valuation_coe]
  exact_mod_cast h

lemma sum_lt {ι : Type} (s : Finset ι) (f : ι → Ql p) (h : ∀ i ∈ s, ‖f i‖ < 1) : ‖∑ i ∈ s, f i‖ < 1 :=
  Finset.sum_induction f (fun x => ‖x‖ < 1)
    (fun _ _ ha hb => (IsUltrametricDist.norm_add_le_max _ _).trans_lt (max_lt ha hb)) (by simp) h


lemma cnt_le {N n u : ℕ} {P : Ideal Zb} {Q : ℕ} (h9 : SkInt) (j : Qb →+* Ql p) (hpar : IsDworkParameterAnyRank N n u) (hs : Std N P Q)
    (hN : ‖(N : Ql p)‖ = 1) (hQ1 : ‖(Q : Ql p) - 1‖ = 1) (c τ : Zb ⧸ P) : ‖j (cnt N n u P c τ Q)‖ ≤ 1 := by
  obtain ⟨z, hz⟩ := (h9 N n u P Q hpar hs).1 c τ
  have hD : ‖j ((N : Qb) ^ (N - 1) * ((Q : Qb) - 1))‖ = 1 := by
    rw [map_mul, map_pow, map_sub, map_natCast, map_natCast, map_one, norm_mul, norm_pow, hN, hQ1]; simp
  have t := norm_map_integer_le_one j z
  rw [← hz, map_mul, norm_mul, hD, one_mul] at t
  exact t

lemma tor_small {N n u : ℕ} {P : Ideal Zb} {Q : ℕ} (h1 : SkFin) (h5 : SkSplit) (h9 : SkInt) (j : Qb →+* Ql p)
    (hpar : IsDworkParameterAnyRank N n u) (hs : Std N P Q) (hN : ‖(N : Ql p)‖ = 1) (hQ : ‖(Q : Ql p)‖ = 1)
    (hQ1 : ‖(Q : Ql p) - 1‖ = 1)
    (hC : ∀ c τ : Zb ⧸ P, c ∈ FQx P Q → c ^ ((Q - 1) / N) ≠ 1 → τ ^ Q = τ →
      rs p (j (cnt N n u P c τ Q)) = rs p (j (cnt N n u P c 0 Q)))
    {c : Zb ⧸ P} (hc : c ∈ FQx P Q) (hc1 : c ^ ((Q - 1) / N) ≠ 1) : ‖j (tor N n u P c 0 Q)‖ < 1 := by
  obtain ⟨bd, hbd, hsum⟩ := h5 N n u P Q c hpar hs hc
  obtain ⟨hmem, hcard⟩ := h1 N P Q hs
  have Q1 : 1 < Q := hs.2.2.1
  have z0 : (0 : Zb ⧸ P) ^ Q = 0 := zero_pow (by omega)
  have key : (Q : Qb) * tor N n u P c 0 Q = ∑ τ ∈ fq P Q, (cnt N n u P c 0 Q - cnt N n u P c τ Q) := by
    have e1 : ∀ τ ∈ fq P Q, cnt N n u P c 0 Q - cnt N n u P c τ Q =
        tor N n u P c 0 Q - tor N n u P c τ Q := fun τ hτ => by
      rw [hbd τ ((hmem τ).1 hτ), hbd 0 z0]; ring
    rw [Finset.sum_congr rfl e1, Finset.sum_sub_distrib, Finset.sum_const, hcard, hsum, nsmul_eq_mul, sub_zero]
  have t : ‖j ((Q : Qb) * tor N n u P c 0 Q)‖ < 1 := by
    rw [key, map_sum]
    refine sum_lt _ _ fun τ hτ => ?_
    rw [map_sub]
    exact norm_sub_lt_one_of_residue_eq₂ (cnt_le h9 j hpar hs hN hQ1 c 0) (cnt_le h9 j hpar hs hN hQ1 c τ)
      (hC c τ hc hc1 ((hmem τ).1 hτ)).symm
  rwa [map_mul, map_natCast, norm_mul, hQ, one_mul] at t

lemma norm_torusJacobiSum_sub_lt_one {N n u : ℕ} {P : Ideal Zb} {Q : ℕ} (h1 : SkFin) (h5 : SkSplit) (h6 : SkFour) (h9 : SkInt)
    (j : Qb →+* Ql p) (hpar : IsDworkParameterAnyRank N n u) (hs : Std N P Q) (hN : ‖(N : Ql p)‖ = 1) (hQ : ‖(Q : Ql p)‖ = 1)
    (hQ1 : ‖(Q : Ql p) - 1‖ = 1)
    (hC : ∀ c τ : Zb ⧸ P, c ∈ FQx P Q → c ^ ((Q - 1) / N) ≠ 1 → τ ^ Q = τ →
      rs p (j (cnt N n u P c τ Q)) = rs p (j (cnt N n u P c 0 Q))) (i k : ZMod N) :
    ‖j (TorusJacobiSum₃ N P Q (bj N n u i)) - j (TorusJacobiSum₃ N P Q (bj N n u k))‖ < 1 := by
  obtain ⟨hmem, -⟩ := h1 N P Q hs
  obtain ⟨-, -, hchr, hchr1⟩ := h9 N n u P Q hpar hs
  rw [h6 N n u P Q i hpar hs, h6 N n u P Q k hpar hs, ← map_sub, ← Finset.sum_sub_distrib, map_sum]
  refine sum_lt _ _ fun c hc => ?_
  have hc' : c ∈ FQx P Q := by
    simp only [residueFieldNonzeroElements, Finset.mem_filter] at hc
    simp only [FQx, Set.mem_ofPred_eq]
    exact ⟨(hmem c).1 hc.1, hc.2⟩
  rw [← sub_mul, map_mul, norm_mul]
  by_cases h : c ^ ((Q - 1) / N) = 1
  · rw [hchr1 c h]; simp
  · have t := tor_small h1 h5 h9 j hpar hs hN hQ hQ1 hC hc' h
    obtain ⟨z, hz⟩ := hchr c
    have hz1 := norm_map_integer_le_one j z
    rw [← hz] at hz1
    have hb : ‖j (chr N P Q c ^ i.val - chr N P Q c ^ k.val)‖ ≤ 1 := by
      rw [map_sub, map_pow, map_pow, sub_eq_add_neg]
      refine (IsUltrametricDist.norm_add_le_max _ _).trans (max_le ?_ ?_)
      · rw [norm_pow]; exact pow_le_one₀ (norm_nonneg _) hz1
      · rw [norm_neg, norm_pow]; exact pow_le_one₀ (norm_nonneg _) hz1
    exact (mul_le_of_le_one_left (norm_nonneg _) hb).trans_lt t


theorem traceOdd_of_jacobi_sums (h1 : SkFin) (h2 : SkStd) (h3 : SkConj) (h4 : SkMove) (h5 : SkSplit) (h6 : SkFour)
    (h7 : SkNorm) (h8 : SkGal) (h9 : SkInt) : DeRhamReciprocity.MonodromyResidualImage.TraceNontriviality.TrOdd := by
  intro N n u p _ j B hpar hpN hp2 hC P hPm hoff hq hpP hNP
  by_contra hne
  have pp : p.Prime := Fact.out
  have N3 : 3 ≤ N := hpar.three
  have N0 : 0 < N := by omega
  obtain ⟨g, hg⟩ := h3 N N0
  obtain ⟨hPm', hqq, hnat⟩ := h4 N g P hPm
  have hoff' : AutomorphyLiftingStatement.Off B (g • P) := fun r hr hrp => hnat r (hoff r hr hrp)
  have hq' : (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) (g • P)).Prime := by rw [hqq]; exact hq
  have hCP := hC P hPm hoff hq
  have hCP' := hC (g • P) hPm' hoff' hq'
  have hs := h2 N P N0 hPm hNP hq
  have hs' := h2 N (g • P) N0 hPm' (hnat N hNP) hq'
  rw [hqq] at hCP' hs'
  obtain ⟨Q, hQdef⟩ : ∃ Q, GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P = Q := ⟨_, rfl⟩
  rw [hQdef] at hCP hCP' hs hs' hne hq
  have Q1 : 1 < Q := hs.2.2.1
  have hN : ‖(N : Ql p)‖ = 1 := DworkFamily.StickelbergerRootsOfUnity.nat_norm_one pp DefiniteUnitaryGroup.norm_prime_lt_one₇ hpN
  have hQn : ‖(Q : Ql p)‖ = 1 := by
    refine DworkFamily.StickelbergerRootsOfUnity.nat_norm_one pp DefiniteUnitaryGroup.norm_prime_lt_one₇ fun hd => ?_
    have e := (Nat.prime_dvd_prime_iff_eq pp hq).1 hd
    obtain ⟨r, f, hr, hrP, hQr⟩ := hs.2.2.2.2
    have f0 : f ≠ 0 := by rintro rfl; rw [pow_zero] at hQr; omega
    apply hpP
    rw [e, hQr, Nat.cast_pow]
    exact Ideal.pow_mem_of_mem P hrP f (Nat.pos_of_ne_zero f0)
  have hQ1 : ‖(Q : Ql p) - 1‖ = 1 := by
    have hd : ¬ p ∣ Q - 1 := by
      intro hd
      apply hne
      have t := (CharP.cast_eq_zero_iff (ZMod p) p (Q - 1)).2 hd
      rw [Nat.cast_sub Q1.le, Nat.cast_one, sub_eq_zero] at t
      exact t
    have e : (Q : Ql p) - 1 = ((Q - 1 : ℕ) : Ql p) := by rw [Nat.cast_sub Q1.le, Nat.cast_one]
    rw [e]; exact DworkFamily.StickelbergerRootsOfUnity.nat_norm_one pp DefiniteUnitaryGroup.norm_prime_lt_one₇ hd
  have a1 := norm_torusJacobiSum_sub_lt_one h1 h5 h6 h9 j hpar hs hN hQn hQ1 hCP 1 (-1)
  have a2 := norm_torusJacobiSum_sub_lt_one h1 h5 h6 h9 j hpar hs' hN hQn hQ1 hCP' 1 (-1)
  rw [h8 N P Q g _ hs hg, h8 N P Q g _ hs hg] at a2
  have one0 : (1 : ZMod N) ≠ 0 := by
    have : Fact (1 < N) := ⟨by omega⟩
    exact one_ne_zero
  have n1 := h7 N n u P Q 1 hpar hq hs one0
  have n2 := h7 N n u P Q (-1) hpar hq hs (neg_ne_zero.2 one0)
  have inA1 : MemPowersMod N n u 1 := ⟨0, hpar.np.pos, (pow_zero _).symm⟩
  rw [if_pos inA1] at n1
  rw [if_neg hpar.neg] at n2
  have hb : ∀ b, ‖j (TorusJacobiSum₃ N P Q b)‖ ≤ 1 := fun b => by
    obtain ⟨z, hz⟩ := (h9 N n u P Q hpar hs).2.1 b
    rw [hz]; exact norm_map_integer_le_one j z
  have key : ‖j (TorusJacobiSum₃ N P Q (bj N n u 1) * TorusJacobiSum₃ N P Q (-bj N n u 1)) -
      j (TorusJacobiSum₃ N P Q (bj N n u (-1)) * TorusJacobiSum₃ N P Q (-bj N n u (-1)))‖ < 1 := by
    rw [map_mul, map_mul]
    have e : ∀ a b c d : Ql p, a * b - c * d = a * (b - d) + d * (a - c) := fun a b c d => by ring
    rw [e]
    refine (IsUltrametricDist.norm_add_le_max _ _).trans_lt (max_lt ?_ ?_)
    · rw [norm_mul]; exact (mul_le_of_le_one_left (norm_nonneg _) (hb _)).trans_lt a2
    · rw [norm_mul]; exact (mul_le_of_le_one_left (norm_nonneg _) (hb _)).trans_lt a1
  have e : ((Q : Qb) - 1) ^ 2 * (Q : Qb) ^ (N - 2) - ((Q : Qb) - 1) ^ 2 * (Q : Qb) ^ (N - 3) =
      ((Q : Qb) - 1) ^ 3 * (Q : Qb) ^ (N - 3) := by
    have t : N - 2 = N - 3 + 1 := by omega
    rw [t, pow_succ]; ring
  rw [n1, n2, ← map_sub, e, map_mul, map_pow, map_pow, map_sub, map_natCast, map_one, norm_mul, norm_pow,
    norm_pow, hQ1, hQn] at key
  simp at key

end DeRhamReciprocity.MonodromyResidualImage.JacobiSumTraceEstimate
end
end
section

open scoped Matrix Pointwise Classical
open CharactersWithLocalConditions AutomorphyLiftingStatement LocalLiftingRing IsLocalRing NumberField Polynomial

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
open PolarisedDeformation hiding IsAttachedIntegerExponent hp hf Rg Known Out Res HasCongruentHeckePolynomials
open DworkFamily DworkFamily.F DworkFamily.R DworkFamily.M

def Cong (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (B : Finset ℕ) : Prop :=
  ∀ P : Ideal Zb, P.IsMaximal → AutomorphyLiftingStatement.Off B P → (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P).Prime →
    ∀ c τ : Zb ⧸ P, c ∈ FQx P (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P) → c ^ ((GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P - 1) / N) ≠ 1 →
      τ ^ GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P = τ →
        rs p (j (cnt N n u P c τ (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P))) = rs p (j (cnt N n u P c 0 (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P)))

def GoodFibreCountsIntegral (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (B : Finset ℕ) : Prop :=
  ∀ P : Ideal Zb, P.IsMaximal → AutomorphyLiftingStatement.Off B P → (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P).Prime →
    ∀ c τ : Zb ⧸ P, c ∈ FQx P (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P) → c ^ ((GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P - 1) / N) ≠ 1 →
      τ ^ GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P = τ → j (cnt N n u P c τ (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P)) ∈ Ol p

def IsAdmissibleShift₂ (N n u : ℕ) (j : ZMod N) : Prop := j ≠ 0 ∧ ¬ MemPowersMod N n u (-j)
def shiftedLabels (N n u : ℕ) (j : ZMod N) : Fin (N - 1) → ZMod N :=
  fun i => lab N n u (-j + 1 + (i.val : ZMod N)) + j
def Adm {N s : ℕ} (a : Fin s → ZMod N) : Prop := (∀ i, a i ≠ 0) ∧ ∑ i, a i = 0
def wt (N s : ℕ) (a : Fin s → ZMod N) (t : ZMod N) : ℕ := (∑ i, (t * a i).val) / N
def phi (N e s : ℕ) (a : Fin s → ZMod N) : ZMod e :=
  ∑ t ∈ (Finset.range N).filter (fun t => Nat.Coprime t N), (wt N s a (t : ZMod N) : ZMod e) * (t : ZMod e)⁻¹

def TwV : Prop := ∀ N n u : ℕ, IsDworkParameterAnyRank N n u → ∀ j : ZMod N, IsAdmissibleShift₂ N n u j → Adm (shiftedLabels N n u j)

def TwTor : Prop := ∀ (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (J : Jac p j) (B : Finset ℕ), IsDworkParameterAnyRank N n u →
  ¬ p ∣ N → Cong N n u p j B → GoodFibreCountsIntegral N n u p j B → ∀ P : Ideal Zb, P.IsMaximal → AutomorphyLiftingStatement.Off B P → (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P).Prime →
    (p : Zb) ∉ P → (N : Zb) ∉ P → ∀ j₁ j₂ : ZMod N, IsAdmissibleShift₂ N n u j₁ → IsAdmissibleShift₂ N n u j₂ →
      rs p (j (fermatJacobiTwistedCount N (N - 1) (shiftedLabels N n u j₁) P (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P))) =
        rs p (j (fermatJacobiTwistedCount N (N - 1) (shiftedLabels N n u j₂) P (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P)))

def TwGal : Prop := ∀ (p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (J : Jac p j) (N s : ℕ) (a a' : Fin s → ZMod N)
  (B : Finset ℕ), 0 < N → ¬ p ∣ N → 2 ≤ s → Adm a → Adm a' →
  (∀ P : Ideal Zb, P.IsMaximal → AutomorphyLiftingStatement.Off B P → (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P).Prime → (p : Zb) ∉ P → (N : Zb) ∉ P →
    rs p (j (fermatJacobiTwistedCount N s a P (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P))) = rs p (j (fermatJacobiTwistedCount N s a' P (GaloisComparison.qq (AutomorphyLiftingStatement.cyc N) P)))) →
  ∀ g ∈ Gal (AutomorphyLiftingStatement.cyc N), residue (Ol p) (J.th N s a g : Ol p) = residue (Ol p) (J.th N s a' g : Ol p)

def HeckeCharacterCongruentPhi : Prop := ∀ (p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (J : Jac p j) (N s e : ℕ) (a a' : Fin s → ZMod N),
  0 < N → ¬ p ∣ N → 2 ≤ s → Adm a → Adm a' → e.Prime → e ∣ N → e ≠ 2 →
  (∀ g ∈ Gal (AutomorphyLiftingStatement.cyc N), residue (Ol p) (J.th N s a g : Ol p) = residue (Ol p) (J.th N s a' g : Ol p)) →
  phi N e s a = phi N e s a'

def PhiNonconstantOnShifts : Prop := ∀ N n u : ℕ, IsDworkParameterAnyRank N n u → Squarefree N → ¬ N.Prime → (∀ e : ℕ, e.Prime → e ∣ N → n + 2 < e) →
  ∃ (e : ℕ) (j₁ j₂ : ZMod N), e.Prime ∧ e ∣ N ∧ e ≠ 2 ∧ IsAdmissibleShift₂ N n u j₁ ∧ IsAdmissibleShift₂ N n u j₂ ∧
    phi N e (N - 1) (shiftedLabels N n u j₁) ≠ phi N e (N - 1) (shiftedLabels N n u j₂)

def TrTwoL : Prop := ∀ (N n u : ℕ) [Fact (2 : ℕ).Prime] (j : Qb →+* Ql 2) (J : Jac 2 j) (B : Finset ℕ),
  IsDworkParameterAnyRank N n u → Squarefree N → ¬ N.Prime → (∀ e : ℕ, e.Prime → e ∣ N → n + 2 < e) → Cong N n u 2 j B → GoodFibreCountsIntegral N n u 2 j B → False

theorem traceTwo_of_hecke_characters (hv : TwV) (ht : TwTor) (hg : TwGal) (hh : HeckeCharacterCongruentPhi) (ha : PhiNonconstantOnShifts) : TrTwoL := by
  intro N n u _ j J B hpar hsq hnp norms_le_uniformBound hc hci
  obtain ⟨e, j₁, j₂, he, heN, he2, hv₁, hv₂, hne⟩ := ha N n u hpar hsq hnp norms_le_uniformBound
  have h2N : ¬ 2 ∣ N := fun h => (Nat.not_even_iff_odd.mpr hpar.odd) (even_iff_two_dvd.mpr h)
  have hN : 0 < N := by have := hpar.three; omega
  have hs : 2 ≤ N - 1 := by have := hpar.three; omega
  have hcg := hg 2 j J N (N - 1) (shiftedLabels N n u j₁) (shiftedLabels N n u j₂) B hN h2N hs (hv N n u hpar j₁ hv₁)
    (hv N n u hpar j₂ hv₂) (fun P hP hoff hq h2 hNP => ht N n u 2 j J B hpar h2N hc hci P hP hoff hq h2 hNP j₁ j₂ hv₁ hv₂)
  exact hne (hh 2 j J N (N - 1) e (shiftedLabels N n u j₁) (shiftedLabels N n u j₂) hN h2N hs (hv N n u hpar j₁ hv₁)
    (hv N n u hpar j₂ hv₂) he heN he2 hcg)

end DeRhamReciprocity.MonodromyResidualImage.TwistingGaloisCharacter
end
end
section

open scoped Matrix Pointwise Classical
open CharactersWithLocalConditions AutomorphyLiftingStatement LocalLiftingRing IsLocalRing NumberField Polynomial

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage
open DworkFamily

namespace AdjointIrreducibility
variable {n : ℕ}
def AdSt {K : Type} [Field K] (P : Set (Matrix (Fin n) (Fin n) K)) (W : Submodule K (Matrix (Fin n) (Fin n) K)) :
    Prop := ∀ A ∈ P, ∀ X ∈ W, A * X * A⁻¹ ∈ W
def AdIrrM {K : Type} [Field K] (P : Set (Matrix (Fin n) (Fin n) K)) : Prop :=
  ∀ W : Submodule K (Matrix (Fin n) (Fin n) K), (∀ X ∈ W, X.trace = 0) → AdSt P W →
    W = ⊥ ∨ ∀ X, X.trace = 0 → X ∈ W
end AdjointIrreducibility
open AdjointIrreducibility

def AdjointSLAbsolutelyIrreducible : Prop := ∀ (p n f : ℕ) [Fact p.Prime] (P : Set (Matrix (Fin n) (Fin n) (kl p))) (Y : GL (Fin n) (kl p)),
  2 ≤ n → ¬ p ∣ n → 4 ≤ p ^ f →
  (∀ A : GL (Fin n) (kl p), C.Fix (p ^ f) A.val → A.val.det = 1 → ∃ B ∈ P,
    C.inn B = C.inn (Y.val * A.val * Y⁻¹.val)) → AdIrrM P

def AdjointIrreducibleLifts : Prop := ∀ (p n : ℕ) [Fact p.Prime] (P : Set (GL (Fin n) (Ol p))),
  AdIrrM ((fun X => (rd X).val) '' P) → AdIrrM ((fun X => (gn X).val) '' P)

def AdjointIrreducibleOfUnipotent : Prop := ∀ (K : Type) [Field K] [CharZero K] (n : ℕ) (Γ : Type) [Group Γ] (σ : Γ →* GL (Fin n) K)
  (Γ' : Subgroup Γ) (γ : Γ), Γ'.Normal → Γ'.FiniteIndex → σ γ ≠ 1 → ((σ γ).val - 1) ^ 2 = 0 →
  AdIrrM (Set.range fun g => (σ g).val) → AdIrrM ((fun g => (σ g).val) '' (Γ' : Set Γ))

def AdjointBurnside : Prop := ∀ (K : Type) [Field K] [IsAlgClosed K] (n : ℕ) (Γ : Type) [Group Γ] (σ : Γ →* GL (Fin n) K)
  (H : Subgroup Γ), AdIrrM ((fun g => (σ g).val) '' (H : Set Γ)) → ∃ T : Finset Γ, (∀ t ∈ T, t ∈ H) ∧
    ∀ L : Matrix (Fin n) (Fin n) K →ₗ[K] Matrix (Fin n) (Fin n) K, (∀ X, X.trace = 0 → (L X).trace = 0) →
      ∃ c : Γ → K, ∀ X, X.trace = 0 → L X = ∑ t ∈ T, c t • ((σ t).val * X * (σ t).val⁻¹)

def SpanningOpenCondition : Prop := ∀ (p n : ℕ) [Fact p.Prime] (Γ : Type) (ρ : Γ → GL (Fin n) (Ol p)) (T : Finset Γ),
  (∀ L : Matrix (Fin n) (Fin n) (Ql p) →ₗ[Ql p] Matrix (Fin n) (Fin n) (Ql p),
    (∀ X, X.trace = 0 → (L X).trace = 0) → ∃ c : Γ → Ql p, ∀ X, X.trace = 0 →
      L X = ∑ t ∈ T, c t • ((gn (ρ t)).val * X * (gn (ρ t)).val⁻¹)) →
  ∃ k : ℕ, ∀ (S : Subgroup G) (r : Rep n (Ol p)) (X : GL (Fin n) (Ol p)),
    IsHom S r → (∀ t ∈ T, ∃ s ∈ S, ∀ a b, (p : Ol p) ^ k ∣ (X * r s * X⁻¹).val a b - (ρ t).val a b) →
      AdIrr S (gen r)

end DeRhamReciprocity.MonodromyResidualImage
end
end
section

open scoped Matrix Pointwise Classical
open CharactersWithLocalConditions AutomorphyLiftingStatement LocalLiftingRing IsLocalRing NumberField Polynomial

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage
open DworkFamily
namespace FiniteAdjointWitness
open AdjointIrreducibility

theorem adjointIrreducibleFiniteWitness_of (hS : AdjointSLAbsolutelyIrreducible) (hL : AdjointIrreducibleLifts) (hU : AdjointIrreducibleOfUnipotent) (hB : AdjointBurnside) (hA : SpanningOpenCondition) : AdjointIrreducibleFiniteWitness := by
  intro p n f _ Γ _ ρ Γ' Y γ h2 hpn hq hN hFI hsurj hγ hnil
  have h1 : AdIrrM ((fun X => (rd X).val) '' Set.range ρ) :=
    hS p n f _ Y h2 hpn hq fun A hA hd => by
      obtain ⟨g, e⟩ := hsurj A hA hd
      exact ⟨_, ⟨ρ g, ⟨g, rfl⟩, rfl⟩, e⟩
  have h2' := hL p n _ h1
  let σ : Γ →* GL (Fin n) (Ql p) := (Matrix.GeneralLinearGroup.map (algebraMap (Ol p) (Ql p))).comp ρ
  have h3 : AdIrrM (Set.range fun g => (σ g).val) := by
    have e : (Set.range fun g => (σ g).val) = (fun X => (gn X).val) '' Set.range ρ := by
      ext M
      constructor
      · rintro ⟨g, rfl⟩; exact ⟨ρ g, ⟨g, rfl⟩, rfl⟩
      · rintro ⟨_, ⟨g, rfl⟩, rfl⟩; exact ⟨g, rfl⟩
    rw [e]; exact h2'
  have finj : Function.Injective (algebraMap (Ol p) (Ql p)) := Subtype.val_injective
  have hσγ : σ γ ≠ 1 := fun h => hγ (Units.ext (Matrix.map_injective finj (by
      have := congrArg Units.val h
      show (ρ γ).val.map _ = (1 : Matrix (Fin n) (Fin n) (Ol p)).map _
      rw [Matrix.map_one _ (map_zero _) (map_one _)]
      simpa [σ] using this)))
  have h4 := hU (Ql p) n Γ σ Γ' γ hN hFI hσγ hnil h3
  obtain ⟨T, hT, hsp⟩ := hB (Ql p) n Γ σ Γ' h4
  obtain ⟨k, hk⟩ := hA p n Γ ρ T (fun L hL' => hsp L hL')
  exact ⟨k, T, hT, hk⟩

end FiniteAdjointWitness
end DeRhamReciprocity.MonodromyResidualImage
end
end
section

open scoped Matrix Pointwise Classical
open CharactersWithLocalConditions AutomorphyLiftingStatement LocalLiftingRing PolarisedDeformation DworkFamily DworkFamily.F DworkFamily.R

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage
namespace PolarisedTargetForm

section lin
variable {n : ℕ} {K : Type} [Field K]

def inverseTransposeHom₂ : GL (Fin n) K →* GL (Fin n) K :=
  MonoidHom.mk' (fun A => ⟨A⁻¹.valᵀ, A.valᵀ, by rw [← Matrix.transpose_mul, ← Units.val_mul]; simp,
    by rw [← Matrix.transpose_mul, ← Units.val_mul]; simp⟩) (fun A B => by
    apply Units.ext
    show (A * B)⁻¹.valᵀ = A⁻¹.valᵀ * B⁻¹.valᵀ
    rw [mul_inv_rev, Units.val_mul, Matrix.transpose_mul])

lemma tIv_val (A : GL (Fin n) K) : (inverseTransposeHom₂ A).val = A⁻¹.valᵀ := rfl

lemma inner_action_mul (A B : GL (Fin n) K) (M : Matrix (Fin n) (Fin n) K) :
    C.inn (A * B).val M = C.inn A.val (C.inn B.val M) := by
  simp only [C.inn, ← Matrix.coe_units_inv]
  simp only [mul_inv_rev, Units.val_mul, Matrix.mul_assoc]

lemma out_mul (A J : GL (Fin n) K) (M : Matrix (Fin n) (Fin n) K) :
    C.out (A * J).val M = C.inn A.val (C.out J.val M) := by
  simp only [C.inn, C.out, ← Matrix.coe_units_inv]
  simp only [mul_inv_rev, Units.val_mul, Matrix.mul_assoc,
    Matrix.mul_neg, Matrix.neg_mul]

lemma out_tIv (J B : GL (Fin n) K) (M : Matrix (Fin n) (Fin n) K) :
    C.out (J * inverseTransposeHom₂ B).val M = C.out J.val (C.inn B.val M) := by
  simp only [C.inn, C.out, ← Matrix.coe_units_inv]
  simp only [mul_inv_rev, ← map_inv, Units.val_mul, tIv_val,
    inv_inv, Matrix.transpose_mul, Matrix.mul_assoc]

lemma out_out (J₁ J₂ : GL (Fin n) K) (M : Matrix (Fin n) (Fin n) K) :
    C.out J₁.val (C.out J₂.val M) = C.inn (J₁ * inverseTransposeHom₂ J₂).val M := by
  simp only [C.inn, C.out, ← Matrix.coe_units_inv]
  simp only [mul_inv_rev, ← map_inv, Units.val_mul, tIv_val,
    inv_inv, Matrix.transpose_mul, Matrix.transpose_neg, Matrix.transpose_transpose, Matrix.mul_assoc,
    Matrix.mul_neg, Matrix.neg_mul, neg_neg]

lemma innerConj_one (M : Matrix (Fin n) (Fin n) K) : C.inn (1 : GL (Fin n) K).val M = M := by
  simp [C.inn]

lemma tIv_sym (J : GL (Fin n) K) (h : J.valᵀ = J.val) : inverseTransposeHom₂ J = J⁻¹ := by
  refine eq_inv_of_mul_eq_one_left (Units.ext ?_)
  rw [Units.val_mul, tIv_val, Units.val_one, ← h, ← Matrix.transpose_mul, ← Units.val_mul,
    mul_inv_cancel, Units.val_one, Matrix.transpose_one]

end lin

section grp
variable {n : ℕ} {K : Type} [Field K] (L F : Fld) (ρ : G → GL (Fin n) K) (c₀ : G) (J₀ : GL (Fin n) K)

def formAtElement (τ : G) : GL (Fin n) K := if τ ∈ Gal L then 1 else ρ (τ * c₀⁻¹) * J₀

def twistedAdjointAction (τ : G) (M : Matrix (Fin n) (Fin n) K) : Matrix (Fin n) (Fin n) K :=
  if τ ∈ Gal L then C.inn (ρ τ).val M else C.out (ρ (τ * c₀⁻¹) * J₀).val M

structure Hyps : Prop where
  hom : IsHom (Gal L) ρ
  le : Gal L ≤ Gal F
  two : ∀ g ∈ Gal F, ∀ h ∈ Gal F, g ∉ Gal L → h ∉ Gal L → g * h ∈ Gal L
  cF : c₀ ∈ Gal F
  cL : c₀ ∉ Gal L
  csq : c₀ * c₀ = 1
  pol : ∀ g ∈ Gal L, ρ (c₀ * g * c₀⁻¹) = J₀ * inverseTransposeHom₂ (ρ g) * J₀⁻¹
  sym : inverseTransposeHom₂ J₀ = J₀⁻¹

variable {L F ρ c₀ J₀}

lemma rho_one (hy : Hyps L F ρ c₀ J₀) : ρ 1 = 1 := by
  have := hy.hom 1 (one_mem _) 1 (one_mem _)
  rw [mul_one] at this
  exact left_eq_mul.mp this

lemma rho_inv (hy : Hyps L F ρ c₀ J₀) {x : G} (hx : x ∈ Gal L) : ρ x⁻¹ = (ρ x)⁻¹ := by
  refine eq_inv_of_mul_eq_one_left ?_
  rw [← hy.hom _ (inv_mem hx) _ hx, inv_mul_cancel, rho_one hy]

lemma mul_inv_mem_gal_of_not_mem (hy : Hyps L F ρ c₀ J₀) {a : G} (ha : a ∈ Gal F) (hA : a ∉ Gal L) : a * c₀⁻¹ ∈ Gal L :=
  hy.two a ha _ (inv_mem hy.cF) hA fun h => hy.cL (by simpa using inv_mem h)

lemma cjL (hy : Hyps L F ρ c₀ J₀) {g : G} (hg : g ∈ Gal L) : c₀ * g * c₀⁻¹ ∈ Gal L := by
  have h1 : c₀ * g ∉ Gal L := fun h => hy.cL (by simpa using mul_mem h (inv_mem hg))
  exact mul_inv_mem_gal_of_not_mem hy (mul_mem hy.cF (hy.le hg)) h1

theorem twistedAdjointAction_mul (hy : Hyps L F ρ c₀ J₀) {a b : G} (ha : a ∈ Gal F) (hb : b ∈ Gal F) :
    twistedAdjointAction L ρ c₀ J₀ (a * b) = twistedAdjointAction L ρ c₀ J₀ a ∘ twistedAdjointAction L ρ c₀ J₀ b := by
  funext M
  simp only [Function.comp_apply, twistedAdjointAction]
  by_cases hA : a ∈ Gal L <;> by_cases hB : b ∈ Gal L
  · rw [if_pos (mul_mem hA hB), if_pos hA, if_pos hB, hy.hom a hA b hB, inner_action_mul]
  · have hab : a * b ∉ Gal L := fun h => hB (by simpa using mul_mem (inv_mem hA) h)
    rw [if_neg hab, if_pos hA, if_neg hB, mul_assoc a b, hy.hom a hA _ (mul_inv_mem_gal_of_not_mem hy hb hB),
      mul_assoc (ρ a), out_mul]
  · have hab : a * b ∉ Gal L := fun h => hA (by simpa using mul_mem h (inv_mem hB))
    have e : a * b * c₀⁻¹ = (a * c₀⁻¹) * (c₀ * b * c₀⁻¹) := by group
    rw [if_neg hab, if_neg hA, if_pos hB, e, hy.hom _ (mul_inv_mem_gal_of_not_mem hy ha hA) _ (cjL hy hB), hy.pol b hB,
      show ρ (a * c₀⁻¹) * (J₀ * inverseTransposeHom₂ (ρ b) * J₀⁻¹) * J₀ = ρ (a * c₀⁻¹) * J₀ * inverseTransposeHom₂ (ρ b) by group, out_tIv]
  · have hab : a * b ∈ Gal L := hy.two a ha b hb hA hB
    have hb' := mul_inv_mem_gal_of_not_mem hy hb hB
    have e : (a * c₀⁻¹) * (c₀ * (b * c₀⁻¹) * c₀⁻¹) = a * b * (c₀ * c₀)⁻¹ := by group
    rw [hy.csq, inv_one, mul_one] at e
    rw [if_pos hab, if_neg hA, if_neg hB, out_out, ← e, hy.hom _ (mul_inv_mem_gal_of_not_mem hy ha hA) _ (cjL hy hb'),
      hy.pol _ hb', map_mul, hy.sym]
    simp only [mul_assoc]

lemma transpose_rho_mul_J_eq_of_involution (hy : Hyps L F ρ c₀ J₀) (hJ : J₀.valᵀ = J₀.val) {c : G} (hcF : c ∈ Gal F) (hcL : c ∉ Gal L)
    (hcc : c * c = 1) : (ρ (c * c₀⁻¹) * J₀).valᵀ = (ρ (c * c₀⁻¹) * J₀).val := by
  have hx := mul_inv_mem_gal_of_not_mem hy hcF hcL
  have e : c₀ * (c * c₀⁻¹)⁻¹ * c₀⁻¹ = (c₀ * c₀) * (c * c)⁻¹ * (c * c₀⁻¹) := by group
  rw [hy.csq, hcc, inv_one, one_mul, one_mul] at e
  have E := hy.pol _ (inv_mem hx)
  rw [e, rho_inv hy hx] at E
  have EV := congrArg Units.val E
  rw [Units.val_mul, Units.val_mul, tIv_val, inv_inv] at EV
  rw [Units.val_mul, Matrix.transpose_mul, hJ]
  conv_rhs => rw [EV]
  rw [Matrix.mul_assoc _ J₀⁻¹.val, ← Units.val_mul, inv_mul_cancel, Units.val_one, Matrix.mul_one]

end grp

end PolarisedTargetForm
end DeRhamReciprocity.MonodromyResidualImage
end
end
section

open scoped Matrix Pointwise Classical
open CharactersWithLocalConditions AutomorphyLiftingStatement LocalLiftingRing PolarisedDeformation DworkFamily DworkFamily.F DworkFamily.R
open DeRhamReciprocity.MonodromyResidualImage.PolarisedTargetForm

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage
namespace PolarisedTargetRepresentation

variable {n : ℕ} {K : Type} [Field K]

theorem exists_pullback_PR {L : Fld} (S : Sg (kp L)) (ρ : G → GL (Fin n) K) (lam : G →* Kˣ) (c₀ : G) (J₀ : GL (Fin n) K)
    (hy : Hyps L (kp L) ρ c₀ J₀) (hlam : ∀ g ∈ Gal L, lam g = 1) :
    ∃ B : PolarisedRepWithAdjoint S L n K, (∀ h, B.ρ h = ρ (S.σ h)) ∧ (∀ h, B.lam h = lam (S.σ h)) ∧
      ∀ h, B.J h = formAtElement L ρ c₀ J₀ (S.σ h) := by
  let f : FunctionFieldGaloisGroup (kp L) → Matrix (Fin n) (Fin n) K → Matrix (Fin n) (Fin n) K := fun h => twistedAdjointAction L ρ c₀ J₀ (S.σ h)
  have hf : ∀ a b, f (a * b) = f a ∘ f b := fun a b => by
    simp only [f, map_mul]
    exact twistedAdjointAction_mul hy (S.mem a) (S.mem b)
  have hf1 : f 1 = id := by
    funext M
    simp only [f, map_one, twistedAdjointAction, if_pos (one_mem (Gal L)), rho_one hy, innerConj_one, id]
  have hinv : ∀ h x, f h⁻¹ (f h x) = x := fun h x => by
    have := congrFun (hf h⁻¹ h) x
    rw [inv_mul_cancel, hf1] at this
    exact this.symm
  have hinv' : ∀ h x, f h (f h⁻¹ x) = x := fun h x => by
    have := congrFun (hf h h⁻¹) x
    rw [mul_inv_cancel, hf1] at this
    exact this.symm
  let Ad : FunctionFieldGaloisGroup (kp L) →* Equiv.Perm (Matrix (Fin n) (Fin n) K) :=
    { toFun := fun h => ⟨f h, f h⁻¹, hinv h, hinv' h⟩
      map_one' := Equiv.ext (fun x => congrFun hf1 x)
      map_mul' := fun a b => Equiv.ext (fun x => congrFun (hf a b) x) }
  refine ⟨⟨fun h => ρ (S.σ h), fun h => lam (S.σ h), fun h => formAtElement L ρ c₀ J₀ (S.σ h), Ad,
    fun a b ha hb => ?_, fun a b _ _ => ?_, fun s g _ => ?_, fun s g hs hg => ?_, fun h hh => ?_,
    fun h hh => ?_⟩, fun _ => rfl, fun _ => rfl, fun _ => rfl⟩
  · simp only [map_mul]; exact hy.hom _ ha _ hb
  · simp only [map_mul]
  · simp only [map_mul, map_inv]
    rw [mul_comm (lam (S.σ s)), mul_assoc, mul_inv_cancel, mul_one]
  · show (ρ (S.σ (s * g * s⁻¹))).val = (lam (S.σ g) : K) •
      ((formAtElement L ρ c₀ J₀ (S.σ s)).val * (ρ (S.σ g))⁻¹.valᵀ * (formAtElement L ρ c₀ J₀ (S.σ s))⁻¹.val)
    rw [hlam _ hg, Units.val_one, one_smul, formAtElement, if_neg hs]
    simp only [map_mul, map_inv]
    have hx := mul_inv_mem_gal_of_not_mem hy (S.mem s) hs
    have hyL := cjL hy hg
    have key : ρ (S.σ s * S.σ g * (S.σ s)⁻¹) =
        (ρ (S.σ s * c₀⁻¹) * J₀) * inverseTransposeHom₂ (ρ (S.σ g)) * (ρ (S.σ s * c₀⁻¹) * J₀)⁻¹ := by
      rw [show S.σ s * S.σ g * (S.σ s)⁻¹ = (S.σ s * c₀⁻¹) * (c₀ * S.σ g * c₀⁻¹) * (S.σ s * c₀⁻¹)⁻¹ by group,
        hy.hom _ (mul_mem hx hyL) _ (inv_mem hx), hy.hom _ hx _ hyL, rho_inv hy hx, hy.pol _ hg]
      group
    rw [key, Units.val_mul, Units.val_mul, tIv_val]
  · show twistedAdjointAction L ρ c₀ J₀ (S.σ h) = _
    funext M
    simp only [twistedAdjointAction, if_pos hh]
  · show twistedAdjointAction L ρ c₀ J₀ (S.σ h) = _
    funext M
    simp only [twistedAdjointAction, formAtElement, if_neg hh]

theorem tgt : PolarisedTargetOverFunctionField := by
  intro N n p q _ L M S om ρ c₀ J₀ _ hfd hmu hM ho hc tg
  have cm := hfd.1
  have hy : Hyps L (kp L) ρ c₀ J₀ :=
    { hom := tg.hom, le := IntermediateField.fixingSubgroup_antitone cm.le, two := cm.two,
      cF := PolarisedDeformation.hf.tr_conj cm.tr hc, cL := cm.cx c₀ hc, csq := PolarisedDeformation.hf.conj_sq hc,
      pol := fun g hg => Units.ext (by rw [Units.val_mul, Units.val_mul, tIv_val]; exact tg.pol g hg),
      sym := tIv_sym J₀ tg.sym }
  have hlam : ∀ g ∈ Gal L, om g = 1 := fun g hg => by
    have h1 : ActsOnRootsOfUnityByPow p g 1 := fun z hz => by
      have hz' : z ∈ L := hmu z (by rw [pow_mul', hz, one_pow])
      rw [ZMod.val_one, pow_one]
      exact (IntermediateField.mem_fixingSubgroup_iff _ _).1 hg z hz'
    have := ho.2 g 1 h1
    rw [ZMod.val_one, Nat.cast_one, one_pow, mul_one] at this
    exact Units.val_eq_one.1 this
  obtain ⟨B, hB1, hB2, hB3⟩ := exists_pullback_PR S ρ om c₀ J₀ hy hlam
  refine ⟨B, ⟨fun h _ => hB1 h, fun h _ => hB2 h, tg.hom, ⟨M, hM, fun g hg hgM => tg.ker g hg hgM⟩⟩,
    fun h hh => by rw [hB3, formAtElement, if_neg hh], fun h hh => ?_⟩
  have hcL : S.σ h ∉ Gal L := cm.cx _ hh
  rw [hB3, formAtElement, if_neg hcL]
  exact transpose_rho_mul_J_eq_of_involution hy tg.sym (S.mem h) hcL (PolarisedDeformation.hf.conj_sq hh)

end PolarisedTargetRepresentation
end DeRhamReciprocity.MonodromyResidualImage
end
end
section

open scoped Matrix Pointwise Classical
open CharactersWithLocalConditions AutomorphyLiftingStatement LocalLiftingRing PolarisedDeformation DworkFamily DworkFamily.F DworkFamily.R

noncomputable section
namespace DeRhamReciprocity.MonodromyResidualImage
namespace PolarisationMultiplierSign

def PolarisationMatrixIntegral : Prop := ∀ (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (J : Jac p j) (F : Fam N n u p j J) (O : IntegralFamilyMonodromy F)
  (L : Fld) (c : Qb) (S : Sg (kp L)) (Θ : ConjugationTransport N n u L c S) (h : FunctionFieldGaloisGroup (kp L)), IsDworkParameterAnyRank N n u → ¬ p ∣ N → Fd L →
  K0 N n u ≤ L → c ∈ kp L → c ≠ 0 → IrG F → GreenbergWilesCohomology.Conj (S.σ h) → ∃ J₀ : GL (Fin n) (Ol p),
    ∀ g (σ' : G), ScalesParameterByRootOfUnity N n u g → Over g σ' →
      eps p σ' ^ (N - 2) • (gn (O.ro (Θ.g h * g * (Θ.g h)⁻¹))).val = (gn J₀).val * ((gn (O.ro g))⁻¹.val)ᵀ * (gn J₀)⁻¹.val

def PolarisationMatrixSymmetric : Prop := ∀ (N n u p : ℕ) [Fact p.Prime] (j : Qb →+* Ql p) (J : Jac p j) (F : Fam N n u p j J) (O : IntegralFamilyMonodromy F)
  (L : Fld) (c : Qb) (S : Sg (kp L)) (Θ : ConjugationTransport N n u L c S) (Y : GL (Fin n) (kl p)) (A : PolarisedRepWithAdjoint S L n (kl p))
  (h : FunctionFieldGaloisGroup (kp L)) (J₀ : GL (Fin n) (Ol p)), IsDworkParameterAnyRank N n u → ¬ p ∣ N → Pty p n → Fd L → K0 N n u ≤ L → c ∈ kp L →
  c ≠ 0 → IrG F → (∀ g, A.ρ g = Y⁻¹ * F.rhob (Θ.g g) * Y) → (∀ g, S.σ g = 1 → A.lam g = 1) →
  GreenbergWilesCohomology.Conj (S.σ h) → (A.J h).valᵀ = (A.J h).val → O.ro (Θ.g (h * h)) = 1 →
  (∀ g (σ' : G), ScalesParameterByRootOfUnity N n u g → Over g σ' →
    eps p σ' ^ (N - 2) • (gn (O.ro (Θ.g h * g * (Θ.g h)⁻¹))).val = (gn J₀).val * ((gn (O.ro g))⁻¹.val)ᵀ * (gn J₀)⁻¹.val) →
  (gn J₀).valᵀ = (gn J₀).val

end PolarisationMultiplierSign
end DeRhamReciprocity.MonodromyResidualImage
end
end
