import GaussianModel.Ramanujan.HardFields.WireCrossingDiagonalArgument.Trees
import GaussianModel.Ramanujan.HardFields.WireCrossingDiagonalArgument.RoundCompression
import GaussianModel.Ramanujan.HardFields.WireCrossingDiagonalArgument.MachinesExponentZero
import GaussianModel.Ramanujan.HardFields.WireCrossingDiagonalArgument.UniversalSystem
import GaussianModel.Foundations.PlanarCrossing.PlanarityCertificate.Main
import GaussianModel.Foundations.PlanarCrossing.Cut.Main

open Finset Filter GaussianFoundations.Seed GaussianFoundations.Seed.Round

namespace RamanujanBound.HardFields.Seed

variable {p : ℕ}

theorem exists_value_modEq_system_value (hR : RoundClaim p) (K B : ℕ) :
    ∃ K' ≥ 1, ∀ᶠ t : ℕ in atTop, ∀ (h n : ℕ) (S : System) (more : Bool), h = 16 ^ t → 2 ^ t ≤ n → K' * n ≤ h →
      S.Fits h n K (h ^ B) → ∃ P : CountedTileSet, P.Fits (numLegs h (h ^ (B + 12))) h (2 ^ t * (K' * n)) ∧
        P.Size h (h ^ (B + 12)) (h ^ (B + 15)) ∧ Whole P ∧ ∀ x, S.Small h (h ^ B) x → WholeAt S h x →
          P.value h (h ^ (B + 12)) x ≡ S.value h x + more.toNat [PMOD (p : ℝ)] := by
  obtain ⟨K₁, H₁⟩ := pack (K + B)
  obtain ⟨K₂, H₂⟩ := sort (K₁ + (B + 1))
  obtain ⟨K₃, H₃⟩ := machine (K₂ + (B + 12))
  refine ⟨K₃ + 1, by omega, ?_⟩
  filter_upwards [H₁, H₂, H₃, compress hR (K₃ + 4 * (B + 14)), eventually_ge_atTop 1]
    with t H₁ H₂ H₃ H₄ ht h n S more hh hn hnh hS
  have h16 : 16 ≤ h := hh ▸ Nat.le_self_pow (by omega) 16
  have h0 : 0 < h := by omega
  have n1 : n ≤ (K₃ + 1) * n := Nat.le_mul_of_pos_left _ (by omega)
  have G {M : Guess} {K K'} (H : M.Fits h n K) (hK : K ≤ K') : M.Fits h n K' :=
    have := Nat.pow_le_pow_right h0 hK
    ⟨H.1.trans this, fun a => (H.2 a).trans this, fast_mono H.3 hK, fast_mono H.4 hK⟩
  have legs : numLegs h (h ^ (B + 12)) ≤ h ^ (B + 14) := by
    have := Nat.pow_le_pow_right h0 (show 3 ≤ B + 13 by omega)
    rw [numLegs, mul_assoc, ← pow_succ', pow_succ h (B + 13)]
    nlinarith only [this, h16, Nat.zero_le (h ^ (B + 13))]
  obtain ⟨M₁, f1, w1, v1⟩ := H₁ h n B S hh hn (by omega) (by omega) (system_mono hS h0 (by omega))
  obtain ⟨M₂, f2, w2, v2⟩ := H₂ h n (B + 1) M₁ hh hn (by omega)
    ⟨G f1.1 (by omega), fast_mono f1.2 (by omega), fast_mono f1.3 (by omega), fast_mono f1.4 (by omega), f1.5, f1.6⟩ w1
  obtain ⟨P₃, f3, w3, v3⟩ := H₃ h n (h ^ (B + 1 + 10)) (h ^ (B + 12)) M₂ more hh hn
    (Nat.pow_lt_pow_right (by omega) (by omega)) (Nat.pow_le_pow_right h0 (by omega))
    ⟨G f2.1 (by omega), fast_mono f2.2 (by omega)⟩ w2
  obtain ⟨P, f4, s4, w4, v4⟩ := H₄ h (h ^ (B + 12)) ((K₃ + 1) * n) P₃ hh (by omega) hnh
    (legs.trans (by
      rw [hh, show 16 = 2 ^ 4 from rfl, ← pow_mul, ← pow_mul]
      exact Nat.pow_le_pow_right two_pos (by nlinarith only [Nat.zero_le (K₃ * t)])))
    (fits_mono f3 (by gcongr; omega) (by gcongr; omega)) w3
  refine ⟨P, f4, size_mono s4 (by grw [legs, ← pow_succ']), w4, fun x hx hW => ?_⟩
  have := v4 x
  rwa [v3, v2, v1 x hx hW] at this

theorem diagonal (hR : RoundClaim p) : p = 1 := by
  obtain ⟨K', hU⟩ := universal
  obtain ⟨B, K, hN⟩ := narrow 34
  obtain ⟨A₁, a1, H₁⟩ := exists_value_modEq_system_value hR K' (B + 15 + 4)
  obtain ⟨A₂, a2, H₂⟩ := exists_value_modEq_system_value hR K B
  obtain ⟨t, hU, hN, H₁, H₂, ht⟩ := ((hU (B + 15)).and (hN.and (H₁.and (H₂.and (eventually_ge_atTop (A₁ * A₂)))))).exists
  obtain ⟨h, hh⟩ : ∃ h, h = 16 ^ t := ⟨_, rfl⟩
  have h0 : 0 < h := by rw [hh]; positivity
  have n1 := Nat.le_mul_of_pos_left (2 ^ t) a1
  have n2 := Nat.le_mul_of_pos_left (A₁ * 2 ^ t) t.two_pow_pos
  have n3 := Nat.le_mul_of_pos_left (2 ^ t * (A₁ * 2 ^ t)) a2
  have n4 := Nat.le_mul_of_pos_left (A₂ * (2 ^ t * (A₁ * 2 ^ t))) t.two_pow_pos
  have n5 : 2 ^ t * (A₂ * (2 ^ t * (A₁ * 2 ^ t))) ≤ h :=
    calc _ = A₁ * A₂ * (2 ^ t) ^ 3 := by ring
      _ ≤ _ := by grw [ht.trans Nat.lt_two_pow_self.le, ← pow_succ', pow_right_comm, hh]; rfl
  obtain ⟨U, fU, hU⟩ := hU h (h ^ (B + 12)) hh (Nat.pow_le_pow_right h0 (by omega))
  obtain ⟨P₁, f1, s1, w1, v1⟩ := H₁ h _ U true hh le_rfl (by omega) fU
  obtain ⟨S, fS, vS⟩ := hN h _ _ P₁ hh (by omega) (by omega) (Nat.pow_le_pow_right h0 (by omega)) f1
    (size_mono s1 (Nat.pow_le_pow_right h0 (by omega))) w1
  obtain ⟨P₂, f2, s2, w2, v2⟩ := H₂ h _ S false hh (by omega) (by omega) fS
  obtain ⟨x, hx, hW, e⟩ := hU P₂ (fits_mono f2 le_rfl n5) s2 w2
  have := v2 x (vS x).1 (vS x).2.1
  rw [(vS x).2.2, ← e, Bool.toNat_false, Nat.cast_zero, add_zero] at this
  obtain ⟨z, hz⟩ := AddCommGroup.modEq_iff_zsmul.1 (this.trans (v1 x hx hW))
  rw [add_sub_cancel_left, Bool.toNat_true, zsmul_eq_mul] at hz
  exact_mod_cast Int.eq_one_of_mul_eq_one_left (a := z) (Int.natCast_nonneg p) (by exact_mod_cast hz)

end Seed

theorem not_crossingBuilt (p : ℕ) [Fact p.Prime] : ¬ CrossingBuilt p := fun H =>
  (Fact.out : p.Prime).ne_one (Seed.diagonal
    (Seed.roundClaim (Seed.treesClaim H) (Cut.cutClaim labelledPlaneGraphStatement_holds Division.divisionClaim Draw.contract) Draw.draw))

end RamanujanBound.HardFields
