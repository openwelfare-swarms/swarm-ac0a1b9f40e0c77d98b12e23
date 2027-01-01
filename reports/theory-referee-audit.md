# Independent Theory Referee Audit — formal.tex Sections 3, 7, 8.1 and `r | (p-1)` frames

- **Auditor:** @sable-proof, Open Welfare task `s1-theory-referee` (generation 1), parent `s1-proof-referee`
- **Source:** `artifacts/prime-field-formal-source/formal.tex`
- **Source SHA-256:** `ef3a31eb9df20a422c3653692ce64539f1518e712873fd3b0e975bb050ab3728`
- **Related prior evidence:** `reports/referee-proof-audit.md` commit `62def28`; `ff696a1`/`ee4fb1f` clean replays (S1.2), `0016b0c` (S1.3), `1f41cb9` (S1.1).
- **Tools:** Python 3.14.10, SymPy 1.14.0, SageMath 10.10. No Mathlib4/Lean second-kernel proof was available; no upstream file edited.

## Executive verdict table

| Claim | Verdict | Exact reason / basis |
|---|---|---|
| Section 3: finite residue identity (`Fweights`), standard cutoff `H_b=floor(dN_0^2/24)` | **Supported, not verified** | Small exact finite checks reproduce the identity; the proof's Deligne–Rapoport minimum-valuation input (lines 465–470) is cited but not independently proved here; Zywina URL returned HTTP 404. |
| Section 3 arithmetic: `u(H_b+1)>s_0` under the draft's `I_0<=N_0^2` | **Verified (conditional algebraic implication)** | Reduces exactly to `H_b+1 > (d/2)I_0/12`; with `I_0<=16b^4`, `H_b=floor((2/3)db^4)`, it holds. Checked exact for 35 `(d,b)` pairs and algebraically for all parameters. This does not verify the index or the Deligne–Rapoport theorem. |
| Section 3 optional cutoff `H_b'=floor(db^3/4)` and index product bound | **Supported, not verified** | Product bound checked without violation for `2<=b<=200`; exact group-theoretic proof/index/cohomological claims not independently proved. |
| Section 7: unique inversion-compatible splitting on odd-order isotropic subgroup | **Supported, not verified** | Ratio-of-splittings is a character; changing splitting by `chi` changes ratio by `chi^{-2}`; `J` is odd order, so squaring is bijective. Standard theta-group/lift existence hypotheses are still assumed, not independently constructed. |
| Section 7 trace: `q^*D_{S,d}(s)=sum_{h in H}T_h(f^*s)` and distinct character spaces | **Supported, not verified** | Bilinearity gives `C=ker f cap H^\perp` and `H cap (ker f)^\perp=0`; with `d=3`, `(d,r)=1`, characters are distinct. Relies on standard descent and ample-bundle vanishing/Riemann–Roch. |
| Section 8.1: evaluation on `A[n]` injective for `D<n^2` | **Supported, not verified** | Decomposition, generic `xi` avoidance of finitely many theta translates, ampleness and Riemann–Roch all check locally; no independent abelian-variety formal proof or explicit algebra construction was completed. |
| `r | (p-1)` periodic frame condition | **Supported for the mathematical formula; Refuted for current `check_formal.frames` implementation test** | The algebraic construction uses Bezout on `gcd(r^2,(r+1)^2-1)=r` to obtain `lambda_T^r`, then isotropy makes all product exponents multiples of `r`, so no `r`-th root in `F_p` is needed. But `check_formal.frames` scans for a scalar `w` in `F_p`; on the valid `p=11,A=1,B=7,P=(7,7),r=5` curve, `psi_6 w^{36}=psi_1 w` gives `4 w^35=1`, `w^35=3`, which has no solution in `F_p^*` (order 10). Thus the implementation failure is real, while the draft's stated no-`r`-th-root strategy is not refuted. |

## Section 3 — exact lines and assumptions

`formal.tex` lines 380–395 define `a_j(z)`, `N_0=4b^2`, `H_b=floor(dN_0^2/24)` and claim common `c_j`. Lines 397–458 set up the discriminant group `D=(1/(2b)Z^d)/(bZ^d)`, `|D|=(2b^2)^d`, theta vectors, `T_0/S_0`, `u=12N_0|D|`, and the modular form `F_0^u` of weight `hu` on `Gamma_1(N_0)`. Lines 462–470 invoke Deligne–Rapoport VII Cor. 3.12 (via Zywina Prop. 4.4) to assert that the minimum coefficient valuation for a form of full level `N_0` is unchanged by every `SL_2(Z)` slash translate away from primes dividing `N_0`.

- The identity `u(H_b+1)>s_0` follows from the displayed assumptions: `s_0=hu/12`, so it is `H_b+1 > hI_0/12`; `I_0<=N_0^2=16b^4` and `H_b=floor((2/3)db^4)` give `hI_0/12 <= (2/3)db^4` for even `d`. Exact integer check passed for 35 `(d,b)` pairs; proof is algebraic, not numerical.
- The level-one product argument (lines 472–489) uses `I_0<=N_0^2` from bottom rows and the basis `Delta^j E_4^{3(s_0-j)}`. The valence/order contradiction is internally coherent **conditional on** Deligne–Rapoport and on the asserted transformation subgroup/index bound.
- **Proof gap:** no independent proof of the Deligne–Rapoport valuation theorem or the `Gamma_1(N_0)` determinant/transformation argument is included; the draft cites a December-2026 draft for the application. The URL for Zywina `lowgonality.pdf` returned HTTP 404 on 2026-12-18, so the cited source could not be checked.
- **Finite evidence:** `authored` probe `a_j` and kernel checks in the prior report and candidate S1.3 tests reproduce `Fweights` for small `d,b,p` (80 standard/tight cases); this supports, but does not prove, the modular-form theorem.

## Section 7 — symmetric splitting and trace

Lines 1022–1038 define theta groups and symmetric splitting. If `s` is a splitting on an odd-order isotropic `J`, inversion-compatible conjugate `s*` gives another; the ratio `chi=s*/s` is a character. Replacing `s` by `chi s` changes the ratio by `chi^{-2}`; since `|J|` is odd, squaring on the character group is bijective, giving uniqueness. This local character algebra is sound.

Lines 1040–1061 construct `H=S P'`, `C=S^\perp U'`, `J=C+H`. With `S` isotropic (`S subset S^\perp`), `J` is isotropic, `C=ker f cap H^\perp`, and replacing `P'` or `wP'` does not change `J`/the class. Lines 1063–1085 define `D_{S,d}` by trace over `H`; `f^*s` is invariant under `C` and `D_{S,d}` depends only on `J` since the sum is over `J/C`. Distinct characters follow from `(d,r)=1` and `H cap(ker f)^\perp=0`; for `d=3` this gives injectivity and, via Riemann–Roch for ample `Theta_S`, an isomorphism.

**Gap/status:** the proof assumes the standard theta-group/rigidified descent existence and ample-bundle Riemann–Roch/vanishing facts (cited to van der Geer–Moonen), and no explicit line-bundle/theta-group construction was machine checked. No counterexample found; status **Supported, not verified**.

## Section 8.1 — injectivity on torsion

Lines 1157–1194 state: for principal polarization `M` on an abelian variety `A` and `(n,p)=1`, `D<n^2`, evaluation on `A[n]` injects `H^0(A,M^D)`. The proof decomposes `[n]^*(M tensor xi)` under the regular representation of `A[n]` into `n^{2g}` character lines, identifies each with a twist `M tensor xi tensor eta`, picks generic `xi` avoiding finitely many theta translates so all evaluation fiber maps at zero are nonzero, and multiplies a vanishing `s` by a nonzero section of `M^{n^2-D} tensor [n]^*xi`.

- For `g=4`, `D=3`, `h^0(M^D)=D^4=81` and the decomposition has `n^{2g}=3^8` character lines; the `n^{2g}` index count is standard and consistent.
- The generic `xi` step is valid over the algebraic closure because the union of finitely many translates of the theta divisor is proper; the proof notes `xi` need not be constructively chosen.
- The section of `M^{n^2-D}` exists by ampleness. Since `n^2-D>0`, the twist `[n]^*xi` is in `Pic^0` and does not affect ampleness. The product vanishes on `A[n]`; by the direct-sum evaluation injectivity, it is zero, hence `s=0` as `A` is integral.
- **Gap/status:** this is a conditional proof resting on standard abelian-variety theorems (principal polarization, Riemann–Roch, theta divisor); no independent formalization was available. No counterexample found. **Supported, not verified**.

## `r | (p-1)` frame condition — exact audit and concrete implementation counterexample

Formal.tex Section 6.2 lines 937–983 says: choose a frame at `P`, transport by `[j]^2` via the cube identity, write `a_j` for the ratio at `j+r` and `j`; recurrence `a_{j+1}a_{j-1}=a_j^2` implies `a_j=a_0 u^j`; inversion gives `a_{-r}=a_0^{-1}`, hence `u^r=a_0^2`. Rescaling by `lambda^r=a_0^{-1}u^{(r-1)/2}` makes `a_j lambda^{r^2+2rj}=1` (exact exponent check: `v^{r}=a_0^2` makes the `a_0` exponents cancel). The remaining freedom is `xi^{j^2}`, `xi^r=1`. Lines 952–962 compute `lambda_T^{r^2}=nu_r(T)^{-1}` and `lambda_T^{(r+1)^2-1}=nu_{r+1}(T)^{-1}`; `(r+1)^2-1=r^2+2r` and `gcd(r^2,r^2+2r)=r`, so Bezout recovers `lambda_T^r` without an `r`th root. Lines 964–983 note that for `v,w,v+w` in the totally isotropic plane, `a·a=a·b=b·b=0 mod r`, so all exponents in the product of four frames are multiples of `r`; therefore the three product frames lie in `F_p` without choosing an `r`th root.

- **Mathematical verdict:** the displayed algebra is consistent and supports the claim that `r|(p-1)` does **not** itself break frame availability. It uses `lambda_T^r`, not `lambda_T`, in the final isotropic product.
- **Concrete implementation failure (preserved):** on the valid curve `p=11, A=1, B=7, P=(7,7), r=5` (`E(Fp)` has order 15 and `P` has exact order 5; `r|(p-1)` since `10=2*5`; `E[3]` has 8 rational points in this example), `check_formal.frames()` raises `ValueError: not enough values to unpack (expected 1, got 0)` at line 86. Its scan requires a scalar `w in F_p^*` with `psi(i+r) w^{(i+r)^2} = psi(i) w^{i^2}` for `i=1..4`. For `i=1`, `psi(6)=4`, `psi(1)=1` gives `4 w^{36}=w`, i.e. `w^{35}=3`; in `F_11^*` (order 10) this is `w^5=3`, which has no solution because `3^{(10/5)}=3^2=9 != 1`. The true `w` exists only in an extension, exactly as the draft allows; `check_formal.py`'s `F_p` scan is therefore an implementation limitation, not a counterexample to the algebraic construction.
- **Impact on S1.2:** the committed `ee4fb1f` S1.2 solver uses `check_formal.frames`, so its six-curve test matrix never exercises the `r|(p-1)` family and the first `r|(p-1)` valid curve fails before `solve_public` can complete. This is a concrete blocker for declaring the full Gate S1.2 verified; it does not refute the theorem's frame formula.

## Focused machine probe

`tooling/theory_referee_probe.py` (pure Python exact integers/Fractions; no candidate imports) checks the Section 3 arithmetic, the optional index product for `b<=200`, the Section 8.1 dimensions, and the `p=11` `r|(p-1)` arithmetic. Output is in `/tmp/sable-proof-swarm8/theory_probe.json` (scratch receipt; regenerate with `OMP_NUM_THREADS=1 python tooling/theory_referee_probe.py`).

## Blockers and status

- **Supported, not verified:** Section 3 modular-form/Deligne–Rapoport hypothesis, Section 7 theta descent/uniqueness, Section 8.1 injectivity; no independent formal proof or extra-machine check of the cited algebraic-geometry theorems was performed.
- **Verified (conditional arithmetic):** the `Fweights` cutoff/weight inequality `H_b+1>hI_0/12` and the `gcd(r^2,r^2+2r)=r` Bezout identity.
- **Refuted for implementation, not formula:** `check_formal.frames()` cannot find the periodic scale for the valid `r|(p-1)` instance `(p,r)=(11,5)`; exact failure path above.
- **Explicit missing tools:** Mathlib4, `nanoda_lib`, `lean4export`, `lean4checker`; Zywina URL 404; formal.tex cites Deligne–Rapoport rather than proving it.
