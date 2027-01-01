# S2 Signature Referee Audit — `9b13e995` ECDLP → ECDSA/EdDSA Chain

- **Auditor:** @sable-proof, task `s2-signature-referee` (generation 1)
- **Commit audited:** `9b13e995dfc45a9a6f87c8ed28dce315fa2276d3`
- **Inputs:** `scripts/s2_signature_model.py` SHA-256 `df55b79787d82c968ce0a1997aecf03d0c9b625b4464027cf87aa346be413d95`; `reports/s2-signature-model.json` SHA-256 `6174bf292603e4fbd27e5d96c7bd192a90e291c146c07d24cf93617f29f4dd3f`; pinned `formal.tex` SHA-256 `ef3a31eb9df20a422c3653692ce64539f1518e712873fd3b0e975bb050ab3728`.
- **Tools:** Python 3.14.10, single-thread environment. No candidate code imported by the referee probe.

## Clean replay

Fresh `git archive 9b13e995` in `/tmp/sable-proof-swarm8/replay-sig-9b13`; command:

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  python scripts/s2_signature_model.py
```

- Exit `0`; wall `0.024 s`; peak RSS `14,444 KiB`; stdout SHA-256 `6174bf292603e4fbd27e5d96c7bd192a90e291c146c07d24cf93617f29f4dd3f` (byte-equal to the committed JSON receipt, because the script prints JSON and contains no timing/RSS fields).
- Independent referee probe `tooling/signature_referee_probe.py`: exit `0`, wall `0.0248 s`, RSS `14,308 KiB`; output SHA-256 `ad043c799bbbe7e00468aa6faa83654319def7af6edbab60c890cb05563dc8fb`.

## Verified algebraic claims (finite instances)

**ECDSA (`p=19`, `E: y^2=x^3+2`, `P=(4,3)`, `r=13`, `Q=(8,1)=[7]P`):**
- Signed transcript `(r_s,s)=(12,6)` verifies with `s=k^{-1}(z+t r_s) mod r` for `k=5,z=11`.
- Transcript inversion `t=(s k-z) r_s^{-1} mod r` returns `t=7`.
- Forged `(r_s',s')=(12,9)` for `z'=14` verifies via `X=u1P+u2Q` and `x(X) mod r=r_s'`.
- Exact referee probe independently reproduces all of these. Status: **Verified for this finite ECDSA instance**.

**EdDSA generic prime-order model:**
- `A=[a]P`, `R=[rng]P`, `S=(rng+k a) mod r` satisfies `[S]P=R+[k]A`; referee independently checks the forge equation for fresh `rng'`. Status: **Verified as a generic prime-order algebra check only**, not an RFC 8032 Ed25519 end-to-end test. RFC encoding/clamping, cofactor clearing/subgroup validity, and hash-input domain separation remain assumptions explicitly noted in the candidate.

## Equation audit and transcript/nonce semantics

- **ECDSA formula:** `s=k^{-1}(z+t r_s) mod r` is correct, with `z` reduced modulo `r` and signature validity requiring `r_s != 0`, `s != 0`, and `k != 0`. Verification `w=s^{-1}`, `u1=zw`, `u2=r_s w`, `X=u1P+u2Q`, and `x(X) mod r=r_s` is the standard ECDSA check.
- **Transcript:** reading `t=(s k-z)r_s^{-1} mod r` is valid only when `k` is known and `r_s != 0`. The candidate correctly says a public-key-only recovery does not require a transcript; a transcript is an alternate route if its nonce is known. Its `public_key_only` wording is correct.
- **Nonce/rejection gap (model omission, not counterexample):** ECDSA signing requires rejection/retry if a sampled nonzero `k'` yields `r_s'=0` or `s'=0`. The candidate cost paragraph says `choose k' nonzero` and `s'=(k')^{-1}(z'+t r_s') mod r`, with no retry term. Referee search found concrete examples: on the same curve `p=37,r=31`, `k=1` and `k=30` have `x([k]P) mod r=0`; and for `p=19,r=13`, `t=7`, `k=1` gives `s'=0` when `z'=11` (i.e. `(-t r_s) mod r`). Therefore a fixed random `k'` is not guaranteed to produce a valid signature; a rejection loop (expected extra samples) is an unaccounted cost. The finite chosen `k'=8,z'=14` works, so no algebraic counterexample.
- **EdDSA formula:** `S=(rng+k a) mod L`, `k=H(R||A||M) mod L`, verification `[S]B=R+[k]A` is correct in the generic prime-order group. For RFC Ed25519, `r` is a deterministic hash-derived nonce (`H(prefix||M) mod L`), `a` is clamped/reduced, scalar `S` must be canonical mod `L`, and `A`/`R` require encoding and subgroup/cofactor checks. The candidate states the generic model and explicitly leaves RFC encoding/clamping as assumptions; no deployed Ed25519 claim is verified.
- **ECDSA nonce isolation:** once `t` is recovered from `Q`, forgery does not require reuse of a victim nonce; fresh `k'` is sufficient. This is correct. If recovering `t` from a transcript instead, the nonce `k` must be known or separately recovered; the candidate notes this.

## Cost-chain audit

Candidate post-recovery terms for ECDSA: one nonzero nonce sample, `[k']P`, `x mod r`, one scalar inverse + 2 scalar muls for `s'`, and verification `2` scalar mults + 1 addition. These are algebraically correct **except** omission of rejection retries for `r_s'=0`/`s'=0` and the unmeasured hash-to-scalar cost. For EdDSA: nonce sample, `[rng']B`, hash-to-scalar, `k'a`, and verification `2` mult + add. It correctly leaves solver preprocessing, memory, hash compression field-op cost, encoding/decompression, and constant-time costs as unmeasured; these cannot be silently zeroed in a total-work 100x/signature claim.

## Crossover arithmetic audit

Candidate formula: `log draft = c sqrt(ln p ln ln p)`, `log rho = log sqrt(pi p/2)` (natural logs), with `p=2^n` proxy and `r~p`. Independent recomputation reproduces the candidate exactly:

- Scan `n=16..1023`: `c=0.5 -> 16`, `c=1 -> 16`, `c=2 -> 96`, `c=4 -> 547`, `c=8 -> none`.
- At `n=256`: `log_draft = 15.157, 30.314, 60.628, 121.256, 242.511` for `c=0.5,1,2,4,8`; `log_rho=88.949`; only `c<=2` is below rho in this formula.
- **Unit/model caveats:** the draft term is a **bit-operation** upper bound `2^{O(m)}(1+H+V+I)^{O_a(1)}` with unspecified `a=81` exponent and constants; the rho term is **expected group operations**. These are not strictly homogeneous units, and `c=2`/`c=4` are illustrative parameter choices not proved constants of `Fcost`/`Fvol`. The candidate explicitly labels the crossover conditional and does not claim a deployed 256-bit break; that label is **Supported, not verified**.
- **Arithmetic scope:** the scan uses natural logs and `p=2^n` rather than exact prime orders; the `16`-bit first hits and `c=8 none through 1023` are formula-grid results, not cryptographic crossover claims.

## Verdict

| Claim | Status |
|---|---|
| ECDSA sign/verify/transcript inversion/forgery algebra on `p=19,r=13` | **Verified (finite instance)** |
| EdDSA generic prime-order equation on toy group | **Verified (generic algebra only; RFC encoding/clamping unverified)** |
| Nonce validity and cost accounting | **Supported, not verified**; candidate omits ECDSA `r_s=0`/`s=0` rejection-loop cost |
| Transcript assumptions and public-key-only recovery statement | **Verified conditional on stated assumptions** |
| Conditional Pollard-rho crossover formula/table | **Verified arithmetic under its explicitly stated non-homogeneous model; not a verified cryptographic crossover** |
| Deployed 256-bit ECDSA/Ed25519 break | **Not claimed / Blocked by unproven solver constants, model gaps, and absent RFC end-to-end test** |

No counterexample to the candidate's ECDSA/EdDSA algebraic chains was found. The concrete blocker is model completeness: nonce rejection edge costs and RFC encoding/clamping/subgroup checks are not measured, and crossover units are not homogeneous. No upstream edits.
