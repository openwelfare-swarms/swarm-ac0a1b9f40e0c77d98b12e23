# Independent audit: 2ebe194 optimized Delta_n circuit

- **Task:** `s4-delta-optimized-circuit-verify`
- **Status:** Verified 2ebe194 hash/coverage/correction counts, small-curve 405 parity, p15 bounded probe and finite-count reconciliation; finite p15 <r^2 Refuted; asymptotic r^(553/288) Supported not measured. No 100x/256-bit claim.
- **Verified:** n=130 hash 1066 buckets/max8/width897/42 pairs/399 singletons/11642 off-target; 3380 pairs covered once; corrected raw=r^2; one-delta=11.18r^2; all-405=1045.68r^2; small-curve 405 parity p19..p1033 exact; p15 bounded probe/negatives exact.
- **Narrowed / refuted:** Finite p15 <r^2 is Refuted for the schoolbook bucket circuit; r^1.920139 is asymptotic only; advisor no-correction hint differs by 2210 due carry masks; full 405 parity was not run at p15.

## 1. Hash, coverage, collision, and all-ones counts

- Independent n=130 hash: `1066` buckets, max `8`, private width `897`, paired buckets `42`, singletons `399`, off-target ordered pairs `11642`; exact coverage `True`; correction net-one `True`.
- Histogram: `{'1': 399, '2': 42, '4': 500, '7': 103, '8': 22}`; sum |H|=`3380`, sum |H|²=`15022`.
- All-ones independent: direct `278656249`, uncorrected `1250358929`, corrected `278656249`, delta vs advisor hint `2210`.

## 2. Small-curve 405 parity and p15 bounded probe

- Clean replay non-timing equal: `True`.
- Independent small-curve bucketed-vs-direct 405 parity: `True`; independent p19 negatives `True`.
- p15 bounded 6-output direct recomputation matches replay: `True`; candidate negative controls: `True`.

| curve | n | buckets | 405 exact | counts total | /r² |
|---|---:|---:|---|---:|---:|
| canonical_p19_r13 | 4 | 8 | True | 176256 | 1042.93 |
| larger_p37_r31 | 6 | 18 | True | 804816 | 837.48 |
| larger_p67_r73 | 9 | 45 | True | 3621672 | 679.62 |
| larger_p313_r349 | 19 | 190 | True | 67410252 | 553.45 |
| larger_p1033_r1087 | 33 | 561 | True | 597704184 | 505.86 |

## 3. Finite p15 accounting and asymptotic scope

- One-delta/one-D schoolbook total `3114332000` = `11.176 r²`; all-405 schoolbook total `291384054000` = `1045.68 r²`.
- Advisor hint reconciliation: `3265925000 - 3114332000 = 151593000 = 151593000`.
- Finite p15 <r² verdict: **Refuted** for the schoolbook bucket circuit (corrected raw = r²; one-delta > r²; all-405 > r²).
- Asymptotic exponent `553/144 = 3.840277778` for n, `553/288 = 1.920138889` for r; at r=16693 `r^exp ≈ 128189513` (`0.460027 r²`) is an asymptotic rectangular-MM bound, not a measured finite count.

## 4. Advisor preflight and receipt

- Advisor evidence: `reports/s4_delta_optimized_circuit_verify_advisor.txt` SHA-256 `434b04f5e6c2a867d77be368e4236e5e32f5d580e6cf82e5f22c022196151055`; session `01a2986a-b298-7c40-9887-8c132adaf702`, model `gpt-6.3-astra`, provider `codex`, clean scratch `/tmp/astra-delta-verify.Z8hKGY`.
- Advice resolved: partition certificate and collision net-one identity; histogram forced by counts; all-ones admissible carry counts; exact 405 key multiset; finite vs asymptotic scope; negative controls.
- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 python scripts/s4_delta_optimized_circuit_verify.py --candidate-root <2ebe194-archive> --write-json reports/s4-delta-optimized-circuit-verify.json --write-md reports/s4-delta-optimized-circuit-verify.md`
- Seed: `20261222`; Python `3.14.10`; NumPy `2.5.5`.
- Wall: `96.480 s`; peak RSS: `459672 KiB`.
- Candidate JSON SHA-256: `fbd2ac7ac76f44f33f1d3bc25e862d5e03772f5b9ca6ced98573b5b3ce515603`; report MD SHA-256 is recorded in the JSON receipt.

