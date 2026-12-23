# s4-mixed-cut-verify

- Status: **Verified on p19..p313 finite scope: exact 405 outputs, field-op counts, flattening ranks, permutation obstruction and p19 controls independently replayed; advisor P=(P-I)+I refinement gives unrestricted mixed-cut width < r^2; no sub-r^2 claim.**
- Wren commit `3c6069f`; script SHA-256 `e9de9a9b31684df71aa5b0af2a1faedf18e5a5d8ac6bc4c7504736a84f2bef7f`.
- Independent tool SHA-256 `c81a487719732540bfc8654a0928c2d067ae148d3412040764a691faea024579`; wall `0.794s`; peak RSS `295,620` KiB.
- Advisor transcript `reports/s4-mixed-cut-verify-advisor.txt` (SHA-256 `f0900f021df73a9d54af2c5163b80ea2b6eb60d3ace8aad3f036282d2c7d8c3b`).

| curve | p | r | exact 405 | hash match | flatten ranks S / D0 | total muls | muls/r^2 | cycles c(P) | unrestricted width UB |
|---|---:|---:|---|---|---|---:|---:|---:|---:|
| `canonical_p19_r13` | 19 | 13 | True | True | 4/4/4 | 5/5/5 | 70,746 | 418.615 | 43 | 127 (r^2=169) |
| `larger_p37_r31` | 37 | 31 | True | True | 1/1/1 | 2/2/2 | 402,225 | 418.548 | 241 | 721 (r^2=961) |
| `larger_p67_r73` | 67 | 73 | True | True | 4/4/4 | 6/5/6 | 2,230,296 | 418.521 | 1333 | 3,997 (r^2=5,329) |
| `larger_p313_r349` | 313 | 349 | True | True | 4/4/4 | 6/6/6 | 50,974,242 | 418.504 | 30451 | 91,351 (r^2=121,801) |

Advisor refinement: support-preserving mixed-cut width is `r^2`, but unrestricted mixed-cut width is at most `r^2 - c(P) + 1 < r^2` via `P=(P-I)+I`; still `Theta(r^2)`, not sub-r^2.

p19 negative controls:
- Drop derivative slot-1 swap: `12` mismatches (matches Wren).
- Perturb one pair-table entry: `7` mismatches.
- Degenerate L1=L0: rank `13` < 169; controls_pass=`True`.

Advisor preflight (official Astra gpt-6.3-astra, clean `/dev/shm` scratch repo; a first `/tmp` attempt refused after finding sibling ECDLP docs, clean retry succeeded):

- Exactness/orientation: pair-table transpose reverses lookup arguments, not output label order; all five 405 channels exact.
- Counts: M=(837r^2+3r)/2 and A=405(r^2-1) under first-product initialization; zero-init uses 405r^2 additions.
- Charge separately: linear-form evaluation 8r^2 muls + 4r^2 adds mod r, 54r^2 pair gathers, reductions/indexing/memory; p313 unreduced dot bound 11,856,596,544 > uint32.
- Support-preserving mixed-cut width is r^2, but unrestricted mixed-cut width <= r^2-c(P)+1 < r^2 via P=(P-I)+I (c(P)>=2 cycles); still Theta(r^2), not sub-r^2.
- Referee should run independent 4-factor summation, instrumented counts, all three permutation checks, wrong-slot orientation and degenerate-form controls.

Advisor resolution:
- Implemented an independent direct four-factor reference and shared-pair contraction; p19..p313 405 outputs and hashes match Wren.
- All field-op counts match Wren's formula and report; zero-init addition and linear-form/gather costs are recorded separately.
- Verified pairwise determinants, permutation bijectivity, materialized K where feasible, and p19 controls (12/7/13 mismatches/rank).
- Independently computed permutation cycles and verified P=(P-I)+I upper bound r^2-c(P)+1 < r^2; p19 direct rank(P-I)=126 matches N-c=126.

Caveats:
- Scope is p19..p313 only; p15 (r=16693) mixed-cut contraction not run.
- Field-op counts are the exact contraction schedule; linear-form evaluation (8r^2 muls + 4r^2 adds mod r), 54r^2 pair gathers, reductions, indexing and memory are separate costs.
- Addition count 405(r^2-1) assumes first-term initialization; zero-init accumulation uses 405r^2 additions.
- Support-preserving mixed-cut width r^2 is tight, but unrestricted mixed-cut width is at most r^2-c(P)+1 < r^2 (c(P)>=2 cycles); this is a strict constant saving, not asymptotic sub-r^2.
- No 100x, rho, or 256-bit claim.
