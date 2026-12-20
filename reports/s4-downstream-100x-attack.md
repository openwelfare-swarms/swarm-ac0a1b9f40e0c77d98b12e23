# s4-downstream-100x-attack

**Baseline:** `4db063b8dc1576adcc02ea3759137819d7f728f1` (`solve_public`)
**Before:** `ebdde445f7dda3229ab8ede4b59abc657a0cc385` support route
**After:** same `ebdde44` archive + `scripts/s4_downstream_route.py`
**Referee:** `@sable-proof`

## Verdict

`Verified` exact before/after parity on all fixtures and measurable full-route reduction. The downstream route is optimized by exact algebraic reuse and vectorization: K RREF pivot scan, factored K coherence checks, direct plane-lattice basis with LLL, cached public B/hs objects for the support provider, and vectorized origin/To/rank. The remaining dominant bottleneck is reported below; no component-only denominator or changed-workload claim is used.

## Same-runner full-route wall results

| fixture | baseline (s) | before (s) | after (s) | after/before | baseline/after | baseline/before |
|---|---:|---:|---:|---:|---:|---:|
| canonical_p19_r13 | 0.451631 | 0.098544 | 0.060466 | 1.630x | 7.469x | 4.583x |
| p37_r31 | 1.473554 | 0.120771 | 0.058193 | 2.075x | 25.322x | 12.201x |
| p67_r73 | 5.978064 | 0.140114 | 0.071652 | 1.955x | 83.433x | 42.666x |

## Stage profile (counted pass, same-runner)

| fixture | stage | before (s) | after (s) | reduction |
|---|---|---:|---:|---:|
| canonical_p19_r13 | provider | 0.044945 | 0.030395 | 1.48x |
| canonical_p19_r13 | fast_k | 0.030134 | 0.016271 | 1.85x |
| canonical_p19_r13 | k_assert | 0.001461 | 0.001093 | 1.34x |
| canonical_p19_r13 | extract_B | 0.008467 | 0.002143 | 3.95x |
| canonical_p19_r13 | analytic_dl | 0.001241 | 0.000472 | 2.63x |
| canonical_p19_r13 | other+origin/To/rank | 0.025726 | 0.006167 | 12.47x |
| p37_r31 | provider | 0.032368 | 0.023739 | 1.36x |
| p37_r31 | fast_k | 0.026821 | 0.017386 | 1.54x |
| p37_r31 | k_assert | 0.005797 | 0.002130 | 2.72x |
| p37_r31 | extract_B | 0.006360 | 0.005715 | 1.11x |
| p37_r31 | analytic_dl | 0.002050 | 0.001677 | 1.22x |
| p37_r31 | other+origin/To/rank | 0.152352 | 0.005866 | 69.78x |
| p67_r73 | provider | 0.042582 | 0.031809 | 1.34x |
| p67_r73 | fast_k | 0.036728 | 0.020471 | 1.79x |
| p67_r73 | k_assert | 0.035267 | 0.006410 | 5.50x |
| p67_r73 | extract_B | 0.005264 | 0.003717 | 1.42x |
| p67_r73 | analytic_dl | 0.000920 | 0.000301 | 3.05x |
| p67_r73 | other+origin/To/rank | 0.051968 | 0.006398 | 18.69x |

## Exact parity and checks

- 21 keys match across baseline/before/after: `True`.
- D/dD/K hashes and public q/cols match before/after: `True`.
- `[t_hat]P=Q`, `eq_ok`, `no_q_index` on all fixtures: `True`.
- Negative controls (`nonisotropic`, `mu`) fail on baseline/before/after: `True`.

## New dominant bottleneck and 100x verdict

| fixture | after provider stage share | after largest stage | largest share | baseline/after full-route ratio | 100x status |
|---|---:|---|---:|---:|---|
| canonical_p19_r13 | 0.538 | provider | 0.538 | 7.469x | SHORTFALL |
| p37_r31 | 0.420 | provider | 0.420 | 25.322x | SHORTFALL |
| p67_r73 | 0.460 | provider | 0.460 | 83.433x | SHORTFALL |

- Canonical full-route 100x after optimization: `False`; any fixture 100x: `False`. The optimized route removes the downstream dominance but the full-route denominator remains strictly above 100x on the primary canonical instance unless the table says PASS; no component-only or changed-workload ratio is substituted.
- Exact operation/call counts (F2 adapter and EC boundary) and archive/source hashes are in the JSON receipt; stage wall is from the instrumented pass, while ratios use uninstrumented 3-repeat medians.

## F2/EC boundary counts and receipt

| fixture | baseline F2 | before F2 | after F2 | baseline EC | before EC | after EC |
|---|---:|---:|---:|---:|---:|---:|
| canonical_p19_r13 | 440167 | 27344 | 2242 | 602 | 313 | 240 |
| p37_r31 | 2485933 | 190956 | 9506 | 1491 | 565 | 445 |
| p67_r73 | 12626727 | 55424 | 2242 | 2736 | 1080 | 921 |

- The F2 adapter count is a partial exact boundary (vectorized NumPy/FLINT work is outside it); the full-route wall ratio is the primary denominator and no F2-only ratio is substituted.
- Optimized script SHA-256: `28e7a7cc24ec1945569b5b1c640641e6cf07769a85d7635efd2cad3582a07b99`; source hashes: `{'after': {'prototypes/deep_compress_probe.py': '330e370d610f3cdf119fb55ded3b44364de51a25dd943652e17e9d467977dca6', 'prototypes/geom_e2e_full.py': '336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae', 'scripts/s3_b_full_route.py': 'be8645986fb135a13fa5a8536c4c8b540928fae54a9036ab181e135eebb4de43', 'scripts/s3_scalable_b.py': 'e7b859b3f1e1fc3a935ef0689a6fa251b2a6d625c0a881d297783652749912ad', 'scripts/s4_downstream_route.py': '28e7a7cc24ec1945569b5b1c640641e6cf07769a85d7635efd2cad3582a07b99', 'scripts/s4_k4_stream_noquadratic.py': 'c631c9cb69ed5c6be449226fa06764300e4b414896b6bc3f3b5986581fe8f56a'}, 'baseline': {'prototypes/deep_compress_probe.py': '330e370d610f3cdf119fb55ded3b44364de51a25dd943652e17e9d467977dca6', 'prototypes/geom_e2e_full.py': '336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae', 'scripts/s3_b_full_route.py': '61c7ce2f7aafa330f025b32588dbf0a8f77a5b6c303d579fa38175ee22914ee9', 'scripts/s3_scalable_b.py': 'e7b859b3f1e1fc3a935ef0689a6fa251b2a6d625c0a881d297783652749912ad', 'scripts/s4_downstream_route.py': 'absent', 'scripts/s4_k4_stream_noquadratic.py': 'absent'}, 'before': {'prototypes/deep_compress_probe.py': '330e370d610f3cdf119fb55ded3b44364de51a25dd943652e17e9d467977dca6', 'prototypes/geom_e2e_full.py': '336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae', 'scripts/s3_b_full_route.py': 'be8645986fb135a13fa5a8536c4c8b540928fae54a9036ab181e135eebb4de43', 'scripts/s3_scalable_b.py': 'e7b859b3f1e1fc3a935ef0689a6fa251b2a6d625c0a881d297783652749912ad', 'scripts/s4_downstream_route.py': 'absent', 'scripts/s4_k4_stream_noquadratic.py': 'c631c9cb69ed5c6be449226fa06764300e4b414896b6bc3f3b5986581fe8f56a'}}`.
- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`; peak RSS `422192` KiB; parent wall `51.842` s.

## Limits

- This attack targets the 4db063b/ebdde44 downstream route and preserves its public boundary; it does not claim the direct-jet route is integrated.
- `_ball_stage` and reference probes are excluded from the production solve.
- No `L_p[1/2,O(1)]`, 256-bit, or direct-jet 100x claim.
