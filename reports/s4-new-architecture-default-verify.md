# s4-new-architecture-default-verify

**Candidate:** `93b4062` (code `4c5512cbd468973691eb5ccc0bf542ff000feeaf`)
**Referee:** `@sable-proof`
**Tool:** `tooling/s4_new_architecture_default_verify.py`

## Verdict

`Verified` finite clean replay and route protection; `Refuted` the candidate's global `orbit_sizes` histogram and its use of `expanded_required_tensor_entries` as unique required entries on p19/p37; `Supported, not verified` for the retained sub-`r^2` support-orbit metric only. The actual contraction kernel is strictly above `r^2` at every tested curve and at 15 bits.

Clean archive replay exit `0`; non-timing JSON diff count `0`. Probe wall `191.636 s`, peak RSS `422192 KiB`.

## Clean replay receipt

- Command: `scripts/s4_new_architecture_default.py` in a fresh `git archive 93b4062`; exit `0`.
- Replay wall `213.23174550000113` s, peak RSS `392720` KiB.
- Committed JSON SHA-256 `0ec691486dd227bff82cface1a23a69933416b7fb22d261fddc54bc4d5bb9eaa`; replayed JSON SHA-256 `c33f6e1de6208c601a8a8b57dd6f8dba6fb091cd1c5764e1d59f64675596f8ca`; stdout SHA-256 `d1a36abf7e52e9a33063d87044866fe39cf1bd0f68335519cd8b2a94b4784cd5`.
- Non-timing JSON diffs: `[]` (wall/RSS fields excluded).

## Advisor preflight

The codex-advisor wrapper was consulted before this verification commit; the concrete per-orbit/scale-accumulation recommendation is recorded in `reports/advisor-sable-new-architecture.md` (SHA-256 `ca19eb919bbecf9c6e303087a0844e6c5a34c63e20f3dcfd2f6739b2a01f91a1`). The acceptance gate it proposed is implemented below: separate unique-required vs evaluated entries, independently recomputed orbit histograms, explicit scale/accumulation accounting, and stabilizer/scale negative controls.

## Finite route and counter audit

| curve | r² | true orbits | reported nonzero hist match | origin omitted | true unique entries | evaluated entries | 21 keys | zero counters | K cert/rank/rows | t_hat P=Q | active wall |
|---|---:|---:|---|---|---:|---:|---|---|---|---:|---:|
| canonical_p19_r13 | 169 | 6 | False | True | 155 | 283 | True | True | False/323/328 | True | 0.096 s |
| larger_p37_r31 | 961 | 51 | False | True | 1673 | 2003 | True | True | False/323/328 | True | 0.083 s |
| larger_p67_r73 | 5329 | 223 | True | True | 5331 | 5331 | True | True | False/323/328 | True | 0.138 s |
| larger_p313_r349 | 121801 | 5076 | True | True | 121803 | 121803 | True | True | False/323/328 | True | 0.755 s |
| p16477_r16693 | 278656249 | 11610678 | True | True | 278656251 | 278656251 | True | True | True/323/328 | True | 87.367 s |

The independent point-orbit audit is an exhaustive `(h,j)` grid enumeration for `r<=73` (p19/p37/p67), and an exhaustive projective-line orbit decomposition with the exact point-orbit formula `|orbit|=|line orbit|*|K|` for p313/p15. The two methods agree on p19/p37/p67. All group matrices are checked to be invertible, closed under multiplication, and to contain the identity.

## Orbit and entry-count discrepancies

- **canonical_p19_r13:** reported `orbit_sizes={'72': 5}`; true full `orbit_sizes={'1': 1, '24': 4, '72': 1}` (nonzero-only match `False`); reported `expanded_required_tensor_entries=283` vs true unique required `155` (entries/orbit independent: `56`).
- **larger_p37_r31:** reported `orbit_sizes={'24': 50}`; true full `orbit_sizes={'1': 1, '24': 35, '8': 15}` (nonzero-only match `False`); reported `expanded_required_tensor_entries=2003` vs true unique required `1673` (entries/orbit independent: `40`).
- **larger_p67_r73:** reported `orbit_sizes={'24': 222}`; true full `orbit_sizes={'1': 1, '24': 222}` (nonzero-only match `True`); reported `expanded_required_tensor_entries=5331` vs true unique required `5331` (entries/orbit independent: `24`).
- **larger_p313_r349:** reported `orbit_sizes={'24': 5075}`; true full `orbit_sizes={'1': 1, '24': 5075}` (nonzero-only match `True`); reported `expanded_required_tensor_entries=121803` vs true unique required `121803` (entries/orbit independent: `24`).
- **p16477_r16693:** reported `orbit_sizes={'24': 11610677}`; true full `orbit_sizes={'1': 1, '24': 11610677}` (nonzero-only match `True`); reported `expanded_required_tensor_entries=278656251` vs true unique required `278656251` (entries/orbit independent: `24`).

On p67/p313/p15 the group acts freely on nonzero vectors, so the reported nonzero orbit sizes and evaluated-entry count coincide with the true values, but the origin orbit `{1:1}` is omitted from the reported `orbit_sizes` map. On p19/p37, where a nonidentity matrix has eigenvalue 1, the candidate both omits the origin and synthesizes `orbit_sizes={len(G): support_orbits-1}` and evaluates the full global required table for every nonzero orbit; that is an evaluated table count, not the unique required count.

The support-orbit totals (`6/51/223/5076/11610678`) and `3*orbits` totals (`18/153/669/15228/34832034`) are strictly below `r^2` on all five fixtures (p15: both below `278656249`). Only that orbit metric is supported; the expanded contraction below is not sub-`r^2`.

## Actual contraction work (operation model)

Count source-level integer/Fp products in the active contraction kernel. A written Fp product is one `*` in an expression modulo `p`; the `_ff2_mul_np`/`_mul2` formulae execute 5 written products per complex multiply (`4` bilinear products plus the intermediate `nr*a1` scaling product), 2 additions and 2 reductions. Counts omit additions, mod reductions, inversions, O(r) setup/helper work and the fixed 81-label `analytic_dl`; the core counts are therefore lower bounds on the total work.

| curve | r² | q | nonzero orbits | batch tensor written muls | scale/accum Fp muls | core written muls | core/r² | candidate 6r² |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| canonical_p19_r13 | 169 | 56 | 5 | 4200 | 7560 | 11760 | 69.585799 | 1014 |
| larger_p37_r31 | 961 | 40 | 50 | 30000 | 25200 | 55200 | 57.440166 | 5766 |
| larger_p67_r73 | 5329 | 24 | 222 | 79920 | 111888 | 191808 | 35.993245 | 31974 |
| larger_p313_r349 | 121801 | 24 | 5075 | 1827000 | 2557800 | 4384800 | 35.999704 | 730806 |
| p16477_r16693 | 278656249 | 24 | 11610677 | 4179843720 | 5851781208 | 10031624928 | 36.000000 | 1671937494 |

Formula for the two dominant loops:

- batch table: `3*q*n * 5` written products (`3*q*n` complex-mul elements; `12*q*n` bilinear Fp products excluding the fixed `nr` scaling product);
- scale/accumulation: `3*|G|*n` terms, each with 4 kernel scales + 1 `a_prod` + 2 component scales = 7 reduced Fp products, i.e. `21*|G|*n` Fp products.

The candidate's `tensor_entry_fp2_muls=3*evaluated_entries` is a complex-multiply element count, not expanded Fp products; it also charges the 3 origin entries as 9 complex multiplies whereas the implementation evaluates them with 12 `_mul2` calls. The candidate's `reconstruction_scalar_fp_muls=6r²` accounts only for the two component-scaling products (`2*3*|G|*n`); at p15 that is `6*(r²-1)`, to within 6 of `6r²`, and it omits the 5 kernel/`a_prod` Fp products per scale term. Actual scale/accumulation work at p15 is `5,851,781,208` Fp products versus the reported `1,671,937,494`.

## Production-route protection and negatives

- Active route invokes `support_route_labels_fast` exactly once per curve. All legacy/fallback counters are zero: `original_norm_W`, `find_E3_points`, `inner_inverse`, `cf_get_tensor`, `full_box_table`, `meshgrid`, route orbit/direct-stream providers, and `full_box_provider`.
- Route negatives `negative_nonisotropic` and `negative_mu` fail as required on p19; the live transform self-check raises on a corrupted scale factor; the p19 stabilizer negative confirms raw group sums require division by the point stabilizer.
- Independent transform identities are checked on the full grid for p19 and p37 (and on the deterministic sample for larger curves); all are exact. This is a finite identity check, not a proof for arbitrary r.

## Limits

- The support-orbit count (`support_orbits` and `3*orbits`) is sub-`r^2` at all five fixtures, including p15. That does not make the actual expanded tensor/scale work sub-`r^2`; at p15 the core contraction alone is `35.999999871` times `r²`.
- The p15 transform identity is sampled, not exhaustive; the point orbit histogram is exhausted over all 16,694 projective lines, not over all 278,656,249 point pairs. The exhaustive direct-grid p19/p37/p67 checks validate the line-orbit formula.
- No `L_p[1/2,O(1)]`, 100x, 256-bit, or asymptotic claim is made.

## Tool, hashes and check status

- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`; pinned `OMP/OPENBLAS/RAYON/LEAN_NUM_THREADS` = `1/1/1/1`; seed none (deterministic public fixtures).
- Candidate input hashes: `scripts/s4_new_architecture_default.py` `0295135377228a18e1e4997dd5aec892cacd0181bdc33cca07528314d741ae50`; `scripts/s4_k4_stream_noquadratic.py` `c631c9cb69ed5c6be449226fa06764300e4b414896b6bc3f3b5986581fe8f56a`.
- Passed checks: clean replay exact except timing fields; all five support-orbit/route/t_hat/zero-counter/21-key checks; independent orbit/histogram checks; p15 K certificate rank/rows and bad pairs; route/scale/stabilizer negatives on p19.  Failed candidate fields: reported `orbit_sizes` full histogram (all curves omit origin; p19/p37 nonzero histogram wrong) and p19/p37 evaluated-vs-unique entry equality.  Skipped: p15 route negatives were not rerun (covered by p19 route negatives and p15 clean replay).
