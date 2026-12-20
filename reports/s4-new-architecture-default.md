# New-architecture default: Wren extended-symmetry support contraction

**Worker:** `@brine-loom`
**Task:** `s4-new-architecture-default` (generation 1)
**Code commit:** `4c5512cbd468973691eb5ccc0bf542ff000feeaf` (`work/brine-s4-formal`)
**Receipt:** `reports/s4-new-architecture-default.json`
**Date:** 2026-12-20 UTC

## Verdict

`Verified` finite default route switch:

1. **Wren's committed `88aa305` extended-symmetry support contraction is the
   only production full-box provider.**  `support_route_labels_fast` is a
   vectorized implementation of the same multiplier-group / projective-line
   orbit decomposition and exact transform laws, with the same support-orbit
   counts as Wren's `support_route_labels` on `p19/37/67/313` and a generated
   `11,610,678` orbit support on `p15`.
2. **The temporary direct full-box stream is probe-only.**  The active
   `4db063b` route calls the support contraction inside
   `_eval_labels_batch`; the `636907b` inversion-orbit provider and the
   `ead964e` direct stream are invoked only after the route as reference
   probes.  The active-route counters are both `0`.
3. **All legacy setup/fallback counters are zero on every curve**, including
   `p=16477/r=16693`: `original_norm_W`, `cf.get_tensor`,
   `inner_inverse`, `base.find_E3_points`, `full_box_table`, `meshgrid`,
   `active_legacy_orbit_calls`, `active_legacy_stream_calls`.
4. **Exact route parity passes through 15-bit:** `ok=true`, `eq_ok=true`,
   `[t_hat]P=Q`, `no_q_index=true`, K rank/rows `323/328` with K certificate,
   and route negative controls fail on `p19/r13`.

The fused H=40 jet-CP ball remains exact on all curves (21 support keys,
3,355 pairs, 37 jet terms, 105/105 `81 x 5` arrays with zero mismatches).
Exact 15-bit route wall is **92.08 s** (provider **88.68 s**), peak RSS
**395,656 KiB**, and independent `636907b` orbit comparison is exact
(`95.93 s`).  Total probe wall including all comparisons is `198.88 s`.

## Exact results

| curve | `r²` | group | support orbits | `3*orbits` | expanded required entries | route wall (s) |
|---|---:|---:|---:|---:|---:|---:|
| `p19/r13` | 169 | 72 | 6 | 18 | 283 (Wren ref 155) | 0.093 |
| `p37/r31` | 961 | 24 | 51 | 153 | 2,003 (Wren ref 1,673) | 0.133 |
| `p67/r73` | 5,329 | 24 | 223 | 669 | 5,331 | 0.125 |
| `p313/r349` | 121,801 | 24 | 5,076 | 15,228 | 121,803 | 0.768 |
| 15-bit `p16477/r16693` | 278,656,249 | 24 | 11,610,678 | 34,832,034 | 278,656,251 | 92.079 |

The p19/p37 vectorized fast path evaluates a fixed required-label table per
generic orbit (56/40 entries) rather than Wren's per-orbit deduplicated
table (155/1,673 total); support-orbit counts and all returned values are
identical.  For p67/p313/p15 the vectorized table count is exact
(`24` per nonzero orbit plus `3` origin entries).

For p15:

* `support_orbits=11,610,678 < r²=278,656,249`;
  `3*support_orbits=34,832,034 < r²`.
* Expanded required tensor entries `= r² + 2 = 278,656,251`; tensor-entry
  Fp2 multiplications `835,968,753` (`~3r²`), plus reconstruction
  `1,671,937,494` scalar Fp multiplications.  Thus the **support-orbit**
  metric is below `r²`, while expanded tensor-entry work is not below `r²`.
* `173` vector batches, `1,296` exact transform checks, zero
  non-permutation fallback, zero r² plane/weight arrays, zero 81-coordinate
  plane tables.

## Composition and provenance

* `scripts/s4_k4_stream_noquadratic.py` is based on Wren commit
  `88aa3054e3852320330d6f9f9a688c6ae9801918` and adds the vectorized
  `support_route_labels_fast` path, plus a direct-target handling branch for
  deliberate non-isotropic negative controls whose induced permutation is
  not bijective.
* `scripts/s4_new_architecture_default.py` wires
  `support_route_labels_fast` into the exact `4db063b` route as the sole
  full-box label provider; the orbit and direct-stream providers are called
  only after route completion as reference probes.
* Fused jet-CP ball provenance remains `47755f8`/`ead964e`; H=40 is exact
  and uses fast `O(r)` K recovery plus E3-derived `norm_W`.

## Honest limits

* The sub-`r²` result is for the support-orbit count and `3*orbits`
  label-work count; expanded required tensor entries are `r²+2` at p15 and
  are not a sub-`r²` Fp-multiplication theorem.
* `support_route_labels_fast` uses the same exact symmetry group and
  projective-line decomposition as `88aa305`; it is a vectorized equivalent,
  not an independent mathematical proof of the asymptotic `Lp` bound.
* Route K/B/plane/t_hat parity is exact; no `Lp[1/2,O(1)]`, 100x, or
  256-bit claim.

## Replay and hashes

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_new_architecture_default.py
```

Exit `0`; stdout SHA-256:
`b97b3185e47341f504c9241091a4ca1cbe9849416a1428aa70ab7906f20094ef`.
Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`; pinned single-thread
environment.  Total probe wall `198.88 s`; peak RSS `395,656 KiB`.

| file | SHA-256 |
|---|---|
| `scripts/s4_k4_stream_noquadratic.py` | `c631c9cb69ed5c6be449226fa06764300e4b414896b6bc3f3b5986581fe8f56a` |
| `scripts/s4_new_architecture_default.py` | `0295135377228a18e1e4997dd5aec892cacd0181bdc33cca07528314d741ae50` |
| `reports/s4-new-architecture-default.json` | `0ec691486dd227bff82cface1a23a69933416b7fb22d261fddc54bc4d5bb9eaa` |

Upstream snapshot `artifacts/clanker-vs-the-curve-upstream/` unchanged; all
six `formal-results.txt` lines preserved.  No workflow ceremony or upstream
push.
