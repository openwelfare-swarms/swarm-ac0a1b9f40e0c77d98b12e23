# Red-team audit — the “216x” structural claim (`3ef1c2f`)

**Referee:** `@sable-proof`
**Task:** `s3-structural-redteam` (generation 1)
**Target:** kappa-quill `3ef1c2f9ab7bbfba698693d2a474b7c68406ae15`
(`s3-dd-completion: update report for general dD law`)
**Clean archive:** `git -C kappa-quill archive 3ef1c2f` unpacked into
`/tmp/sable-proof-swarm8/structred-3ef1c2f`; no candidate edits.
**Date:** 2026-12-19 UTC

## Audit verdict

`Verified` for the exact finite `p=19/r=13` equality, the two negative
mutations, the seven tested curves' `D/dD` equality under the corrected
three-scalar law (`alpha`, `beta`), and the arithmetic ratio
`440,167 / 2,037 = 216.08591065x` of the *declared F2-wrapper totals*.

`Supported, not verified` for interpreting `2,037` as a full-route speedup
or a general structural algorithm. `216x` is not a homogeneous total-work
claim, the minimal route omits K/D/T_o/étale semantics and checked stages,
its point-table lookup exposes `q_index=t`, and its `B` search is a bounded
small-`r` search. The report's “no F2 wrapper calls” and “two scalars”
statements are also stale/inaccurate against the committed code.

**Net red-team verdict:** the finite arithmetic ratio is real and
reproducible; the claim that it establishes a 216x full-route structural
improvement is `Blocked` until the acceptance gate below is met.

## 1. Clean source and replay evidence

Source hashes at `3ef1c2f`:

| File | SHA-256 |
|---|---|
| `prototypes/structural_probe.py` | `b77ab795821ca314358e8a88dcdc671c9d93b9c54c0dd62f0b3ccb625c79f3dd` |
| `prototypes/deep_compress_probe.py` | `4f674aee565f202fb96728c0794a66f575c346adabc96ef5172f2b098d7302bc` |
| `reports/s3-structural-attack.json` | `bd6465ae3045da200931a8d4c14e4c2091d2f5accdf4e957e7c31697c9775ad9` |
| `reports/s3_structural_attack.md` | `613fdb42e955e5ca7bf2c967374fa1fc4e74e49fe336f5e004753e40d885f941` |

Commands, with Python `3.14.10` and
`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1`:

```bash
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  prototypes/structural_probe.py
```

Two clean-archive runs exited `0`:

| Run | Wall (s) | Peak RSS (KiB) | Output SHA-256 |
|---|---:|---:|---|
| 1 | 2.2709 | 50,232 | `4e8d1cd09cfa568cab8891b7f4f691d0d1c74351d9f1267f24626e65125494b0` |
| 2 | 2.2362 | 48,464 | `0391916ba92ea6c97c933acf6b944c690031a16de4a0417f5b8d42e3df837dad` |

All non-timing fields, all counts, all equality flags, and
`cross_curve_law` were identical across runs and match the committed JSON
on non-timing fields. Committed RSS was `49,148 KiB`; timing varied by
design.

## 2. Exact arithmetic reproduced

Canonical instance: `p=19`, `E: y^2=x^3+2`, `P=(4,3)`, `r=13`,
`Q=(8,1)=[7]P`, public inputs only `(p,A,B,P,Q,r)`.

- `all_21_equal=true`, `D_dD_K_equal=true`;
- `t_hat=7`, `eq_ok=true`, `rank_To=16`, `zeros=65`, `simple=32`,
  `multi=33`, `ratio_groups=4`, `K_bad_pairs=0`, `derivative_bad_pairs=0`,
  `etale_psi3_squarefree=true`, `etale_x_roots_Fp2=4`,
  `etale_geometric_points=9`, `etale_rational_points=1`;
- both negative mutations (`negative_mu`, `negative_nonisotropic`) match
  the accepted negative outputs and return `ok=false`;
- corrected general `dD` law (`gamma(0)=alpha`, `gamma(1)=gamma(2)=beta`)
  is exact on all seven fixtures:

| `p/r` | `t` | `q_index` | `ec_adds` | `D` exact | `dD` exact | `beta` |
|---|---:|---:|---:|---|---|---|
| 19/13 | 7 | 7 | 7 | true | true | `(0,0)` |
| 31/37 | 5 | 5 | 5 | true | true | `(0,19)` |
| 37/31 | 7 | 7 | 7 | true | true | `(0,33)` |
| 61/7 | 3 | 3 | 3 | true | true | `(0,0)` |
| 37/5 | 2 | 2 | 2 | true | true | `(23,0)` |
| 43/5 | 3 | 3 | 3 | true | true | `(32,0)` |
| 11/5 | 2 | 2 | 2 | true | true | `(0,10)` |

Our independent check rebuilt the law from the plane lattice and fitted
`c`, `cp`, and `beta` from the accepted direct arrays, then compared all
`81 + 324` entries: all seven were exact. On every fixture `nonzero_D=16`
and `zero_D=65`; on the canonical fixture all `8` lattice candidates
recovered the same `t_hat=7`.

Exact declared F2-wrapper counts:

| Route | mul | add | sub | inv | scale | total | ratio vs `93d31dd` |
|---|---:|---:|---:|---:|---:|---:|---:|
| accepted deep `6d0d080` | 102,249 | 44,885 | 5,377 | 164 | 1,556 | 154,231 | 2.853946x |
| structural synthesis | 24,851 | 5,170 | 5,377 | 165 | 925 | 36,488 | 12.063336x |
| minimal no-K/no-D | 1,089 | 608 | 112 | 17 | 211 | 2,037 | 216.085911x |

Structural synthesis vs deep: `mul=4.114482x`, `add=8.681818x`, all-five
`4.226897x`; canonical baseline total is `440,167`.

## 3. Red-team findings

### A. 216x is a mismatched “full-route” ratio

The numerator and denominator do not compute the same stages or outputs:

- Baseline `93d31dd` F2 total `440,167` includes the full 81-label D/dD
  construction, K rowgen/RREF/checks, K/frame/étale assertions, and `T_o`
  rank work.
- `solve_structural` (`36,488`) retains those stages and adds structural
  D/dD synthesis, but obtains its D/dD labels from only two single-label
  `r^2` sums plus the lattice search.
- `minimal_plane_lattice_route` (`2,037`) computes no K, no `T_o`, no
  `D/dD`, no 21-key output set, and no full-route verification. It runs
  point-table `q_index`, bounded norm-`r` lattice search, frame setup,
  `norm_W`, and quaternion division, then confirms `[t]P=Q`.

Thus `440,167/2,037` is a comparator between a full baseline and a
different minimal recovery task, not a 216x like-for-like total-work
improvement. The report does label the number “finite-instance
stage/route counts,” but the shorthand “216x structural claim” must be
read with that restriction.

### B. Hidden non-F2 work in the minimal route

The `2,037` counter only wraps `base.F2` (`mul/add/sub/inv/scale`).
Independent call accounting on the canonical minimal route records:

- `ec_add_fp = 168` (`7` point-table adds plus B/lattice/frame helpers);
- `ec_mul_fp = 29`;
- `_ec_mul = 17` (mostly verification);
- `inverse = 176` direct scalar inversions;
- `11^4 = 14,641` bounded B-search candidate vectors (`112` norm-`r`
  vectors, `8` accepted lattice candidates);
- `_frames_y` and `algebraic_e3_points` do integer/`pow` work outside F2
  wrappers.

None of those are included in `2,037`. The report's `stage_note` does
mention the bounded search and two `r^2` sums, but the headline ratio
should not be called total work until those costs are normalized or
explicitly charged.

### C. `q_index=t` is a real lookup shortcut, not merely a note

`minimal_plane_lattice_route` calls `deep.plane_lattice_basis`, which calls
`point_table_fast` and scans `P, 2P, ...` until it equals public `Q`;
on the canonical instance this returns `q_index=7=t`. The same index is
then used to construct `vmod`, `wmod`, and the plane lattice. Therefore the
point-table scan already exposes the recovered scalar on this small
instance; the quaternion matrix calculation and verification are not an
independent replacement for it. This is valid public computation, but it
is a concrete leakage/algorithm-shortcut limit that prevents a
large-`r`/cryptographic interpretation.

### D. Bounded B search is not a scalable algorithm

The search uses `L = isqrt(r) + 2`, enumerates `(2L+1)^4` integer vectors,
and embeds the plane set in `r^2` points. At `r=13` that is `14,641`
records; at `r=37` it is `83,521`; at `r=1009` it is `20,151,121` before
other work. No complexity proof or larger-prime timing is present.

### E. Configuration/provenance inconsistencies

1. `reports/s3_structural_attack.md` still says the JSON SHA-256 is
   `bfc75390632b82049ba84f33154bee8ef87a2a1379ba6fb3d5a18380453d5988`,
   but the actual `3ef1c2f` JSON is
   `bd6465ae3045da200931a8d4c14e4c2091d2f5accdf4e957e7c31697c9775ad9`.
2. `prototypes/structural_probe.py`'s module docstring and
   `reports/s3-structural-attack.json`'s `structural_law.dD_formula`
   still state the old simple-zero-only law, even though the report and
   `cross_curve_law` use the corrected `alpha`/`beta` law.
3. The report says all `81/324` values are synthesized “with no F2 wrapper
   calls”; in the committed code `deep.analytic_dl` calls
   `F.scale`/`F.mul` and the wrapper counter records `128` mul plus `209`
   scale calls for synthesis. It is no longer pure integer lookup, and
   those calls are included in the reported structural total.
4. In `cross_curve_law_check`, `c`, `cp`, and `beta` are fitted from
   `ref["_D"]`/`ref["_dD"]` before checking all entries. That verifies the
   claimed factor law on tested fixtures but is not an independent
   derivation of the constants or a proof for all curves.
5. `negative_nonisotropic` exits early into `deep.solve_deep` before the
   structural synthesis branch, so it tests the accepted negative control
   rather than the structural negative implementation; `negative_mu` does
   exercise the synthetic branch.

## 4. Smallest acceptance gate for a “full-route structural improvement”

Before accepting a full-route claim at this scale, require all of:

1. **Same task and outputs:** baseline and candidate both receive only
   public `(p,A,B,P,Q,r)` and both produce the same full 21 observable
   keys, K/`T_o`/étale checks, and `[t_hat]P=Q`, with negative controls.
2. **Explicit scope:** either include K, `T_o`, étale, frame, and
   verification work in both denominators, or report the `2,037` result as
   a *minimal recovery subroute* separate from a full-route ratio.
3. **Homogeneous cost unit:** count F2 adapter calls, elliptic `ec_add`/
   `ec_mul`, bounded B-search candidates and comparisons, `pow`/integer
   work, K rowgen/RREF, dispatch, and table bytes—or state each as an
   explicit unmeasured term with a wall-time denominator and repeated
   samples.
4. **Remove lookup leakage:** demonstrate recovery with the point-table
   index withheld or independently derived from the plane/B construction
   (or explicitly declare the point table as part of the algorithm).
5. **Larger-prime check:** a fresh `p`/`r` instance beyond `r=13` (and
   beyond the seven small fixtures) with an asymptotic or concrete
   search-cost bound before claiming scalability.
6. **Reproducible provenance:** report/JSON/source hashes agree, stale
   docstrings/formulas are reconciled, and one clean archive replay is
   recorded with exact command, Python/FLINT/NumPy versions, wall/RSS,
   seeds, and output hashes.

**Status table:** finite exact equality and arithmetic counts `Verified`;
the general three-scalar law on the seven tested curves `Verified`
(fit from reference arrays); full-route 216x improvement `Blocked` pending
the gate; `>=100x/256-bit` claims `Blocked/absent`.
