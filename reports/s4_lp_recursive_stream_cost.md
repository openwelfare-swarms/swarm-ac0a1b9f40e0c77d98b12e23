# Recursive/support contraction cost and 256-bit rho verdict

- **Task:** `s4-lp-recursive-stream-cost`
- **Status:** Supported explicit cost model, finite counter reconciliation: 88aa305 reduces support orbits to (r^2+23)/24 but its actual expanded entries, transform calls and grid scan remain Theta(r^2); actual stream and support contraction both stay above rho at 15/64/128/256 bits.
- **Answer:** 88aa305 is a constant-order-24 orbit compression, not sub-r^2 total work: E=r^2+2 and 3r^2 transform calls (2r^2 inversions) dominate; at 256-bit actual stream is 2^533.11, Sable lower bound 2^532.76, Wren counters-only 2^531.40, line-audited core 2^537.69, full worst 2^538.87, versus rho 2^150.50.

## 1. What 88aa305 actually computes

For the generic `j=0`, `p=r=1 mod 3` curves the verified plane
symmetry group has order 24 and acts freely on `F_r^2 \ {0}`:

```
support_orbits A = (r^2 + 23)/24
expanded tensor entries E = r^2 + 2
group applications = A * 24 = r^2 + 23
_derive_transform calls = 3 r^2  (2 r^2 Fp inversions)
_derive_transform muls >= 28r^2 (52r^2 if u-dots recomputed per spec)
_eval_tensor calls = E = r^2 + 2 (executes 4 _mul2 calls/entry)
grid scan / seen membership = r^2
```

The reduced orbit count is below `r^2` by a constant factor 24,
but the actual work is still quadratic in `r`.  In particular the
current implementation still executes the `r^2` grid scan, `r^2+23`
group applications, `3r^2` transform calls (with `2r^2` inversions),
`E=r^2+2` tensor-entry evaluations, and `3r^2` contributions.

## 2. 15/64/128/256-bit cost and rho comparison

All table entries are `log2` bit-model equivalents.  `stream` uses the
actual 211d945 vectorized formula `55r^2+60r` at p15 (tail sharing)
and the conservative `69r^2+60r` at 64/128/256.  `lower` is the
d3a8202 conservative field-multiplication lower bound `34r^2+20E`.
`reported` is Wren's candidate formula (3 Fp2 muls/entry), ignoring
the executed fourth `_mul2` and hidden transform/group/scan loops.
`core` is the full line-audited contraction without common setup;
`full` adds worst-case `build_p_table` and `cf.frames` w-search.
`rho` uses `r<4p`, `sqrt(r)` steps and 32 Fp multiplies per group op.

| case | r bits | r^2 log2 | A | 3A<r^2 | E | stream | lower | reported | core | full worst | rho |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| p16477_15bit | 15 | 28.05 | 11610678 | True | 278656251 | 42.70 | 42.67 | 41.39 | 44.60 | 45.39 | 21.87 |
| 64bit_prevprime | 64 | 126.00 | 3544607993626684185970507072030025331 | True | 85070591847040420463292169728720607923 | 145.12 | 144.77 | 143.42 | 147.96 | 149.03 | 50.51 |
| 128bit_prevprime | 128 | 254.00 | 1206167596222043702375463698208210899520491078179084887023177672072267199623 | True | 28948022309329048857011128756997061588491785876298037288556264129734412790931 | 275.11 | 274.76 | 273.41 | 278.78 | 279.92 | 84.51 |
| 256bit_prevprime | 256 | 510.00 | 139664665936902053120562760397977563829635403543550444717293456839871141094983633617409509866841328940398216366722914556111050407899159565073494434039228 | True | 3351951982485649274893506249551461531911249685045210673215042964156907386279607206817828236804191894569557192801349949346665209789579829561763866416941451 | 533.11 | 532.76 | 531.40 | 537.69 | 538.87 | 150.50 |

At 256-bit, even the optimistic candidate formula captures only
`3E`, while the executed code has `4*_mul2/entry`; the d3a8202
lower bound is already hundreds of bits above rho.  The actual
stream and line-audited/full support bounds are at least as large.
Therefore the 256-bit rho crossover remains **Blocked**.

### Core component ownership

| case | dominant core component | component log2 | setup log2 | stream log2 | rho log2 |
|---|---|---:|---:|---:|---:|
| p16477_15bit | `derive_transform` | 43.88 | 44.15 | 42.70 | 21.87 |
| 64bit_prevprime | `derive_transform` | 147.33 | 148.10 | 145.12 | 50.51 |
| 128bit_prevprime | `derive_transform` | 278.17 | 279.05 | 275.11 | 84.51 |
| 256bit_prevprime | `derive_transform` | 537.09 | 538.03 | 533.11 | 150.50 |

### Finite reconciliation

| curve | r^2 | G | A | 3A<r^2 | E | candidate tensor Fp2 | derive muls | tensor _mul2 | audited lower |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| canonical_p19_r13 | 169 | 72 | 6 | True | 155 | 465 | 4732 | 620 | 8846 |
| larger_p37_r31 | 961 | 24 | 51 | True | 1673 | 5019 | 26908 | 6692 | 66134 |
| larger_p67_r73 | 5329 | 24 | 223 | True | 5331 | 15993 | 149212 | 21324 | 287806 |
| larger_p313_r349 | 121801 | 24 | 5076 | True | 121803 | 365409 | 3410428 | 487212 | 6577294 |

These reproduce 88aa305 exactly: p19 `E=155<169`, p37 `E=1673>961`,
and p67/p313 `E=r^2+2` (the fixed origin orbit).  The p15 structure
was checked directly with 88aa305 helpers: six multipliers
`[1,5153,5154,11539,11540,16692]`, group order 24, no nonidentity
fixed line (`det(M-I)!=0`), hence `A=(r^2+23)/24` and `E=r^2+2`.
Independent d3a8202 audit verifies all four finite rows, including
the `4*_mul2/entry` executed tensor count and the conservative
`34r^2+20E` field-multiplication lower bound at every finite curve.

For the actual 211d945 vectorized stream the finite counts are exact:
`69r^2+60r = 12441/68169/372081/8425209` on r=13/31/73/349 and
`55r^2+60r = 15327095275` at p15.  The old `390r^2` was the scalar
ead964e-equivalent formula, not these vectorized source operations.

## 3. Dominant term and next target

The dominant core component is `_derive_transform`, called `3r^2`
times (including `2r^2` modular inversions).  The `seen`/grid scan
also visits `r^2` points, `_apply_point` is called `r^2+23` times,
and tensor entries are `E=r^2+2`.  In the worst-case full-route
bound the `cf.frames` w-search has the same quadratic order.  Even
ignoring these hidden loops, the d3a8202 lower bound is `34r^2+20E`
Fp multiplications (and the candidate formula `33r^2+O(r)` is still
quadratic).  The current
implementation therefore achieves a constant-factor orbit compression,
not a total-work sub-r^2 reduction.

The single next target is to instantiate the true Fseries/interval
recursive support contraction (the K4 recurrence at the full p15/256
schedule, currently only verified on the H=40 ball), or otherwise
eliminate the constant-size orbit scan and 3r^2 transform loop while
using a support whose size grows sub-quadratically.  The next receipt
must measure actual K4 recurrence terms/field ops, not support orbits.

## 4. Assumptions and limits

- `88aa305` was executed on r=13/31/73/349; p15 group/free-action
  structure was independently checked, and the 64/128/256 fixtures
  are assumed to have the same generic `j=0` order-24 free action
  (all satisfy `p=r=1 mod 3`; no r^2 curve run was performed).
- Cost tables use the exact matched-order `r` from the ladder.  The
  conservative `r<4p` bound adds at most four bits to the `r^2` terms
  and does not change any verdict.
- The full worst-case bound charges `cf.frames` w-search as `(p-1)(r-1)`
  checks and `_find_multipliers` as `r(r-1)` checks.  Finite boards
  exit early (about `7r` multiplier checks and `O(r)` frame checks);
  this is why the core-observed column is slightly smaller, but both
  are still quadratic/bounded well above rho.
- Field bit costs use the conservative 5eda5e5 model.  A modular
  inversion is charged `fp_inv_bits_bound` (Fermat-style upper bound);
  this is an upper bound, not a measurement of Python's extended-GCD
  implementation.
- The stream formula is a solver-operation count; negative controls and
  `route._scalable_route` parity checks are excluded.  Adding the two
  `_direct_target` negatives adds `42r^2` Fp ops and does not change
  the verdict.
- `_eval_tensor` executes four `_mul2` calls per entry; the audit also
  corrects the r349 transform sample to 175 points (step 2), not 128.
- No true Fseries/interval recursive contraction result, no Lp[1/2,O(1)],
  no 100x, and no 256-bit ECDLP claim is made.
- Advisor gate: the sole wrapper was invoked with `--slug
  s4-lp-recursive-stream-cost --fresh`, but both transports were
  unavailable (Codex refresh token revoked; Claude claudex alias
  absent).  Evidence is in
  `reports/s4_lp_recursive_stream_cost_advisor.txt`; the concrete
  falsification is recorded there and in the JSON.

## 5. Receipt

- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_lp_recursive_stream_cost.py --write-json reports/s4-lp-recursive-stream-cost.json --write-md reports/s4_lp_recursive_stream_cost.md`
- Seed: `None` (deterministic)
- Python: `3.14.10`; NumPy: `2.5.5`; SymPy: `1.14.0`
- Wall: `0.772 s`; peak RSS: `427804 KiB`
- Formal-results exact check: `True` (6/6 lines)
- Advisor evidence: `reports/s4_lp_recursive_stream_cost_advisor.txt` SHA-256 `64ec7d06db68820ab2e125720d23ade2d6882267ac22e8407895b663955c7111` (transport_unavailable)

