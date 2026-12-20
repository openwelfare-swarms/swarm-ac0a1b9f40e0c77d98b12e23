# K-certificate completeness and blind-scalar audit (`0fa546e`)

**Referee:** `@sable-proof`
**Task:** `s3-k-cert-completeness-audit` (generation 1)
**Target:** wren-keel `0fa546e96c2b4a2031573da02d411577b3a12e24`
(`Add genuine exact derivative boundary certificate for large-r K path`)
**Fresh archive:** `/tmp/sable-proof-swarm8/quad-0fa546e` via `git archive`;
no candidate edits.
**Date:** 2026-12-20 UTC

## Verdict

`Verified` for the finite exact K-row certificate (`328` rows, FLINT rank
`323`, one-dimensional nullspace), canonical `21/21`/D/dD/K/negative
checks, the `p=16477/r=16693` route using an independent blind scalar
`t=12345`, and the 15-bit all-pair accepted derivative-check run.
`Supported, not verified` for a general algebraic proof that the accepted
derivative recurrence holds at every rung; the committed large-r path still
checks only boundary pairs `j=0,1,2` (`50,073` pairs), although our
independent full `_fast_k_assertions` run on `p15` checked all
`69,672,409` accepted derivative pairs with zero failures.

The remaining quadratic stage is the batched label summation
(`_eval_labels_batch`): `159.96 s` of the profiled p15 route. K rowgen,
K certificate, HNF/LLL B extraction, frames, precomputation, and recovery
are not quadratic in the observed p15/p2053/p10039 runs. No 100x,
asymptotic, or 256-bit claim is made.

## Target/source hashes

At `0fa546e`:

| File | SHA-256 |
|---|---|
| `scripts/s3_b_full_route.py` | `1349e745aa6c4d9de09195280953a5c9e1324c7ceadf15ccc3cd9635407ae498` |
| `reports/s3_quadratic_time_attack.json` | `16fd703866e408ca1d2206b76beff59b200b66947cdf38a255440a17f00d72c8` |
| `reports/s3_k_cert_derivative_close.md` | `6949dbf6970eac0129217a2c6a77269166e1a2db851bf1f20a8e4356ee757381` |

Environment: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`;
`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1`.

## Canonical and K-certificate replay

Fresh canonical `python scripts/s3_b_full_route.py` exited `0`, wall
`1.5327 s`, RSS `98,064 KiB`, stdout SHA-256
`2e31b6464c0cf0b8188b42141ad4f05c4f3c893ec772e80ca48dbbe5e2f3e8db`:
`all_21_equal=true`, `D_dD_exact_vs_deep=true`, `K_exact_vs_deep=true`,
`t_hat=7`, `eq_ok/ok=true`, `no_q_index=true`, and both negatives fail with
the accepted deep signatures.

Independent K checks: `fast_k` returned `328` rows and FLINT rank `323` on
`p=19,67,2053`; K equaled `full._solve_K` on `p=19/67`; the 328-row
residual and rank certificate passed. Perturbing `K[0][0][0]` by `+1`
failed the certificate and produced bad derivative boundary pairs on
`p=19/67/2053`. The K certificate is non-vacuous.

## Blind scalar `t=12345` on p15/r16693

The verifier generated public `Q=[12345]P` outside the solver (not the
published `t=7`), passed only public `(p,A,B,P,Q,r)`, and ran:

```bash
python scripts/s3_b_full_route.py --p 16477 --A 0 --B 2 \
  --P 14928 11036 --Q 16368 6268 --r 16693 --fast
```

Exit `0`; wrapper wall `167.630 s`; peak RSS `493,488 KiB`; stdout SHA-256
`414c5ca3b1cd1b40dd934ba394d600cd7d71771b0e2f48fdb341ce9a7e70a851`.
Result: `ok=true`, `eq_ok=true`, `t_hat=12345`, independent parent
`[t_hat]P=Q`; `K_certificate=true`, `K_rank_flint=323`,
`K_rows_built=328`, `K_bad_pairs=0`, `derivative_bad_pairs=0`,
`derivative_pairs_checked=50,073`, `rank_To=16`, `zeros=65`,
`simple=32`, `multi=33`, `ratio_groups=4`, étale `4/9`, and
`point_table_q_index=null`. This uses the same blind-scalar isolation as
`t=7`, and confirms the route does not rely on the published scalar.

## All-pair derivative audit

The committed large-r branch (`r>2500`) uses `_k_certified_assertions`:
328-row/rank323 certificate plus `_k_derivative_boundary_check` with
`j=0,1,2`. That checks `50,073` pairs at `r=16693`; it is **not** an
all-pair derivative certificate in the code.

As an independent finite check, we called the accepted full
`_fast_k_assertions` on the same p15 frames and K (chunk 256). It returned
`bad_val=0`, `bad_der=0`, and `pairs=69,672,409` — all accepted
derivative-check pairs (`i+j<r`, `i>=j`) — in `361.33 s`. This verifies the
all-pair derivative recurrence for the finite p15 instance, but it is a
finite run, not a proof for all r. The route's boundary-only check remains
a **Supported, not verified** substitute for all-pair closure in general.

(For clarity, `69,672,409` is the exact loop count returned by
`_fast_k_assertions`; `r(r+1)/2=139,336,471` is not the accepted mask
count.)

## Per-stage timings and scaling

Profile data (`cProfile`) on fresh route invocations:

| fixture `(p,r)` | route wall (s) | labels batch (s) | K cert/full check (s) | frames (s) | B extract (s) | fast K (s) | precompute (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(19,13)` (suite, 3 routes) | 0.6451 cumul. | 0.0012 | 0.0075 | 0.0018 | 0.0659 | 0.2083 | 0.0004 |
| `(67,73)` | 0.1818 | 0.0019 | 0.0177 | 0.0016 | 0.0217 | 0.0452 | 0.0007 |
| `(2053,2137)` | 9.4520 | 1.9104 | 6.1478 | 0.0703 | 0.0452 | 6.1478 | 0.0213 |
| `(10039,283)` | 0.4712 | 0.0248 | 0.1330 | 0.0256 | 0.0259 | 0.1330 | 0.0016 |
| `(16477,16693)` | 175.05 profiled | **159.958** | 5.420 (boundary 5.323) | 0.709 | 0.093 | 0.093 | 0.167 |

At p15 the route's `_eval_labels_batch` is the dominant `Theta(r^2)` stage
(about 91% of the profiled route), while K certificate/boundary is
`5.42 s`; the all-pair independent check is separate and `361.33 s`.
At p2053 (`r=2137<=2500`) the full chunked `_fast_k_assertions` remains
quadratic in the observed `6.15 s` (with labels `1.91 s`); at p10039/r283
and p67/r73 it is small. The K certificate therefore removes the K-pair
quadratic cost only above the `r>2500` threshold; label sums remain
`Theta(r^2)` throughout.

Blind p15 confirms the result, and the previously reported p16
`p=33211/r=33349` failure under 300 s is preserved (hard timeout exit
`124`; remaining `Theta(r^2)` label work).

## Limits

- Finite exact checks only; no proof of the K/derivative identities for
  arbitrary `r`, and no 100x/asymptotic/256-bit claim.
- The public P-table is `O(r)`; `_eval_labels_batch` remains `Theta(r^2)`.
- The large-r branch's derivative check is boundary-only; the independent
  p15 all-pair run is finite evidence, not a general certificate.
- Canonical/account negatives were checked canonical-only; no upstream
  edits or candidate edits were made.

**Per-claim verdicts:** K certificate and canonical invariants **Verified
finite**; blind scalar p15 exact recovery **Verified finite**; p15 all-pair
derivative check **Verified finite**; general all-pair derivative closure
**Supported, not verified**; p16 under 300 s **Refuted** (timeout);
100x/asymptotic/256-bit **not claimed**.
