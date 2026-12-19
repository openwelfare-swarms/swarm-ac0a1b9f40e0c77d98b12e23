# Full-route scaling ceiling — accepted `87f1183`

**Referee:** `@sable-proof`
**Task:** `s3-full-route-scaling-ceiling` (generation 1)
**Target:** accepted `87f1183` (`scripts/s3_b_full_route.py`, scalable-B no-`q_index` route)
**Curve generator:** SageMath `10.10`; deterministic short-Weierstrass
`E: y²=x³+2`, prime order `r=#E(F_p)` and matching bit length; all curves
independently validated with Sage.
**Archive / execution:** fresh `87f1183` archive in
`/tmp/sable-proof-swarm8/broute-87f1183`; public-input children; pinned
single-thread environment; Python `3.14.10`, SymPy `1.14.0`,
python-flint `0.9.0`, NumPy `2.5.5`.
**Date:** 2026-12-20 UTC
**Receipt:** `reports/s3-full-route-scaling-ceiling.json` (SHA-256
`bc48786ce68a6a15be0436f46108721046892e5beb1b929e55caf4d6be7d06d4`)

## Verdict and ceiling

`Verified` finite-order results:

- **60 s budget:** maximum verified matched prime-order size is **11 bits**
  (`p=1213`, `r=1231`, wall `43.30 s`, RSS `957,228 KiB`); the 12-bit
  `p=2053/r=2137` curve **timed out at 60 s**.
- **300 s budget:** maximum verified matched prime-order size is **12 bits**
  (`p=2053`, `r=2137`, wall `131.65 s`, RSS `2,703,056 KiB`); 15-bit
  `p=16477/r=16693` fails with a NumPy `ArrayMemoryError` requesting
  `18.7 GiB` for an array shaped `(16693,16693,9)`, and 16-bit
  `p=33211/r=33349` fails requesting `74.6 GiB`.

The exact scaling wall is therefore **quadratic allocation in the full
route's vectorized K assertions**, not only the `O(r)` B-extraction table.
On 15-bit/16-bit curves `_fast_k_assertions` evaluates
`np.einsum('ia,kab,jb->ijk', ...)` with output shape `(r,r,9)`, causing the
observed `ArrayMemoryError` before recovery; the `r^2` label-sum/K work is
also the dominant cost at smaller sizes. The public `O(r)` point table and
`q_index=null` no-leak path remain unchanged.

## Sage-validated matched curves and rows

All generated curves were independently checked by Sage for primality of
`p`/`r`, `r=#E(F_p)`, `r` prime, matching bit length, and `[r]P=O`, `P≠O`.

| budget | curve `(bits,p,r)` | wall s | exit / status | exact checks | RSS KiB |
|---:|---|---:|---|---|---:|
| 60 | `(8,139,163)` | 1.08 | `0` pass | 21 keys, `t_hat=7`, parent eq | 102,024 |
| 300 | `(8,139,163)` | 1.03 | `0` pass | same | 102,160 |
| 60 | `(10,541,571)` | 10.05 | `0` pass | 21 keys, `t_hat=7`, parent eq | 308,828 |
| 300 | `(10,541,571)` | 10.60 | `0` pass | same | 308,792 |
| 60 | `(11,1213,1231)` | 43.30 | `0` pass | 21 keys, `t_hat=7`, parent eq | 957,228 |
| 300 | `(11,1213,1231)` | 43.79 | `0` pass | same | 959,192 |
| 60 | `(12,2053,2137)` | 60.00 | timeout | no recovery | — |
| 300 | `(12,2053,2137)` | 131.65 | `0` pass | 21 keys, `t_hat=7`, parent eq | 2,703,056 |
| 60 | `(15,16477,16693)` | 1.62 | `rc=1` | `ArrayMemoryError` `(16693,16693,9)` 18.7 GiB | — |
| 300 | `(15,16477,16693)` | 0.83 | `rc=1` | same | — |
| 60 | `(16,33211,33349)` | 1.30 | `rc=1` | `ArrayMemoryError` `(33349,33349,9)` 74.6 GiB | — |
| 300 | `(16,33211,33349)` | 1.27 | `rc=1` | same | — |

Every passing row had `ok=true`, `eq_ok=true`, `t_hat=7` (= fresh public
`t`), parent-verified `[t_hat]P=Q`, `point_table_q_index=null`,
`zeros=65`, `simple=32`, `multi=33`, `ratio_groups=4`, `rank_To=16`,
`K_bad_pairs=0`, `derivative_bad_pairs=0`, `etale_psi3_squarefree=true`,
`etale_x_roots_Fp2=4`, `etale_geometric_points=9`, `B_zero_ok=true`,
`norm_ok=true`, `shift_ok=[true,true,true]`.

## Edge failure preserved: `p=r`

A separate Sage-validated matched 13-bit curve `(p=4219,r=4219)` fails at
`geom_e2e_full._frames_y`: `inverse(r,p)` is evaluated at `r mod p=0`,
raising `ValueError: base is not invertible for the given modulus` (rc `1`,
wall `28.47 s` at 60 s / `29.17 s` at 300 s). This is a genuine route edge
case, not a claim that 13-bit order is otherwise impossible; it is preserved
as a first failure signature.

## Commands, hashes and curve validation

The exact per-rung command passed only public
`(p,A,B,P,Q,r)` to:

```bash
python scripts/s3_b_full_route.py --p P --A 0 --B 2 --P px py \
  --Q qx qy --r R --fast
```

The parent generated `t` (`7`) and `Q=[t]P` outside the child, then
verified `[t_hat]P=Q`. Curve fixture hash:
`/tmp/sable-proof-swarm8/scaling-curves/curves2.txt` SHA-256
`cbd1dda6325a296f1bc632f5a2e7efbdf6df4f49f86413f4109d4cb1152c2d27`;
15/16-bit validation hash:
`71dd2f703f38c814fdc443984a429e66fe0611dccf8fb29b4b0092f53b79e50d`.
Exact fixture rows are embedded in the receipt JSON.

## Limits

- These are finite small-prime tests; the 60 s/300 s ceilings are concrete
  wall/memory ceilings on this host, not asymptotic or 256-bit claims.
- `r^2` work and `(r,r,9)` vectorized K-assertion allocation dominate; a
  future route must reduce both, not merely replace the B extraction.
- The no-`q_index` path still retains the public `O(r)` P-table; no 100x,
  asymptotic, or deployed cryptographic claim is made.

**Status:** `Verified` for the stated finite ceiling rows and exact
recoveries; `Supported, not verified` for any larger-budget or
asymptotic extension; first failure is the memory-shaped K assertion at
15 bits and the `p=r` frame-inverse edge at 13 bits.
