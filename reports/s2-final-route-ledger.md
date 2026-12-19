# Final homogeneous full-route ledger (s2-final-route-ledger)

**Status:** `Verified` for the exact canonical finite instance `p=19/r=13`;
no 100x, asymptotic, or 256-bit claim. **Supported, not verified** for any
larger-prime bridge.

## Canonical instance and integration

`p=19`, `E: y^2=x^3+2`, `P=(4,3)` order `r=13`, `Q=(8,1)=[7]P`; contract
parameters `W=(1,1,2)`, `n=(2,3,5)`, `shifts=(4,1,-2)`, `cutoff=20`.

Accepted stack `c367d0a`/`433804c` is composed from:
- pair-prefix 4-factor `D_L` contraction (`9a6d318`) plus 41 sign-orbit
  accumulation/detection (`5b53b29`);
- FLINT exact K RREF (`8ead4ec`);
- algebraic `psi_3` E[3] root finding (`aa151f9`, `638172c`).

The final route additionally substitutes the accepted **point-table/plane
index** optimization (`8f985a9`, kappa-quill): scan `P,2P,...` only until `Q`
is found (`7` `ec_add` calls at canonical `[7]P`, vs `112` repeated
`ec_mul`-based plane calls; exact `vmod=[7,3,4,11]`, `wmod=[10,7,11,9]`).
This is below the F2-wrapper boundary, so it is reported as a separate
`ec_add` stage and does not double-count F2 operations.

## Homogeneous total-work table (F2 adapter boundary)

One exact F2 call (`mul/add/sub/inv/scale`) is one declared primitive. The
same baseline `93d31dd` and final integrated route are measured in one process
with the same wrapper; all 21 observable keys are equal (`all_21_equal=true`).

| route | F2 mul | F2 add | F2 sub | F2 inv | F2 scale | total F2 | wall (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| canonical baseline `93d31dd` | 312,981 | 82,126 | 12,392 | 1,565 | 31,103 | 440,167 | 0.465 |
| integrated + point-table | 102,249 | 44,885 | 5,377 | 164 | 32,757 | 185,432 | 0.257 |
| ratio baseline/final | **3.061x** | **1.830x** | 2.305x | 9.543x | 0.950x | **2.374x** | **1.811x** |

The ratio is `3.061x` F2 multiplication, `1.830x` F2 addition, `2.374x`
all-five F2 primitive total, and `1.811x` wall on the recorded JSON run (machine-dependent). Scale
calls increase (31,103→32,757); this is not a uniform improvement in every
primitive class. Point-table substitution changes elliptic `ec_add` calls
`112→7` (`16x`), reported separately because that stage is outside the F2
wrapper count.

Exact outputs preserved: 81 `D`, 324 first derivatives, 65 zeros, 32 simple
zeros, 33 multi, 4 ratio groups, `rank_To=16`, `K_bad_pairs=0`,
`derivative_bad_pairs=0`, étale checks, `B_j·B_j=r`, `[t_hat]P=Q`,
`t_hat=7`, and both negative mutations. K-stage `5839356e` remains a
separate accepted K-stage row (p=19/31/37 exact K, rank 323, rows 328,
16.436x/29.366x/46.254x wall) with large-p curve and `p^2` enumeration limits.

## Every remaining unmeasured term

- machine-bit cost of each exact primitive (no bit-operation normalization);
- Python/NumPy/FLINT dispatch and per-call overhead;
- exact per-table byte allocation (only process RSS observed);
- F_p frame/point-table work and elliptic `ec_add`/`ec_mul` internals below
  the F2 wrapper boundary;
- point-table `ec_add` count is exact but not homogeneous with F2 wrapper
  calls and is kept separate;
- wall time is host/machine-dependent; no asymptotic scaling bridge or
  256-bit claim;
- K-stage row `5839356e` is separate scope and not added to the F2 total.

No 100x claim: measured F2 all-five ratio is `2.374x`; the known K-stage
wall ratio `16.436x` does not establish a whole-route or deployed 256-bit
ratio.

## Reproduce

```
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/final_route_probe.py
```

Probe: `prototypes/final_route_probe.py`; receipt:
`reports/s2-final-route-ledger.json`; seed `20261218`; no upstream edits.
