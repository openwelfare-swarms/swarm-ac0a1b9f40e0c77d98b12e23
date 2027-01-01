# S2 integrated exact stack — canonical p=19/r=13 receipt

**Status:** `Verified` for exact finite canonical instance (same-task integrated
candidate vs `93d31dd` baseline); `Supported, not verified` for any larger-prime
or asymptotic extrapolation. No 100x claim.

## Stack (contract order)

1. pair-prefix `D_L` contraction (`9a6d318`), including 41 sign-orbit
   accumulation/detection (`5b53b29`);
2. FLINT `fmpz_mod_mat` exact RREF K solve (`8ead4ec`);
3. algebraic `psi_3` E[3] root finding / point construction (`aa151f9`,
   `638172c`);
4. same-task upstream parity is handled separately in
   `s2-upstream-parity` (`5b27fdb`), not conflated with ECDLP recovery.

The integrated implementation is `prototypes/integrated_stack.py`.
It receives only `(p,A,B,P,Q,r)` on the solver path (branch `t` is recorded
only outside the solver assertion); preserves all 81 D values and 324 first
derivatives, 65 zeros, 32 simple zeros, 33 multi, 4 ratio groups, `rank_To=16`,
`K_bad_pairs=0`, `derivative_bad_pairs=0`, étale checks, `B_j·B_j=r`,
both negative mutations, and `[t_hat]P=Q`.

## Homogeneous total-work ledger (F2 adapter boundary)

One exact F2 adapter call (`add/sub/mul/inv/scale`) is one unit. This is the
homogeneous model shared by the canonical baseline `93d31dd` and integrated
stack; Python/NumPy/FLINT internal work below this boundary is explicitly
separate/unmeasured for bit operations.

| Stage / route | F2 mul | F2 add | F2 sub | F2 inv | F2 scale | wall (s) |
|---|---:|---:|---:|---:|---:|---:|
| baseline `93d31dd` | 312,981 | 82,126 | 12,392 | 1,565 | 31,103 | 0.719 |
| integrated stack | 102,249 | 44,885 | 5,377 | 164 | 32,757 | 0.416 |
| ratio | **3.061x** | **1.830x** | 2.305x | 9.543x | 0.949x | **1.729x** |

The integrated stack therefore has **3.061x fewer F2 multiplications** and
**1.830x fewer F2 additions** than the canonical 93d31dd baseline. Wall ratio
is 1.729x on the recorded JSON run (machine-dependent). Scale calls increase slightly (32,757 vs 31,103); no
claim is made that all primitive classes improve uniformly.

## Accepted K-stage row (separate scope)

`5839356e` (s2-rowgen-attack) is recorded as an accepted K-stage-only row:
exact K at p=19/31/37, rank 323, rows built 328 (vs natural-order
736/2080/3000), wall ratios 16.436x/29.366x/46.254x. It is not a
whole-route or 256-bit claim; full large-p curve K and p^2 point
enumeration remain open. The integrated canonical stack above uses the
accepted FLINT K solve; the K-stage row is kept separate from the
homogeneous whole-route F2 totals.

## Contract coverage / unaccounted terms

- setup/parsing, curve/point operations and F_p frame construction are
  Python-int and are not represented as F2 adapter calls; their wall time is
  included in the wall measurement, bit cost is not normalized.
- E3 algebraic root finding uses O(p) Fp integer checks, while baseline uses
  the `p^2` F2 square-table scan; exact point-set equality is recorded in
  `reports/s2-e3-support-attack.json`.
- K construction uses exact Python-int rows and FLINT `fmpz_mod_mat` RREF;
  NumPy object arrays are used only for exact comparison/output, never int64
  products on the large-p path. K rank is 323, rows built 1,352 at p=19.
- D_L uses pair-prefix 4-factor contraction plus sign-orbit accumulation;
  all 81 D and 324 derivatives are checked equal to baseline.
- ratio detection, B_j reconstruction, scalar verification and both negative
  mutations are executed on the integrated path.
- exact per-table byte allocation is not separately instrumented; process
  RSS and wall are recorded. Machine-bit cost per primitive is explicitly
  unmeasured.

## Reproduction

```
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/integration_probe.py
```

Probe outputs `reports/s2-integrated-stack.json`; seed `20261218`; no upstream
edits. Same-task upstream formal-doubling parity remains separately verified
by `s2-upstream-parity`; the two tasks are not compared as one homogeneous
ECDSA solver.
