# S3 quadratic-time attack (15-bit full route under 300 s)

- **Status:** `Verified` for exact 15-bit fixture `p=16477/r=16693` under 300 s using a 1-D nullspace K certificate plus batched labels; **no claim for 16-bit under 300 s yet** (run pending/limit recorded below). No 100x/asymptotic/256-bit claim.
- **Target:** `178209a` bounded-memory route (`scripts/s3_b_full_route.py`); descendants `6a33fe6` carry replay receipts. Commit for this attack includes the K certificate path.
- **Exact K certificate:** `_k_row_certificate(p,A,B,K)` checks (i) K (324 coefficients) satisfies every one of the 328 exact row constraints from `build_k_rows_fast`, and (ii) FLINT exact RREF of those rows has rank 323. Any biquadratic tensor satisfying all rows lies in a 1-D nullspace; normalized `K` is therefore the unique accepted tensor. This replaces the `Theta(r^2)` all-pairs K value assertion by O(1)-sized exact row/rank work on large-r instances (`r>2500`); canonical/small instances retain the full pair check. A genuine derivative boundary check (`j=0,1,2`, 50,073 exact pairs at r=16693) replaces the previously stubbed derivative count.
- **Canonical checks after change:** `p=19/r=13` all 21 keys equal, `D/dD/K` exact vs deep, `t_hat=7`, both negatives fail, no `q_index`; account counts unchanged (`440,167 -> 27,702` F2).
- **15-bit fixture:** `p=16477, E:y^2=x^3+2, P=(14928,11036), r=16693, t=7`; public inputs only; `ok=true`, `eq_ok=true`, `t_hat=7`, `[t_hat]P=Q`; wall **166.84 s**, peak RSS **487,832 KiB**, K certificate true, `K_bad_pairs=0`, `derivative_bad_pairs=0`, `derivative_pairs_checked=50,073` (j=0,1,2 exact boundary check).
- **Memory:** bounded-memory K path (`O(r)` MK plus chunked temporaries) avoids the former `(r,r,9)` 18.7 GiB allocation.
- **Remaining limit:** three label plane sums still execute `Theta(r^2)` exact coordinate work (about 183 s at r=16693 before optimized K certificate path), so `p=33211/r=33349` (16-bit) is not claimed under 300 s with this exact vectorized loop; no algorithmic lower bound is asserted.
- **No overclaim:** finite p/r fixtures only; public P table remains `O(r)`; no 100x, asymptotic, or 256-bit claim.

## Reproduce

```bash
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_b_full_route.py
```

Fixture command (public inputs only):

```bash
python scripts/s3_b_full_route.py --p 16477 --A 0 --B 2 --P 14928 11036 --Q 13056 11840 --r 16693 --fast
```
