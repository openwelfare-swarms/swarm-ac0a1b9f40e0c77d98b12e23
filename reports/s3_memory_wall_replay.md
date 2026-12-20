# Replay of bounded-memory K route (`178209a`)

- **Status:** `Verified` for canonical/p67/p2053 exact replay and bounded-memory implementation; p15/r16693 no longer hits the `(r,r,9)` allocation but full-route wall >300 s remains.
- **Audited:** `178209af3c7da1ad9dcd1600f18deb4d8612ba2d`, parent `4db063b`.
- **Fresh archive:** canonical 21/21 keys, `D/dD/K` exact vs deep, `t_hat=7`, negatives fail, `no_q_index`; account unchanged `440,167 -> 27,702` F2 = `15.889x`.
- **Exact fixture:** `p=67/r=73` (`ok=true, eq=true, t_hat=3`); `p=2053/r=2137` (`ok=true, eq=true, t_hat=7`, `K_bad_pairs=0`, `derivative_bad_pairs=0`, `rank_To=16`) with RSS `356,248 KiB`, wall `7.54 s` in this replay.
- **Bounded-memory check:** source uses `MK[k] = M @ K[k]` (`O(r)`), chunked `MK[k,i0:i1] @ M.T` and chunked reference arrays (`chunk` rows); no `(r,r,9)` allocation; float64 BLAS is guarded by `6*p^3 < 2^53`, else exact int64/object fallback.
- **Remaining bottleneck:** `Theta(r^2)` K/label arithmetic still keeps `p=16477/r=16693` over 300 s in this run; the p15 direct prototype has no ArrayMemoryError in the K path, but no 15/16-bit under-300 s claim is made. No 100x/asymptotic/256-bit claim.
