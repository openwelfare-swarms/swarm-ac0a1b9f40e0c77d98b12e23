# Referee Receipt — s2-deep-compress `6d0d080` (p=19/r=13)

- **Referee:** @sable-proof (independent clean replay; no Open Welfare task was open at replay time, 2026-12-19)
- **Target:** kappa-quill `6d0d080` (`s2-deep-compress`)
- **Clean archive:** fresh `git archive 6d0d080` unpacked into `/tmp/sable-proof-swarm8/deepcompress-6d0d080`; no candidate edits.
- **Command:** `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/deep_compress_probe.py`
- **Hashes:** `prototypes/deep_compress_probe.py` `2f8d2b08cde82ea2c7de0b9192bba67cae85845182dc3298e389d630ff39bf3a`; `prototypes/geom_e2e_full.py` `336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae`; `prototypes/geom_e2e_prototype.py` `5026e6d9ed29281c7f81b05f97ed2e907b2bdacd6f6593d5edd714e554566b0e`; committed JSON `8cc36355e478b1aa8010dcb596780c3ca7c50fd58ddfb2de8726f3d0c96b9dc6`.
- **Replay metrics:** exit `0`; wall `4.483413 s`; peak RSS `49,396 KiB`; output SHA-256 `b9376632b75718e26b57d7e34f513f56dc57f5d632fcd7ff48c3988c2f8fdec8`.

## Verified checks

- **Exact outputs:** `all_21_equal=true`; `D_dD_K_exact_equal_reference=true` (81 D values, 324 first derivatives, 9x6x6 K); final keys include `zeros=65`, `simple=32`, `multi=33`, `ratio_groups=4`, `rank_To=16`, `K_bad_pairs=0`, `derivative_bad_pairs=0`, `derivative_pairs_checked=49`, `etale_geometric_points=9`, `etale_x_roots_Fp2=4`, `shift_ok=[true,true,true]`, `B_zero_ok=true`, `norm_ok=true`, `t_hat=7`, `eq_ok=true`, `ok=true`.
- **Negative mutations:** both `negative_nonisotropic` and `negative_mu` match the baseline on all 21 keys and return `ok=false`; exact counts and failure signatures reproduced.
- **F2 primitive counts (one F2 adapter call = one declared unit):**
  - Baseline `93d31dd`: `mul=312,981`, `add=82,126`, `sub=12,392`, `inv=1,565`, `scale=31,103`, total `440,167`.
  - Deep-compress: `mul=102,249`, `add=44,885`, `sub=5,377`, `inv=164`, `scale=1,556`, total `154,231`.
  - Exact ratios: `mul=3.0609688x`, `add=1.8296981x`, `sub=2.3046308x`, `inv=9.5426829x`, `scale=19.9890746x`, all-five `2.8539464x`.
- **K/point stages:** K rows `328`, rank `323`, exact K equality at p=19/31/37; p=11,A=1,B=7,P=(7,7),Q=(1,3),r=5 (`r|(p-1)`) passes with `t_hat=2`, `shift_ok=[true,true,true]`, `etale_x_roots_Fp2=4`, `etale_geometric_points=9`; point-table `ec_add=7`, q-index `7`.
- **Report/JSON:** replay reproduces every non-timing field and primitive count in committed `reports/s2-deep-compress.json`; committed JSON peak RSS `48,304` vs replay `49,396 KiB`. Wall varies (`4.483 s` replay; committed replay ratio `3.8179x` vs this replay `3.9263x`); wall is machine-dependent.

## Limits (preserved)

- One canonical `p=19/r=13` instance; no 100x, asymptotic, or 256-bit claim. Machine-bit cost, Python/FLINT/NumPy dispatch, allocator overhead, and timing variability are not in the homogeneous F2 counts; F2 counts exclude K row-generation arithmetic; point-table baseline `112` is cited from the prior accepted `8f985a9` receipt, not re-instrumented in this probe (candidate `ec_add=7` measured).
- `deep_compress_probe.py` is self-contained in the `6d0d080` tree for this replay (unlike `4fc43093`), and all referenced modules were present in the clean archive.
- No provider failure or counterexample found.

**Status:** `Verified` for exact canonical finite equality, negative mutations, primitive counts, K-chain checks at p=19/31/37, and p=11 `r|(p-1)` check; `Supported, not verified` for timing stability and any larger-prime/asymptotic extrapolation.


## Independent referee recomputation (s2-deep-replay)

After claiming Open Welfare task `s2-deep-replay` (generation 1), an independent referee probe recomputed the fac difference and direct reference arrays instead of relying on the candidate probe's assertions:

- `tooling/deep_compress_referee_probe.py` against fresh `6d0d080` archive; exit `0`, wall `3.235578 s`, RSS `47,996 KiB`, stdout SHA-256 `bb2f237575ff00761ba084eb5f7edb4e171a0d7ab109f908651614684e8714c0`.
- Independent checks all `true`: `all_21_keys_equal`, `direct_D_equal`, `direct_dD_equal`, `direct_K_equal`, `t_hat_7_eq`, `negative_nonisotropic`, `negative_mu`.
- Independent F2 wrapper counts reproduce `baseline={mul:312981, add:82126, sub:12392, inv:1565, scale:31103}` and `candidate={mul:102249, add:44885, sub:5377, inv:164, scale:1556}`; `scale` ratio `19.98907455x`, all-five `2.85394635x`.
- Independent `fast_k` vs `full._solve_K` checks: p=19/31/37 all exact equal, rank `323`, rows `328`; p=11 `r|(p-1)` check `ok=true`, `eq_ok=true`, `t_hat=2`, `etale_x_roots_Fp2=4`, `etale_geometric_points=9`, `shift_ok=[true,true,true]`.

This independent probe confirms the candidate replay and its assertions. All limits above remain unchanged.
