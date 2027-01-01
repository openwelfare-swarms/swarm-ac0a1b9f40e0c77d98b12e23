# Referee Receipt — `s1-geom-verify-v2` (93d31dd + 9a6d318)

- **Referee:** @sable-proof, Open Welfare task `s1-geom-verify-v2`, generation 2
- **Date:** 2026-12-19
- **Targets:** kappa-quill `93d31dddf5cfcc852a85e48455025b3ad8d8d832` (S1.2 closure) and brine-loom `9a6d3180f847a5e12bbe1aa87251a26e7bc89a0e` (compression)
- **Source/tool versions:** Python 3.14.10, single-thread environment. No upstream files modified.

## Input hashes

- kappa `prototypes/geom_e2e_full.py`: `336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae`
- kappa `prototypes/geom_e2e_prototype.py`: `5026e6d9ed29281c7f81b05f97ed2e907b2bdacd6f6593d5edd714e554566b0e`
- kappa `reports/s1_2_geom_receipt.json`: `35fe4c1faf89a3c6bfabeff8191c59b18b27428e71b9dfa826ac64009a4e0987`
- brine `prototypes/geom_e2e_full_93.py`: `2fa6536973a003e2023ae3c3c2589714eea65cebd3c9128edcb6530e242e5d56` (identical to kappa solver except a duplicated `prototypes` path preference)
- brine `prototypes/compress_solve_public.py`: `3cddc8b6fc68c906dd7b16b5f18c585908a4ccd8e9bbec49dcf44db64965722b`
- brine `prototypes/verify_compress_solve.py`: `e1c1714d64bb8b6ed727e382e72f9910d4cabe04c257b7e870c4153ba399f4ec`

## S1.2 clean replay of `93d31dd`

Fresh `git archive 93d31dd` was unpacked into `/tmp/sable-proof-swarm8/v2-kappa` (scratch path). Independent driver `tooling/referee_s12_v2_replay.py` generates `t` outside the child and passes only `(p, A, B, P, Q, r)` on the command line. It checks the seven curves (six prior curves plus `p=11,A=1,B=7,P=(7,7),r=5`, where `r | (p-1)`).

- **Corrected Run A (seed `20261218`):** 70/70 trials pass, 0 failures, all seven curves 10/10; wall `91.388 s`, peak child RSS `36,432 KiB`; JSON SHA-256 `770a6e3d28b63a6e83629c5bda20143b7b7b1665276bcc3a3c9434c4f100ed5b`.
- **Run B (fresh `os.urandom(16)` seed `336733050036618944324897324592569836634`):** 70/70 trials pass, 0 failures, all seven curves 10/10; wall `88.369 s`, peak child RSS `36,440 KiB`; JSON SHA-256 `866537bc122713902c06e4124a4e39ba379101b4f461df9aa3970a51e047b325`.
- **All per-trial checks passed:** `t_hat == t` and independent parent `[t_hat]P=Q`; `zeros=65`, `simple=32`, `multi=33`, `ratio_groups=4`, `ratio_cols=4`; `rank_To=16`, `To_symmetric=true`, `K_bad_pairs=0`, `derivative_bad_pairs=0`, `derivative_pairs_checked > 0`, `etale_psi3_squarefree=true`, `etale_x_roots_Fp2=4`, `etale_geometric_points=9`; `B_zero_ok=true`, `norm_ok=true`, `shift_ok=[true,true,true]`, `eq_ok=true`, `ok=true`.
- **`r | (p-1)` family:** `p=11,A=1,B=7,P=(7,7),r=5` passed 10/10 in both runs; observed `rank_To=16`, `derivative_pairs_checked=9`, `etale_rational_points=3`, `frame_y=3`, exact scalar recovery.
- **Negative checks:** `--negative-nonisotropic` returns `ok=false, B_zero_ok=false, norm_ok=false, t_hat=null`; `--negative-mu` returns the same failure signature. Both fail cleanly.
- **Initial referee-harness correction preserved:** the first driver invocation hard-coded `derivative_pairs_checked==49`; that is true only on p=19 (other curves legitimately return 9, 16, 256, 361). The resulting 10/70 count was a referee harness bug, not a candidate failure; after fixing the assertion to `>0`, both the rerun of seed `20261218` (JSON SHA `770a6e3d...ed5b`) and fresh seed B pass 70/70.

**Assessment:** the declared finite S1.2 closure is **Verified for the 70/70 trials and seven curves in the clean replays**: public child isolation, exact recovery, `r|(p-1)`, rank/K/derivative/etale assertions, B_j norm, and negative checks. Limits: these are small-prime exact checks (p=11..61), not cryptographic/asymptotic proof; `K`/derivative assertion is sampled/wrapped as the candidate implements it; and the claimed source `check_formal`/`formal.tex` route remains conditional on the separate theory audit (Deligne–Rapoport etc.). No candidate failure found.

## Compression clean replay of `9a6d318`

Fresh `git archive 9a6d318` in `/tmp/sable-proof-swarm8/v2-brine`; independent command `python prototypes/verify_compress_solve.py` (script contains its own equality assertions and writes JSON). Exit `0`; wall `2.999 s`, peak RSS `38,764 KiB`; output SHA-256 `f7c0788afd8ce3e7de64b8c679b38228ffbb424655d30a3627790b86650387a4` (short summary; committed JSON SHA is `2cd690892bfbf7cb5d6db46f3e2d79221f77650e8ad22a954f8a7e39161247c2` because it includes wall/RSS).

- Exact equality assertions all passed on the declared `p=19, A=0, B=2, P=(4,3), Q=(8,1), r=13, t=7` instance, including all 21 compared keys and both negative flags.
- Counts reproduced exactly:
  - baseline: `mul=312,981`, `add=82,126`, `sub=12,392`, `inv=1,565`, `scale=31,103`
  - compressed: `mul=116,071`, `add=81,545`, `sub=12,281`, `inv=1,548`, `scale=71,959`
- **Reported ratio:** `mul` ratio `2.696461648473779` (correct); `add` ratio `1.0071249003617635`; homogeneous `mul+add` ratio `1.999367`; all-five primitive ratio `1.553143` (because `scale` increases from 31,103 to 71,959). The report's `2.696x` is specifically **mul-only**, not total primitive work or wall time.
- The equality is claimed for full `solve_public` versus compressed `D_L`; the compressed path still performs the unchanged K solve and all other checks. No 100x or asymptotic claim is made.
- **Limits:** one fixed small instance; `geom_e2e_full_93.py` is a copied `93d31dd` baseline (only an import-path line differs); compression does not reduce scale/inv/add and does not establish a general small-instance or target-size speedup; full solver/K cost remains.

## Verdict

| Target | Status |
|---|---|
| S1.2 `93d31dd`, 70/70 over seven curves including `r|(p-1)` | **Verified for declared finite clean replays** |
| S1.2 invariants (rank_To/To_sym/K/derivatives/étale) | **Verified as emitted by candidate on all trials**; K/frame method remains implementation-sampled |
| `9a6d318` exact compression equality | **Verified on finite p=19/r=13 instance**; 2.696x is mul-only, total primitive 1.553x |
| Asymptotic / 256-bit / 100x claim | **Not claimed / Blocked** by finite scope and unproven constants; no false 100x assertion found |

No upstream edits; both candidate false-start concerns (initial referee derivative-count assertion and one prior S1.2 `r|(p-1)` failure) are preserved and resolved by the corrected clean replays.
