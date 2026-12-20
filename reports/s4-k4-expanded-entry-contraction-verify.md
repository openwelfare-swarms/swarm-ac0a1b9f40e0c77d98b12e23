# s4-k4-expanded-entry-contraction-verify

**Candidate:** `2a32939` (work/38, Wren's fused 2+2 contraction)
**Referee:** `@sable-proof`
**Tool:** `tooling/s4_k4_expanded_entry_contraction_verify.py`

## Verdict

`Verified` finite fused contraction counts and exact route parity; `Supported, not verified` for fused-contraction and coefficient-cancelled-entry `< r^2` metrics only. `Refuted` any total-work inference: atomic Fp2 multiplications exceed `r^2` on all five rungs, and the production path also performs a full `r^2` grid scan and `3r^2` `_derive_transform` calls (~28r^2 Fp products plus inversions/mod-r work), absent from `int_muls_formula`.

## Replay and route parity

- Fresh `git archive 2a32939` replay: exit `0`, wall `23.631194700021297` s, peak RSS `646740` KiB; non-timing JSON diff count `0`.
- Committed JSON SHA-256 `cc00e20f34db509b162ac87f0b8ff036f31655783b1208299303f0f127611184`; replayed JSON `f50c38ce7f87a165c1acd7483a1d600f448fda3e1ede54ee5e1c98869e4af6ab`; stdout `0b3c9d10984357858b060060c33a74f71b90217deb54eb0b9e3f8fdd86c29b9f`.
- Committed negative controls all true: `True` ({'corrupt_contribution': True, 'omit_orbit': True, 'vmod_shift': True, 'wrong_label': True}).
- Replay command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_k4_expanded_entry_contraction.py --out-json reports/s4-k4-expanded-entry-contraction.json --out-md reports/s4-k4-expanded-entry-contraction.md` inside the fresh `git archive`.
- Every curve: exact independent coefficient/rank/plan reconciliation; exact c/alpha/beta/D/dD and all 21 route keys against the default 4db063b route seam; `[t_hat]P=Q`, no `q_index`, K/B/plane checks, and zero legacy/fallback counters.
- p19 negative controls: omit-orbit, corrupt-contribution, wrong-label, vmod-shift, and corrupted transform scale all detected.

## Counts (candidate = independent) and work verdict

| curve | r² | support orbits | nonzero entries | fused contractions | atomic Fp2 muls | int_muls_formula | production Fp lower bound | / r² |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| canonical_p19_r13 | 169 | 6 | 99 | 46 | 171 | 1005 | 6210 | 36.745562 |
| larger_p37_r31 | 961 | 51 | 1673 | 752 | 2858 | 15530 | 43559 | 45.326743 |
| larger_p67_r73 | 5329 | 223 | 3555 | 1779 | 6225 | 38229 | 190074 | 35.667855 |
| larger_p313_r349 | 121801 | 5076 | 81203 | 50752 | 182708 | 1045490 | 4468487 | 36.686784 |
| larger_p1033_r1087 | 1181569 | 49233 | 787715 | 393858 | 1378504 | 8467944 | 41591013 | 35.199817 |

Exact count reconciliation:

- Independent direct `(h,j)` orbit enumeration and independent rank factorizations reproduce support orbits, orbit-size histograms, `orbit_types`, `plan_usage`, nonzero entries, fused contractions, pair/final Fp2 counts, scalar counts and `int_muls_formula` on all five curves.
- The factorization matrix is checked `A @ B == M mod p` for every plan; `_mul2` calls equal `total_fp2_muls`; `_linear_combo` calls equal `fused_contractions + final_channel_fp2_muls`; `_eval_plan` calls equal `support_orbits`.
- `int_muls_formula = 5*total_fp2_muls + fp_scalar_muls` counts only the fused evaluation plan. It omits `3r^2` `_derive_transform` calls (28r^2 Fp products, 2r^2 modular inversions and 24r^2 mod-r products when 2 of 3 specs have derivatives), the `r^2` grid/seen scan, `support_orbits*|G|` point applications, `36r` value-table products and output normalization. Adding just the derive-transform and table products raises the production lower bound to 35.2-45.3x `r^2` (see table).

## Metric-specific status

- `fused_contractions < r^2`: Verified on all five (46, 752, 1779, 50,752, 393,858 vs 169, 961, 5,329, 121,801, 1,181,569).
- `nonzero_expanded_entries < r^2`: Verified on p19/p67/p313/p1033 (99/3,555/81,203/787,715); **p37 is 1,673 > 961**.  The p19 count 99 is after orbit coefficient cancellation, not the 155 unique required entries reported by the earlier support audit.
- `total_fp2_muls < r^2`: **false on all five** (171, 2,858, 6,225, 182,708, 1,378,504).
- Actual total work below `r^2`: **Refuted**; scan/transform/inversion categories alone remain `Theta(r^2)` and the counted Fp lower bound is already 35.2-45.3x `r^2`.
- Route K checks: `K_rank_flint=323`, `K_rows_built=328`, `K_bad_pairs=0`, `derivative_bad_pairs=0`, and `[t_hat]P=Q` on all five; `K_certificate` is false for these bounded rungs (the route only enables the certificate path above r=2500).

## Limits

- No `L_p[1/2,O(1)]`, 100x, or 256-bit claim; bounded rungs stop at `p=1033/r=1087`.
- `orbit_size_distribution` here includes the origin orbit and is correct on all five; this differs from the later 4c5512c fast-path histogram audited separately.
- The 21-key parity is finite on the five supplied fixtures; it is not a general proof for arbitrary curves.

## Tool, hashes and check status

- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`; pinned `OMP/OPENBLAS/RAYON/LEAN_NUM_THREADS` = `1/1/1/1`; seed none (deterministic public fixtures).
- Candidate input hashes: `scripts/s4_k4_expanded_entry_contraction.py` `782e594f32ec5bd5569174aeb39771b8c69a48148f89e43ac7c8de1ebce18414`; `scripts/s4_k4_stream_noquadratic.py` `cacff89201c4a5d18cdb15b0456b910b6e6b6b006185368bdfca2e0e4f1e8d02`.
- Passed checks: clean replay non-timing exact; all five independent orbit/plan/count reconciliations; all helper/operation-call checks; all 21 route keys and c/alpha/beta/D/dD; t_hat P=Q; zero legacy counters; p19 negatives and corrupted transform scale all detected.
