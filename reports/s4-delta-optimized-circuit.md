# s4-delta-optimized-circuit
Status: **Supported, not verified (independent replay pending)**
Advisor preflight: official Astra clean-scratch (`/tmp/astra_delta_scratch`, `gpt-6.3-astra`, provider codex); evidence `reports/s4-delta-optimized-circuit-advisor.txt`.
## Hash (n=130)
- buckets **1066**, max size **8**, private width **897**, paired buckets **42**, singletons **399**, ordered off-target pairs **11642**
- size histogram `{'1': 399, '2': 42, '4': 500, '7': 103, '8': 22}`; partition covers all **3380** pairs once; matches advisor hints: **True**
## p15 all-ones negative control (raw integer count, before field reduction)
- direct digit-box count = **278656249** = r^2 (True); no-correction count = **1250358929** = 4.4871 r^2; corrected count = **278656249**
- advisor hint 1,250,356,719; reconstructed hash gives 1,250,358,929 (delta 2210).
## p15 bounded 405 probe
- probe: value triple (0,0,0) dotted against 6 slot3 variants (3 val + 3 deriv)
- bucketed vs direct values parity: **[True, True, True, True, True, True]**
- bucketed wall 5.476s, direct r^2 wall 15.247s, counts `{'P': 571220000, 'stage2': 571220000, 'corr': 1967498000, 'dot': 26364000}`
- negative controls: omit-correction detected **True**, overlap-removal detected **True**

## Actual-frame 405 parity (p19..p1033)
Small-rung 405 parity uses a generic size-2 collision hash (`pair_b`) to exercise collision subtraction; the advisor n=130 hash is verified separately and used for the bounded p15 probe.
| curve | p/r | n | 405 exact | scalar exact | counts (P/stage2/corr/dot) | total/r^2 | negatives | wall |
|---|---:|---:|---|---|---|---:|---|---:|
| canonical_p19_r13 | 19/13 | 4 | True | True | 13824/55296/55296/51840 | 1042.93 | {'omit_correction_changes_405': True, 'overlap_removal_changes_405': True, 'table_perturb_changes_405': True, 'zero_deriv_tables_changes_deriv': True} | 0.20s |
| larger_p37_r31 | 37/31 | 6 | True | True | 69984/279936/279936/174960 | 837.48 | {'omit_correction_changes_405': True, 'overlap_removal_changes_405': True, 'table_perturb_changes_405': True, 'zero_deriv_tables_changes_deriv': True} | 0.49s |
| larger_p67_r73 | 67/73 | 9 | True | True | 354294/1417176/1259712/590490 | 679.62 | {'omit_correction_changes_405': True, 'overlap_removal_changes_405': True, 'table_perturb_changes_405': True, 'zero_deriv_tables_changes_deriv': True} | 1.06s |
| larger_p313_r349 | 313/349 | 19 | True | True | 7037334/28149336/26667792/5555790 | 553.45 | {'omit_correction_changes_405': True, 'overlap_removal_changes_405': True, 'table_perturb_changes_405': True, 'zero_deriv_tables_changes_deriv': True} | 5.77s |
| larger_p1033_r1087 | 1033/1087 | 33 | True | True | 64039734/256158936/248396544/29108970 | 505.86 | {'omit_correction_changes_405': True, 'overlap_removal_changes_405': True, 'table_perturb_changes_405': True, 'zero_deriv_tables_changes_deriv': True} | 24.03s |

## Scaling and verdict
- advisor asymptotic: n^(553/144+o(1)) = r^(553/288+o(1)) = r^(1.920139+o(1)); at r=16693, r^1.920139 ~ 128,189,513 (0.460 r^2) versus r^2 = 278,656,249.
- p15 one-triple/one-D schoolbook count (both carries): P=571,220,000 + stage2=571,220,000 + corr=1,967,498,000 + dot=4,394,000 = **3,114,332,000** (11.18 r^2); advisor sparse-schoolbook hint 3,265,925,000 differs by 151,593,000 = 897*2*5*130^2, reconciling exactly (True).
- p15 support-floor hint 331,747,000 uses 1066+897=1963, whereas reconstructed sum|H|=3380 gives stage1 571,220,000.
- p15 all-405 schoolbook count: 27 P combos 15,422,940,000 + 108 stage2 61,691,760,000 + 108 corrections 212,489,784,000 + 405 dots 1,779,570,000 = **291,384,054,000** (1045.7 r^2).
- finite p15 < r^2 is **Refuted** for the schoolbook bucket circuit (even one triple exceeds r^2); the sub-r^2 exponent is **Supported** only via the advisor's rectangular-MM asymptotic construction. No 100x/256-bit claim.

Limits:
- Exact 405-output parity on actual geometric frames p19..p313 and p1033/r1087; p15 checked on a bounded 6-output probe plus exact hash/all-ones counts.
- Small-rung 405 parity uses a generic size-2 collision hash (pair_b); the advisor n=130 hash is verified separately (1066 buckets, max size 8, private width 897, 42 paired buckets, 399 singletons) and used for the bounded p15 probe among other checks; the exact uncorrected all-ones count differs from the advisor hint by 2210.
- Finite p15 schoolbook bucketed counts remain above r^2; the r^(553/288+o(1)) exponent relies on the advisor's fast rectangular matrix multiplication circuit.
- No Lp[1/2,O(1)], 100x or 256-bit claim.

## Reproduce
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_delta_optimized_circuit.py \
  --out-json reports/s4-delta-optimized-circuit.json \
  --out-md reports/s4-delta-optimized-circuit.md
```

Tool versions: `{'python': '3.14.10', 'numpy': '2.5.5'}`; seed: none (deterministic tables); input SHA-256: `{'scripts/s4_delta_optimized_circuit.py': 'f5ccb6679a4b2bc9f43aa845903d6da852fccf89e7774640c1a3a0646451d7a1', 'reports/s4-delta-optimized-circuit-advisor.txt': '4d632210a5d9e91d6931493e4a40e3b80700742da5e0ce686f8222ace8572fcd'}`.

Peak RSS: 465632 KiB; wall: 61.529s.
