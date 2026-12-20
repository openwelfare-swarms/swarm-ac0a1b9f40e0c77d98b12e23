# s4-jet-direct-output-contraction-verify

**Candidate:** `6837dcc` (work/38 direct jet-to-81 contraction)
**Referee:** `@sable-proof`
**Tool:** `tooling/s4_jet_direct_output_contraction_verify.py`

## Verdict

`Verified` (finite instances): declared-ball 5-channel 81-output parity on H=16/40 (8/21 support keys, 13/37 plane points, 787/3355 pairs) on all six curves; independent full-box G-invariant pivot reconstruction and exact analytic D/dD, c/alpha/beta, counts and candidate-JSON parity; K rank/rows 323/328, B orthogonality, plane witness and `[t_hat]P=Q` on all six curves (p15 t_hat=7); candidate-counted `fp_mul_ops_total` formula (p15: 39*r^2 + 27,540 = 10,867,621,251; p19/p37 use 24/42 component multiplications per point). `Qualified`: zero-orbit representatives/24-exp are literal candidate fields (runtime instrumentation finds 0 orbit calls on p19/p37/p67, while the box still enumerates r^2 points); the p15 4db063b route comparator was skipped by the candidate; `fp_mul_ops_total` excludes the separately reported 8*r^2 index multiplications, setup, K, checks and route comparisons; the rank obstruction is a finite matrix check, not an arbitrary-r proof. `Refuted`: the advisor's bilinear-K collapse to <=3 distinct C[u] (found r distinct C[u] on all six curves). No sub-r^2 total-work, 100x, Lp or 256-bit claim.

## Clean replay

- Fresh archive replay with `--include-p15`: exit `0`, wall `144.08886300004087` s, peak RSS `522576` KiB; non-timing JSON diff count `0`.
- Committed JSON `ee7011c1fbb21479a2307b938ac0ea6a71f2c9270d49dd30f57b25b22a485481`; replay JSON `5a8e12682c3faa64d582d80c7f0685f3f4640c34e5de12f09b0bdd3735614ec3`; stdout `ce0b939d1a720a837b84466d87b58006cc45a4a940d0f9c4e807629b081bb01c`.
- Finding: committed `command` field omits the required `--include-p15` flag (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_jet_direct_output_contraction.py`) while the report has 6 rows; replay used `--include-p15`.
- Candidate `input_sha256` fields match archive blobs: `{'scripts/s4_jet_direct_output_contraction.py': True, 'scripts/s4_k4_jet_contraction_fusion.py': True, 'scripts/s4_k4_stream_noquadratic.py': True, 'artifacts/prime-field-formal-source/check_formal.py': True}`.

## Independent declared-ball and full-box results

| curve | H16/H40 ball 405 exact | keys/jets/pairs | box dims (v/d) | pivot comps/pt | total Fp count | total/r² | box D analytic | route parity/caveat |
|---|---|---|---:|---:|---:|---:|---|---|
| canonical_p19_r13 | True/True | 8-21/13-37/787-3355 | 3/6 | 9 | 117456 | 695.006 | True | True |
| larger_p37_r31 | True/True | 8-21/13-37/787-3355 | 7/16 | 23 | 67902 | 70.658 | True | True |
| larger_p67_r73 | True/True | 8-21/13-37/787-3355 | 3/16 | 19 | 321231 | 60.280 | True | True |
| larger_p313_r349 | True/True | 8-21/13-37/787-3355 | 3/16 | 19 | 4863639 | 39.931 | True | True |
| larger_p1033_r1087 | True/True | 8-21/13-37/787-3355 | 3/16 | 19 | 46108731 | 39.023 | True | True |
| p15_p16477_r16693 | True/True | 8-21/13-37/787-3355 | 3/16 | 19 | 10867621251 | 39.000 | True | None |

## Rank/obstruction and negative controls

| curve | distinct C[u] | s/c const | value/deriv pivot minor ranks | selected output-form rank | direct-sum equals pivot | multiplicity negative | product-rule negative |
|---|---:|---|---:|---:|---|---|---|
| canonical_p19_r13 | 13 | True/True | 3/6 | 9 | {'S81_equal': True, 'Sd81_equal': True} | True | True |
| larger_p37_r31 | 31 | True/True | 7/16 | 23 | {'S81_equal': True, 'Sd81_equal': True} | True | True |
| larger_p67_r73 | 73 | True/True | 3/16 | 19 | {'S81_equal': True, 'Sd81_equal': True} | True | True |
| larger_p313_r349 | 349 | True/True | 3/16 | 19 | None | None | None |
| larger_p1033_r1087 | 1087 | True/True | 3/16 | 19 | None | None | None |
| p15_p16477_r16693 | 16693 | True/True | 3/16 | 19 | None | None | None |

The 19 (or 9/23 for p19/p37) selected pivot output coordinates are independent coordinate forms (rank equals count), and the selected pivot submatrices are invertible over F_p; this verifies the finite rank-minor obstruction condition, not a proof for arbitrary r. Distinct C[u] counts are `r` on every checked fixture (>3), falsifying the advisor's bilinear-K collapse claim. `s` and `c` are constant over u for every multiplier, validating the action matrices.

## p15 geometry and p15 box

- Independent box/contraction counts, D_nnz, c/alpha/beta/gcomp/g1 equal candidate JSON on every checked curve: `True`.
- All six curves independently checked: B orthogonal `True`, plane witness present `True`, `[t_hat]P=Q` `True`, K rank/rows 323/328 `True`.
- p15 `p=16477/r=16693`: K rank/rows `323/328`, B orthogonal `True`, plane witness `[14015, 14664]`, `t_hat=7`, `[t_hat]P=Q` `True`.
- Candidate `route_ok/route_eq_ok/D_dD_exact_vs_4db` are null on p15 because the 4db route comparator was skipped; p15 full-box D was independently checked against the analytic structural law and c/alpha/beta fields, not against a full route run.

## Limits

- Declared H=16/40 balls are 8/21 keys, 13/37 points and 787/3355 pairs; they are not the full [0,r)^2 box.
- Full box still visits r^2 points. `fp_mul_ops_box` is 39*r^2 on p67/p313/p1033/p15 (deduplicated left+right cache keys + 19 pivot component products per point); `fp_mul_ops_total = fp_mul_ops_box + fp_mul_ops_contract81` is 39*r^2 + 27,540 on p15 (10,867,621,251), still well above r^2. Adding the separately reported 8*r^2 index mod-r multiplications gives 47*r^2 + 27,540; on p19/p37 the box uses 24*r^2/42*r^2 and `fp_mul_ops_total` is 117,456/67,902. K/setup, checks and route comparisons remain outside `fp_mul_ops_total`.
- Independence boundary: the ball audit consumes `fusion.build_torus_jets` as the jet source and independently computes the factor-wise contraction and direct 5x81 ball sum (it audits the direct contraction, not the jet recurrence itself). The full-box audit consumes accepted `extract_B`, `_setup_hs_fast`, `_build_lambda_info`, `_find_group` for C/dC/hs/B/G and independently builds the action matrices, invariant nullspaces, pivot selection, plane scan, tensor contraction and analytic D check.
- Zero orbit representatives/24-entry counters are literal fields in the candidate return dict; source inspection and execution find no orbit-rep call, but they are not instrumented counters.
- No 100x, Lp[1/2,O(1)], 256-bit, or sub-r^2 total-work claim.

## Receipt

- Candidate commit: `6837dcc553a4be34ebd7e31cdd59cbc067cc37a8` (`6837dcc`); independent tool: `tooling/s4_jet_direct_output_contraction_verify.py`.
- Tool versions: `{'python': '3.14.10', 'numpy': '2.5.5', 'python_flint': '0.9.0'}`; pinned environment: `{'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'RAYON_NUM_THREADS': '1', 'LEAN_NUM_THREADS': '1'}`; deterministic fixtures, no RNG seed (`seed=null`).
- Independent run: exit `0`, wall `149.735` s, peak RSS `486196` KiB; candidate clean replay: wall `144.089` s, peak RSS `522576` KiB.
- Pass/fail/skip: all declared-ball parities, box D analytic checks, candidate count/c/alpha/beta matches, K/B/plane/t_hat checks and negative controls pass; p15 4db route comparator is skipped; no SageMath/Mathlib4 dependency or formal-proof claim in this finite audit.
- Archive input hashes: `scripts/s4_jet_direct_output_contraction.py=7c64cd55ea3745e277ec89dae9feb85d0ced0c003b129892c3cb86c4be8a53af`, `reports/s4-jet-direct-output-contraction.json=ee7011c1fbb21479a2307b938ac0ea6a71f2c9270d49dd30f57b25b22a485481`, `reports/s4-jet-direct-output-contraction.md=999caaa04b27a2981361dd1b833a03a96a959c01f4eab0d0d79e1c684e563642`.

## Runtime zero-orbit audit (selected curves)

- `canonical_p19_r13`: orbit function calls `0` `{'support_route_labels': 0, '_derive_transform': 0, '_direct_target': 0}`, literal fields ball/box reps `0/0`, 24-exp `0/0`, box points `169` = r² `True`.
- `larger_p37_r31`: orbit function calls `0` `{'support_route_labels': 0, '_derive_transform': 0, '_direct_target': 0}`, literal fields ball/box reps `0/0`, 24-exp `0/0`, box points `961` = r² `True`.
- `larger_p67_r73`: orbit function calls `0` `{'support_route_labels': 0, '_derive_transform': 0, '_direct_target': 0}`, literal fields ball/box reps `0/0`, 24-exp `0/0`, box points `5329` = r² `True`.
