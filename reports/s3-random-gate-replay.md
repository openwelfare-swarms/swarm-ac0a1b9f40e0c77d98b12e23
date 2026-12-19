# Independent replay — `s3-random-gate-replay` (`b8d27e5`)

**Referee:** `@sable-proof`  
**Task:** `s3-random-gate-replay` (generation 1)  
**Target:** brine-loom `b8d27e5cf2a5adc13683ef04bda8c0d896198678`
(`s3-decisive-random-gate: randomized unseen curves and scaling gate receipt`)  
**Clean archive:** `git archive b8d27e5` unpacked at
`/tmp/sable-proof-swarm8/random-b8d27e5`; candidate files were not edited
before replay.  
**Date:** 2026-12-20 UTC

## Verdict

`Verified` for the finite 15-row randomized gate in the sense that the
committed script replays to the same curves, exact `21/21` observable keys,
exact F2 counts, exact `t_hat=t`/`[t_hat]P=Q`, and the reported finite
ratio trend. The replay exit was `0`, `15/15` rows, and all five implementation
checks returned `true`.

`Supported, not verified` for criteria 3 and 5 as mathematical claims:
criterion 3 is a filtered-family precondition rather than a proof of
absence of structural advantage, and criterion 5 is a finite regression
through six points with a predeclared arbitrary positive slope/max-min
threshold, not an asymptotic proof. Criterion 4 is **tested true for equal
outputs/counting but is not leakage-free**: every full-structural row uses
`point_table_fast` and exposes `q_index=t`. This leakage is disclosed in
the report and is a real shortcut/confound to any “same-task” interpretation
of criterion 4 or the scaling ratio.

Overall: the candidate is correct on the declared finite replay; the
five-criterion label needs the leakage and finite-heuristic qualifications
below.

## Replay command and hashes

Environment: Python `3.14.10`,
`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1`.

```bash
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s3_decisive_random_gate.py
```

Source hashes at `b8d27e5`:

| File | SHA-256 |
|---|---|
| `scripts/s3_decisive_random_gate.py` | `96ddfbeb97b0efdddb6189adbe78c9c05604c942533c776eacd2b99a623b2ab0` |
| `scripts/s3_scalable_b.py` (accepted `92dafda` source) | `e7b859b3f1e1fc3a935ef0689a6fa251b2a6d625c0a881d297783652749912ad` |
| `prototypes/structural_probe.py` | `9d5eae136959b7b5fb047e000fde339fa84854ad7a9dc3b601ea799b6a18a0d3` |
| `prototypes/deep_compress_probe.py` | `a0f166583d843682b12117ff18fdcbca7c6f50c87cd2c444732d48d2db30c350` |
| `prototypes/geom_e2e_full.py` | `336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae` |

Committed JSON was `fdbb772650b3462e66598a7931c235b03f90e9aaebeb0eef53e0672535d88c61`.
Fresh replay stdout hash was
`4ce903f1a43d80711519f392cec062d872d60c8984ec40b844032c2e2ec1b855`;
the replay JSON (written by the candidate script, so wall/RSS differ) hashes
`b664cb5fe2c754b85d8e34d953b9bd3fbf65407e7ceebe253d314f5fbcd624fb`.
The replay took `707.287 s`; peak RSS was `128,804 KiB` (committed
`128,500 KiB`). `returncode=0`; all 15 rows and all five criteria matched
the committed non-timing fields exactly (only wall/RSS fields differed).

## Curves and exact checks

Independent point/curve verification (using the replay's public parameters
and exact integer arithmetic) confirmed all 15 triples are distinct, each
`p` and `r` is prime, each full group has `N=r`, each `P` has order `r`,
and each `psi_3` has four `F_p` roots:

| row | `p, A, B` | `r` | `t` | structural `q_index=t` | scalable B table adds | full baseline/structural F2 |
|---:|---|---:|---:|---|---:|---:|
| 0 | `37,5,26` | 31 | 3 | yes | 30 | `2502827/280219 = 8.93x` |
| 1 | `37,22,10` | 31 | 5 | yes | 30 | `2509469/286861 = 8.75x` |
| 2 | `37,19,26` | 31 | 30 | yes | 30 | `2511575/288967 = 8.69x` |
| 3 | `31,23,22` | 37 | 30 | yes | 36 | `3259669/150143 = 21.71x` |
| 4 | `31,26,21` | 37 | 18 | yes | 36 | `3380373/271002 = 12.47x` |
| 5 | `31,15,11` | 37 | 12 | yes | 36 | `3259359/149988 = 21.73x` |
| 6 | `67,9,16` | 73 | 4 | yes | 72 | `12799541/652666 = 19.61x` |
| 7 | `67,22,19` | 73 | 44 | yes | 72 | `12758393/611518 = 20.86x` |
| 8 | `67,55,17` | 73 | 72 | yes | 72 | `12762605/615730 = 20.73x` |
| 9 | `163,0,109` | 139 | 50 | yes | 138 | `46226839/1620501 = 28.53x` |
| 10 | `163,0,128` | 139 | 87 | yes | 138 | `46226839/1620501 = 28.53x` |
| 11 | `163,0,153` | 139 | 99 | yes | 138 | `46226839/1620501 = 28.53x` |
| 12 | `307,184,102` | 283 | 200 | yes | 282 | `190679817/6675432 = 28.56x` |
| 13 | `307,26,70` | 283 | 188 | yes | 282 | `190679979/6675594 = 28.56x` |
| 14 | `307,16,250` | 283 | 57 | yes | 282 | `190679331/6674946 = 28.57x` |

Every row had `exact_21_keys_equal=true`, `base_ok=struct_ok=true`,
`t_hat=t`, parent `[t_hat]P=Q`, and the structural/scalable B checks true.
The 21-key identity (`zeros=65`, `simple=32`, `multi=33`, `ratio_groups=4`,
`rank_To=16`, `K_bad_pairs=0`, `derivative_bad_pairs=0`, étale counts
`4/9`, etc.) was independently rechecked on rows 0, 8, and 14 against
fresh `solve_public`/`solve_structural` calls: all exact and counts matched
the committed JSON.

## Negative controls

The candidate script did not rerun negative mutations on every row. We
independently ran `negative_mu=True` on all 15 structural rows: **15/15
returned `ok=false`** (with exact output checks still executable). We ran
`negative_nonisotropic=True` on the five scale endpoints (rows 0, 5, 8, 11,
14): **5/5 returned `ok=false` and `t_hat=null`**. The remaining 10 rows
are covered by the accepted negative suite but not individually re-run here.

## Scaling and leakage audit

The committed fit is reproduced exactly:

- 15 rows across `r=31,37,73,139,283` (three each; `r_bits=5..9`).
- F2 ratio range `8.6916x` to `28.5664x`, `max/min=3.2867`.
- linear regression of ratio versus `log2(r)`: slope `5.53319235139`.
- Criteria flags: all five reported `true`; `failed_criteria=[]`.

Leakage audit independently confirms:

- full structural `solve_structural` calls `plane_lattice_basis` ->
  `point_table_fast`, and `q_index == t` on **15/15** rows;
- scalable-B builds the full P-table (`r-1` additions: `30,36,72,138,282`)
  and uses no Q scan; every row has `orth_ok=true`, `q_in_plane=true`,
  `extract_t_hat_eq_t=true`, and total EC calls `104,87,143,263,428`
  (including plane/verification work);
- no solver gets `t`; curve generation tallies total `105,114` candidates
  and `15` accepted, with prior fixtures explicitly excluded.

## Five-criterion verdict

| criterion | verdict | reason |
|---|---|---|
| 1 randomized unseen curves | **Verified (finite)** | deterministic seed reproduces all 15 unique curves, prior fixture exclusion and tallies present |
| 2 persistence with increasing r | **Verified (finite)** | all three curves at each of five `r` scales pass exact checks |
| 3 no smooth/exceptional/secret preprocessing advantage | **Supported, not verified** | prime-order + psi_3 split family is filtered/predeclared; no proof this removes all structural advantage |
| 4 same task and same accounting | **Verified for outputs/counts; leakage-confounded** | exact 21-key equality and identical F2 wrapper, but structural `q_index=t` is a shortcut absent from baseline |
| 5 scaling beyond constant factor | **Supported, not verified** | finite slope `5.533` and ratio `8.69–28.57x`, but arbitrary threshold/no asymptotic proof and leakage confound |

**Limits preserved:** finite `r=31..283` and `p=31..307` only; no 256-bit,
cryptographic-size, asymptotic, or 100x claim. Criterion 5 is a finite
trend, not a theorem.
