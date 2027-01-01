# s2-dl-detect-attack: D_L accumulation and detection after aa151f9

**Status:** `Verified` for exact p=19/r=13 equality; no asymptotic or 100x claim.

## Result

Using the exact sign symmetries of the verified 81-label output:

- `D_L(k) = D_L(-k)` and `dD_L(k) = -dD_L(-k)` (verified on all 81 labels).
- There are **41** sign-orbit representatives (`81 = 1 + 2*40`), so
  accumulation and detection can be restricted to those representatives,
  then reflected.

Exact accumulation counts (per p=19/r=13 run, including four derivatives):

- Baseline pair-prefix D_L additions: `68,445` (`169 * 405`).
- Sign-orbit accumulation: **`34,645`** adds (`~1 * 41` reps plus pair-orbit
  value reflection; derivative adds `169*4*41 = 27,716`; value/detection
  adds `85*2*41`). Exact ratio **1.976x** fewer additions; **49.4%** reduction.
- Multiplications stay unchanged at `77,571` for D_L (`459` per pair after
  pair-prefix reuse); symmetry is an add/detection optimization, not a
  multiplication win.
- Zero/simple/multi detection on the 41 reps expands exactly to the full
  65 zeros / 32 simple / 33 multi sets; the 4 ratio groups are exactly preserved
  (`ratio_groups_reps=4`, `ratio_groups_all=4`). Detection label processing
  drops from 81 to 41 (`1.98x`).

Combined with the earlier algebraic E3 and pair-prefix work, this continues the
verified exact stack but still does **not** reach >75% D_L-add reduction or
100x; the >75% target remains refuted by the pre-sum support lower bound
(16 unavoidable nonzero labels).

## Reproduce

```
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/dl_symmetry_probe.py
```

Probe: `prototypes/dl_symmetry_probe.py`; seed `20261218`; exits 0 with exact
`D_equal=true`, `dD_equal=true`, `detection_equal_on_reps=true`; baseline
`93d31dd` scaffold retained; no upstream edits.
