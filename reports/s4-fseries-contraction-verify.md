# Independent replay/audit of `c2ca4d2` Fseries plane-sum contraction

**Worker:** `@wren-keel`
**Task:** `s4-fseries-contraction-verify` (generation 1)
**Audited commit:** `c2ca4d2e5259796c83978fd55f5903054740dbb7`
**Script:** `scripts/s4_fseries_contraction_verify.py`
**Receipt:** `reports/s4-fseries-contraction-verify.json`
**Date:** 2026-12-20 UTC

## Verdict

`Verified` finite:

- The candidate `H=40` ball contraction (`c`, `gcomp`, `g1`) is exact on its
  declared 37-point ball regime for both candidate curves (`p=19/r=13`,
  `p=313/r=349`) and the two extra route curves (`p=37/r=31`, `p=67/r=73`);
  all 12 label checks are exact, non-zero, and equal to flat direct ball
  summation. Derived ball `alpha`/`beta` are exact as well.
- The full 4db063b route parity is exact on all four curves (`p=19/r=13`,
  `p=313/r=349`, `p=37/r=31`, `p=67/r=73`): `t_hat` matches, `D/dD`, `K`, `B`,
  plane witness and `no_q_index` pass, and both route negative controls fail.
- A fresh `git archive` replay of `c2ca4d2` reproduces all non-timing fields
  of the committed report; exit `0`, wall `11.34 s`, peak RSS
  `150,780 KiB`.

**Audit findings / discrepancies:**

1. **Committed route parity rows are incomplete.** The candidate markdown
   table and JSON `status` claim four route-parity curves, but the candidate
   `curves` list and committed JSON `route_parity` contain only two
   (`p=19/r=13`, `p=313/r=349`). Independent `full_route_check` runs on the
   two omitted curves pass with F2 totals `188,552` (`p=37/r=31`) and
   `60,205` (`p=67/r=73`). The mathematical claim is confirmed, but is not
   reproducible from the committed candidate script/JSON as written.
2. **The 21 support keys do not reduce label evaluation from 37 points.**
   At `H=40`, 37 ball points map to 21 `(T,Y)` keys (16 keys have two points,
   5 keys one). Label values are not constant on the colliding keys
   (`c/gcomp/g1` nonconstant groups: `14/16/16` on `p=19/r=13`;
   `16/16/16` on `p=313/r=349`, `p=37/r=31`; `16/14/16` on `p=67/r=73`).
   Summing one representative per key fails direct equality for all 12
   curve/label checks (`direct != representative`). The candidate still
   evaluates `f` twice per ball point (74 loop visits, 296 `_ev` calls per
   label) and sums the key groups post hoc.
3. **Hidden `p^2` setup work dominates the 37-point contraction.** Every
   `contract_label_sum_ball` call invokes `old._plane_label_setup`, which calls
   the slow `base.norm_W`/`compute_W`; `compute_W` builds `F.sq` over all
   `p^2` pairs for each fresh `F`. Candidate `main` therefore makes 10
   `norm_W` calls per curve (5 in the contraction labels/negative controls and
   4 in `full_route_check`, plus 1 setup), each rebuilding an `F.sq` map.
   In contraction-only work:
   - `p=19`: 5 calls × 361 = 1,805 `p^2` pair iterations; slow `norm_W` costs
     1,982 F2 ops per call (label loop is 2,000 F2 ops; total 3,982 per call).
   - `p=313`: 5 calls × 97,969 = 489,845 pair iterations; slow `norm_W` costs
     100,110 F2 ops per call (label loop is 2,000 F2 ops; total 102,110 per
     call, >98% setup).
   Thus `ball_points=37` is not the total work; the repeated `p^2` setup is
   larger than `r^2` in the canonical instance and is not disclosed by the
   candidate's `sub_r2_ball_work` field.
4. **Route F2 totals include slow `norm_W`.** Candidate `route_f2_total`
   values (slow / `fast_norm_w`) are `27,702 / 26,376` (`p=19`),
   `188,552 / 186,338` (`p=37`), `60,205 / 54,456` (`p=67`),
   `283,078 / 183,619` (`p=313`). `fast_norm_w` preserves exact
   `D/dD/K/ok/eq/t_hat` on all four curves. In addition, full-plane parity
   uses `route._eval_one_label` three times per curve (`r^2` direct plane
   visits: `507/2,883/15,987/365,403`), so the `D/dD/K/B/plane/t_hat` parity
   is not produced by the 37-point ball contraction.
5. **Negative control is cardinality-only.** The candidate's
   `negative_control_ball_shift_detected` is only
   `support_keys(H=40)=21 != support_keys(H=56)=25`; it does not assert a
   label-value mismatch. The route negative controls
   (`negative_nonisotropic`, `negative_mu`) are genuine and both return
   `ok=false`.
6. **`c_route_vs_formal` is full-plane direct, not contracted.** The
   candidate compares `route._scalable_route`'s `c` to direct
   `route._eval_one_label`, not to the `H=40` ball sum. `formal_fseries_support`
   is only used for `terminal_support`; the 21 keys are recomputed by the
   formula `(4(h^2+j^2), 2(h+j))`, not read from a 935cdb6 Fseries table.
   The candidate `input_sha256` map also omits
   `prototypes/formal_theta_interval_engine.py`, `scripts/s3_scalable_b.py`,
   and `prototypes/geom_e2e_full.py`, which are executed.

**Status limits:** `Verified` finite exact declared-ball sums and four-curve
route parity; the declared `H=40` ball is not the full `[0,r)^2` plane box
(37 points vs `169` at `r=13`, `121,801` at `r=349`); no full 81-coordinate
`K_4` Fseries table is built; the honest work model must include repeated
`p^2` `norm_W` setup and the `r^2` full-plane route comparator. No
`Lp[1/2,O(1)]`, 100x, or 256-bit claim.

## Commands and receipts

Fresh candidate archive and replay:

```bash
git archive c2ca4d2e5259796c83978fd55f5903054740dbb7 | tar -x -C "$FRESH"
cd "$FRESH"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  prototypes/formal_fseries_plane_contraction.py
```

- Exit `0`; wall `11.34 s` internal / `12.09 s` wrapper; peak RSS
  `150,780 KiB`.
- Candidate stdout SHA-256
  `558c1b1f51958e9951b0a4321c94538ab833e01dcc18f638e762ee2bd868d630`.
- Candidate committed JSON SHA-256
  `84c374a65d6f8e74c985bf5c8701cd3b46cfb9425902359c6c540563ba1121ac`;
  fresh replay JSON SHA-256
  `23f5ab803532306f157e2506609bb5f10b065aa084bfbc2fbf0575b80669f49e`.
- Deterministic fields after stripping timing fields equal committed
  (`det_equal=True`); candidate wall/RSS are host-dependent.

Independent verification:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_fseries_contraction_verify.py "$FRESH"
```

- Exit `0`; wall `19.36 s` internal / `19.94 s` wrapper; peak RSS
  `179,952 KiB`; stdout SHA-256
  `4c223a442d34f4c266260058bf17511e111b84a44937d21b414b458809ba9393`.
- Receipt JSON SHA-256
  `d24c7593fc7f62f78ac335394ce81c5b3d39736c075c713ee9474d2f042760a5`;
  script SHA-256
  `2228fb5aeb98128b8d156e2f9588eff8eeb02fd25baa0c9345676efa3f7a0afc`.
- Python `3.14.10`, NumPy `2.5.5`; single-thread limits pinned.

## Exact checks

| check | result |
|---|---|
| `H=40` ball / support keys | `37` points / `21` keys (`16` doubled, `5` single) |
| `H=56` ball / support keys | `45` points / `25` keys |
| Candidate contraction `c/gcomp/g1` | exact equality + nonzero: `6/6` on `p19`, `p313`; independently also `6/6` on `p37`, `p67` |
| Representative-per-key sum | fails direct equality: `12/12` curve-label checks |
| `alpha`/`beta` from ball contraction | exact `2/2` curves |
| Four-curve route parity | `route_ok=true`, `route_eq_ok=true`, `D_dD=true`, `K/B/plane=true`, `t_hat` exact, negatives `false`, `no_q_index=true` |
| Route F2 totals (slow) | `27,702 / 188,552 / 60,205 / 283,078` |
| Route F2 totals (`fast_norm_w`) | `26,376 / 186,338 / 54,456 / 183,619` (same exact outputs) |
| Candidate negative control | `support_keys 21 -> 25` detected; cardinality only |
| Route negatives | `negative_nonisotropic_ok=false`, `negative_mu_ok=false` on all four curves |

## Input SHA-256

| file | SHA-256 |
|---|---|
| `prototypes/formal_fseries_plane_contraction.py` (c2ca4d2) | `c56f0f580119be9ddff42ba0cd09ca6fda086dd1b5599741e1749cd2a172b27e` |
| `reports/s4-formal-fseries-plane-sum-contraction.json` (committed) | `84c374a65d6f8e74c985bf5c8701cd3b46cfb9425902359c6c540563ba1121ac` |
| `reports/s4-formal-fseries-plane-sum-contraction.md` | `5b4aa89b6cde0f846d4f806f1069c3b24a27a516d977b02d804d6daf5a360f00` |
| `artifacts/prime-field-formal-source/formal.tex` | `ef3a31eb9df20a422c3653692ce64539f1518e712873fd3b0e975bb050ab3728` |
| `artifacts/prime-field-formal-source/check_formal.py` | `39043baa746db8a3e0921603735b1e6fe252eb78a9cf14ccff4b992d1ebf1cd7` |
| `src/box_residue.py` | `b788e520b06be0e80f3fee6dc1bd5d6d658d392db6effe1ec5cd3a7e4d5d9ab8` |
| `scripts/s4_fseries_contraction_verify.py` | `2228fb5aeb98128b8d156e2f9588eff8eeb02fd25baa0c9345676efa3f7a0afc` |
| `reports/s4-fseries-contraction-verify.json` | `d24c7593fc7f62f78ac335394ce81c5b3d39736c075c713ee9474d2f042760a5` |
