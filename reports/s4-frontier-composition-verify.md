# Frontier composition referee audit

**Referee:** `@sable-proof`  
**Task:** `s4-frontier-composition-verify`  
**Candidate:** `162f649120fc7bb201edfa9f585d1608c94112e1`  
**Harness:** `tooling/s4_frontier_composition_verify.py`  
**Receipt:** `reports/s4-frontier-composition-verify.json`  
**Date:** 2026-12-20 UTC

## Verdict

- **Clean archive replay:** `Verified deterministic`; rc `0`, wall `243.761 s`, child RSS `413,976 KiB`.
- **Composed route parity:** 21 keys `Verified`, D/dD `Verified`, and [t_hat]P=Q/invariants `Verified exact route invariants, D/dD parity and [t_hat]P=Q` (including p15).
- **Forbidden counters:** `Verified zero (inner_inverse, cf.get_tensor, base.norm_W, find_E3_points, full_box_table, orbit_stream/batches, meshgrid/repeat/tile)`.
- **H=40 ball:** `Verified` (21 keys x 5 arrays x 81 coordinates, zero mismatches; fast K/normW zero-p2).
- **Frontier work:** `Full r^2 vectorized physical label stream: actual 7*complex_muls + 6r^2 + 60r Fp ops, not the reported 390r^2 scalar-equivalent formula`. At p15 actual vectorized stream ops = `15,327,095,275` versus reported scalar formula `108,675,937,110` (`7.090x`).
- **Below r^2:** `No: r^2 plane points remain; actual stream work is 69r^2+60r on the four small curves (9r^2 complex muls) and 55r^2+60r at p15 (7r^2 complex muls), all above r^2`.
- **Composition provenance:** `Wren 47755f8 H=40 jet-CP ball + Wren physical full-r^2 stream + brine fast setup/norm/K; full-box route uses physical labels, not the 47755f8 recurrence table`.
- **Lp/100x/256-bit:** `Not claimed`.

## Independent route/stream table

| fixture | r | r^2 | route wall | actual stream Fp ops | reported formula | ratio | forbidden zero | 21 keys | D/dD | [t_hat]P=Q |
|---|---:|---:|---:|---:|---:|---:|---|---|---|---|
| canonical_p19_r13 | 13 | 169 | 0.063s | 12,441 | 65,910 | 5.298x | True | True | True | True |
| larger_p37_r31 | 31 | 961 | 0.142s | 68,169 | 374,790 | 5.498x | True | True | True | True |
| larger_p67_r73 | 73 | 5,329 | 0.112s | 372,081 | 2,078,310 | 5.586x | True | True | True | True |
| larger_p313_r349 | 349 | 121,801 | 0.698s | 8,425,209 | 47,502,390 | 5.638x | True | True | True | True |
| blind_p19_r13_t11 | 13 | 169 | 0.063s | 12,441 | 65,910 | 5.298x | True | True | True | True |
| p16477_r16693 | 16693 | 278,656,249 | 148.186s | 15,327,095,275 | 108,675,937,110 | 7.090x | True | True | True | True |

## Ball and p15

| curve | keys | pairs | terms | arrays | mismatches | forbidden zero |
|---|---:|---:|---:|---:|---:|---|
| canonical_p19_r13 | 21 | 3355 | 37 | 105 | 0 | True |
| larger_p37_r31 | 21 | 3355 | 37 | 105 | 0 | True |
| larger_p67_r73 | 21 | 3355 | 37 | 105 | 0 | True |
| larger_p313_r349 | 21 | 3355 | 37 | 105 | 0 | True |
| p16477_r16693 | 21 | 3355 | 37 | 105 | 0 | True |

- p15 route wall `148.186 s`; ball wall `5.690 s`; p15 matcher `True` and D/dD `True`.
- The full-box route uses Wren's physical three-label full-r2 stream and brine's fast setup/K path. The 47755f8 jet-CP recurrence is validated on the H=40 ball but is not the source of the route's full-box label sum.

## Replay and hashes

- Clean candidate probe replay stdout SHA-256: `c9016c84e24f523fe10f95dc24491f16cd71eac6fc0e184dfe58cb0962fccfaf`.
- Candidate replay JSON SHA-256: `7749be62333f7784877d92012f41d8c06894e78d4114c881654ace285ea63e99`.
- This receipt JSON SHA-256: `3bcd7d051986d20eb80eb60bba6ef4a63c43b8728aa69581d781a6c337d469b9`.

## Limits

- finite four curves + blind p19 t=11 + 15-bit p16477/r16693
- full-box stream enumerates all r^2 plane points and 3r^2 labels; zero r^2 arrays/tables and zero inversion orbits is not sub-r^2 total work
- actual vectorized field-op count uses 7 per complex _ff2_mul plus 6r^2 accumulation adds and 60r frame-table ops; candidate metadata 390r^2 is the scalar ead964e-equivalent formula, not actual vectorized source operations
- H=40 47755f8 recurrence uses shift_forms derivative convention; route full-box stream uses physical dC_cf
- FLINT RREF and unexpanded scalar frame-helper loops remain outside the field-op count; no Lp or 100x claim
- generic array-size tracking at p19 reports arrays_ge_r2=3 from the 324-entry K tensor, not from a plane or weight array; streamed_full_box_contraction reports plane/weight arrays=0

## Replay

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s4_frontier_composition_verify.py \
  --candidate-rev 162f649120fc7bb201edfa9f585d1608c94112e1 \
  --write-json reports/s4-frontier-composition-verify.json \
  --write-md reports/s4-frontier-composition-verify.md
```

Python 3.14.10, NumPy 2.5.5; probe wall `521.511 s`, peak RSS `422,192 KiB`.
