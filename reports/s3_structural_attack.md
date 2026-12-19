# S3 structural attack (`s3-structural-attack`)

- **Status:** `Verified` for exact equality on the finite canonical instance `p=19/r=13`; structural law verified on seven small-prime curves (`p=11,19,31,37,43,61`); **no 100x/asymptotic/256-bit claim**.
- **Probe:** `prototypes/structural_probe.py` (plus `prototypes/deep_compress_probe.py` reference helpers); receipt `reports/s3-structural-attack.json`.
- **Seed:** `7`. **Peak RSS:** 47,384 KiB. **Wall:** machine-dependent single-process timing in JSON.
- **Instance:** `p=19`, `E:y^2=x^3+2`, `P=(4,3)`, `r=13`, `Q=(8,1)=[7]P`; inputs to solver are only `(p,A,B,P,Q,r)`.

## Structural equivalence found

On the canonical instance, in the quaternion lattice basis `B` (columns `B_j`):

- **D law:** with `u = B^T k mod 3` and `chi(0)=0, chi(1)=1, chi(2)=-1`,
  `D_L(k) = c * prod_j chi(u_j)`. Hence `D_L` has only `16` nonzero labels (all `u_j != 0`), `65` zeros, and only two nonzero values (`6` and `13`) on `p=19/r=13`.
- **dD law:** if `u` has a unique zero `u_z=0`, then
  `dD_L(k)_dd = cp * (prod_{j!=z} chi(u_j)) * (B_z)_dd` when `u` has exactly one zero `z`; on the other 5/7 curves the all-nonzero term is supplied by `dD_L(k)_dd = sum_z gamma(u_z) * (prod_{j!=z} chi(u_j)) * (B_z)_dd`, with `gamma(0)=alpha`, `gamma(1)=gamma(2)=beta` (`beta=0` on `p=19/r=13` and `p=61/r=7`).
- `c` is obtained from one nonzero-label D evaluation over the `r^2` plane terms; `cp` is obtained from one derivative component of one simple-zero label; then all `81` D values and `324` derivatives are synthesized with **no F2 wrapper calls** (pure integer lookups/linear forms).
- For canonical p=19/r=13: `c=(6,0)`, `cp=(0,6)` in `F_{p^2}` (values recorded in JSON); the `B` search from the public plane gives 8 exact norm-`r` candidates `q` with the same recovered `t_hat=7`.

## Cross-curve checks

Curves checked (including `r | (p-1)` and non-split E[3]): `(19,0,2,r=13)`, `(31,3,11,r=37)`, `(37,5,11,r=31)`, `(61,0,5,r=7)`, `(37,2,14,r=5)`, `(43,3,13,r=5)`, `(11,1,7,r=5)`. On every curve `D_L` had exactly 16 nonzero labels and 65 zeros and matched the rank-one `D` law. The corrected general `dD` factor formula matched all 324 entries on all seven curves (including the 16 all-nonzero `u` labels on 5/7 curves); `beta=0` on `p=19/r=13` and `p=61/r=7`, and nonzero `beta` values are recorded in `cross_curve_law`. Zero-support/simple-zero counts (32 simple, 33 multi) and minimal plane-lattice `t_hat` recovery matched exactly on all seven.

## Exact homogeneous comparison (one F2 adapter call = 1 primitive)

| route | mul | add | sub | inv | scale | total F2 |
|---|---:|---:|---:|---:|---:|---:|
| accepted deep candidate `6d0d080` | 102,249 | 44,885 | 5,377 | 164 | 1,556 | 154,231 |
| structural D/dD synth (same K/To/etale stages) | 24,851 | 5,170 | 5,377 | 165 | 925 | 36,488 |
| minimal no-K/no-D plane-lattice route | 1,089 | 608 | 112 | 17 | 211 | 2,037 |

- Structural synth vs accepted deep candidate: `mul 4.114x`, `add 8.682x`, all-five `4.227x`, wall `2.384x` (recorded run; machine-dependent).
- Against canonical baseline `93d31dd` (`440,167`), structural synth is `12.063x` all-five (`2,037` minimal route is `216.09x` all-five); **these are finite-instance stage/route counts, not a 100x cryptographic claim**.
- All 21 keys, `D`, `dD`, and `K` are exactly equal to the accepted deep route; both negative mutations (`negative_mu`, `negative_nonisotropic`) fail and their `D`/`dD` equal the accepted negative outputs.

## Important limit (why no cryptographic claim)

`plane_lattice_basis` obtains the plane index set from the point table scan stopping at `Q`, and bounded exact norm-`r` search. That table lookup already exposes `q_index = t` on this small canonical instance (the same artifact is present in the accepted small-instance `point_table_fast` stage). It is an exact structural shortcut on the finite `p=19/r=13` instance, not a verified large-`r` or 256-bit algorithm. The structural D/dD factor law is mathematically exact on the tested instances; the `B` extraction step is `O(r^2 * search)` finite search and is recorded with explicit limits.

## Reproduce

```bash
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/structural_probe.py
```

Artifacts: `prototypes/structural_probe.py`; `reports/s3-structural-attack.json` (SHA-256 `bfc75390632b82049ba84f33154bee8ef87a2a1379ba6fb3d5a18380453d5988`); this report.
