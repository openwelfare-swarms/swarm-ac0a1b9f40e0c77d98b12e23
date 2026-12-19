# S3 plane-index scaling (`s3-plane-index-scaling`)

- **Status:** `Verified` exact affine plane-index equivalence on three curves (`p=19/r=13`, `p=31/r=37`, `p=33211/r=33349`); **generic `Ω(√r)` barrier** under the black-box generic-group model. No sub-√r exact formula found or claimed; no 256-bit/asymptotic claim.
- **Probe:** `prototypes/plane_index_scaling.py`; receipt `reports/s3-plane-index-scaling.json`.
- **Evidence:** accepted `92dafda`/`87f1183` B extraction uses `r`-entry public table; `32`-bit and `64`-bit attacks used BSGS/rho for plane indices.
- **Operation model:** exact modular arithmetic; generic group model lower bound (`Ω(√r)` group operations for DLP in prime-order group); HNF+LLL in fixed dimension 4 is polylog.

## Exact equivalence

For public quaternion plane coefficients:

- `v_i(t) = av_i + bv_i·t mod r`
- `w_i(t) = aw_i + bw_i·t mod r`

When any `bv_i ≠ 0` (or `bw_i ≠ 0`), one observed nonconstant index `s_i` recovers

```
t = (s_i - av_i) · bv_i^{-1} mod r
```

with one subtraction, one multiplication, and one inversion. Conversely, `t`
gives all eight plane indices by eight affine evaluations (`O(log r)` bit
operations). Thus a nonconstant plane index is equivalent to the public ECDLP
point `Q=[t]P`.

Checked fixtures: `bv=[0,6,0,4]` (`r=13`), `[0,18,0,3]` (`r=37`),
`[0,16674,0,8887]` (`r=33349`); all coordinates with nonzero slope recovered
`t`, all maps were injective on `F_r` for `r≤33349` (exhaustive), and both
negative controls (perturbed index; swapped plane vector) failed to recover
`t`.

## Barrier

For a generic cyclic prime-order group, Shoup's generic-group lower bound
gives `Ω(√r)` group operations for any exact discrete-log algorithm. Since a
nonconstant plane index is equivalent to `Q=[t]P`, structural B extraction
cannot obtain it below `Ω(√r)` in the black-box model. HNF+LLL and fixed
dimension-4 norm-`r` enumeration are polylog arithmetic after indices, so they
do not remove this term.

## Costs and implications

| curve | p bits | r bits | log2 r | √r security bits | BSGS baby m | BSGS giant worst |
|---|---:|---:|---:|---:|---:|---:|
| p19/r13 | 5 | 4 | 3.700 | 1.850 | 4 | 4 |
| p31/r37 | 5 | 6 | 5.209 | 2.605 | 7 | 6 |
| p33211/r33349 | 16 | 16 | 15.025 | 7.513 | 183 | 183 |

- The `100x`/`216x` finite-instance F2 ratios are wrapper counts, **not** a sub-√r or 256-bit improvement.
- For 256-bit prime order, √r ≈ 2^128 group operations; no sub-√r exact plane-index formula is demonstrated here.
- Negative controls: `perturb_plane_index_plus_1_recovers_wrong_t=true`, `wrong_plane_coordinate_fails=true`.
- `peak_rss=99,668 KiB`, wall `0.092 s`; receipt SHA-256 `c3026f0b0d5db1ccdc3448fd5b41c384203e46072070460a4f89820970da3bfd`.

## Reproduce

```bash
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/plane_index_scaling.py
```
