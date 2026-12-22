# s4-64bit-ball-scalar

Status: **Supported, not verified (independent replay pending): exact object-safe ball outputs audited; zero-D/key obstruction leaves 64-bit ball t_hat=None; full_box required for the audited zero-D recovery.**

- Script: `scripts/s4_64bit_ball_scalar.py` (sha256 `62edbf6cdff9fa3c0e2775d87b8ff7581cdfaccb25eced79083c599166a1dd7b`)
- Advisor: `reports/s4-64bit-ball-scalar-advisor.txt`
- Checks: `PASS`; wall `113.25s`; peak RSS `458216 KiB`

## Exact obstruction

- For full_box, `D_total` has **65 zeros** on every tested curve; the recovered `B mod 3` predicts exactly
  the union of four independent F_3 hyperplanes, size `4*27 - 6*9 + 4*3 - 1 = 65`.
- `recover_from_DdD` accepts a norm-r quaternion only when the observed zero-label set equals that
  65-label set, then uses simple-zero `dD` ratios to recover `t_hat`.
- The exact 64-bit ball H16/H40/H64 outputs and direct H16..H1024 scans have **0 zero labels**
  (`simple=0`, `ratio_groups=0`), so no candidate quaternion, `B_plane` or `t_hat` is recovered.
- Small-curve balls can have sporadic zeros (p19 H16/H40: 8; p37/p67/p313 H16/H40: 0), but never the
  65-label hyperplane union; all ball `t_hat` remain `None`.
- `K6` is exact from the lift (`deep.fast_k` match on p19..p313; 64-bit K-law/dual controls pass)
  but is curve-only and does not determine `B`/`t`.

| curve | full_box zeros | full_box t_hat | ball H16 zeros | ball H40 zeros | ball H16/H40 t_hat |
|---|---:|---:|---:|---:|---|
| canonical_p19_r13 | 65 | 7 | 8 | 8 | None/None |
| larger_p37_r31 | 65 | 12 | 0 | 0 | None/None |
| larger_p67_r73 | 65 | 3 | 0 | 0 | None/None |
| larger_p313_r349 | 65 | 17 | 0 | 0 | None/None |

## 64-bit public ball and higher-H scan

| H | public? | states/merge/W | payload sha | D zeros | t_hat |
|---:|---|---|---|---:|---|
| 16 | public route | 61/4/16 | `1e88175317a036a0..` | 0 | None |
| 40 | public route | 137/4/16 | `b01e1886b447e83a..` | 0 | None |
| 64 | public route | 213/4/16 | `12c3bcf0df99d346..` | 0 | None |
| 100 | direct ball scan | — | — | 0 | None |
| 144 | direct ball scan | — | — | 0 | None |
| 196 | direct ball scan | — | — | 0 | None |
| 256 | direct ball scan | — | — | 0 | None |
| 400 | direct ball scan | — | — | 0 | None |
| 576 | direct ball scan | — | — | 0 | None |
| 1024 | direct ball scan | — | — | 0 | None |

## Scope

- No hidden full_box or r^2 work in ball rows; `plane_pairs=0`, `r2_plane_scan=False`.
- No 100x, sub-r^2, Lp, or rho claim; no claim about unexamined zero-free algorithms.
