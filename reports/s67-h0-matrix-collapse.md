# s67 no-wrap secp256k1 H0 matrix schedule and component collapse

**Status:** exact no-wrap schedule audit and executed sparse-K6/stabilizer
controls. The advisor two-matrix H0 construction does **not** give a
tractable real secp256k1 schedule below the 20,958,540,544-update baseline.
The best conditional collapsed stage model is `2^137.084` field operations
against `2^34.287` baseline updates, so it is still `2^102.797` above the
baseline. This is not a scalar-recovery claim.

## Advisor artifact

The advisor `s133-H0-matrix` package was copied into
`artifacts/pipeline-handoff/advisor/s133-H0-matrix/`. Its `verify.py plan`
check passes (`Verified gate formulas, no full P64 run`). The package's
`plan.json` is the **p64 wrapping control** (`r=9223372043186831161`,
`N=2^69=63r+...`), not the real secp256k1 no-wrap instance.

## Real secp256k1 no-wrap interval

For real secp256k1,

```text
p = 0xffff...fc2f
r = 0xffff...4141
N = 2^69 = 590295810358705651712
N < r   (no wrap)
```

The advisor's canonical `boxes(r,N)` construction produces 86 tags and
4,504 atoms because both `r` and `r-N` are 256-bit. Its stage-model total is
`2^516.490` field operations (`m=2.393e63`), far worse than
the direct single-box path.

The direct no-wrap path is one box `[0,N)` with one atom. Optimizing the
advisor matrix width gives:

| model | D | width n | tiles | total field ops | log2 |
|---|---:|---:|---:|---:|---:|
| dense advisor matrix | 1296 | 774,056,185,954,304 | 581,560,285,201 | 4,713,012,098,845,957,398,201,723,277,468,196,895,886,231 | 141.758 |
| stabilizer entries | 199 | 422,212,465,065,984 | 1,954,689,202,404 | 862,903,677,436,461,361,778,082,202,234,997,244,448,050 | 139.308 |
| stabilizer orbits | 55 | 158,329,674,399,744 | 13,900,004,649,441 | 272,409,005,409,065,152,289,707,028,038,674,122,631,663 | 137.645 |
| quotient-state model | 37 | 237,494,511,599,616 | 6,177,779,844,196 | 184,672,079,015,625,774,954,078,324,966,750,996,110,846 | 137.084 |

The explicit H0 lower bound is `N^2 = 2^138` ordered pairs. Thus the dense
matrix algorithm is worse than explicit H0, while the collapsed stage models
beat explicit H0 by at most `0.916` bits (1.89x) but remain `2^102.797`
above the measured plain-affine baseline.

## Existing components fed into the collapse

- **K6 sparsity:** `K6` has 48 nonzeros; `J=K[:,2]` has 16 nonzeros.
  `J^{⊗4}` has `16^4=65,536` nonzeros. The sparse `J` identity was executed
  on 5 public secp256k1 frame pairs with 0 mismatches. A separate executed
  p67/r73 2x2 tile control reproduced all 405 value/four-variation
  coordinates from the sparse K6 contraction without forming a
  1296-dimensional matrix (`0/405` mismatches).
- **[405,37] quotient decoder:** H16 has 61 blocks (57 singleton width 33,
  4 merge width 37), total state width 2,029; H40 has 137 blocks (133
  singleton, 4 merge), total state width 4,537. Per-block decoders are
  `405 x 33` or `405 x 37`.
- **33-coordinate radix state:** per-factor degree dimensions are
  `[6,12,24,48,96,192]` at `D=[2,4,8,16,32,64]`; the four-factor companion
  dimensions are `[1296,20736,331776,5308416,84934656,1358954496]`.
- **secp256k1 24-element stabilizer:** the action on the 1296-entry tensor
  has 55 nonzero orbits, 199 surviving entries, and 1,097 forced-zero
  entries; covariance was checked at 3 public plane points with 0 failures.

The collapsed schedules above are stage-model estimates using `D=199/55/37`;
they are not executed full H0 runs. The next required step is an actual
collapsed contraction that carries the quotient/radix state without forming
the 1296-dimensional matrices.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s67_h0_matrix_collapse.py \
  > reports/s67-h0-matrix-collapse.json
```
