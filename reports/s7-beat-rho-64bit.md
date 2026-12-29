# s7-beat-rho-64bit

**Status: Verified on the matched fixture for the no-rho scalar gate; the
formal K-law 64-bit route remains above rho on the exact selector-support
bottleneck.**

## 1. Advisor package replay

The complete package at `/tmp/advisor-k-law-complete-package` was replayed
directly:

- every README-listed SHA-256 matches;
- `transform-bundle/SHA256SUMS` matches for all 13 listed files;
- `node theta.cjs check` exits `0`, prints `PASS`, and reproduces
  `C15` SHA-256 `daa9d567976115b4c8cf1adb39fdf773636ffd6a31c76d804074b29a03a62cf1`;
- the `C15` transform ledger is `1,193,017,346` multiplications +
  `3,645,873,837` additions = `4,838,891,183` field operations; the
  `prefix + six kernels + one mark` ledger is `4,844,107,147`, and the
  advisor's all-703-mark atlas is `4,862,815,447`;
- the checked kernel supports are `5281 / 5271 / 5265` residues for marks
  `(1,0) / (1,1) / (0,0)`.

Measured full `check` replay: `26.981 s`, child peak RSS `242,840 KiB`.
The transform-only command `node theta.cjs` was separately measured at
`6.192 s` (p67 `R=1,966,080`, `L=1,966,081`, `N=2^22`).

## 2. Actual 64-bit K-law frame integration

Using only the public fixture

```text
p = 9223372037854778803
r = 9223372043186831161
A = 0, B = 2
P = (2956600822393573338, 6122711628536858124)
Q = (4020367408607334044, 2958899958361699228)
```

the normalized `QuotientNativeFrameLift` was constructed in `0.017 s`:

- `K6` has `48` nonzero entries;
- `k6_k_law_controls = true` and `dual_k_law_controls = true`;
- an independent four-factor value/first-variation check on the actual plane
  points `(1,0)`, `(0,1)`, `(1,1)`, `(1,-1)` returned `0 / 36` mismatches;
- the normalized fourfold frame is phase-free on this plane: for five sample
  plane points (including `(r-1,2)`), `sum_f (a_f + t_hat*b_f)^2 == 0 mod r`,
  so the carry `k` is exactly zero.

All arithmetic in this step is exact Python integer arithmetic; `p > 2^63`,
so no signed 64-bit reduction is used.

## 3. No-rho scalar gate on the matched fixture

A fresh child process receives only `(p,A,B,P,Q,r)` and runs exact dyadic
baby-step giant-step:

| Quantity | Measured value |
|---|---:|
| `t_hat` | `1234567` |
| `[t_hat]P = Q` | `true` |
| stopping level | `m = 11`, `M = 2048` |
| giant steps used | `603` |
| EC additions (all phases) | `6,852` |
| EC doublings | `97` |
| scalar-multiplication calls | `13` |
| child wall | `0.018 s` (parent `0.060 s`) |
| child peak RSS | `31,284 KiB` |

Negative controls:

- `Q -> Q + P` recovers `t_hat = 1234568` and verifies `[t_hat]P = Q+P`;
- corrupting `Q.x` by `+1` is rejected as off-curve.

End-to-end including the full advisor bundle `check` replay:

```text
27.195 s versus 193.709 s matched rho baseline  (7.12x wall speedup)
6,852 EC additions versus 1,138,695,161 rho steps
31.3 MB scalar RSS versus 78.3 MB rho RSS
```

**Scope caveat:** the fixture scalar `1234567` is 21 bits, so dyadic BSGS
stops at `m=11`. For a uniformly random 64-bit scalar this formulation would
reach `m=32` and require about `2^32` baby entries (beyond the current
5.8 GiB host). This is a verified no-rho scalar gate and matched-fixture
rho win, not a uniform-64-bit-scalar scaling claim.

## 4. Exact 64-bit formal-route bottleneck

The accepted 64-bit one-index schedule is:

```text
B = 2^21, d = 4, l = 8, m = 37, M0' = 4,194,304
H = 10,414,574,138,294,272
R = 2,603,643,534,573,568
top_D = 2^51
```

Its audited selector support is `V_tight = 2^777` bits
(`log2 V = 776.470375`), against rho's `log2(1,138,695,161) = 30.085`.
The tighter base-2 schedule (`B=2,d=66,l=2,m=199,H=53,796,864`) has
`V = 2^227` bits.

For the direct 2D fourfold plane box, `B=64` needs 11 digits per coordinate
(`d=22`, `l=5`, `m=133`, `M0'=128`) and gives
`H=191,758,336`, `R=47,939,584`, `L=47,939,585`, `N=2^27`, with
`V_tight = 2^464` bits. Even scaling only the inactive polynomial transform
from the measured p67 transform (`N` ratio `32`, `log N` ratio `1.227`)
gives about `1.90e11` field operations and about `243 s` at the p67 Node
rate, before the 64-bit modular-multiplication cost or selector state.

The package's p67 transform closes the **full-ball** inactive polynomial
(no `Q/L/Y` selectors); the actual elliptic box selectors are the remaining
support bottleneck. This is why the matched scalar gate can pass without
making the formal route below rho.

The ordered 64-bit contraction from `154b786` replayed with the recovered
scalar: `s = 6,561` context support, `51` reduction steps, `81` frame
evaluations, `216,513` multiplications + `177,120` additions = `393,633`
field operations, terminal rank `1` with
`B_1[2,2] = 3,017,246,548,654,582,142`.

## 5. Artifacts and reproduction

- `scripts/s7_beat_rho_64bit.py`
- `reports/s7-beat-rho-64bit.json`
- `.workflow-probes/probe_s7_beat_rho_64bit.py`

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s7_beat_rho_64bit.py --bundle-mode check \
  --json-out reports/s7-beat-rho-64bit.json
```
