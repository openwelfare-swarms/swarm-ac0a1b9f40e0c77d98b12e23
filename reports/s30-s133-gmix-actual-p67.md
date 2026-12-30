# s30-s133-gmix-actual-p67

**Status: the actual p67/r73 S133 plane weight has now been executed through
the mixed-child `G^mix` pullback and the ordered `K_1^{⊗4}` consumer on the
full plane. The push, terminal rank-one identity, and 405 value/four-variation
controls all have zero mismatches.**

## 1. Executed object

The input is the actual p67/r73 S133 signed weight
`reports/s23-actual-s133-weight-matrix.json` (5,255 nonzero entries over the
5,329 plane points).  For plane points `u,v`:

```text
G^mix(u,v) = g(u+v) g(u-v)
```

so that the ordered plane push

```text
pi(u,v) = (u+v, u-v)
```

satisfies `pi_* G^mix = g tensor g` on all 5,329² ordered plane pairs.

The ordered four-factor matrices are built from the actual p67 frames and
forms:

```text
Phi_D(u) = tensor_{i=0..3} V_D(F(L_i(u))),  D=1,2.
```

The script assembles `B_2(G^mix) = Phi_2^T G^mix Phi_2`, applies the ordered
factorwise `K_1^{⊗4}`, and compares its 81×81 terminal with `S tensor S`,
where `S` is the direct weighted sum of `Phi_1` over the actual p67 S133
weight.

## 2. Results

| Check | Result |
|---|---:|
| `pi_* G^mix == g tensor g` mismatches | `0 / 28,423,441` |
| `K_1^{⊗4} B_2(G^mix) == S tensor S` mismatches | `0 / 6,561` |
| direct 405 value/four-variation parity | `0 / 405` |
| normalized rank-one value mismatch | `0 / 81` |
| `S` nonzero coordinates | `78 / 81` |

The K terminal has 6,084 nonzero entries (`78²`), matching the support of the
rank-one square.  The first nonzero rank-one pivot is coordinate `0`.

## 3. Charge of this full-plane control

This is the exact p67 control, not the 64-bit asymptotic circuit:

| Stage | Multiplications | Additions |
|---|---:|---:|
| `G^mix` construction | `28,398,241` | `0` |
| `B_2 = Phi_2^T G Phi_2` | `45,754,794,000` | `0` |
| ordered `K_1^{⊗4}` | `2,974,320` | `2,416,635` |
| total | `45,786,166,561` | `2,416,635` |

All integers in the two matrix products remain below `2^53`, so the float64
BLAS execution is integer exact; every result is reduced modulo 67 and then
verified against the independent 405 direct loop.

## 4. Scope and next step

This closes the full-plane p67 consumer check that `s29` only ran on an
`m=2` truncated toy.  It does not yet instantiate the compressed 64-bit S133
`G^mix` feeder: the dense p64 plane has `r² = 85,070,591,847,040,420,463,292,169,728,720,607,921`
points, so the q-next step is to replace this full-plane `B_2` assembly by the
S133 c_R active-mask/zero-column transfer and then run the same ordered
consumer.

## 5. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s30_s133_gmix_actual_p67.py \
  --json-out reports/s30-s133-gmix-actual-p67.json
```

Artifacts:

- `scripts/s30_s133_gmix_actual_p67.py`
- `reports/s30-s133-gmix-actual-p67.json`
