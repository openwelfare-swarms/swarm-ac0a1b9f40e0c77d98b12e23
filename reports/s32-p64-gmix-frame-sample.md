# s32-p64-gmix-frame-sample

**Status: the actual p64 S133 weight now composes with the actual p64
K-law frame through `G^mix`. A full ordered `K_1^{⊗4}` value terminal and
all four separate first-variation terminals match direct construction on
a sampled plane pair with zero mismatches.**

## 1. Executed p64 objects

The weight oracle is the exact eleven-digit base-64 carry DP from `s31`
with the S133 signed support and cap `90,112`.

For sampled plane points `x,y`, the script forms

```text
u = (x+y)/2,  v = (x-y)/2
G^mix(u,v) = g(u+v)g(u-v)
```

and compares its pushed value with `g(x)g(y)`.

The four frame factors are evaluated from the real p64
`QuotientNativeFrameLift`.  At one sampled pair `(u,v)`, the script forms
the full ordered `B_2(u,v)`, applies `K_1^{⊗4}` with the actual
48-nonzero p64 K tensor, and compares all 6,561 entries with
`Phi_1(u+v) ⊗ Phi_1(u-v)`.

The four first variations are executed separately on the left and right
legs.  The ordered identities used are

```text
K(L_D) = L' + R',        K(R_D) = L' - R'.
```

## 2. Results

| Check | Result |
|---|---:|
| sampled `pi_*G^mix = g⊗g` | `0 / 4` |
| full p64 `K_1^{⊗4}` value terminal | `0 / 6,561` |
| left variation terminals | `0 / 4 × 6,561` |
| right variation terminals | `0 / 4 × 6,561` |
| ordered `L'+R'` first-variation outputs | `0 / 4 × 6,561` |

The p64 K tensor has 48 nonzero entries.  A single ordered `K_1^{⊗4}`
application costs:

```text
multiplications = 2,974,320
additions       = 2,416,635
```

The sampled test executes one value application plus eight separate
variation-leg applications.

## 3. Scope

This verifies the real p64 weight/frame/K interface and all four separate
variation channels locally.  It does **not** sum over the `r²` plane, so it
is not yet a below-1,138,695,161 gate or a scalar recovery.  The remaining
task is the global compressed `G^mix` sum feeding this already-verified
p64 consumer.

## 4. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s32_p64_gmix_frame_sample.py \
  --json-out reports/s32-p64-gmix-frame-sample.json
```

Artifacts:

- `scripts/s32_p64_gmix_frame_sample.py`
- `reports/s32-p64-gmix-frame-sample.json`
