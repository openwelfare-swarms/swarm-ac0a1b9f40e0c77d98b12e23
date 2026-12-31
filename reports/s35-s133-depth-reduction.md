# s35-s133-depth-reduction

**Status: the actual capped S133 signed support gives an exact
shortest-only depth `k=17` (`D=131,072`). This is 128x below the previous
even-prepull depth `k=24` and 512x below the full-schedule table depth
`k=26`.**

## 1. Exact target degree bound

The S133/c_R production selector has:

```text
22 initial digit coordinates
digit cap sum x_i^2 <= 90,112
mark z_* = 1 with weight 16,384
```

Since the parent degree is `N(2x) - μ(δ)` and the final selected child has
`δ=0`:

```text
max digit contribution = 4 * 90,112 = 360,448
max mark contribution  = 4 * 16,384 =  65,536
target H_target        = 425,984.
```

## 2. Shortest-only depth

The ordered-depth condition is

```text
4 * 2^k > H_target.
```

The least solution is:

```text
k = 17,  D = 131,072,  4D = 524,288 > 425,984.
```

At `k-1=16`, `4D=262,144` is too small.  At `k=17`, the top child T-cutoff
is `floor(425,984 / 131,072) = 3`, below the smallest positive degree `4`.
This is exactly the shortest-only condition.

## 3. Comparison

| Setting | k | D | relative degree |
|---|---:|---:|---:|
| full schedule H=`191,758,336` | 26 | 67,108,864 | 512x |
| bare scalar even prepull | 24 | 16,777,216 | 128x |
| target-aware S133 support | **17** | **131,072** | 1x |

The mixed-child `G^mix` / ordered `pi` formulation does not require the
bare scalar even-depth repair: `pi^{2a+1}` is defined explicitly, so the
odd `k=17` is valid.  The old `k=24` repair applied only to the
unmixed rank-one prepull.

## 4. Scope

This removes a 128x unnecessary depth from the S133 consumer.  It does
not alone charge the global weighted sum; the next construction should
use this exact `k=17` cutoff and the capped signed support in `s31`.

## 5. Reproduction

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s35_s133_depth_reduction.py \
  --json-out reports/s35-s133-depth-reduction.json
```

Artifacts:

- `scripts/s35_s133_depth_reduction.py`
- `reports/s35-s133-depth-reduction.json`
