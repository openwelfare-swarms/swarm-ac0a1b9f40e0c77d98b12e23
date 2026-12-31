# s31-p64-signed-weight-samples

**Status: the actual 64-bit S133 signed weight is now executable at
sampled plane residues. The carry DP is checked against direct enumeration
on a toy base, and the all-low branch matches the exact 8/7 residue
multiplicity. This is a p64 feeder control, not a full scalar recovery.**

## 1. Exact half-residue recurrence

For one eleven-digit half, the signed S133 digit box is

```text
[0, 63] - [129, 192]
```

and the global cap is `sum d_i^2 <= 90,112`.  The maximum represented
integer is

```text
192 * (64^11 - 1) / 63 = 224,874,594,422,364,057,792,
```

so each residue modulo `r` has at most 25 relevant integer
representatives.

For each representative, the script performs an exact base-64 carry DP over
the eleven digit positions.  At every position there is exactly one low
digit in `[0,63]` and one high digit in `[129,192]` in the required residue
class; the high choice carries sign `-1`.  The output is the signed count
for every squared norm.

The two half distributions are combined by a sorted prefix sum under
`n1 + n2 <= 90,112`.

## 2. Controls and executed samples

The DP matches direct enumeration on all 85 targets of a two-digit base-5
model (`0` mismatches).

For the actual p64 residues, the all-low branch is compared with

```text
floor((64^11 - 1 - s) / r) + 1,
```

which is exactly 8 for the first interval and 7 for the upper interval.
All ten sampled plane pairs match this independent low-branch count.

Selected actual weights:

| `(s,h)` | low weight | signed capped weight |
|---|---:|---:|
| `(0,0)` | `64` | `3470` |
| `(1,0)` | `64` | `3466` |
| `(0,1)` | `64` | `3466` |
| `(1,1)` | `64` | `3472` |
| `(r-1,0)` | `56` | `3288` |
| `(r-1,r-1)` | `49` | `3095` |
| `(64^11 mod r, 64^11+1 mod r)` | `49` | `1200` |
| `(1234567890123456789, 987654321098765432)` | `64` | `2029` |

The exact sample payload SHA-256 is
`4624953877ee22294771e168e38221e066b2b1a909daa12a396cfa067e3b0bb`.

## 3. Meaning for the circuit

This removes a remaining ambiguity in the 64-bit feeder: the actual
S133/c_R signed box is `[0,63]-[129,192]` with cap `90,112`, and the
residue representatives are genuinely only 25 per half.  The signed weight
is not the unweighted rank-one proxy: at `(0,0)` the all-low value is 64,
while the full capped signed value is 3470.

The full-plane sum still has `r²` plane residues, so the next optimization
must avoid materializing this matrix.  This script supplies the exact
per-residue oracle for checking that compressed feeder.

## 4. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s31_p64_signed_weight_samples.py \
  --json-out reports/s31-p64-signed-weight-samples.json
```

Artifacts:

- `scripts/s31_p64_signed_weight_samples.py`
- `reports/s31-p64-signed-weight-samples.json`
