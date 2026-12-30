# s14 p67 complete-period and N=128 boundary referee

**Task:** `s14-uniform-p67-referee` (child of active
`s9-signed-aggregate-normalization`)  
**Target:** gln-scout commit `7284c73`  
**Verdict:** **Uniform algebra and output projection Verified; the stated
45,370 charge Refuted by one stage-accounting error, corrected to 46,542
(still 29 below 46,571). The N=128 698,670 circuit is only the
normalized-coordinate variant, not the production raw-coordinate target.**

## Independent algebra and projection

The referee reconstructs the p67 K-law from the supplied context and checks
all 5,329 pairs of the base table:

```text
value K-law mismatches              0 / 5,329
first-variation mismatches           0 / 5,329
second-variation mismatches          0 / 5,329
reflection mismatches                0
```

The normalized-form signed stabilizer has order **24**, acting with 223
orbits on `Z_73^2` (`1` origin plus `222` size-24 nonzero orbits).
The complete-period projection has:

```text
source coordinates       70
A pair products          25
B pair products          25
distinct rows            31
row terms               118
projection rank          19
```

All seven declared units (`1,6,19,25,48,54,67`) match their direct
complete-period sums on all 405 coordinates with zero mismatches.

## Uniform charge correction

The reported shared `through_check` stage is `2,158`, but the supplied
p67 ledger stores:

```text
through_check = [1013 additions, 159 subtractions, 2158 multiplications]
              = 3,330 total gates
```

The report adds only the multiplication entry. The uniform core is exact:

```text
M = 26,758
A = 15,562
core = 42,320
```

With feeder `892` and the full `through_check` stage:

```text
reported:  42,320 + 2,158 + 892 = 45,370
corrected: 42,320 + 3,330 + 892 = 46,542
```

The corrected count is still below `46,571`, by only **29 gates**. The
`45,370` receipt itself is not exact.

## N=128 boundary: normalized versus production target

For the normalized-coordinate weight used in `7284c73`, the exact
boundary has 219 matrices, average rank `367.735`, `288,152` unique-row
terms, and charge:

```text
boundary = 682,990
uniform + boundary, before shared stage/feeder = 698,670
with corrected shared stage/feeder             = 702,892
```

The complete-period sum is invariant under the GL2 normalization, so its
45,370/46,542 result applies to the uniform part in either basis. The
`N=128` weight is not invariant. The production p67 one-leg target weights
the raw coordinates `n(s)n(t)`, while `7284c73` applies `n(s)n(t)` after
normalizing `L_raw` to the first two coordinate axes.

For the raw-coordinate target the corresponding boundary is:

```text
matrices                  219
average rank              375.900
unique-row terms          292,310
nonzero destinations      87,810
boundary charge           690,356
uniform + boundary        706,036  (before shared stage/feeder)
with feeder and stage     710,258
```

The normalized target using the same p67 table and raw target differ in
**400 / 405** outputs. The reported unit-1 normalized vector differs from
the supplied p67 one-leg output vector in **395 / 405** coordinates.
Therefore the `698,670` figure is a normalized-coordinate instance, not
the production p67 `N=128` target.

## Memory

The submitted JSON reports no field-register or public-word charge. A
materialized uniform implementation needs at least:

```text
438 F,D words + 70 source accumulators + 31 row values + 405 outputs
= 944 field words
```

Its 31-row/118-term output table needs at least `2*118 + 405 = 641`
public routing words. The normalized boundary table needs at least
`2*288,152 + 87,966 = 664,270` public words, and the raw boundary table
needs at least `672,430`. The memory claim is therefore **Blocked by
omission**, not Verified.

## Reproduction

```sh
PYTHONPATH=scripts python3 -B scripts/s14_p67_uniform_referee.py \
  --json-out reports/s14-p67-uniform-referee.json
```

The declared instance copy has SHA-256
`e81177af35615db939cfbe6ca4494b28bf1df6e45829a7958728be0c40e5050d`.

Machine-readable receipt:
[`reports/s14-p67-uniform-referee.json`](s14-p67-uniform-referee.json).
