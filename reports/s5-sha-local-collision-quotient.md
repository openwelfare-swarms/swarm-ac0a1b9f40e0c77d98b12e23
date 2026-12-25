# s5-sha-local-collision-quotient

**Status: Supported, not verified — the K-law state has no sparse local
differential beyond support 8/9, while the equal-weight mask affine hull gives
an exact 34-bit mask-class reduction at 256 bits. The remaining
`K(r)=r/sqrt(ln r)` Laurent factor still puts the family ceiling above
`2^128`, so no `o(√r)` shortcut is claimed.**

## SHA-style search, with the p=7 correction enforced

The p=7 counterexample was replayed explicitly:

```text
p=7, r=13, lambda=5, omega=3, |Gamma|=12, S_all=3
```

Thus `S_all=-1` is not assumed anywhere in the mask search. The chair's
`#7622` target is the actual mask/Laurent cost, not the `S_all` observation.

The actual K-law quotient states `Z_j=(F(mu^j) tensor F(lambda mu^j))` were
searched over every relative quotient shift:

| Fixture | Quotient size | Minimum state-difference support | Max coordinate quiet tail | Linear quiet window |
|---|---:|---:|---:|---:|
| p67/r73 | 6 | 8 / 9 | 1 | 6 |
| p313/r349 | 29 | 8 / 9 | 1 | 9 (all shifts) |
| p15/r16693 | 1391 | 8 / 9 | 1 | 8 (selected shifts `[1,13,107,553,1390]`) |

No low-support state differential or long coordinate quiet tail exists on
the supplied fixtures. The p67 linear window is only the full 6-cycle,
because the 9-dimensional state has no rank-9 obstruction on a 6-cycle.

## Exact mask affine-hull result

The formal diagonal weights from the actual p67/p313/p15/256-bit schedules
have equal-weight groups that can be paired. For a pair of equal-weight bits
`(i,j)` with mask bits unequal, the exponent difference of a two-bit flip is

```text
delta e(delta, gamma) = 4*w*(gamma_i - gamma_j).
```

It is zero on the half of mask pairs where `gamma_i = gamma_j`; a balanced
`k`-pair differential has support `2k` and is quiet on `2^(m-k)` masks.
An affine hull with every pair constrained by `a_i xor a_j = 1` also fixes
the one unpaired weight bit, giving constant `mu_a` and constant Laurent
shift `s_a = T^(2*mu_a)`.

| Schedule | `m` | Pair constraints / unpaired | Constant-`mu` hull dimension / size | Single-pair quiet masks | All-pair quiet masks | Distinct `mu` values |
|---|---:|---:|---:|---:|---:|---:|
| p67/r73 | 15 | 7 / 1 | 7 / 128 | 16,384 | 256 | 30 |
| p15/r16693 | 15 | 7 / 1 | 7 / 128 | 16,384 | 256 | 270 |
| 256-bit | 67 | 33 / 1 | 33 / `2^33` | `2^66` | `2^34` | `1,049,193,782` |

The p67/p313/p15 equal-weight hull reduces the mask-class representation by
8 bits; the 256-bit hull reduces it by 34 bits. The maximum paired
differential supports are 14 bits at p67/p15 and 66 bits at 256-bit.

## Exact cost ceiling

The following counts use the structured four-factor `K_D` RHS:

| Case | Masks | Field operations | log2 field ops | Peak word bits (log2) |
|---|---:|---:|---:|---:|
| p67, original | `2^15` | `205,085,349,009` | 37.577 | 33.414 |
| p67, paired hull | `2^7` | `801,119,889` | 29.577 | 29.200 |
| 256-bit, original | `2^67` | `933,567,581,477,551,955,823,826,065` | 89.593 | 85.340 |
| 256-bit, paired hull | `2^33` | `54,340,785,222,456,465` | 55.593 | 51.340 |

At 256 bits the Laurent-key multiplier is
`log2 K(r)=256 - 0.5*log2(256 ln 2)=252.264`. Therefore:

- original RHS ceiling: `89.593 + 252.264 = 341.857` bits;
- paired-hull RHS ceiling: `55.593 + 252.264 = 307.857` bits;
- even collapsing the mask side to `N=1` leaves
  `274.858` bits from the Laurent factor and unavoidable four-factor solve.

The best mask-only pruning is therefore a **34-bit reduction at 256 bits**,
but the family ceiling remains above `2^128` by about 146 bits. The next
required reduction must act on the Laurent key count or evaluate the final
sum without materializing `K(r)` keys.

## p67 regression

The p67 regression is exact and unchanged:

```text
d = [61,15,35,32,11,58]
d_j + d_{j+3} = 26
S_* = 65, S_all = 66
c-label factors = [62,62], c = 25
81 D entries + 324 derivative slots exact
t_hat = 3 with [t_hat]P = Q
```

The paired-hull mask-class reduction is `8` bits at p67; it does not alter
any p67 output or regression value.

## Verdict

- **K-law state sparse-differential/quiet-tail search:** exact negative on
  all tested quotient shifts; minimum state support is 8/9.
- **Mask affine-hull search:** exact quiet hull exists, `2^33` constant-`mu`
  masks and `2^34` all-pair quiet masks at 256 bits, with a 34-bit
  constant-`mu` mask-class reduction.
- **`o(√r)` shortcut:** not obtained; exact family ceiling remains
  `>2^307` for the paired hull and `>2^274` even with ideal mask collapse.
- **Next target:** apply the same affine-hull/quiet-tail method to the
  Laurent `q(x)` key aggregation, not merely the binary mask index.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  /usr/bin/python3 -B scripts/s5_sha_local_collision_quotient.py \
  --json-out reports/s5-sha-local-collision-quotient.json
```

The receipt contains all state-search witnesses, mask group counts, exact
field/word ceilings, p67 regression checks, and the p=7 correction witness.
