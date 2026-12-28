# Seed-lazy top-level `K_D` gate

**Status: exact p67 parity Verified; top-level sparse `K_D` removed; the
256-bit route is still above `2^128`.**

The previous gate removed dense `K_D` but still paid the full sparse
contraction at `D=8`.  At the highest recursion level the input is not a
generic tensor: it is a sum of pure minimum-table seeds
`V_{2D}(F(C[j]))`.  The exact `K` law gives a seed-pair jump

```text
K_D(V_{2D}(F(C[j1])) tensor V_{2D}(F(C[j2])))
  = V_D(F(C[j1+j2])) tensor V_D(F(C[j1-j2])),
```

including the dual-number derivative channel.  Replacing that top contraction
by seed-pair jumps preserves every p67 coefficient, value, and derivative.

## Measured p67 improvement

The accepted p67 direct solver is unchanged.  The new circuit executes the
seed jump only at the first level above the minimum table and keeps the
sparse `K_D` circuit for all lower levels.

| Weights | Cutoff | Max `D` | Coefficient vectors | Top `D` seed pairs | Top-layer ops | Lower sparse ops | Total charged ops | Mismatches |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `(1,1)` | `48` | `8` | `251` | `81` | `737,262` | `33,794,536` | `34,531,798` (`2^25.041`) | `0 / 0 / 0` |
| `(2,1)` | `16` | `4` | `79` | `81` | `102,546` | `505,410` | `607,956` (`2^19.214`) | `0 / 0 / 0` |

On the `D=8` layer:

```text
previous 27 sparse K_D applications: 921,175,740 field operations
new 81 pure-seed jumps:                 737,262 field operations
measured reduction:                     1,249.5x
```

The total charged p67 field work for the `H=48` recursion drops from
`954,970,276` to `34,531,798`, a `27.65x` reduction.  The seed-pair charge
is concrete: each pair generates two degree-`D` dual Veronese vectors using
power tables and product-rule derivatives, scales one side, and forms the
dual outer product.  At `D=8`, `b_D=45`, one pair costs
`6,849 M + 2,253 A = 9,102` operations; the implementation uses the fast
monomial constructor and compares it against `check_formal.monomials`.

The mutation control changes the phase scalar from `2` to `3`; the seed
output changes and is detected.  The direct replay still reports:

```text
p=67 r=73 dimension=2 levels through D=8 coefficient vectors=251 vanishing unmarked minima=0
p=67 r=73 dimension=2 levels through D=4 coefficient vectors=79 vanishing unmarked minima=0
```

## Exact seed-pair obstruction at `m=15` and `m=67`

For `m` mask coordinates, each mask `delta` has `2^{|delta|}` shortest
integer seeds.  Across all masks the number of pure seed pairs is

```text
sum_{a,c in {0,1}^m} 2^{|a|}2^{|c|} = 9^m.
```

The zero output mask alone has `5^m` pairs, because each coordinate has
five choices: `(0,0)`, `(1,1)` with four sign pairs.  For the actual schedule
top degrees:

| Case | Top `D` | All-mask seed pairs | Zero-mask seed pairs | Seed-jump field ops | Materialized output words | Below `2^128` |
|---|---:|---:|---:|---:|---:|:---:|
| p15 `m=15` | `2^24` | `9^15 = 2^47.549` | `5^15 = 2^34.829` | `2^143.549` | `2^142.549` | NO |
| 256-bit `m=67` | `2^102` | `9^67 = 2^212.385` | `5^67 = 2^155.569` | `2^620.385` | `2^619.385` | NO |

At `m=15`, the new top-level charge is `2^143.549`, down from the previous
sparse `K_D` lower bound `2^225.508`, but still 15.549 bits above the rho
threshold.  At `m=67`, the all-mask seed-pair term is `2^620.385`, down from
`2^979.508`.  The exact integer pair counts are in the JSON receipt.

Even if the top output vector were kept as seeds instead of materialized,
the all-mask pair count at `m=67` is `9^67 = 2^212.385`, and the zero-mask
pair count is `5^67 = 2^155.569`; both numbers are already above `2^128`.
Thus this seed-lazy explicit circuit cannot be a rho win at 256 bits.

## What changed and what remains

The improvement is real and removes the dominant `D^9` contraction at the
top p67 level.  It does not remove the high-dimensional seed-pair term:
the next unresolved requirement is a compressed sum over the `9^m` local
seed pairs, not a larger dense tensor or a faster field operation.  No
statement is made here about an algebraic compression that never expands
individual mask seeds; that is the remaining research gate.

Artifacts:

- `scripts/s6_seed_lazy_top_level.py`
- `reports/s6-seed-lazy-top-level.json`
- verification: fast-monomial parity, phase mutation control, direct
  `check_formal` parity through `D=8`, and all p67 seed counts
