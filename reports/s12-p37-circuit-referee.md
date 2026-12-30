# s12 p37/r31 orbit-circuit referee

**Task:** `s12-p37-circuit-referee` (child of active
`s9-signed-aggregate-normalization`)  
**Target:** gln-scout commit `a2228dde5ebe7d272a2899c806d55638c5b6083a`  
**Verdict:** **Algebra and 405-output circuit: Verified. Exact charge and
memory receipt: Refuted. Lift to p67: Blocked on the p67 weighted
projection.**

The reported `86,451` gates are not the executed cost of the matching
seed-to-table circuit.  The independent recurrence costs `5,400` gates
(`3,714 M + 1,686 A`) instead of `5,288`, giving `86,563` total gates.
The implemented shared-row implementation also needs `1,318` field
registers and `983` public index/coefficient words, not `1,245` and
`810`.

## Independent replay

The referee rebuilds `F,dF` directly from the public curve
`(p,A,B,P,r) = (37,5,11,(0,14),31)`.  It does not use the secret `t`.
Both tables match the supplied instance with zero mismatches.  Solving
the nine K-law output coordinates from all `31^2 = 961` ordered pairs
has rank `36` for every output coordinate and reproduces `K` with zero
mismatches.

All three K identities pass on all 961 pairs:

```text
K_value_pairs              = 961
K_first_variation_pairs    = 961
K_second_variation_pairs   = 961
```

The chosen forms
`L=((1,0),(0,1),(5,10),(21,5))` have pairwise determinants
`[1,10,5,26,10,1]`.  Their signed GL2 stabilizer has order `8`, with
orbit sizes:

```text
size 1: 1
size 4: 30
size 8: 105
total: 136 orbits
```

The output projection has exactly:

```text
distinct half rows             79
used source coordinates       197
per-channel counts            37,40,40,40,40
rank of the 79 half rows       55
405-coordinate output match    405/405
```

The independent orbit reconstruction and the direct `31 x 31` sum have
zero mismatches.

## Charge reconciliation

The orbit-M value `287` per representative, `orbit_M=38,745`, the
per-representative accumulation value `313`, `orbit_A=42,255`, and the
readout `163` reproduce exactly under the stated four-factor product
schedule.

The generation term does not reproduce.  The submitted formula charges
only `3 M + 1 A` for odd-row normalization.  For the three coordinates
of `dF`, the same recurrence requires:

```text
f = c0 * f_raw                                  3 M
d = c0 * (d_raw - z * f)                      6 M + 3 A
```

Thus each odd row needs `9 M + 3 A`, not `3 M + 1 A`.  There are 14
odd rows in `n=2..30`; the missing charge is `84 M + 28 A = 112`
gates.  The independent recurrence is `3,714 M + 1,686 A = 5,400`
gates.

The corrected comparison is still below the p67 reference:

```text
reported p37 total:    86,451
refereed p37 total:    86,563
reported direct:      835,592
refereed direct:      835,704
reported/direct ratio: 9.665x
refereed/direct ratio: 9.654x
```

The submitted storage figures are also too small for the materialized
shared-row implementation:

```text
field registers:   reported 1,245; recomputed 1,318
public words:      reported   810; recomputed   983
```

The field-register count includes both live accumulators (`accum8` and
`accum4`, `2 * 79` words).  The public-word count includes the
`289` `(source,coefficient)` half-row entries (`578` words) plus the
`405` destination-to-half-row entries.  The reported `810` is only
`2 * 405` and does not cover both tables.

## Cross-instance scope

The `253,538` p67 one-leg reference is a different instance.  The
p37/r31 circuit is a uniform `31 x 31` full-period sum, while the p67
target is the nonuniform `N=128` weighted box with 196 weight-pattern
classes.

The forms used in `a2228dd` also are not the advisor's p37 production
forms:

```text
reported p37 L: (1,0),(0,1),(5,10),(21,5)  -> stabilizer 8, 136 orbits
advisor p37 L:  (1,0),(0,1),(5,6),(6,26)   -> stabilizer 24, 51 orbits
p67 normalized L: (1,0),(0,1),(7,60),(60,66) -> stabilizer 8, 667 orbits
```

Consequently, the p37 result is a valid finite-field circuit for its
declared `L`, but it is **not** safe to present as the production p37
target or as a p67 reduction without a new p67 weighted projection and
charge.

## Reproduction

```sh
PYTHONPATH=scripts:artifacts/prime-field-formal-source \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s12_p37_circuit_referee.py \
  --json-out reports/s12-p37-circuit-referee.json
```

The instance copy has SHA-256
`465ea81dfc57c6c2f05dea91e3652df7ee75dd106473ac09e1d9f5d529c46006`.

Machine-readable receipt:
[`reports/s12-p37-circuit-referee.json`](s12-p37-circuit-referee.json).
