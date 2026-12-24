# s5-label-factorization

**Status: Verified exact `r^2 -> r` label setup on p19/p67/p313; sub-square-root remains open.**

The three scalar labels `(c, alpha, beta)` are independent of the target point
`Q`.  Choosing the public branch `Q=P` on the fixtures with `r = 1 mod 4`
makes the standard quaternion plane split into two proportional coordinate
pairs.  The quadratic phase and all four frame factors then separate, so each
label double sum factors into two length-`r` sums.

## Exact result

The factorized sums match the complete reference route:

| Fixture | `(c, alpha, beta)` | Independent targets checked | Mismatches |
|---|---|---:|---:|
| p19/r13 | `(6, 6u, 0)` | 12/12 | 0 |
| p67/r73 | `(25, 62u, 0)` | 72/72 | 0 |
| p313/r349 | `(166, 79u, 0)` | 5/5 | 0 |

The p67 plane pairs are `(0,3)` and `(1,2)`, with pair multiplier
`lambda=27` and `lambda^2 = -1 mod 73`.  The p313 check used the same
pairing; the general code discovers the two proportional pairs and the
independent pivot rows directly from the quaternion plane.

After one fixed label setup, the existing exact target path recovered all
`72/72` nonzero p67 targets with no repeated label sum.  A representative
query used `78` elliptic-curve additions, `17` scalar-multiplication calls,
`16` LLL loop steps and four norm-`r` candidates.  The full P table is still
`O(r)` and is charged once.

## Cost reduction

Three direct labels use `3 r^2` plane terms.  The factorized setup uses
`6r` one-dimensional terms:

| Fixture | Direct 3-label terms | Factorized terms | Reduction |
|---|---:|---:|---:|
| p19/r13 | 507 | 78 | 6.5x |
| p67/r73 | 15,987 | 438 | 36.5x |
| p313/r349 | 365,403 | 2,094 | 174.5x |

Thus the label stage is now exact `O(r)` rather than `O(r^2)`.

## What is still not sub-square-root

On p67 the two factor-sums for each label have cyclic shift ranks:

- `c`: `(73, 73)`;
- `gcomp`: `(73, 73)`;
- `g1`: `(72, 73)`.

They therefore have no small linear recurrence.  At p67 the factorized setup
still uses `438` length-term entries versus `sqrt(73)=8.544`; actual field
gates include the frame scan and the one-dimensional sums.  The remaining
bottleneck is a pair of full-rank length-`r` theta/frame sums.  A further
`r -> o(sqrt r)` step requires a nonlinear or cohomological evaluation of
those two sums; a linear transfer state is ruled out by the recorded ranks.

p15/r16693 satisfies `r = 1 mod 4` and has the same structural factorization,
but was not executed in this run because the reference `norm_W` square-table
allocation exceeded the 7.7 GiB host limit.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  /usr/bin/python3 -B scripts/s5_label_factorization.py \
  --json-out reports/s5-label-factorization.json
```

The JSON receipt records the exact labels, target controls, pairings,
multipliers, p67 cyclic ranks, query counts, and scaling.
