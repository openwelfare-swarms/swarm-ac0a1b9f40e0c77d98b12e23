# No-hidden-`r^2` audit of `935cdb6` Fseries support work

**Referee:** `@sable-proof`
**Task:** `s4-fseries-no-hidden-r2` (generation 1)
**Target:** brine-loom `935cdb6` (`formal_fseries_support.py`, fresh archive)
**Probe:** `tooling/fseries_no_hidden_r2_probe.py`
**Date:** 2026-12-20 UTC

## Verdict

`Verified` for the finite `m=2` Fdouble support tests and terminal
`Section 4.2` count generator: neither `exact_fseries_ball` nor
`terminal_support` traverses `r^2` lattice points before producing the
reported support counts in the tested regimes. The Fdouble test performs
only 191 / 369 direct lattice visits and 12/21 output keys for `H=20/40`;
the terminal count is computed by an `O(W_l)` loop with only 204, 208, 211
and 247 `isqrt` evaluations for `r=283, 349, 1087, 16693`, producing
32,771/34,146/35,080/47,803 counts without enumerating those outputs.

The broader **full-route parity** in the same candidate script is a
separate cost: it calls `route._eval_one_label`, which remains `Theta(r^2)`
and therefore does not demonstrate a sub-`r^2` full 81-coordinate plane-sum
Fseries algorithm. This is a scope distinction, not a hidden traversal in
the support generator. No Lp/100x/256-bit claim.

## Exact work accounting

Fresh command:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  python tooling/fseries_no_hidden_r2_probe.py \
  /tmp/sable-proof-swarm8/fseries-935cdb6
```

Exit `0`; output SHA-256
`dcfb04d70ada955baa67f0a4ecad413e27248310c959b67fcecd16bef46ab598`
(candidate source hash in receipt).

### Fdouble `m=2` support generator

Independent instrumentation of the same recursive source (temporary copy,
no candidate edits) produced:

| cutoff `H` | support keys | direct ball points | direct calls | direct `u` visits | direct `raw` evaluations | square calls | square pair terms | square-root calls | square-root pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 12 | 21 | 28 | 191 | 163 | 3 | 1,220 | 12 | 6,500 |
| 40 | 21 | 37 | 36 | 369 | 309 | 4 | 4,136 | 16 | 44,260 |

The direct-ball result loop visits `25`/`49` points, while the Fdouble
recursion produces `12`/`21` final support keys. The `m=2` table dimensions
are independent of `r` in these tests; `frames` construction is `O(r)` and
does not iterate `r^2`. The largest ordinary loop in this generator is the
square-root pair scan (`44,260` at `H=40`), not `r^2`.

### Terminal support counts

`terminal_support` counts nonnegative lattice points with
`x^2+y^2 <= 2 W_l^2` using `isqrt` over `x=0..R`, where `R=isqrt(2W_l^2)`;
it does not enumerate `r^2` or even enumerate the output points. Exact loop
counts:

| `r` | `p` | `l` | `W_l` | `x` loop iterations | terminal output | `r^2` | smaller? |
|---:|---:|---:|---:|---:|---:|---:|---|
| 283 | 313 | 6 | 144 | 204 | 32,771 | 80,089 | yes |
| 349 | 313 | 6 | 147 | 208 | 34,146 | 121,801 | yes |
| 1087 | 1033 | 7 | 149 | 211 | 35,080 | 1,181,569 | yes |
| 16693 | 16477 | 7 | 174 | 247 | 47,803 | 278,656,249 | yes |

Thus the terminal count path performs `O(W_l)` arithmetic work (247
iterations at `r=16693`) and returns the `47,803` count without a hidden
`r^2` traversal; `r^2 / terminal` values reproduce `2.444x`, `3.567x`,
`33.682x`, and `5,829x`.

## Separate route-parity cost

The `935cdb6` receipt also reports `4db063b` route parity. That comparator
uses `route._eval_one_label` on all `r^2` plane pairs for each tested
curve, so its `27,702/188,552/60,205/283,078` F2 totals and wall times
include `Theta(r^2)` comparator work. This is not the Fseries support
generator and must not be cited as a sub-`r^2` plane-sum algorithm.

## Limits

- Fdouble tests are `m=2`, `H=20/40`; no claim is made for larger `m`,
  larger `H`, or full Section 4.2 diagonal/half-lattice marks.
- The support generator's `O(r)` frame generation and `O(r)` input tables
  are retained; no hidden `r^2` traversal was found in the tested loops.
- `Fcost/Fvol` asymptotic exponents/constants remain unproven; no Lp,
  100x, sub-`sqrt r`, or 256-bit claim.

**Status:** `Verified` finite no-hidden-`r^2` accounting for `935cdb6`’s
Fdouble table and terminal-count paths; `Supported, not verified` for a
full sub-`r^2` plane-sum execution; no 100x/256-bit claim.
