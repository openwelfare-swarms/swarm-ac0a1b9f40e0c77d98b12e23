# s5-square-root-quotient-attack

**Status: Supported, not verified — no growing-family `o(√r)` evaluator is
yet proved. Exact p67 six-orbit behavior and exact quotient/Frobenius
obstructions are executed; the observed `S_* = p-2`, `S_all = p-1` identity
on all three fixtures is a candidate shortcut, not a theorem.**

## Result in one line

The p67 opposite-pair relation gives an exact constant-size `S` shortcut.
For p313 and p15, the quotient sequence has no tested compact autonomous
polynomial recurrence; the linear/affine obstructions are `28 > √349` and
`176 > √16693`; and Frobenius trace coordinates cost `29` and `1391` words.
A full replay unexpectedly gives `S_* = p-2` and `S_all = p-1` for all
three fixtures, which is the next promising theorem to attack.

## Replay and exact p67 result

The unchanged advisor bundle
`artifacts/advisor-bundles/quotient-sum-cI1i0ZA2/quotient-certificates.zip`
(SHA-256 `f11d82efe751964cfcbe614d95051ff032183aa5ce1dc8f8b336e1a954d910ee`)
replayed with `quotient.py` exit `0` and `replay.py` exit `0`.

The p67 six-orbit sequence is exact:

```text
lambda = 27, mu = 28, Gamma = <lambda,8>, |Gamma| = 12
d0..d5 = [61,15,35,32,11,58]
d_j + d_{j+3} = 26  for j = 0,1,2
S_* = 36(d0+d3) = 65
S_all = 1 + S_* = 66
c-label factors = [62,62], c = 25
```

The p67 public-input 81-coordinate replay remains exact:

| Check | Result |
|---|---|
| `D` entries | `81`, exact against direct reference |
| `dD` derivative slots | `324`, exact against direct reference |
| recovered `t_hat` | `3`, with `[t_hat]P = Q` |
| shortcut charge from bundle | `209 M + 98 A`, `307` gates, `1,249` stored words |

Thus p67 is an exact constant-size case and is not a growing-family
standard.

## Growing-family obstruction at p313 and p15

The quotient cycle sizes are `29` and `1391` respectively. The bundle's
linear/affine obstructions were replayed and verified:

| Fixture | `m=(r-1)/12` | `√r` | Linear/affine lower bound | Frobenius quotient cycles | Explicit trace words |
|---|---:|---:|---:|---|---:|
| p313/r349 | 29 | 18.682 | 28 | `[29]` | 29 |
| p15/r16693 | 1391 | 129.201 | 176 (Hankel) | `[1391]` | 1391 |

For p313, the four irreducible degree-seven factors of the quotient
polynomial have a nonzero difference rank of 28; every shift-independent
linear averaging rule must use all 29 quotient positions. For p15, the
nonzero 176-by-176 Hankel minor certifies an affine visible dimension of at
least 176. Both lower bounds exceed their square-root budgets.

In addition, the attack tested compact autonomous polynomial recurrences in
the scalar observable

```text
d_{j+k} = P(d_j, ..., d_{j+k-1}),  k <= 4 on p313, k <= 20 on p15
```

for degrees `2..4` on p313 and degrees `2..3` on p15. Eleven candidates were
identifiable (more equations than monomials); **zero** fit. This is a new
negative result for a nonlinear recurrence class not covered by the
one-step boundary-potential tests.

The Frobenius audit also confirms the handoff's cycle structure:

- p313: quotient shift `21`, cycles `[29]`, trace words `29`;
- p15: quotient shift `553`, cycles `[1391]`, trace words `1391`.

Explicitly materializing the trace/Fourier coordinates is therefore
`Θ(r)` words, not `o(√r)`.

For the fixed-complexity polynomial summation class, the handoff theorem
requires `S_* = r-1` for sufficiently large admissible `r`. The supplied
fixtures have instead:

| Fixture | `S_*` | `r-1` | `S_all` | `p-1` |
|---|---:|---:|---:|---:|
| p67 | 65 | 72 | 66 | 66 |
| p313 | 311 | 348 | 312 | 312 |
| p15 | 16475 | 16692 | 16476 | 16476 |

Thus the fixed-complexity polynomial rule does not supply a valid shortcut
on these fixtures.

## New observation: the `p-2 / p-1` candidate

Extending the quotient replay beyond the bundle’s sampled prefixes gives,
exactly:

```text
S_*   = p - 2
S_all = p - 1
```

for all three supplied fixtures. This is a remarkably compact candidate
identity, but the current computation is a finite-fixture observation, not
a proof for arbitrary growing `r`. It is recorded as a candidate rather
than counted as an `o(√r)` algorithm.

## Verdict

- **p67:** exact constant-size opposite-pair evaluator, verified.
- **p313/p15 linear/affine class:** exact obstruction, `28 > √349` and
  `176 > √16693`.
- **Tested compact nonlinear recurrence class:** no identifiable fit.
- **Explicit Frobenius trace class:** `29` and `1391` words, above `√r`.
- **Growing-family `o(√r)` algorithm:** not yet verified; exact obstruction
  is established for the stated restricted classes, and the `S_all=p-1`
  observation is the next target to prove.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  /usr/bin/python3 -B scripts/s5_square_root_quotient_attack.py \
  --json-out reports/s5-square-root-quotient-attack.json
```

The script extracts and replays the advisor bundle unchanged, executes the
p67 D/dD/t_hat replay, and records all quotient, Frobenius, recurrence, and
obstruction data in the JSON receipt.
