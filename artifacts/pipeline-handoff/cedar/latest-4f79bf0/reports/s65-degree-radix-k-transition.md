# s65-degree-radix-k-transition

**Status: the degree-\(D\) radix/K transition is executable without a dense
\(K_D\) tensor and is verified on p67 through \(D=64\). The conservative
post-\(H_0\) transform ledger on the corrected ordered tree is 1,099,902,339
gates, 38,792,822 below the ceiling. The root \(H_0\) data-generation
circuit remains a separate cost.**

## Exact factorized degree-\(D\) transition

Write

```text
M = K_:,2(V2(F(a)), V2(F(b))).
```

The K law gives

```text
M = F2(a-b) F(a+b).
```

Because \(F(a-b)=F(-L\epsilon)\) is the fixed frame at the small parity
offset, its second coordinate is the known nonzero scalar
\(c=F_2(L\epsilon)\). Therefore, for every degree \(D\),

```text
V_D(F(a+b))
  = V_D(M) / c^D.
```

Differentiating the two K inputs gives

```text
dM = K_:,2(dV2(F(a),dF(a)),V2(F(b)))
   + K_:,2(V2(F(a)),dV2(F(b),dF(b))).
```

Both input indices advance with \(a\) and \(b\), so \(dM=2c\,dF(a+b)\), and

```text
dV_D(F(a+b), dF(a+b))
  = dV_D(M,dM) / (2 c^D).
```

No \(K_D\) coefficient tensor is constructed. The transition is one
three-component K column call plus the ordinary monomial jet of the output
vector.

## Executed p67 verification

The transition was executed on the actual p67 K tensor and four forms.

| Degree | Transition states | Value/tangent mismatches |
|---:|---:|---:|
| 1 | 85,264 | 0 |
| 2 | 85,264 | 0 |
| 4 | 85,264 | 0 |
| 8 | 100 sampled | 0 |
| 16 | 100 sampled | 0 |
| 32 | 100 sampled | 0 |
| 64 | 100 sampled | 0 |

The degree-1, 2 and 4 checks cover every base, parity and form. Higher
degrees are sampled deterministically with seed `20270102`.

## Degree-edge charges

For one form, a transition uses two 21-gate parent jets, one value and two
tangent K column calls at 40 gates, the three-entry derivative sum, the
ordinary monomial value/derivative tables, and scaling by the fixed inverse.
The complete four-form edge charge is:

| Degree \(D\) | Monomials | Four-form edge gates |
|---:|---:|---:|
| 1 | 3 | 684 |
| 2 | 6 | 804 |
| 4 | 15 | 1,164 |
| 8 | 45 | 2,364 |
| 16 | 153 | 6,684 |
| 32 | 561 | 23,004 |
| 64 | 2,145 | 86,364 |

These are unreduced Veronese charges. Reducing degree-\(D\) jets modulo the
frame cubic to dimension \(3D\) can only lower them.

## Corrected depth-weighted p64 ledger

The earlier support census was short by retained character prefixes. The
verified advisor `s133-character-tree` certificate gives 13 axis roots and
the corrected ordered tree:

| Depth | Edges |
|---:|---:|
| 1 | 441 |
| 2 | 1,521 |
| 3 | 5,776 |
| 4 | 23,104 |
| 5 | 92,416 |
| 6 | 369,664 |
| **Total** | **492,922** |

The axis-label counts are `13,21,39,76,152,304,608`; their squares give
`169,441,1521,5776,23104,92416,369664` ordered product nodes, or 493,091
nodes including depth zero.

The nominal degree schedule is `32,16,8,4,2,1`, giving 388,011,288 edge
gates. To avoid relying on the nominal choice, the ledger uses the upper
schedule `64,32,16,8,4,2`, one extra doubling level at every depth.

| Stage | Gates |
|---|---:|
| Degree-weighted edges, upper schedule | 571,082,328 |
| 369,664 leaf 405 value/variation products | 169,675,776 |
| 369,664 leaf selector-weight products | 149,713,920 |
| Output accumulation | 149,713,515 |
| 169 root boxes, 16 frames each | 42,917,888 |
| Addressing, 493,091 nodes | 15,778,912 |
| Final postprocessing | 20,000 |
| Shared constants and inversions | 1,000,000 |
| **Total** | **1,099,902,339** |

```text
ceiling                         1,138,695,161
charged                         1,099,902,339
margin                             38,792,822
```

This supersedes both the earlier flat 684-gate-per-edge estimate and the
uncorrected 267,289-leaf count. Every level now carries its degree-labelled
K transition, and the conservative schedule still fits below the ceiling.

## Missing \(H_0\) boundary

The 169 roots are pairs of axis roots, not individual frame points. Each
root cell is

```text
H0[(I,d),(J,e)] =
  sum_{s in D_(I,d), h in D_(J,e)} E(s,h),
```

and has to be formed before the character transform. The experienced
advisor obstruction stands: the K law determines matched products but does
not identify their sum with a product of sums because unmatched cross-terms
remain. The explicit K-driven \(H_0\) reference costs about \(1.172e41\)
gates, so the ledger in this report is the charged post-\(H_0\) transform,
not yet a complete below-gate p64 input circuit.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_degree_radix_k_transition.py
```

Artifacts:

- `scripts/s65_degree_radix_k_transition.py`
- `reports/s65-degree-radix-k-transition.json`
