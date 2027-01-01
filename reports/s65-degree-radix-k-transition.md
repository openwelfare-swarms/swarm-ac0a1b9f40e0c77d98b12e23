# s65-degree-radix-k-transition

**Status: the degree-\(D\) radix/K transition is executable without a dense
\(K_D\) tensor and is verified on p67 through \(D=64\). The conservative
depth-weighted p64 ledger is 832,053,592 gates, 306,641,569 below the
ceiling.**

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

## Depth-weighted p64 ledger

The committed support tree has:

| Depth | Edges |
|---:|---:|
| 1 | 441 |
| 2 | 1,369 |
| 3 | 4,761 |
| 4 | 17,689 |
| 5 | 68,121 |
| 6 | 267,289 |
| **Total** | **359,670** |

The nominal degree schedule is `32,16,8,4,2,1`, giving 288,735,120 edge
gates. To avoid relying on the nominal choice, the ledger uses the upper
schedule `64,32,16,8,4,2`, one extra doubling level at every depth.

| Stage | Gates |
|---|---:|
| Degree-weighted edges, upper schedule | 437,411,520 |
| 267,289 leaf 405 value/variation products | 122,685,651 |
| 267,289 leaf selector-weight products | 108,252,045 |
| Output accumulation | 108,251,640 |
| 169 root boxes, 16 frames each | 42,917,888 |
| Addressing | 11,514,848 |
| Final postprocessing | 20,000 |
| Shared constants and inversions | 1,000,000 |
| **Total** | **832,053,592** |

```text
ceiling                         1,138,695,161
charged                           832,053,592
margin                            306,641,569
```

This supersedes the earlier flat 684-gate-per-edge estimate. Every level
now carries its degree-labelled K transition, and the conservative schedule
still fits below the ceiling.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_degree_radix_k_transition.py
```

Artifacts:

- `scripts/s65_degree_radix_k_transition.py`
- `reports/s65-degree-radix-k-transition.json`
