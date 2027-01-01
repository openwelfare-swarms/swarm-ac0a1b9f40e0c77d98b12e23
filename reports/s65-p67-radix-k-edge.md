# s65-p67-radix-k-edge

**Status: the radix/K edge is executed on p67 for all values and separate
first variations, and the six-level sparse-tree p64 ledger is below the
1,138,695,161-gate ceiling by 498,038,809 gates.**

The flat 684-gate point-node ledger below is a lower-stage control. The
authoritative degree-labelled ledger is in
`reports/s65-degree-radix-k-transition.md`.

## Exact radix/K transition

For a linear form \(L\), a base \(u\in\mathbb Z_r^2\), and
\(\epsilon\in\{0,1\}^2\), put

```text
z = 2u + epsilon.
```

The two K arguments are \(Lu\) and \(L(u+\epsilon)\). Since
\(F_2(L\epsilon)\ne0\), the K law gives directly

```text
F(L(2u+epsilon))
  = K_{:,2}(V2(F(Lu)), V2(F(L(u+epsilon)))) / F2(L epsilon).
```

Differentiating along the index direction gives

```text
dF(L(2u+epsilon))
  = [K_{:,2}(dV2(F(Lu),dF(Lu)), V2(F(L(u+epsilon))))
     + K_{:,2}(V2(F(Lu)), dV2(F(L(u+epsilon)),dF(L(u+epsilon))))]
    / (2 F2(L epsilon)).
```

Both identities were executed on the actual p67 K tensor and frame table:

```text
bases                         5,329
parities per base                4
forms per transition             4
checked value/tangent states 85,264
value mismatches                  0
derivative mismatches             0
```

A depth-two composition was then carried through all five output channels.
The first edge starts at base \((3,5)\); its four value/tangent outputs are
the complete parent grid of the second edge at base \((6,10)\). The four
grandchildren \((12,20),(13,21),(12,21),(13,20)\) reproduce all 405
value and separate-variation coordinates with `0/405` mismatches.

The complete p67 plane was then rebuilt through the same edge recursion:

```text
K edges                                      1,895
plane points                                 5,329
forms per point                                  4
value mismatches                                 0
derivative mismatches                            0
```

Those K-built values and tangents were fed into the verified root-free
direction/profile contraction over all 74 projective directions. The
result reproduced the requested 405 coordinates with `0/405` mismatches.
Thus the executed control uses the recursive radix/K transition, shares
its form states across all directions, and closes through the actual
root-free profile identity.

## Conservative p64 edge charge

A point-node edge chooses one parity child. It uses the two parent points
\(u\) and \(u+\epsilon\) for all four forms. A value/tangent feature costs
21 gates. It makes four value K calls and eight tangent K calls. The p64
last column has slice cost 40. Extraction costs 12 value gates and 24
tangent gates.

```text
8 parent value/tangent features         168
12 last-column K slices                 480
value extraction                         12
tangent extraction                       24
                                        ----
one point-node edge                     684
```

The executed 2x2-to-2x2 batch primitive, which produces all four parity
children together, costs 2,400 gates. The point-node ledger uses 684 per
edge and re-charges the parent features instead of sharing them across
siblings. The value-only point-node edge costs 220 gates.

## Charged six-level sparse-tree ledger

The committed compact-box census gives 359,839 nodes, 359,670 edges,
267,289 leaves, and 169 root boxes. Each leaf forms the complete 405
value/four-variation tensor in 459 multiplications and is accumulated into
the global output.

| Stage | Charged gates |
|---|---:|
| 359,670 point-node edges x 684 gates | 246,014,280 |
| 267,289 leaves x 459 products | 122,685,651 |
| 267,289 leaves x 405 selector-weight products | 108,252,045 |
| 267,288 x 405 output additions | 108,251,640 |
| 169 roots x 16 frames x 15,872 gates | 42,917,888 |
| 359,839 nodes x 32 addressing gates | 11,514,848 |
| final 405 postprocessing | 20,000 |
| shared constants and inversions | 1,000,000 |
| **Total** | **640,656,352** |

Against the ceiling:

```text
ceilings                       1,138,695,161
charged                         640,656,352
margin                            498,038,809
```

The ledger carries value and all four separate first-variation channels
through the transition and leaf tensor; it does not rely on the p67 linear
derivative postprocessing.

## Conservation and scope

This is a charged sparse-tree circuit. The radix/K edge and a depth-two
composition are executed exactly on p67. The p64 arithmetic is a symbolic
field-gate ledger using the actual p64 K slice cost, actual form count,
actual root-frame charge, and the committed compact-box tree census.
No p64 plane, frequency row, auxiliary prime, or extension-field table is
formed.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p67_radix_k_edge.py
```

Artifacts:

- `scripts/s65_p67_radix_k_edge.py`
- `reports/s65-p67-radix-k-edge.json`
