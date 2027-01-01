# s65-sparse-top-state-count

**Status: corrected ordered Walsh-tree count from the verified advisor
`s133-character-tree` certificate.**

The earlier 267,289-leaf census omitted retained character prefixes. The
13 axis-root lengths are

```text
period: 8, 5, 57, 26, 55, 60, 57
tail:   47, 11, 22, 63, 39, 8
```

For a root length \(\ell=2^t q\) with \(q\) odd, the number of surviving
character prefixes at depth \(j\) is \(2^{\max(0,j-t)}\). Summed over all
13 roots:

| Depth | Axis labels | Ordered product nodes |
|---:|---:|---:|
| 0 | 13 | 169 |
| 1 | 21 | 441 |
| 2 | 39 | 1,521 |
| 3 | 76 | 5,776 |
| 4 | 152 | 23,104 |
| 5 | 304 | 92,416 |
| 6 | 608 | 369,664 |

There are **493,091** ordered nodes and **492,922** tree edges. The
terminal tree has **369,664 leaves**.

With an 81-entry value state per retained record:

```text
369,664 * 81 = 29,942,784 field entries.
```

These nodes are retained transform states. They do not by themselves form
the root \(H_0[(I,d),(J,e)]\) cell sums.

Reproduction:

```sh
python3 -B scripts/s65_sparse_top_state_count.py
```

Artifacts:

- `scripts/s65_sparse_top_state_count.py`
- `reports/s65-sparse-top-state-count.json`
