# s65-sparse-box-walsh

**Status: exact scalar control and support census. The compact selector
boxes have Walsh support of size at most 4, so their convolutions can be
evaluated by direct character sums without any full Walsh sweep.**

For one base-64 digit:

- a full range `[0,64)` has parity counts `(32,32)` and Walsh transform
  `(64,0)`;
- a leading partial range `[0,d)` has parity counts
  `(ceil(d/2),floor(d/2))` and Walsh transform `(d,d mod 2)`.

Lower free digits therefore force frequency bit zero.  Each axis has at
most one partial leading digit and hence support size 1 or 2.  A
two-axis compact box has support size at most 4.

The executable 6-bit p64-field control on a compact box weight gives zero
mismatches between full XOR convolution followed by the functional and
the four-frequency character formula.  Output SHA-256:
`7b3d967201f764ca2c20ed3463bbbfee80d8648dfb8298f64f468b71f9046c68`.

Support-size census over the compact boxes:

| Component | support 1 | support 2 | support 4 |
|---|---:|---:|---:|
| Short axis | 2 | 4 | 0 |
| Full `r` axis | 3 | 4 | 0 |
| Corner | 4 | 16 | 16 |
| Strip | 6 | 20 | 16 |
| Complete period | 9 | 24 | 16 |

At 22 bits, a scalar convolution by either full three-sweep transform or
direct sparse characters costs:

| Evaluation | Gates |
|---|---:|
| Full three-sweep convolution | 285,212,672 |
| Direct characters, support 1 | 8,388,609 |
| Direct characters, support 2 | 16,777,218 |
| Direct characters, support 4 | 33,554,436 |

Even the worst compact box saves `251,658,236` gates on one scalar
convolution.  Therefore the previous 13-dense-sweep obstruction is
bypassed by this functional-support route, provided the final coefficient
functional factors through the compact box parity weight as expected.
The remaining task is to carry that factorization through the ordered
K-law coefficient records and charge the polynomial-record operations.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_sparse_box_walsh.py
```
