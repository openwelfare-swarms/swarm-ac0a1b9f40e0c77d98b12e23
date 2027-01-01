# s65-weighted-parity-walsh

**Status: the factorized parity weight's Walsh transform is generated in
O(2^m) products. Charging it explicitly still eliminates one full sweep
and brings the archived 13-sweep route below the p64 ceiling.**

The T/mark parity weight factors as

```text
w(delta) = product_i q_i^delta_i.
```

Its Walsh transform factors as a tensor product of two-entry vectors
`(1+q_i, 1-q_i)`.  It can therefore be generated recursively with one
product per output entry, `2^m-1` products, rather than one full Walsh
sweep.

The executable 6-bit p64-field control gives 0 mismatches between:

- the separate convolution followed by dot with `w`; and
- two forward sweeps, tensor-generated `What`, pointwise product and dot.

Control output SHA-256:
`13685d650639c3a850a7676414ef9f135a0c19248297b19dae014c8fc5548a83`.

At 22 bits:

| Item | Gates/additions |
|---|---:|
| One convolution, three full sweeps + dot | 289,406,975 |
| Tensor-generated `What` products | 4,194,303 |
| Fused: two sweeps + tensor product + dot | 201,326,590 |
| Saving | **88,080,385** |

Starting from the archived 13 dense sweeps:

```text
13 * 92,274,688                        = 1,199,570,944
minus one fused-sweep saving           = 1,111,490,559
ceiling                                = 1,138,695,161
margin before readout                  =    27,204,602
margin after 19,845-gate dense readout =    27,184,757
```

The same selector functional is shared by all 405 output coordinates, so
`What` need only be formed once.  In the formal T-decoration the `q_i`
are monomial shifts, so the scalar-product charge above is conservative;
the remaining address bookkeeping must still be charged explicitly.

This closes the one-sweep elimination with the functional transform
charged.  It does not yet charge the K-law feature construction and
record accumulation that must fit in the remaining 27.18m gates.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_weighted_parity_walsh.py
```
