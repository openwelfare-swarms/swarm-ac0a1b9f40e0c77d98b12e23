# s65-moment-identity-control

**Status: the p67 full-period 81×81 output square is exactly a fourfold
K contraction of one 1,296-entry degree-two moment vector, with 0/6,561
mismatches.**

Let

```text
S = sum_(s,h) F81(L(s,h))
  = sum_(s,h) tensor_i F3(L_i(s,h))
M = sum_(s,h) tensor_i V2(F3(L_i(s,h))) .
```

Then `M` has `6^4 = 1,296` entries and satisfies

```text
S tensor S = K81(M,M).
```

The executable p67 control evaluates all 5,329 plane points, contracts
the 1,296×1,296 moment square through `K^⊗4`, and matches `S⊗S` on all
6,561 entries: mismatches `0`; `S` has support 6.

This proves that the full-period terminal output representation collapses
to the 1,296-component quadratic moment vector.  It does not compute that
moment vector; its evaluation is the remaining direct-graph problem.

Reproduction:

```sh
PYTHONPATH=scripts:artifacts/prime-field-formal-source \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_moment_identity_control.py
```
