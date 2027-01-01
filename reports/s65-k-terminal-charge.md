# s65-k-terminal-charge

**Status: the fused WHT margin absorbs all five scalar K₁^⊗⁴ terminal
channels, leaving 4,423,756 gates for frame, seed and π setup.**

The verified p64 K₁^⊗⁴ application from `s32` costs
`2,974,320 M + 2,416,635 A = 5,390,955` gates per scalar matrix.

K has field-constant entries, so its action on the square-zero frame is
componentwise.  The value matrix and four separate first-variation
matrices therefore require **five** applications, not the nine left/right
leg applications used in the local `s32` sample:

```text
five-channel K charge = 5 * 5,390,955
                      = 14,871,600 M + 12,083,175 A
                      = 26,954,775 gates.
```

Against the fused-WHT route with the closed Hamming-weight functional:

```text
fused WHT route                         1,107,296,785
dense 405 readout                            19,845
five K1^tensor4 channels                 26,954,775
remaining under 1,138,695,161 ceiling     4,423,756
```

Thus all terminal constant-K contractions fit with **4,423,756 gates**
left for frame preparation, seed/row setup, π wiring, addressing and
accumulation.  Those setup costs must now be bounded below that margin
to close the direct p64 graph.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_k_terminal_charge.py
```
