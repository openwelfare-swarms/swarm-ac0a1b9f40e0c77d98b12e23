# s27-s7-generic-interface

**Status: the generic ordered S7 operator
`G[pair] -> pi^steps -> 81x81 terminal -> normalized 405` is Verified on
p67 for odd and even push depths. This supplies the ordered-contraction
consumer required by `K-LAW-C_R-S7-CONTEXT`; the 64-bit S133 sparse `G`
generator remains the input supplied by the advisor interface.**

## 1. Generic operator

Given a sparse map

```text
G[(u_s,u_h),(v_s,v_h)]  in F_p
```

the script applies the closed-form plane-pair push

```text
pi^(2j)(u,v)     = 2^j (u,v)
pi^(2j+1)(u,v)   = 2^j (u+v, u-v)
```

componentwise on the two plane coordinates.  At the pushed pairs it forms
the terminal matrices

```text
B0     = sum G  Phi(u') tensor Phi(v')
L_f    = sum G  dPhi_f(u') tensor Phi(v')
R_f    = sum G  Phi(u') tensor dPhi_f(v')
```

where `Phi` is the 81-coordinate fourfold frame in the
`j0 + 3*j1 + 9*j2 + 27*j3` coordinate order.

The ordered K_D variation law has

```text
H = [[1, 1], [1, -1]],       H^2 = 2 I.
```

The script applies `H^steps` to `(L_f,R_f)` and inverts it exactly to
recover the normalized separate variation channels.  The rank-one value
terminal `B0 = S tensor S` is normalized through a nonzero diagonal pivot;
the resulting 405 vector is `[S, S_0, S_1, S_2, S_3]`.

## 2. Executed checks

A sparse nine-pair `G` was pulled back through the exact inverse of
`pi^steps`, passed through the generic operator, and compared over all 405
coordinates against the independently assembled target.

| Test | Steps | Coordinates | Mismatches |
|---|---:|---:|---:|
| Sparse pullback, odd depth | 1 | 405 | 0 |
| Sparse pullback, even depth | 20 | 405 | 0 |
| `H` / `H^-1` control | 1..11 | 9 matrices each | 0 |
| p67 separable c_R/S7 prepull | 20 | 405 | 0 |
| p67 uniform full-plane prepull | 20 | 405 | 0 |

The actual p67 prepull uses the nonuniform weight
`f(s,t)=(1+[s<55])(1+[t<55])` and the actual p67 frame/forms.  It verifies
that the prescribed pullback and push reindex to the same 405 target.

The uniform full-plane prepull was then fed through the archived
`contract_405_to_DdD` and `recover_from_DdD` path.  It returned
`t_hat = 3` with `[3]P = Q = (25,4)`, so the ordered G-to-scalar seam is
closed on p67.

## 3. Remaining boundary

This result is the ordered `K_D`/`pi`/405 consumer, not the full 64-bit
scalar gate.  The next input is the exact sparse 64-bit `G[pair]` generated
by the S133 c_R weighted transfer, together with its chosen even push depth.
The interface is implemented and ready to receive it.

## 4. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s27_s7_generic_interface.py \
  --json-out reports/s27-s7-generic-interface.json
```

Artifacts:

- `scripts/s27_s7_generic_interface.py`
- `reports/s27-s7-generic-interface.json`
