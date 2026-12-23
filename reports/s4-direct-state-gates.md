# s4-direct-state-gates

Status: **p19/p37 direct 12/33 stored-state Verified; p67/p313/p15
direct-state extension Refuted by an exact projective obstruction; exact
405 and blind 405 -> `t_hat` Verified independently on all three.**

## Result

The direct-bt state is exact where it was derived.  The p19 schedule stores
12 scalars and expands to 33; the p37 schedule stores 33.  Both feed the
405 decoder exactly, with 101 and 1984 direct-bt arithmetic ops, no divisions,
no address splits, and no same-index feature gates:

| case | stored | expanded | direct-bt M+A | exact 405 | blind `t_hat` |
|---|---:|---:|---:|---|---:|
| p19/r13 | 12 | 33 | 80+21 = 101 | True | 7 |
| p37/r31 | 33 | 33 | 1456+528 = 1984 | True | 12 |

The p67, p313 and p15 examples admit the same rank-6 decoder, and their
independent exact 405 outputs feed the blind downstream recovery:

| case | L normal form | cross-ratio orbit | equianharmonic? | exact 405 hash | blind `t_hat` |
|---|---|---|---|---|---:|
| p67/r73 | `(1,0),(0,1),(7,60),(60,66)` | `{4,19,24,50,55,70}` mod 73 | **False** | `d81f771e...` | 3 |
| p313/r349 | `(1,0),(0,1),(253,105),(105,96)` | `{143,144,145,205,206,207}` mod 349 | **False** | `10babe2c...` | 17 |
| p15/r16693 | `(1,0),(0,1),(461,830),(830,16232)` | `{4417,4488,5941,10753,12206,12277}` mod 16693 | **False** | `9d621802...` | 7 |

The full hashes, decoder counts, candidate-state counts, negative controls
and per-channel readout witnesses are in
[`s4-direct-state-gates.json`](s4-direct-state-gates.json).

## Exact obstruction

The p19/p37 direct-bt identity applies the K-law to the canonical
three-offset family

```text
(x+z, x+w z, x+w^2 z),    w^2+w+1 = 0,
```

with the fourth factor `F(lambda x)`.  Its four projective linear forms have
an equianharmonic cross-ratio: one of the six S3 cross-ratio values satisfies
`lambda^2-lambda+1=0`.

For normalized rows `L0=(1,0)`, `L1=(0,1)`, `L2=(a,b)`, `L3=(c,d)`, the
cross-ratio is computed from `u=b/a`, `v=d/c`, and `lambda=v/(v-u)`.
GL2 changes of the two domain variables preserve the projective cross-ratio;
row signs/dilations from a finite table symmetry do not change projective
points.  The target orbits above contain no root of `lambda^2-lambda+1=0`
(all six values are nonzero modulo `r`), so no `h,w` parameterization of
the same 12/33 direct-bt family can represent these target 405 tensors.

This is a no-go for the **unchanged direct-bt 12/33 construction**, not a
claim that no other 33-entry contraction exists.

Official Astra clean-scratch preflight independently confirmed the invariant:
with `[ij]=det(L_i,L_j)`, the cross-ratio is `lambda=ad/(ad-bc)`, row
scalings `u_i` and `G in GL_2(Z_r)` cancel from `[ij]`, and for the canonical
rows `lambda=-w`, so `lambda^2-lambda+1=w^2+w+1=0`.  The advisor's exact
matrix calculation gives `Q(lambda)=42,65,5899` for p67, p313, p15 and
records the caveat that this is geometric non-equivalence, not a general
state-dimension lower bound.  Full answer:
[`s4-direct-state-gates-advisor.txt`](s4-direct-state-gates-advisor.txt).

## Candidate-state measurements

For each target we still built the natural 33-entry candidate (`h=-a/(b+1)`
and both cube roots) and applied the full 27x9x6 decoder.  The decoder has
rank 6 (`E` rank 6, raw `C` rank 27, `M` nonzeros 161, `M P = E` checked
exactly).  Candidate state generation has zero divisions, zero address
splits, and zero same-index feature gates.  Its measured ops are:

| case | candidate h | w roots | state M+A | decode M+A | chosen-readout matches |
|---|---:|---|---:|---:|---|
| p67/r73 | 31 | 8, 64 | 2989+1263 = 4252 | 527+326 = 853 | value 81/81; derivatives 65/81 each (all 16 nonzeros wrong) |
| p313/r349 | 47 | 122, 226 | 14443+6093 = 20536 | 527+326 = 853 | value 70/81; derivatives 65/81 each |
| p15/r16693 | 1727 | 5153, 11539 | 692719+292113 = 984832 | 527+326 = 853 | value 73/81; derivatives 65/81 each |

The p67 candidate's value channel is exact; each derivative channel has
support 16/81 but all 16 nonzero values differ.  This is the concrete
witness behind the cross-ratio obstruction.

## 405 and blind recovery

The exact 405 hashes match the accepted orbit/local-K-law hashes:

```text
p19   7d550556b5aaccd536b2e9a98f05565adcaed3f36fc977efdebbcda18391593a
p37   04dc8584a4f96e0f24e6eed91013a56a60d20824c6303392cc4951272301ad6c
p67   d81f771e93d1688731fd96c154f89d3bb1450ea2dc12a988f10922d9fabb9869
p313  10babe2c52e02837736cfa33e6fa78d2e6685c981e50f2e6df3b1196eebf281f
p15   9d621802f4214ef6216e09340435888a65b69a40ef408b4d33f0faa9204d5a47
```

The blind downstream path contracts 405 to `D/dD` and recovers `t_hat`
without passing the fixture scalar to the solver; every recovered scalar
satisfies `[t_hat]P=Q`.  The p67/p313/p15 recovery has 65 zero labels, 32
simple labels, 4 ratio groups and 4 ratio columns.  Negative controls
corrupting output entries reject the recovered scalar (`t_hat=None`,
`eq_ok=False`): p67/p313 index 0, p15 index 1.

The p67, p313 and p15 exact outputs were all recomputed directly in this run
through the public 1-D lift and `fast_fullbox_lift` (p15: 278,656,249 pairs,
131 chunks, 184.2s for the lift contraction; total script wall 186.1s).
The p15 result is the accepted hash `9d621802...`; no cached output was
needed for the committed JSON.

## Scope and caveats

- The equianharmonic no-go is a projective invariant; it is not a search
  failure over a few `h` values.
- The exact 405 oracle uses `fast_fullbox_lift` (still a finite `r^2` scan in
  this gate); no sub-`r^2`, 100x, rho, or 256-bit claim is made.
- The direct-state state scan and decoder application are division-free;
  decoder construction and blind downstream recovery are charged separately
  in the JSON.
- No old six-product/feature-bank result is claimed.

## Reproduce

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_direct_state_gates.py --compute-p15
```
