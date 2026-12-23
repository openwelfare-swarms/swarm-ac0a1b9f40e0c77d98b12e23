# s5-prefix-coboundary-prototype

**Status: Verified for the exact p67/r73 level-0/1 identities; sub-square-root Refuted for this explicit prototype.**

Fixture archive SHA-256: `2c7bbb69fd5b557177fc65036afeb12add442116932b9187e645806bdd1a7077`. Parameters: `p=67, r=73, lambda=33, omega=[8, 64]`.

## Narrow rejection control

The advisor's scalar ansatz `f(2x)+f(2x+1)=a+b f(x)+c f(x+1)` has determinant `13 mod 67` (omega=8), `13 mod 67` (omega=64) on `x=0..3`; coefficient rank is 3 and augmented rank is 4, so the four-row system is inconsistent. This is the required refutation of that narrow recurrence.

## Explicit K-law recurrence

For `g in {1,omega,omega^2,lambda}` define

```text
a_g(x) = K_{2,2}(Q_{gx},Q_{gx}) = F2(2gx)
c_g(x) = K_{2,2}(Q_{g(x+1)},Q_{gx}) / F2(g) = F2(g(2x+1))
```

These are exact by the recovered 22-term K-law; both first variations were checked on all `r^2=5329` pairs. With `H_j=0`:

```text
slot 3:  Z1(x) = [a1 a_omega a_omega2, c1 c_omega c_omega2]
slot 19: Z1(x) = [a_lambda a1^3, c_lambda c1^3]
M0 = [1 1]
M1 = [[1 0 1 0], [0 1 0 1]]
Z2(x) = [Z1_0(2x), Z1_1(2x), Z1_0(2x+1), Z1_1(2x+1)]
```

Thus `Z0(2x)+Z0(2x+1)=M0 Z1(x)` and `Z1(2x)+Z1(2x+1)=M1 Z2(x)` symbolically. The finite check covered `108` level-0/1 identities with `0` value mismatches and `0` variation mismatches.

| Slot | d0 | d1 | d2 | feature degree | raw degree L0 | raw degree L1 |
|---|---:|---:|---:|---:|---:|---:|
| slot3 | 1 | 2 | 4 | 3 | 12 | 48 |
| slot19 | 1 | 2 | 4 | 4 | 16 | 64 |

The width/closing tradeoff is explicit: allowing two-term sums inside `Z2` keeps `d2=2`, while single-monomial adjacent-row features require `d2=4`. Continuing the single-monomial lift doubles width (`d_j=2^j`) and quadruples expanded degree per level (`12->48` for slot 3, `16->64` for slot 19). It is not bounded depth-independently.

## Direct T1 parity

The full p67 prefix recurrence (terminal vector plus odd tails, no hidden block sum in the endpoint) agrees with direct T1 enumeration for both slots and roots, and for slot 19 at `lambda in {0,1,33}`:

| Check | Direct T1 parity |
|---|---|
| root_64_lambda_33 | True |
| root_8_lambda_33 | True |
| slot19_lambda_0 | True |
| slot19_lambda_1 | True |
| slot19_lambda_33 | True |

## Charges

All charges are separated; verification is not folded into the query. The supplied-K model has `0` construction gates and `768` input words. Recovering K from the row table costs `31617M + 28125A` with `36` inversions.

| Resource | Slot 3 | Slot 19 |
|---|---:|---:|
| Full-prefix query M+A | 74+38 | 111+38 |
| Direct T1 baseline M+A | 72+37 | 108+37 |
| Row reads at 37 q evaluations | 111 | 74 |
| K-lift one-x M+A | 1722+153 | 1148+102 |

Endpoint functions `H0,H1` are zero, so endpoint cost is zero. The terminal plus odd-tail evaluations still require 37 q-values (`32+1+4`), exactly the p67 prefix size. Memory is charged in the JSON receipt: supplied K input block 768 words, full-extension dense matrices 682 words (62 sparse nonzeros), and at most 64 active vector words.

## Decision

The exact two-level K-law identity is real and `H=0`, but this explicit construction is a dyadic child expansion, not a compact fixed-width recurrence. Its query is still linear (`37` q-values, more gates than the direct baseline), its width doubles, and its expanded degree grows by a factor of four per level. No sub-square-root path is established from this prototype.
