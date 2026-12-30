# s18-zero-frequency-frame

**Status: Verified for the p67 405-coordinate paired interface and for the
generalized index alignment. The naive fixed bilinear K replacement is
Refuted on 36 signed witnesses (rank `X=6`, rank `[X|Y]>=7`). The
degree-at-most-four obstacle is Verified, while a nonlinear row transport
or richer six-seed feature circuit remains open; no sub-ceiling finite-ring
evaluation is claimed.**

The workflow advisor declined technical review of the application framing;
the four executable probes pass and the refusal is recorded as non-approval,
not as a technical finding or approval.

## 1. What was independently executed

The p67/r73 control implements

```text
K^+_{ij}(L,R) = K_ij(V(F((L+R)/2)), V(F((L-R)/2)))
              = F_i(L) F_j(R)
a_t = (sum_i eta^i F_i(L_0)) (sum_j eta^(3j) F_j(L_1))
P_c(t) = frame_c(L_0,L_1,L_2,L_3) * a_t
```

in the degree-nine extension `F_67[eta]/(eta^9-2)`. Here `t=(s,h)`, and
`L_i` are the actual p67 raw forms. The script checks the **unreduced**
expression `P_c(t) * a_t^(p^9-2)` on:

- all `73^2 = 5,329` plane points;
- all 81 value coordinates;
- all four separate first-variation channels, 324 further coordinates;
- the actual p67 box weights, with the substitution `a_t^(p^9-1)=1`.

The result is:

| Check | Result |
|---|---:|
| Plane points | 5,329 |
| `a_t != 0` | 5,329 / 5,329 |
| `a_t * a_t^(-1) = 1` mismatches | 0 |
| Value mismatches | 0 / 81 |
| Derivative mismatches | 0 / 324 |
| Explicit `P_c a_t^(-1)` samples | 5 / 5 |

The factorized inverses need only `2*73` extension-field inversions because
`a_t` is the product of one row functional in `s` and one in `h`. The
charged control uses:

| Quantity | Count |
|---|---:|
| `nu(67^9-2)` | 110 |
| Extension multiplications for inverses | 11,096 |
| Base-field multiplications in those inverses | 898,776 |
| Frame value multiplications | 2,477,985 |
| Frame additions | 2,157,840 |
| Wall time | 0.38 s |

The identity is exact but it is still a **pairing-interface check**, not a
sub-ceiling evaluator: the p67 control still walks all `r^2` plane points.

## 2. Generalized alignment evaluation (`#8322`)

The advisor archive `/tmp/s15-alignment-evaluation.zip` and its verified
report were replayed and retained under
`artifacts/advisor-context/s15-alignment-evaluation/`.  Our independent
script rechecks the normalized large-ring forms, the conic identity, the
alignment multiplier `mu=628227859903282382` and its inverse, the order
`(r-1)/3`, the auxiliary prime `q=8454673159523`, the exact order of `p`
modulo `q`, and the corrected p67 ledger.

The generalized index alignment is **Verified**.  The proposed naive fixed
bilinear K replacement is **Refuted**:

```text
rank X = 6
rank [X | Y] >= 7
```

on the 36 actual signed witnesses.  The order of `nu=mu^(-1)` forces an
invertible row transport of dimension at least `ord_q(p)`, so a 3-dimensional
or fixed six-lift K replacement cannot work.  The advisor's p67 corrected
control ledger is **1,782,835** field gates (`933,824` multiplications plus
`849,011` additions), far below the operation ceiling but not a large-ring
circuit.  The next required object is therefore a nonlinear row transport
or a richer feature family, not the uncorrected six-lift K map.

## 3. Exact finite-ring arithmetic

The script independently recomputes the S133 data:

- `c_R` normalization: all **2,300** folded residue classes pass;
- signed integer mass:
  `-56,181,637,214,623,903,319,478,998,664,619,349,976,115`;
- maximum five-high-digit mass bound:
  `22,688,087,313,676,249,251,400,634,854,185,784,836,096`;
- lower bound on nonzero residue points:
  `335,042,712,677,533,351,353,216,667,437,915,785`.

The `F_{p^54}` and `F_{p^9}` field hypotheses are checked without an
unverified extension-field call. For the large prime:

```text
p mod 4 = 3, p mod 9 = 7
root of order 6 = 2041472731235713555
54 Frobenius scales, 27 squared scales
```

## 4. The first exact obstruction and the first open degree

For an exponent-addition merge of effective degree at most four, a circuit
with `g` gates and 3,645 scalar outputs can span at most

```text
C(g + 3645 + 4, 4)
```

columns. At the operation ceiling `g = 1,138,695,161`, this is
`70,052,594,259,563,578,184,857,214,125,314,510`, below the certified
`335,042,712,677,533,351,353,216,667,437,915,785` nonzero-point lower bound.
The least passing gate floor is **1,683,941,166**.

The degree-five counting bound is not obstructed:

```text
C(1,138,695,161 + 3,645 + 5, 5)
  = 15,953,761,158,166,094,371,600,489,585,853,607,507,609,522
  > 335,042,712,677,533,351,353,216,667,437,915,785.
```

Therefore the degree-at-most-four common merge is **Refuted** at the
operation ceiling, while a degree-five or direct-terminal construction is the next
circuit class to build. The current p67 replay proves the paired algebra
that such a circuit must preserve; it does not prove that the degree-five
monomials can be evaluated with 1,138,695,161 gates.

## 5. Reproduction

```sh
PYTHONPATH=scripts:artifacts/prime-field-formal-source \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s18_zero_frequency_frame.py \
  --json-out reports/s18-zero-frequency-frame.json
```

The exact JSON receipt is `reports/s18-zero-frequency-frame.json`. The
fresh public ring instance remains:

```text
p = 9223372037854778803
r = 9223372043186831161
A = 0, B = 2
P = (2956600822393573338, 6122711628536858124)
Q = (2308053982880181385, 2095561697801668726)
```
