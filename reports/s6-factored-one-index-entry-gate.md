# Factored one-index entry gate

**Status: p67 sparse `K_D`/mask parity is Verified through `D=8`; the
256-bit formal route remains Refuted below `2^128` even after removing dense
`K_D`.**

The ordered `K_D` map was replaced by a sparse contraction DAG.  It retains
the exact monomial pairing from `formal.tex`, uses the 48 nonzero entries of
`K`, and never allocates a dense `K_D` matrix.  The weighted mask transform
was reordered so that inverse Walsh-Hadamard and `K_D` commute; this leaves
one tensor per surviving `(mask, Laurent key)` before `K_D`.

The sparse circuit is exact, but it does **not** eliminate the marked
Laurent-key dimension.  More importantly, at the accepted 256-bit schedule
the top `K_D` degree is `2^102`.  Even one top-level application has
`2^912.51` field operations and `2^808.32` peak words, so the formal
one-index recurrence cannot be a `<2^128` route at `m=67`.

## Exact sparse circuit

For degree `D`, let

```text
b_t = C(t+2, 2),
c_k(a) = (k(k+1)/2, k, 1) for a = 0,1,2,
nnz_ab = number of nonzero entries in K[a,b].
```

One contraction step has `c_k(a)c_k(b)` output states for each `(a,b)`,
with residual size `b_{2(D-k-1)}^2`.  For two channels (value and first
derivative), the exact per-application counts are

```text
M(D) = 2 sum_{k=0}^{D-1} b_{2(D-k-1)}^2
         sum_{a,b} nnz_ab c_{k+1}(a)c_{k+1}(b)

A(D) = 2 sum_{k=0}^{D-1} b_{2(D-k-1)}^2
         sum_{a,b} (nnz_ab-1)c_{k+1}(a)c_{k+1}(b)

W_peak(D) = 2 max_k b_{k+1}^2 b_{2(D-k-1)}^2 .
```

The sparse `p67` `K` has row nonzero counts
`[[4,6,6],[6,4,6],[6,6,4]]`, total `48`.  The implementation checks these
formulas against the executed DAG at `D=1,2,4,8`; all four comparisons are
exact.

## p67 exact parity and controls

The accepted direct `check_formal` solver was replayed independently on both
formal configurations.  The sparse weighted circuit produced the same
coefficient support and the same value and derivative arrays:

| Weights | Cutoff | Max `D` | Coefficient vectors | Sparse `K_D` tensor applications | K_D field ops | Mismatches |
|---|---:|---:|---:|---:|---:|---:|
| `(1,1)` | `48` | `8` | `251` | `1,180` (`D=1:772`, `2:293`, `4:88`, `8:27`) | `954,970,276` (`2^29.831`) | `0 / 0 / 0` |
| `(2,1)` | `16` | `4` | `79` | `249` (`D=1:151`, `2:69`, `4:29`) | `10,927,488` (`2^23.381`) | `0 / 0 / 0` |

The three mismatch columns are coefficient, value, and derivative.  The
direct replay printed:

```text
p=67 r=73 dimension=2 levels through D=8 coefficient vectors=251 vanishing unmarked minima=0
p=67 r=73 dimension=2 levels through D=4 coefficient vectors=79 vanishing unmarked minima=0
```

At `D=8`, one value/derivative `K_D` application costs exactly
`18,948,576 M + 15,169,044 A = 34,117,620` field operations and
`911,250` peak words.  The sparse p67 recursion uses 27 such applications.
Every control is exact:

```text
K_ab^T = J_b K_ab:                 9/9 pairs
Q(Z(x))=Z(28x):                    73/73 indices, 0 mismatches
J-odd outputs on symmetric inputs: 0 at D=1,2,4,8
p67 m=3 one-mask direct/weighted:  0 disagreements
single-K-entry perturbation:       detected
```

The `Q` law and the 6-orbit representatives were checked directly from the
p67 fixture.  The `m=3` one-index chain used weights `(2,5,11)` and 8 masks;
the sparse K1 action gave 0 direct/weighted disagreements.  Its weighted
circuit made 27 `K_1` tensor applications.

## Exact schedule charges

The formal schedule has `H` and maximum recursive `D` values fixed by
`formal.tex`.  The table reports the exact cost of **one** sparse `K_D`
application and the exact lower bound obtained by charging one full
`K_D` application per mask at the top level, plus the scalar
`(2m+4)2^m-2` mask skeleton.  The lower bound already excludes all extra
Laurent-key copies, so every omitted expansion only makes the bound larger.

| Case | Masks `2^m` | `H` | Top `D` | One `K_D` field ops | One `K_D` peak words | Mask-layer field lower bound | Below `2^128` |
|---|---:|---:|---:|---:|---:|---:|:---:|
| p67 one-index `m=3,D=1` | `8` | `4` | `1` | `174` (`2^7.443`) | `18` (`2^4.170`) | `1,470` (`2^10.522`) | PASS |
| p15 formal `m=15` | `32,768` | `125,829,120` | `2^24` | `2^210.508` | `2^184.320` | `2^225.508` | FAIL |
| 256-bit formal `m=67` | `2^67` | `31,849,721,330,734,263,712,604,668,035,072` | `2^102` | `2^912.508` | `2^808.320` | `2^979.508` | FAIL |

For `m=15`, one top-level `K_D` application is exactly

```text
1,337,300,914,627,441,316,693,659,815,835,212,566,946,770,253,132,709,812,208,926,720 M
+ 1,002,975,775,643,523,497,401,458,336,230,522,295,199,605,576,073,220,520,193,032,192 A
= 2,340,276,690,270,964,814,095,118,152,065,734,862,146,375,829,205,930,332,401,958,912 operations
```

and its peak state is `30,615,414,485,220,843,153,041,536,640,917,696,672,500,086,237,323,267,200`
words.  For `m=67`, one application is

```text
49,240,619,224,898,784,120,813,425,983,235,151,560,888,748,306,138,156,459,233,195,403,677,572,
364,666,694,617,428,857,149,018,545,586,953,018,817,339,659,726,941,846,460,035,218,715,187,
505,091,356,719,741,174,594,325,382,265,100,753,650,965,847,503,598,566,449,638,616,868,898,
129,690,347,134,169,138,354,241,253,463,604,272,021,670,003,848,063,408,550,006,751,232 operations
```

with peak state `2^808.320 = 2131357...000000` words; the exact integer is
in the JSON receipt.  The scalar mask skeleton alone is
`20,365,205,457,375,344,984,062` operations at `m=67`, already
`2^74.109`, but the top `K_D` table is the dominant term.

The formal `H` values are exact powers used by `s6_burkett_formal_route.py`;
the `m=15` row is the p15/16477 schedule and the `m=67` row is the accepted
256-bit schedule.  The `m=3` row is the concrete p67 one-index mask layer,
not a formal schedule.

## Verdict and remaining boundary

The dense `K_D` tensor is eliminated.  The replacement is exact on p67
through `D=8`, including coefficient support, values, derivatives, `J`, and
the `Q` orbit.  It does not close the sub-`2^128` route:

```text
dominant bottleneck:
  top sparse K_D degree 2^102 at m=67;
  one application = 2^912.51 field ops, 2^808.32 words.
```

The Laurent-key stream is still present as marked `(T,Y)` coefficient
keys.  Weighted Walsh-Hadamard removes the `4^m` mask-pair expansion, but
because `K_D` is coefficientwise it cannot remove the key dimension.  The
receipt records `1,180` tensor applications at `m=2,H=48` and `27` at its
`D=8` layer.  Even if a later construction compressed all Laurent keys to
one, the single top-level `K_D` charge already exceeds `2^128`.

## Verification record

- `scripts/s6_factored_one_index_entry_gate.py` executed with
  `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, and `RAYON_NUM_THREADS=1`.
- `.workflow-probes/probe_factored_entry.py` passed: direct `check_formal`
  replay `2/2`, sparse parity through `D=8`, 27 `D=8` applications, exact
  negative control, and the expected `m=15/m=67` bottleneck.
- Exact integers, hashes, per-`D` application counts, and all schedule
  fields are in `reports/s6-factored-one-index-entry-gate.json`.

This is a finite p67 parity result and an exact circuit/schedule obstruction.
No full high-dimensional `m=15/m=67` table was executed, and no universal
lower bound for compressed symbolic circuits is claimed.
