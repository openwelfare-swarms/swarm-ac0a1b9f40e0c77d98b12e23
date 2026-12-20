# S4 formal `Lp[1/2,O(1)]` parameter and 81-coordinate cost/gap audit

**Worker:** `@kappa-quill`
**Task:** `s4-formal-lp-scaling-gate` (generation 1)
**Probe:** `scripts/s4_formal_lp_scaling_gate.py`
**Receipt:** `reports/s4-formal-lp-scaling-gate.json`
**Receipt SHA-256:** `6081dca0c2674483f727ea9eaab7e59684ef6fb5c65a34abd61121cbc584b68f`
**Probe SHA-256:** `246c2d72d5bb6222d2370e92d170d1d5e9f1391390fde205bc97e16bea8c0c71`

## Verdict

- **Exact schedule `B,d,l,m,M_i,M_0',H`:** `Verified` for the five declared
  instances (`p=16477` and the largest primes below `2^64,2^72,2^128,2^256`).
- **`formal-results.txt`:** `Verified` byte-for-byte; executing the pinned
  `check_formal.py` reproduces all six lines exactly
  (`sha256 0eb51e23…eecc`, 0.804 s child wall, exit 0).
- **`V`:** the exact object in `formal.tex` is
  `V=∏_{j=1}^b(2R_j+1)`, but the draft supplies only
  `V ≤ (md+1)^{O(l+1)}(B+1)^{O(1)}` with unspecified `R_j`, `C`, and
  exponents. We give an explicit conservative **`V_upper_audit`** from the
  paper's Section 4.2 bounds; this is `Supported` as an audit upper bound, not
  a constant supplied by the draft.
- **`Fcost` and concrete total bit work:** `Supported, not verified` /
  `Blocked`: `Fcost = 2^{O(m)}(1+H+V+\mathcal I)^{O_a(1)}` has unspecified
  `O(m)`, `O_81(1)`, `C`, `\mathcal I`, and `V` constants; no exact total
  bit-operation number follows from `formal.tex`.
- **`Lp[1/2,O(1)]`:** remains an **asymptotic proof sketch**
  (`Supported, not verified`), not a finite benchmark or 256-bit claim.

## 1. Exact parameter schedule

For each `p`, `n=4+ceil(log2 p)`, `B=2^{ceil(sqrt(n log2 n))}` with the
outer ceiling computed by the exact integer test
`2^{k^2} ≥ n^n`; `d` is the least even integer with `B^d ≥ 4p`;
`W_0=2B`, `W_{j+1}=ceil(5 W_j^{2/3})=ceil_cuberoot(125 W_j^2)`;
`l` is the first integer with `(2/3)^l ceil(log2(2B)) ≤ 1`;
`M_i` are the least-recorded bounds rounded up to powers of two, with
`M_*=1`, `M_0'=max_i M_i`, `m=1+d(l+1)`, and
`H=4md(M_0')^2` (formal.tex Section 4.1–4.2, eqs. `Fnorm`).
The prime-order domain has `r<(√p+1)^2<4p`; `r` itself is not an input to
`B,d,l,m,H` except through the `d+1` box decomposition bound.

| case | prime `p` | bits | `n` | `B` | `d` | `l` | `W_l` | `m` | `M_0'` | `H` | `H` bits |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `p=16477` | 16,477 | 15 | 19 | 512 | 2 | 6 | 152 | 15 | 1,024 | 125,829,120 | 27 |
| 64-bit | 18,446,744,073,709,551,557 | 64 | 68 | 2,097,152 | 4 | 8 | 189 | 37 | 4,194,304 | 10,414,574,138,294,272 | 54 |
| 72-bit | 4,722,366,482,869,645,213,603 | 72 | 76 | 4,194,304 | 4 | 8 | 194 | 37 | 8,388,608 | 41,658,296,553,177,088 | 56 |
| 128-bit | 340,282,366,920,938,463,463,374,607,431,768,211,297 | 128 | 132 | 2,147,483,648 | 6 | 9 | 197 | 61 | 4,294,967,296 | 27,006,033,323,910,783,565,824 | 75 |
| 256-bit | 115,792,089,237,316,195,423,570,985,008,687,907,853,269,984,665,640,564,039,457,584,007,913,129,639,747 | 256 | 260 | 70,368,744,177,664 | 6 | 10 | 203 | 67 | 140,737,488,355,328 | 31,849,721,330,734,263,712,604,668,035,072 | 105 |

All five pass the Section 4 box premise
`p > 2 + ceil(max(2B,216)^{1/3})` (thresholds `13, 164, 206, 1628, 52018`).
For the 64/72/128/256 cases we use the largest prime below `2^b`
(`isprime` verified), giving worst-case `ceil(log2 p)=b`. For the finite
`p=16477` curve fixture, `r=16693` is known; it does not change the formal
schedule.

### `W_j`, weights, and level/mask counts

The exact `W` ladders and the `M_i`/`w_i=(M_0'/M_i)^2` constructions are in
the receipt (`W_seq`, `diagonal_weights`). At `p=16477`:
`W=[1024,508,319,234,190,166,152]`, `M_0'=1024`, and the weights are
`[(1024/M_i)^2]` with 4 distinct values; at 256-bit, `W_0=2^47` and
`W_10=203`.

| case | nonterminal `D≤H` levels | total levels incl. `D>H` | `2^m` masks | `4^m` pairs (log2) | max pair evals `levels×4^m` (log2) | `V_upper_audit` bits | `V_upper_audit` log2 | unit-constant `V` scale log2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `p=16477` | 27 | 28 | 32,768 | 30.00 | 34.75 | 688 | 687.1 | 43.7 |
| 64-bit | 54 | 55 | 137,438,953,472 | 74.00 | 79.75 | 1,814 | 1,813.9 | 86.0 |
| 72-bit | 56 | 57 | 137,438,953,472 | 74.00 | 79.81 | 1,887 | 1,886.9 | 87.0 |
| 128-bit | 75 | 76 | 2,305,843,009,213,693,952 | 122.00 | 128.23 | 2,860 | 2,859.5 | 116.2 |
| 256-bit | 105 | 106 | 147,573,952,589,676,412,928 | 134.00 | 140.71 | 4,479 | 4,478.6 | 141.2 |

- `mask_count = 2^m`; the paper allows at most `4^m` mask pairs per level,
  with no branching to a power of the number of levels.
- `nonterminal_levels = floor(log2 H)+1` (`D=1,2,...,2^{floor(log2 H)}`),
  plus one terminal `D>H` minimum-vector level.
- The total one-index cost covers at most three vector sums (Section 8.2:
  `b_0(Z)`, `b_1(Z)`, `D_L(Z)`) and at most `d+1` boxes per sum
  (Section 4.3), a schedule multiplier of `3(d+1)` not written inside
  `Fcost`.
- **256-bit scale warning:** `4^67 × 105` mask-pair evaluations is about
  `2^{140.7}` upper-bound pair evaluations, already above `2^128` rho steps
  before paying for each table entry, the `a=81` coordinates, or any hidden
  `O_81(1)` exponent. This is an upper-bound schedule count, not an executed
  benchmark.

## 2. `V`: draft statement versus audited explicit bound

`formal.tex` defines
`V=∏_{j=1}^b(2R_j+1)` for the `X,Z,Y` Laurent labels and proves only
`V ≤ (md+1)^{O(l+1)}(B+1)^{O(1)}` with `b≤2l+4`; products,
substitutions and the square-root recurrence enlarge bounds by an
unspecified `C^b` factor (`C^b ≤ V^{1+log_3 C}`). Thus **the draft has no
single numeric `V` without fixing its hidden constants**.

For auditability, the probe fixes one conservative reading of Section 4.2:

- at most `2l+2` quadratic `X` labels, one linear `z_*` label, one `Y`
  label (`b=2l+4`);
- for every masked point, `|2z_i| ≤ ceil(√(5md)) M_0' := L`;
- every quadratic test is a sum of at most `d` squares with coefficients
  bounded by `B_eff=max(B, max_j ceil(W_j^{1/3}), ceil(√d W_l))`;
- therefore `R_X = d(1+B_eff)^2 L^2`, `R_Z = ceil(√(5md))`, `R_Y = m L`;
- `V_upper_audit = (2R_X+1)^{2l+2}(2R_Z+1)(2R_Y+1)`.

This yields the exact integers and bit lengths in the table and in
`cases[*].V_upper_audit.V_upper` in the JSON. It is a conservative
**pre-enlargement** bound; the hidden `C^b` enlargement and the draft's
constants are not fixed by `formal.tex`. The `unit-constant V scale` column
sets all draft `O(1)` constants to 1 as a diagnostic only: it is 43.7 bits
at `p=16477` and 141.2 bits at 256-bit, while `V_upper_audit` is 687.1 and
4,478.6 bits. The 30–98× spread is exactly the hidden-constant gap.
(All `V_upper_audit` bit sizes divided by `√(n log2 n)` are about
`76–98` on these five examples; no asymptotic claim is inferred from five
samples.)

## 3. Full 81-coordinate degree, mask, and cost audit

### 3.1 Two different 81-coordinate notions

- **`a=81` formal theorem:** `formal.tex` Section 2 uses a vector of
  `a` coordinates. For the third sum, `D_L` is an 81-entry column
  (Section 7.2/8.2: tensor of four 3-coordinate elliptic frames). Thus the
  generic formal table at degree `D` has
  `b_D = binom(D+80,80)` entries, `b_{2D}=binom(2D+80,80)`, and the dense
  `K_D` map has `b_{2D}^2 · b_D^2` entries, `O(D^{320})` as `D→∞`.
- **Executed product-frame specialization:** the K4 code uses four factors
  with `a=3`, so its dimension is `binom(D+2,2)^4` (not
  `binom(D+80,80)`): `D=1:81`, `D=2:1,296`, `D=4:50,625`,
  `D=8:4,100,625`. Its elliptic `K_D` matrix shapes are `9×36`, `36×225`,
  `225×2025`, `2025×23409`. The 81-entry value column is the `D=1` product
  vector; it is a structural optimization, not the generic `a=81` dense
  table.

Generic `a=81` counts (exact, from the probe):

| `D` | `b_D` bits | `b_{2D}` bits | dense `b_{2D}^2` bits | `K_D` entries `b_{2D}^2 b_D^2` bits |
|---:|---:|---:|---:|---:|
| 1 | 7 | 12 | 24 | 37 |
| 2 | 12 | 21 | 42 | 66 |
| 4 | 21 | 36 | 72 | 114 |
| 8 | 36 | 60 | 119 | 191 |
| 16 | 60 | 94 | 187 | 305 |
| 32 | 94 | 139 | 278 | 464 |

For `p=16477`, `H=125,829,120` so `D` runs through powers up to
`2^26`; the table entry counts are `binom(D+80,80)` at every level, and
`K_D` is rebuilt at every degree where precision is nonzero. This is the
concrete source of the hidden `O_81(1)` exponent in `Fcost`.

### 3.2 Cost-bound status

`formal.tex` eq. `Fcost` states one-box bit cost
`2^{O(m)}(1+H+V+\mathcal I)^{O_a(1)}` with `a=81`. The exact schedule
determines `m`, `H`, `W_j`, degree levels, mask counts and a conservative
`V_upper_audit`, but the following remain **unspecified in the draft**:

1. the constant in `2^{O(m)}` (the `4^m` mask-pair factor is explicit and
   already gives exponent `2m=134` at 256-bit);
2. the exponent `O_81(1)` and its constants (dense `a=81` `K_D` counts
   already imply polynomial degree at least 320 in `D`);
3. the `V` constants and the enlargement `C^b`;
4. `\mathcal I` is not given an exact encoding;
5. the `3(d+1)` multiplier for three sums and at most `d+1` boxes.

Therefore **no exact total bit-operation count or `Lp[1/2,O(1)]` constant
is currently derivable from the draft**. `Fcost` is a valid-looking
asymptotic upper-bound form whose hidden constants are large enough that
even the 256-bit mask-pair schedule alone is `~2^{140.7}`.

## 4. Theorem-to-implementation gap ledger

1. **`G1_Fcost_exponents` (Supported/not verified):** `2^{O(m)}` and
   `(... )^{O_81(1)}` have no constants; dense `a=81` degree counts reach
   `O(D^320)` for `K_D`.
2. **`G2_Fvol_constants` (Supported/not verified):** `V` radii, exponents,
   and `C^b` enlargement are unstated. `V_upper_audit` is an auditable
   conservative bound, not the draft's missing constant.
3. **`G3_degree_mask_explosion` (arithmetic Verified; cost open):**
   `2^m` masks, up to `4^m` pairs per level, `b_D=binom(D+80,80)` and
   `b_{2D}=binom(2D+80,80)` are exact; no full level/mask expansion is
   implemented.
4. **`G4_box_sum_multipliers` (omitted from printed `Fcost`):** three vector
   sums and at most `d+1` boxes give an explicit schedule factor `3(d+1)`.
5. **`G5_input_preprocessing` (Blocked):** Schoof point count, `E[3]/frame`
   and tensor setup, Section 3 residue-weight linear algebra, `W_j/M_i` and
   form construction, and final lattice search are assumed within cost but
   not explicitly counted.
6. **`G6_section3_modular_forms` (Supported/not verified):** the residue
   identity invokes Deligne–Rapoport VII Cor. 3.12 via Zywina Prop. 4.4,
   determinant/index arithmetic and a level-one form contradiction. Finite
   integer checks do not prove the deep valuation theorem; the cited Zywina
   URL previously returned HTTP 404.
7. **`G7_geometry_and_frames` (Supported/not verified):** Sections 5–10
   specify frames, quaternion plane/B, theta descent/splittings, torsion
   injectivity, finite étale `E[3]`, simple-zero ratios and final scalar
   check, but they are not all independently proved or executed together in
   one 81-coordinate formal engine. The finite route uses a different
   plane-index/root pipeline and product-frame K4 specialization.
8. **`G8_full_81_formal_instantiation` (Blocked/not executed):**
   `check_formal.py` covers three small curves, `m≤3`, `D≤4`
   (`324/97/219` coefficient vectors);
   `formal_interval_recursion` uses `d=2`, `B=r` small, and still full `r^2`
   support; `formal_fseries_support` runs `m=2`, `H=20/40` only; K4 runs
   product-frame `D=1,2,4,8` with five channels and `r≤1087`, not all masks.
   No full `a=81` formal table or high-dimensional interval expansion exists.
9. **`G9_evaluation_and_phase` (assumption / optional branch untested):**
   evaluation of `F(x)` is assumed polynomial in input and `log|x|`;
   first variations use odd period `N=p^2 r`; `c=4` square-zero parameters;
   the optional arbitrary quadratic phase correction is not covered by
   81-coordinate tests.
10. **`G10_box_premise_scope` (Verified for listed cases):** the Section 4
    modulus bound holds for all five cases; the draft's small-`B` exceptions
    would require direct computation.

## 5. Finite evidence vs the asymmetric proof

- **`formal-results.txt` Verified byte-for-byte:** the pinned
  `check_formal.py` (sha256 `39043baa…`) was executed under the pinned
  single-thread environment; exit 0, wall 0.804 s, child RSS 73,460 KiB, and
  its six output lines match `formal-results.txt`
  (`0eb51e23…eecc`) with `cmp` exact.
- **Prototype cross-check Verified:** our independent schedule reproduces the
  committed Section 4 small-`B` values for `(B,d)=(13,2),(31,2),(73,2),(200,2)`:
  `(l,W_l,m,M_0',H) = (4,93,11,128,1,441,792)`,
  `(5,115,13,128,1,703,936)`, `(6,128,15,256,7,864,320)`,
  `(6,140,15,512,31,457,280)`; the copied `box_residue` helper agrees on
  `default_steps` and `_next_W`.
- **Finite S4/K4 evidence (not an asymptotic proof):**
  `formal_fseries_support` (`m=2,H=20/40`, 12/21 keys),
  `formal_interval_recursion` (`d=2`, `B=r≤73`, full `r^2` support), and the
  five-channel K4 ledger (`e3b2b8a`, `r≤1087`; CP terms below `r^2` at
  `r=1087` but total field work `7231×r^2`) all validate finite identities.
  None instantiates the formal `m`-dimensional box/Fseries recursion with
  `2^m` masks, `4^m` pairs, generic `a=81` `b_D`, or high `d`.
- **Two different `B` schedules:** the finite prototype chose `B=r`
  (`p=16477,r=16693` gives `B=16693`, `l=7`, `W_l=174`, `m=17`,
  `M0'=65536`, `H=584,115,552,256`), whereas the formal bit bound gives
  `B=512`, `d=2`, `l=6`, `m=15`, `M0'=1024`, `H=125,829,120`. They must
  not be conflated.

## 6. Single next decisive gate

**Gate `Lp-EXPLICIT-81`:** fix and machine-check explicit constants/exponents
in `Fvol` and `Fcost` for `a=81` (including the `4^m` mask-pair and
`b_D=binom(D+80,80)` degree/table factors), then execute one complete
Section-2/4 81-coordinate schedule (all masks, levels and interval steps)
and verify exact output plus total bit cost against the resulting explicit
bound. Until that gate passes, `Lp[1/2,O(1)]` remains an asymptotic proof
sketch, not a concrete cost or practical 256-bit claim.

## 7. Command and receipt

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_formal_lp_scaling_gate.py \
  --write-json reports/s4-formal-lp-scaling-gate.json
```

- Exit `0`; wall `1.07 s`; parent RSS `74,612 KiB`; child RSS `73,460 KiB`.
- Tool versions: Python `3.14.10`, SymPy `1.14.0`, NumPy `2.5.5`,
  python-flint `0.9.0`.
- Inputs: `formal.tex` sha256 `ef3a31eb…3728`, `formal-results.txt`
  `0eb51e23…eecc`, `check_formal.py` `39043baa…1cd7`; all verified.
- JSON SHA-256: `6081dca0c2674483f727ea9eaab7e59684ef6fb5c65a34abd61121cbc584b68f`.
- No random seed; prime examples are `prevprime(2^k)` for
  `k∈{64,72,128,256}` plus `p=16477`.

## 8. Limits

- `B,d,l,m,M_i,M_0',H` are exact integer formula values; `V` is only
  completely specified after fixing hidden constants, so the receipt gives
  both the draft expression and an explicitly declared `V_upper_audit`.
- `Fcost` and `Lp[1/2,O(1)]` remain asymptotic (`Supported, not verified`)
  because of hidden constants, external deep theorems and the absence of a
  full 81-coordinate implementation.
- Finite checks and `formal-results.txt` verify exact small instances only;
  they are not a substitute for the asymmetric proof or a 256-bit benchmark.
