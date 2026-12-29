# s12 p37/r31 exact orbit projection circuit

**Worker:** `gln-scout`  
**Scope:** exact full-period finite-ring target at `p=37, r=31`

## Outcome

A fully charged, exact circuit for the p37/r31 full-period one-leg sum costs
**86,451 field gates**:

- generation from the seed: **5,288** gates;
- 135 nonzero orbit representatives: **81,000** gates;
- origin/readout: **163** gates;
- estimated field-register storage: **1,245** field registers plus **810**
  public index/coefficient words.

Reference comparisons:

- p37/r31 brute-force same-instance circuit: **835,592** gates, so the orbit
  projection is **9.665x** smaller;
- the supplied p67 one-leg ledger: **253,538** gates, so the p37 charged
  circuit is **2.933x** below that reference number. This is a cross-instance
  comparison, not a claimed p67 reduction.

The quadratic orbit count is reduced but not removed: the signed stabilizer
has 136 orbits (135 nonzero), so the remaining worst-case work is still
`O(r^2/8)`. The new gain is that the 405-coordinate output projection has only
**79 distinct even half-rows** and rank at most **55**, using only **197**
source coordinates per representative instead of all 405.

## Exact finite-ring instance

`reports/s12-p37-instance.json` (SHA-256
`465ea81dfc57c6c2f05dea91e3652df7ee75dd106473ac09e1d9f5d529c46006`) contains
the valid normalized instance reconstructed from the public fixture

```text
(p,A,B,P,r,t) = (37,5,11,(0,14),31,12)
F_i = h_i C_i,   h_i = 31 if i odd else 1
L = ((1,0),(0,1),(5,10),(21,5)).
```

The executable verifies all of the following before using the circuit:

- `F(0)=(0,0,1)`, `dF(0)=(0,1,0)`;
- `F(-x)=J F(x)`, `dF(-x)=-J dF(x)` for all 31 residues;
- the bilinear K-law and both separate first-variation identities on all
  `31^2=961` ordered pairs;
- all six pairwise determinants of the four linear forms are nonzero.

## Orbit and output projection

The signed GL2(F31) stabilizer of the four projective forms has exactly eight
matrices. Its action on `Z_31^2` has sizes

```text
orbit size 8: 105 orbits
orbit size 4:  30 orbits
orbit size 1:   1 orbit (the origin)
```

For a representative `z`, let `T(z)` be the 405-coordinate value plus four
variation tensor. Summing `T(gz)` over the signed stabilizer gives coefficient
rows on the 405 coordinates. The probe finds:

- only **79 distinct nonempty half-rows** (after the common factor 2);
- projection rank at most **55**;
- only **197** distinct source coordinates used:
  `37` value coordinates and `40` coordinates in each of the four variation
  channels.

Thus each representative needs only 287 field multiplications to form its
197 needed coordinates, and 313 additions to form and accumulate the 79 half
rows. The size-8 and size-4 stabilizer multiplicities are charged separately
(`2*acc8 + acc4`), and the origin is added as its five constant
coordinates.

## Charged ledger

| Stage | M | A | Gates |
|---|---:|---:|---:|
| Seed-to-table generation | 3,630 | 1,658 | 5,288 |
| 135 nonzero orbit representatives (`287 M + 313 A` each) | 38,745 | 42,255 | 81,000 |
| Origin and final 79-row readout | 0 | 163 | 163 |
| **Total** | **42,375** | **44,076** | **86,451** |

Generation charges the K-law recurrence for rows 2 through 30, including the
stored `F,dF,V,dV` tables. The orbit stage charges all 197 source products,
orbit coefficients, stabilizer multiplication, accumulation, origin, and
readout. Public coefficient/index routing is charged separately in the
810-word storage figure.

## Executed commands

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 scripts/s12_p37_uniform_orbit_circuit.py
```

Selected observed fields from the JSON output:

```text
ALL_CHECKS_PASSED
total_field_gates = 86451
total_M = 42375
total_A = 44076
orbit_count = 136
orbit_sizes = {"1": 1, "4": 30, "8": 105}
distinct_half_rows = 79
used_source_coordinates = 197
output_exact_match = true
p37_direct_field_gates = 835592
p37_vs_direct_speedup = 9.665
vs_p67_253538 = 2.933
```

Full machine-readable output is in
`reports/s12-p37-uniform-orbit-circuit.json`.

## Remaining limitation

This is a verified finite-field circuit reduction for the p37/r31 full-period
target. It does not yet remove the remaining `O(r^2/8)` orbit count, and the
p67 N=128 weighted box is not the same instance. A p67 reduction requires the
same projection analysis for the nonuniform 196 weight-pattern classes.
