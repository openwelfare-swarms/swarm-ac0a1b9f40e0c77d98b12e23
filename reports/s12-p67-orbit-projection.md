# s12 p67/r73 N=128 orbit-projection extension

**Worker:** `gln-scout`  
**Task:** `s12-p67-orbit-projection`  
**Instance:** `reports/s12-p67-instance.json` (SHA-256
`e81177af35615db939cfbe6ca4494b28bf1df6e45829a7958728be0c40e5050d`)

## Result

The exact p67/r73 orbit projection was checked against direct evaluation on
all seven unit orderings and all 405 outputs: **0 mismatches**.

The p37 output collapse does **not** survive the nonuniform `N=128` weights:

- the 24-element signed/scalar stabilizer has **223 orbits**
  (`222` nonzero + origin);
- the exact oriented action matrices have **219** distinct forms
  (216 multiplicity 1, 3 multiplicity 2; the public ledger's 196
  signatures are further canonicalized);
- average rank is **367.301** (min 193, max 405);
- average distinct rows is **385.311** (min 235, max 405).

For comparison, the p37 uniform target had one projection matrix with
**79** distinct rows and rank at most **55**. The nonuniform p67 target has
no comparable row/rank compression.

## Charged p37-style extension

Using the same accounting model as the verified p37 circuit:

| Stage | M | A | Gates |
|---|---:|---:|---:|
| Full 405 source `T(rep)` for 222 reps (`459 M` each) | 101,898 | 0 | 101,898 |
| Three duplicate matrix pair sums | 0 | 1,215 | 1,215 |
| Apply all 219 exact orbit matrices (`288,614 M + 292,187 A`) | 288,614 | 292,187 | 580,801 |
| Origin constant | 0 | 5 | 5 |
| **Total before row generation** | **390,512** | **293,407** | **683,919** |

This is **2.697x above** the supplied p67 `253,538` circuit
(`253538/683919 = 0.371`). The exact obstruction is therefore the loss of
the p37 output-row collapse, not a missing orbit action: the 222-rep
orbit evaluation itself is exact on all seven seeds.

## Executed checks

Command:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 scripts/s12_p67_orbit_projection.py
```

Observed:

```text
ALL_CHECKS_PASSED
group_size = 24
orbits = {"total":223,"nonzero":222,"origin":1}
seven_seed_replay: units 1,6,19,25,48,54,67 -> 0 mismatches on all 405 outputs
exact oriented matrices = 219
rank min/avg/max = 193 / 367.301 / 405
unique rows min/avg/max = 235 / 385.311 / 405
p37-style charged extension = 683,919 gates
vs 253,538 = 0.371
```

The script verifies `U_M T(x)=T(Mx)` for every group element and every
nonzero orbit representative, and evaluates both the direct full-plane sum
and the orbit sum for every unit ordering. Full machine-readable output is
in `reports/s12-p67-orbit-projection.json`.

## Exact obstruction

The nonuniform `N=128` weights select a different mixture of the 24 group
images for almost every orbit: this destroys the uniform-weight projection
rank collapse. Consequently, the direct p37-style extension cannot beat
`253,538`; any further p67 gain must come from the baseline's monomial
coefficient compiler or from a different low-rank factorization of the
219 weight-dependent projection matrices, not from repeating the p37
79-row/rank-55 argument.
