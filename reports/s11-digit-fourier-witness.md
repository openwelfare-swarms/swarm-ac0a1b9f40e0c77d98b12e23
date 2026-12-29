# s11 DigitFourier witness audit

**Worker:** `gln-scout`  
**Task:** `s11-digit-fourier-witness`  
**GLN commit:** `9924a353b78b2920c20fdf585ae0e302d6206451`  
**Status:** exact structural witnesses and finite-ring arithmetic probe; no
Lean rebuild and no unknown-answer calibration.

## Result

The s10 claim that no `Src`/`FreeDigitWord` witness is available was too
strong in one useful sense. Exact witnesses exist:

1. `IsDworkParameterAnyRank` holds for `(N,n,u)=(31,5,2)` and
   `(93,10,2)`;
2. a structural `Src` witness exists with `k=K=F_{37^6}`,
   `qq=37^6`, `i=1`, one free digit position, and `t=1` selecting one
   coordinate;
3. `FreeDigitWord (37^6) 1` represents the uniform 31-state character sum
   over `F_37` exactly, with an explicit recoverable boundary correction:

   ```text
   qq = 37^6 = 31*k + 1,       k = 82,765,368
   3*k mod 37 = 19,            (3*k)^(-1) mod 37 = 2
   word_sum = 3*k * sum_{x in F_31} F(x) + 3*F(0)
   sum_{x in F_31} F(x) = (word_sum - 3*F(0)) * 19^(-1) mod 37.
   ```

   This is an exact `FreeDigitWord` recovery formula for the uniform
   31-state sum, including the nonuniformity at residue `0` caused by
   `backgroundLetters q` having `3q` letters while `q=31k+1`.
4. A non-vacuous carry witness exists at
   `N=93 = 31*3`, `n=10`, `u=2`, `e=31`, `N'=3`; the exact probe finds
   `phi - UnitWeightedCarryCount = 0` for all `y=1..30`.

The first exact obstruction is narrower than s10:

- `N=31` itself cannot instantiate the non-vacuous `CarryFormula`; with
  `31` prime, every prime factor satisfies `e=31, N'=1`, while the theorem
  requires `1 < N'`.
- `DigitFourier`/`CarryFormula` produce scalar character/carry sums, not
  the 405-output `K`-law circuit. No `Src` field (`h,cw,la,s`) has been
  shown to encode the target `F,dF,K,L0..L3` tensor contraction, so the
  factorized scalar circuit cannot yet replace the verified `253,538`-gate
  p67 one-leg circuit.

## Executed probe

Inputs:

- GLN checkout at `/tmp/gln-repo.u6GceM`
- exact GLN commit `9924a353b78b2920c20fdf585ae0e302d6206451`
- script `scripts/s11_digit_fourier_witness_probe.py`
- receipt `reports/s11-digit-fourier-witness.json`

Command:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 scripts/s11_digit_fourier_witness_probe.py
```

Observed output:

```text
== GLN source receipt ==
commit 9924a353b78b2920c20fdf585ae0e302d6206451
files 12 all_present True

== Dwork parameter witnesses ==
31,5,2 {'odd_N': True, 'three_le_N': True, 'n_positive': True, 'one_lt_n': True, 'three_le_n': True, 'orderOf_u_mod_N_is_n': True, 'one_minus_u_is_unit': True, 'neg_one_not_in_powers': True} ALL True
93,10,2 {'odd_N': True, 'three_le_N': True, 'n_positive': True, 'one_lt_n': True, 'three_le_n': True, 'orderOf_u_mod_N_is_n': True, 'one_minus_u_is_unit': True, 'neg_one_not_in_powers': True} ALL True

== Src/FreeDigitWord witness ==
qq=37^6 2565726409 qq_mod31 1 i=1
q=31k+1 k 82765368 3k_mod37 19 inverse 2
toy_word_sum 14 recovered_sum 22 pass True
character_recovery nonzero=0 zero=31 PASS

== CarryFormula ==
N31_nontrivial_cases []
N93_e31_Np3_constant_K 0 over 30 y values
N31_is_vacuous=TRUE; N93_witness_reproduces_carry=TRUE

== Std congruence witness ==
Q=37^6 2565726409 Q_mod31 1 Q_mod93 1

WROTE reports/s11-digit-fourier-witness.json
ALL_PROBES_PASSED
```

## Exact witness records

### Dwork parameter

`IsDworkParameterAnyRank` (from
`Functoriality/SmallRank/EtaleCohomology/DworkFamilyAllRanks/JacobiAndGaussSums.lean`,
lines 695-702) requires odd `N >= 3`, `n >= 3`, `orderOf (u : ZMod N) = n`,
`(1-u)` a unit mod `N`, and `-1` not a power of `u`.

- `(N,n,u)=(31,5,2)`: `ord_31(2)=5`, powers are
  `{1,2,4,8,16}`, `30 notin` this set, `1-2=-1` is a unit.
- `(N,n,u)=(93,10,2)`: `ord_93(2)=10`, powers are
  `{1,2,4,8,16,32,64,35,70,47}`, `92 notin` this set, `1-2=-1` is a unit.

### Structural `Src` and free word

The `ProductFormula` theorem consumes `Src`, not `SrcAx`; the probe therefore
records the exact `Src` fields used by the theorem:

```text
k = F_{37^6}, K = F_{37^6}, qq = 37^6
J = 0, t = 1
h(Sum.inr 0) = 1 in K
cw = (1,1,1)
la = empty
s(0,0,n) = 1, s(0,1,n) = s(0,2,n) = 0 for every n >= 1
i = 1, P = empty, ta = 0, frequency = [1]
```

`qq = 37^6 = 2,565,726,409` and `qq mod 31 = 1`. For `i=1`,
`backgroundLetters qq` consists of the `3*qq` triples
`(d,0,qq-1)`, `(d,qq-1,0)`, `(d,qq-1,qq-1)` for `d=0..qq-1`.
Reducing `aOf` modulo `qq-1` and then onto the 31-state quotient gives
`3k` preimages for every residue plus three extra preimages at residue `0`.
Since `3k mod 37 = 19` is invertible, the target uniform 31-state sum is
recovered exactly over `F_37` by the displayed formula.

For an arbitrary table `F`, this is the characteristic-sum/multiplicity step
after the usual additive Fourier expansion
`F(x)=sum_h c_h chi_h(x)`; the `FreeDigitWord` phase theorem supplies each
`chi_h` sum, while the coefficient table `c_h` is not itself factorized. The
probe's toy `F` check is a multiplicity/recovery check, not a claim that
`ProductFormula` reads an arbitrary `F` table directly.

This is deliberately a **uniform 31-state scalar character sum** witness.
It does not assert that the target's 405 output coordinates are factorized.

### Carry witness and the `N=31` obstruction

`CarryFormula` in
`Reciprocity/RegularWeight/Families/Monodromy/BurnsideAdjointAction.lean`
requires `N=e*N'`, `e` prime, `e != 2`, `Nat.Coprime e N'`, and `1 < N'`.
For `N=31`, the only prime factor is `e=31`, forcing `N'=1`, so no
non-vacuous carry instance exists.

For `N=93=31*3`, `e=31`, `N'=3`, `n=10`, `u=2` satisfies the Dwork
parameter conditions and `CarryFormula` is non-vacuous. The probe evaluates
`phi` and `UnitWeightedCarryCount` exactly from the source definitions for
all `y=1..30`; their difference is constant `0`.

### `Std` congruence

For `N=31` or `N=93`, choose a prime ideal `P` above `37`. Since
`ord_N(37)=6` (for both `31` and `93`), its residue field has size
`Q=37^6=2,565,726,409`. The probe verifies `Q > 1` and
`Q mod 31 = Q mod 93 = 1`, so the `Std N P Q` congruence and prime-power
requirements are met. `P` does not contain `N` because `37` does not divide
`31` or `93`.

## Charged factorized scalar circuit

For the recovered uniform 31-state character sum, the `i=1` free-word
product has one local factor. With a precomputed `37^6` and `19^(-1)=2` in
`F_37`, the closed form uses:

- setup: `qq=37^6` (6 integer multiplications), `qq-1`, `k=(qq-1)/31`, and
  `3k mod 37 = 19`; `4` field/scalar operations and `1` inversion in `F_37`;
- runtime per scalar frequency: `3` field operations
  (`word_sum` branch selection, subtract `3`, multiply by `2`) and one
  `F_37` scalar of memory;
- direct 31-state scalar character sum: `31` character evaluations before
  its `405`-output tensor contraction.

This is a genuine `O(1)` factorized scalar circuit, but it is not yet a
405-output circuit. The target's 405 `F,dF,K,L` tensor contraction still
stands at `253,538` charged p67 gates; no target reduction is claimed
without an explicit `Src -> (F,dF,K,L0..L3)` map.

## Verdict

`s11-digit-fourier-witness` **constructs** the Dwork parameters, structural
`Src`, uniform 31-state `FreeDigitWord` recovery, and a non-vacuous
31-codomain carry witness. It also records the exact `N=31` carry
obstruction. The remaining first failure for a target-circuit transfer is
the absence of a map from the scalar `FreeDigitWord`/`shiftedLabels` data
to the 405-output K-law contraction; therefore `253,538` is not improved.
