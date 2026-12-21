# Independent audit: 2f777b6 cyclic-translation rank

- **Task:** `s4-cyclic-translation-rank-verify`
- **Status:** Verified 2f777b6 cyclic-translation rank/gcd for all 24 tables x 6 curves, dense d=r-1/r, exact quotient/convolution 405 parity and p15 6-probe; literal translation-rank route cannot meet sub-r2/100x thresholds. No universal sub-r2/100x or asymptotic claim.
- **Verified:** All 144 tables have gcd degree in {0,1} with G=z-1 when g=1 and G=1 when g=0, d in {r-1,r}; small dense circulant ranks match d; p19..p1033 405 outputs and p15 6-output probe exact; F=2 and analytic F=1-z controls exact; accounting matches.
- **Narrowed / refuted:** The 100x/sub-r2 refutation is for the literal sparse quotient/convolution route, not all subquadratic/100x strategies. Output-mode incidences (6,760,395) are not shared triple-mode loops (1,802,772); both exceed the 6,510.29 allowance. Literal mul count is schedule-specific; hoisting changes it but not the verdict. The probed single output d=16,692 is below max d=16,693, both above allowance. Six curves do not prove an asymptotic never-o(r) statement; p15 405 is bounded zero-valued 6-output probe.

## 1. Cyclic translation rank and polynomial gcds

| curve | p/r | gcd pattern (slot0) | d values | min/max d | dense | G=z-1 for g=1 | rank match |
|---|---:|---|---|---:|---|---|---|
| canonical_p19_r13 | 19/13 | [1, 1, 0, 1, 0, 1] | [12, 12, 13, 12, 13, 12] | 12/13 | True | True | True |
| larger_p37_r31 | 37/31 | [1, 1, 0, 1, 0, 1] | [30, 30, 31, 30, 31, 30] | 30/31 | True | True | True |
| larger_p67_r73 | 67/73 | [1, 1, 0, 1, 0, 1] | [72, 72, 73, 72, 73, 72] | 72/73 | True | True | True |
| larger_p313_r349 | 313/349 | [1, 1, 0, 1, 0, 1] | [348, 348, 349, 348, 349, 348] | 348/349 | True | True | True |
| larger_p1033_r1087 | 1033/1087 | [1, 1, 0, 1, 0, 1] | [1086, 1086, 1087, 1086, 1087, 1086] | 1086/1087 | True | True | True |
| p15_p16477_r16693 | 16477/16693 | [1, 1, 0, 1, 0, 1] | [16692, 16692, 16693, 16692, 16693, 16692] | 16692/16693 | True | True | True |
- All dense circulant ranks match gcd d on small curves `True`; all-x quotient remainder checks exact on p19/p37 `True`.
- p15 all 24 tables have d in {r-1,r}, G=z-1 for g=1, and all polynomial invariants exact `True`; g=1 exact G=z-1 `True`.

## 2. Exact quotient/convolution parity and controls

| curve | 405 exact | mismatches | mode incidences | literal muls | sign-rev mism | drop-dense mism |
|---|---|---:|---:|---:|---:|---:|
| canonical_p19_r13 | True | 0 | 4,995 | 158,418 | 74 | 267 |
| larger_p37_r31 | True | 0 | 12,285 | 930,186 | 199 | 252 |
| larger_p67_r73 | True | 0 | 29,295 | 5,225,778 | 76 | 264 |
| larger_p313_r349 | True | 0 | 141,075 | 120,344,274 | 72 | 270 |
| larger_p1033_r1087 | True | 0 | 439,965 | 1,169,009,802 | 76 | 270 |
| p15_p16477_r16693 | 6/6 probe `True` | 0 | 6,760,395 | 275,858,268,498 | 1/6 | 6/6 |
- Small 405 parity all exact `True`; all candidate rows match `True`.
- p15 probe parity `[True, True, True, True, True, True]`; direct/conv values all zero `True`; candidate match `True`.
- F=1+delta0 control (constant polynomial 2): candidate match `True`, analytic F=1-z control on all six curves `True`.

## 3. p15 accounting and 100x shortfall

- output-mode incidences `6,760,395`; shared triple-mode loops `1,802,772`; shared (i,y) iterations `30,093,672,996`.
- literal fp muls `275,858,268,498` = `2538.35x` threshold; allowed length-r modes `6510.29`; mode incidences `1038.42x` allowance.
- baseline `10,867,621,251`; 100x threshold `108,676,212.51`; single probed output d=16,692 (2.56x allowance); max output d=16,693.
- The per-output mode incidence count is 6,760,395; candidate shares W within each triple, whose distinct mode loops are 1,802,772. Both exceed the 6,510.29 allowance, and the literal multiplication count is schedule-specific; no 100x/sub-r2 claim.

## 4. Advisor preflight and receipt

- Advisor evidence: `reports/s4_cyclic_translation_rank_verify_advisor.txt` SHA-256 `d3c49aef59bfbc4891ddc979242bf7b96765f0d6a7139cf96f3dd306b4a40a6d`; session `01a298df-9b9e-7be2-954d-4c79dea6dc39`, model `gpt-6.3-astra`, provider `openai`, clean scratch `/tmp/astra-cyclic-rank-verify.ik6778`.
- Advice resolved: exact translation-rank theorem and sparse quotient formulas, G=z-1 and coprime checks, exact output-mode vs shared-loop arithmetic, sign/drop-dense controls, and scope limitation (dense rank defeats the literal route, not all subquadratic or 100x strategies).
- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 python scripts/s4_cyclic_translation_rank_verify.py --candidate-root <2f777b6-archive> --write-json reports/s4-cyclic-translation-rank-verify.json --write-md reports/s4-cyclic-translation-rank-verify.md`
- Seed: 20261222; Python `3.14.10`; NumPy `2.5.5`.
- Wall: `165.365 s`; peak RSS: `458768` KiB.
- Candidate JSON SHA-256: `94fde64fbce468d4fea09d2cf2276ba1a1ab41e6e3b52fe57435bfcede343eb2`; report MD SHA-256 is recorded in the JSON receipt.

