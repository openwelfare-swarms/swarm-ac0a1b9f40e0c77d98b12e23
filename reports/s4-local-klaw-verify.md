# s4-local-klaw-verify

- Status: **Verified on executed finite scope (clean replay of Wren local K-law block/CRT): advisor p103/r17/B4 and p19/p37/p67/p313/p1033 exact; p15 projection only; no finite sub-r^2/100x claim. Advisor conditional r^(51/26+o(1)) is asymptotic and unmeasured. One p15 projection accounting finding: formula_charge omits CRT_S.**
- Chair advisor artifact: `dc82d89:reports/chair-advisor-subr2-bridge.md`.
- Wren commit `d04f970`; script SHA-256 `ac0ec74da788683fc86f515747191797b7ea8b44c4abcd668001396d85c61a21`; report SHA-256 `c11333a0029650a07108f75d5c98296c1f55d1bde42c46bb12f780c96a5272a2`.
- Replay wall `28.686s`; peak RSS `121,680` KiB.

## Independent advisor p103/r17/B4 replay

- Exact 81 value + four arbitrary-slot variations: `True` / `True`.
- Counts: M=`1,337,805`, A=`869,472`, I=`65`; direct=`52,020`; Q=`48`, U=`816`, N=`17`, R=`17`, crt_bits=`289`.
- Negative controls: corrupt inverse `81`, skip tail `81`, early CRT `81` mismatches.

## Real-rung independent replay

| case | p | r | B | exact | M5 | A5 | I5 | Q | N | R | M5/r² | block/direct ops | ungrouped |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `p19_r13` | 19 | 13 | 2 | True | 1,024,875 | 876,105 | 180 | 23 | 39 | 13 | 6064.3 | 12.50x | True |
| `p37_r31` | 37 | 31 | 4 | True | 10,613,925 | 6,928,365 | 360 | 41 | 31 | 465 | 11044.7 | 20.28x | True |
| `p67_r73` | 67 | 73 | 4 | True | 109,762,335 | 71,218,230 | 595 | 46 | 292 | 657 | 20597.2 | 37.74x | True |
| `p313_r349` | 313 | 349 | 4 | True | 3,404,881,935 | 2,207,608,965 | 2030 | 57 | 7329 | 4537 | 27954.5 | 51.20x | True |
| `p1033_r1087` | 1033 | 1087 | 2 | candidate-hash `True` | 13,257,595,395 | 11,313,094,110 | 5635 | 40 | 294577 | 3261 | 11220.3 | 23.11x | formula/ungrouped |

- p313 independent full block exact: `True`; candidate hash match: `True`; cached p313 replay wall `324.314s`.
- p1033 independent value block exact: `True` (wall `229.24s`); independent direct 405 raw hash `f2789905118eec7f93fae479abcec5ddf78347ecb5e7a291bcf9bd87d3a5c5e1`.

## p15 projection (not executed)

| B | N | R | Q | crt_bits | M5 (projected) | M5/r² | Wren A5 | corrected A5 (with CRT_S) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 69,659,889 | 16,693 | 51 | 312 | 3,996,744,415,065 | 14342.9 | 3,410,554,926,510 | 3,410,554,947,165 |
| 4 | 17,410,799 | 83,465 | 83 | 579 | 11,770,350,865,605 | 42239.7 | 7,630,142,369,640 | 7,630,142,403,255 |
| 8 | 4,340,180 | 884,729 | 141 | 1115 | 22,168,883,962,710 | 79556.4 | 13,806,297,349,200 | 13,806,297,406,305 |

- p15 executed: `False` (projection only); Wren accepted 7c5590d hash is context, not a block parity measurement.

## Candidate parity and Wren report checks

- `p103_value_exact`: `True`
- `p103_slots_exact`: `True`
- `p103_value_muls`: `True`
- `p103_value_adds`: `True`
- `p103_value_inv`: `True`
- `p19_r13_candidate_exact`: `True`
- `p37_r31_candidate_exact`: `True`
- `p67_r73_candidate_exact`: `True`
- `p313_candidate_exact`: `True`
- `p1033_candidate_exact`: `True`
- no_finite_sub_r2_claim: `True`
- p1033_r1087_A5: `True`
- p1033_r1087_B_N_R_Q: `True`
- p1033_r1087_I5: `True`
- p1033_r1087_M5: `True`
- p1033_r1087_U_total: `True`
- p1033_r1087_crt_bits: `True`
- p1033_r1087_exact405: `True`
- p1033_r1087_ungrouped: `True`
- p103_Q_U_N_R: `True`
- p103_crt_bits: `True`
- p103_one_channel_A: `True`
- p103_one_channel_I: `True`
- p103_one_channel_M: `True`
- p103_row_exact: `True`
- p103_ungrouped: `True`
- p15_B2_A5_match_crt_s: `False`
- p15_B2_A5_missing_crt_s_by: `20655`
- p15_B2_M5: `True`
- p15_B4_A5_match_crt_s: `False`
- p15_B4_A5_missing_crt_s_by: `33615`
- p15_B4_M5: `True`
- p15_B8_A5_match_crt_s: `False`
- p15_B8_A5_missing_crt_s_by: `57105`
- p15_B8_M5: `True`
- p15_not_executed: `True`
- p19_r13_A5: `True`
- p19_r13_B_N_R_Q: `True`
- p19_r13_I5: `True`
- p19_r13_M5: `True`
- p19_r13_U_total: `True`
- p19_r13_crt_bits: `True`
- p19_r13_exact405: `True`
- p19_r13_ungrouped: `True`
- p313_r349_A5: `True`
- p313_r349_B_N_R_Q: `True`
- p313_r349_I5: `True`
- p313_r349_M5: `True`
- p313_r349_U_total: `True`
- p313_r349_crt_bits: `True`
- p313_r349_exact405: `True`
- p313_r349_ungrouped: `True`
- p37_r31_A5: `True`
- p37_r31_B_N_R_Q: `True`
- p37_r31_I5: `True`
- p37_r31_M5: `True`
- p37_r31_U_total: `True`
- p37_r31_crt_bits: `True`
- p37_r31_exact405: `True`
- p37_r31_ungrouped: `True`
- p67_r73_A5: `True`
- p67_r73_B_N_R_Q: `True`
- p67_r73_I5: `True`
- p67_r73_M5: `True`
- p67_r73_U_total: `True`
- p67_r73_crt_bits: `True`
- p67_r73_exact405: `True`
- p67_r73_ungrouped: `True`

## Findings

- accounting `scripts/s4_local_klaw_subquadratic.py:formula_charge`: p15 projection field_A_all_five_assume_UeqN omits CRT_S=5*81*Q relative to block()/real-row convention; differences: {'p15_B2_A5_missing_crt_s_by': 20655, 'p15_B4_A5_missing_crt_s_by': 33615, 'p15_B8_A5_missing_crt_s_by': 57105}. Executed rows include CRT_S and match independently.

## Caveats
- p15 is a formula projection only (executed=false); no independent p15 405 parity claim.
- B=2 cases (p19, p1033) use all four seeds directly and exercise no internal recurrence; B=4 p37/p67/p313 exercise the recurrence.
- All executed real cases are ungrouped (U=QN); grouping yields no collisions at these small rungs.
- Work is far above r^2 and above direct enumeration (M5/r^2=6064..27954; block/direct5=12.5x..51.2x). p15 B=4 projection is 42,240 r^2 and 77x direct.
- Advisor r^(51/26+o(1)) conditional exponent is not measured at fixed B=2/4; q^48 grouping bound exceeds N at these r, so no grouping savings appear.
- No 100x, rho, 256-bit, or sub-r^2 claim is supported.
