# s4-fseries-fullbox-verify

Status: **Verified for Wren 09a6512 and Brine cc70500 committed fixtures/generic Q; public-Q universal acceptance Refuted (Q=-P unsupported by lift; 4th-root Q duplicate-projective-line TypeError/timeout on r≡1 mod 4); support < r^2 Verified; total Fp2 > r^2 on p37..p15; 64-bit fullbox Blocked**

- Wren target: `09a651208a865644380c4380e67fb316afb6a5ba` (script sha256 `8f3f588639b61fb3849e385fcba4c3c0857140d3f6df6038619c62c28585d365`)
- Brine target: `cc705008db664ebf3e30084fdc6ca08f91afec52` (script sha256 `4dfccd625e5f5ac2a20b3fe2624e8bab32405e80a9150be33da33354a33727bc`)
- Oracle: `28260102bbf3446f7282944de8a39086ebba2684`
- p15 independent reference: sha256 `9d621802f4214ef6216e09340435888a65b69a40ef408b4d33f0faa9204d5a47`, wall `225.13` s, modes `['float64-exact']`.
- Checks: 102 passed, 0 failed, 0 informational

## Wren 09a6512

| curve | terminal | r^2 | terminal<r^2 | (2r+1)^2 keys | keys>r^2 | fixed-star | 405 hash exact |
|---|---:|---:|---|---:|---|---:|---|
| p313_r349 | 34146 | 121801 | yes | 488601 | yes | 11605226961 | yes |
| p1033_r1087 | 35080 | 1181569 | yes | 4730625 | yes | 372832556321 | yes |
| p15_r16693 | 47803 | 278656249 | yes | 1114691769 | yes | 372832556321 | yes |

Clean replay deterministic equal: **yes** (/tmp/wren-fseries-09a6512.W5Q0ee/reports/s4-fseries-fullbox-contraction.json).

## Brine cc70500 fixtures

| curve | r | support/r^2 | fp2/r^2 | 405 exact | t_hat | keys oracle | DdD/K/B oracle | Burnside | counters |
|---|---:|---:|---:|---|---:|---|---|---|---|
| canonical_p19_r13 | 13 | 6/169 | 0.988 | yes | 7 | yes | yes/yes/yes | yes | yes |
| larger_p37_r31 | 31 | 51/961 | 3.417 | yes | 12 | yes | yes/yes/yes | yes | yes |
| larger_p67_r73 | 73 | 223/5329 | 1.251 | yes | 3 | yes | yes/yes/yes | yes | yes |
| larger_p313_r349 | 349 | 5076/121801 | 1.333 | yes | 17 | yes | yes/yes/yes | yes | yes |
| larger_p1033_r1087 | 1087 | 49233/1181569 | 1.250 | yes | 7 | yes | yes/yes/yes | yes | yes |
| p15_p16477_r16693 | 16693 | 11610678/278656249 | 1.250 | yes | 7 | yes | yes/yes/yes | yes | yes |

## Public-Q edge controls (4th roots of unity)

| curve | r mod 4 | 4th roots | duplicate lines | duplicate-root failures | Q=-P outcome |
|---|---:|---|---|---|---|
| canonical_p19_r13 | 1 | [1, 5, 8, 12] | [1, 5, 8, 12] | [(1, 1), (5, 1), (8, 1)] | failed |
| larger_p37_r31 | 3 | [1, 30] | [] | [] | failed |
| larger_p67_r73 | 1 | [1, 27, 46, 72] | [1, 27, 46, 72] | [(1, 1), (27, 1), (46, 1)] | failed |
| larger_p313_r349 | 1 | [1, 136, 213, 348] | [1, 136, 213, 348] | [(1, 1), (136, 1), (213, 1)] | failed |
| larger_p1033_r1087 | 3 | [1, 1086] | [] | [] | failed |
| p15_p16477_r16693 | 1 | [1, 5349, 11344, 16692] | [1, 5349, 11344, 16692] | [(1, 1), (5349, 'timeout'), (11344, 'timeout')] | failed |

For r≡1 (mod 4), all four 4th roots of unity give duplicate projective `(vmod,wmod)` lines; t=1 and t=±sqrt(-1) typically crash in the cross-orbit provider with `TypeError: '<' not supported between instances of 'NoneType' and 'int'`, while p15's t=5349/11344 enter an expanded-group slow orbit-enumeration path and exceed the 60s edge timeout. Separately, Q=-P (t=r-1) is rejected by `QuotientNativeFrameLift` with `ValueError: P+Q=O not supported by this lift` (visible on p37/p1033; on r≡1 mod 4 curves the provider fails earlier). The accepted direct route solves p19 at t=1 (`[t_hat]P=Q`, keys ok).

## 64-bit scope

- p > 2^63: yes; r > 2^63: yes; p^2 > 2^63: yes.
- Fixture checks: P on curve yes, Q on curve yes, rP=O yes.
- 64-bit full_box attempt timed out at 5.0s: yes; output present: no.
- Blocked by O(r) provider tables (r=9223372043186831161) and int64 p^2 overflow; no 64-bit claim.

## Honest scope

- Wren's Section 4.2 terminal-v list is < r^2, but the literal diagonal Fseries table already has >=(2r+1)^2 distinct (T,Y) keys > r^2; the exact reference provider still scans r^2.
- Brine's support orbits are < r^2 (independently verified by Burnside), and `r2_plane_scan=plane_pairs=direct81=q_index=0` hold literally, but total Fp2 evaluation muls are 0.988x..3.417x r^2 (p19 below, p37..p15 above); no sub-r^2 field-op claim.
- No 100x, Lp[1/2,O(1)], rho, or 256-bit claim.

## Advisor preflight (ours)

- Official Astra clean scratch attempt1 refused (ECDLP association); attempt2 returned the concrete advice used above. Session `01a29fd9-8b44-79c0-84ad-be3e76a47e2f`.
- Applied: Burnside/coverage/multiplicity, (2r+1)^2 key witness, terminal-only and 4th-root negative controls, hidden-r^2 instrumentation, honest wide-r/64-bit scope.
