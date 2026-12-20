# s4-k4-jet-contraction-fusion

Fused 47755f8 jet-CP recurrence with the plane-label contraction.

| curve | p/r | ball H40 keys | ball jet pairs | 5-ch ball exact | full stream c exact | full stream D/dD exact | wall |
|---|---:|---:|---:|---|---|---|---:|
| canonical_p19_r13 | 19/13 | 21 | 3355 | True | True | True | 0.632s |
| larger_p37_r31 | 37/31 | 21 | 3355 | True | True | True | 0.632s |
| larger_p67_r73 | 67/73 | 21 | 3355 | True | True | True | 0.854s |
| larger_p313_r349 | 313/349 | 21 | 3355 | True | True | True | 8.648s |

Counters: full 81-coordinate plane tables = 0; r^2 plane arrays = 0; r^2 weight arrays = 0.

Limits:
- declared-ball recurrence contraction is H=40 (21 keys, 37 plane points), not full [0,r)^2
- 47755f8 derivative channels are fixed-K linear-shift formal channels; route gcomp/g1/D/dD use physical factor dC_cf from the streamed label contraction
- streamed full-box contraction is O(r^2) scalar label work (no r^2 arrays/81 table), not sub-r^2 work
- no Lp[1/2,O(1)], 100x, or 256-bit claim

Peak RSS: 174224 KiB; wall: 10.780 s.
