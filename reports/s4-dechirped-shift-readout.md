# s4-dechirped-shift-readout

Status: Supported, not verified.

| probe | p/r | q | s | 405 exact | q^2 rank | direct r^2 | coord r s^2 | ratio |
|---|---:|---:|---:|---|---:|---:|---:|---:|
| synthetic_p103_r17 | 103/17 | 64 | 3 | True | 17 | 289 | 153 | 1.89x |
| synthetic_p509_r127 | 509/127 | 16 | 3 | True | 127 | 16129 | 1143 | 14.11x |

| geometric frame | p/r | q=1 shift rank | primitive min/max | s=r scope |
|---|---:|---:|---|---|
| canonical_p19_r13 | 19/13 | 13 | 13/13 | q=1 and all primitive r-th roots |
| larger_p37_r31 | 37/31 | 31 | 31/31 | q=1 and all primitive r-th roots |
| larger_p67_r73 | 67/73 | 73 | 73/73 | q=1 and all primitive r-th roots |
| larger_p313_r349 | 313/349 | 349 | 349/349 | q=1 and all primitive r-th roots |
| larger_p1033_r1087 | 1033/1087 | 1087 | not checked | q=1 only |

Advisor preflight: corrected A orientation, shared-L derivative, O(r s^2) coordinate expansion, q^2 negative; evidence reports/s4-dechirped-shift-readout-advisor.txt.

Limits:
- synthetic rank-3 probes verify the algorithm and O(r s^2) coordinate expansion; they are not the geometric frames
- work ratio r^2/(r s^2) counts coordinate-sum work units (channel constant factors omitted), not total Fp multiplications or a 100x claim
- geometric frames p19..p313 have s=r for q=1 and every primitive r-th root; p1033 q=1 rank is r; p15 full shift matrix was not bounded
- full shift rank rules out compression for that dechirping; no claim that no other pointwise scaling or asymptotic family can reduce rank
- no 100x/256-bit claim

Peak RSS: 237780 KiB; wall: 14.255s.
