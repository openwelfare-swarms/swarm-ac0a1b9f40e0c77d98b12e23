# s4-open-row-telescoping

Status: **Refuted on actual p19 row 0 (exact rank certificate); independent replay pending**

## Primary actual-frame rows (x=h, y=j)

| curve | p/r | rows inconsistent | first row | rank A | rank [A|R] | first bad (x, output) | direct 405 parity |
|---|---:|---:|---:|---:|---:|---|---|
| canonical_p19_r13 | 19/13 | 13/13 | 0 | 2 | 3 | x=0, value(2, 2, 2, 2) | True |
| larger_p37_r31 | 37/31 | 31/31 | 0 | 2 | 3 | x=0, value(2, 2, 2, 2) | True |
| larger_p67_r73 | 67/73 | 73/73 | 0 | 2 | 3 | x=0, value(2, 2, 2, 2) | True |
| larger_p313_r349 | 313/349 | 349/349 | 0 | 2 | 3 | x=0, value(2, 2, 2, 2) | True |

## Secondary orientations (p19..p67)

| curve | orientation | rows inconsistent | first row | first bad |
|---|---|---:|---:|---|
| canonical_p19_r13 | orig vary j | 13/13 | 0 | x=0, value(2, 2, 2, 2) |
| canonical_p19_r13 | slot s1s3 | 13/13 | 0 | x=0, slot_value(2, 2, 2, 2) |
| larger_p37_r31 | orig vary j | 31/31 | 0 | x=0, value(2, 2, 2, 2) |
| larger_p37_r31 | slot s1s3 | 31/31 | 0 | x=0, slot_value(2, 2, 2, 2) |
| larger_p67_r73 | orig vary j | 73/73 | 0 | x=0, value(2, 2, 2, 2) |
| larger_p67_r73 | slot s1s3 | 73/73 | 0 | x=0, slot_value(2, 2, 2, 2) |

## Boundary identity / controls

- Synthetic valid recurrence (p=19,r=13,a=3,b=5): recurrence exact=`True`, four-boundary identity exact=`True`.
- Interior unit impulse (p=101,r=13,x=5): consistent=`False`, rank A/Aug=2/3, boundary/direct=0/1.
- Constant 2 over Z/4: mod4 solutions=[], mod2 solutions=[(0, 0), (0, 1), (1, 0), (1, 1)], sum/boundary mod4=2/0.
- p15 row-0 consistency: `False` (rank A/Aug=2/3).
- p15 bounded 6/6 probe exact=`True`.

## Cost

| curve | r | 7695r | r^2 | 7695r<r^2 | H_max |
|---|---:|---:|---:|---|---:|
| canonical_p19_r13 | 13 | 100,035 | 169 | False | -99,866 |
| larger_p37_r31 | 31 | 238,545 | 961 | False | -237,584 |
| larger_p67_r73 | 73 | 561,735 | 5,329 | False | -556,406 |
| larger_p313_r349 | 349 | 2,685,555 | 121,801 | False | -2,563,754 |
| larger_p1033_r1087 | 1087 | 8,364,465 | 1,181,569 | False | -7,182,896 |
| p15_p16477_r16693 | 16693 | 128,452,635 | 278,656,249 | True | 150,203,614 |

## Verdict

- **Refuted at p19 row 0**: rank(A)=2, rank([A|R])=3; first bad equation x=0, output `value(2, 2, 2, 2)`. No shared a_y,b_y over F_p satisfies the recurrence.
- All primary rows p19..p313 are inconsistent, while direct 405 parity of the F construction is exact; p15 bounded 6/6 probe is exact.
- The four-boundary identity is exact for synthetic sequences satisfying the recurrence, but actual rows do not satisfy it.
- p15 cost 7695r=128,452,635<r^2=278,656,249 (H<150,203,614), but 7695r exceeds the 108,676,212.51 100x threshold by 19,776,422.49. No 100x claim.
- p15 7695r=128,452,635 is below 2.761% of Direct81 (300,055,022.74), but the 100x threshold 108,676,212.51 is stricter and already missed.
- Provider: `open_row_telescoping_check(curve,vary='h',collect_total=True)` / `open_row_recurrence_check(F,p)`.

Advisor preflight: `after-preaggregation-partition` (`/home/majorplayer/.codex/sessions/2026/12/22/rollout-2026-12-22T04-14-28-01a2992b-1ac0-7633-ac88-ce35ecfe01eb.jsonl`).

Peak RSS: 646836 KiB; wall: 30.776s.
