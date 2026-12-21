# Independent audit: 0ca1912 open-row telescoping

- **Task:** `s4-open-row-telescoping-verify`
- **Status:** Verified 0ca1912 open-row telescoping refutation: p19 row0 rank(A)=2<rank([A|R])=3 with explicit 3x3 minor det 10; all primary rows p19..p313 inconsistent; direct 405 parity exact; p15 row0 inconsistent; 7695r cost arithmetic exact with conditional 100x shortfall. No 100x/sub-r2/Lp/256-bit claim.
- **Verified:** All p19..p313 primary rows inconsistent with exact rank certificates; p19 row0 pivot solve (a,b)=(0,0), first_bad flat 80 value(2,2,2,2), 3x3 minor det 10 and left-null witness (4,0,10); secondary vary-j and slot s1s3 rows inconsistent on p19..p67; direct 405 parity exact; p15 row0 inconsistent and bounded 6/6 probe exact by two methods; synthetic (valid/impulse/mod4/cancellation/r=2,3,4 residual) controls pass; cost and 100x arithmetic exact; provider calls exact.
- **Narrowed / qualified:** first_bad at p19 row 0 is diagnostic for the candidate's pivot solution (pivot equations 0,1; a=b=0; first mismatch flat index 80, x=0 output 80, residual 18 mod 19), not pivot-independent; an explicit 3x3 augmented minor on rows (0,1,80) has det 10 mod 19 and left-null witness (4,0,10) (w^T A=0, w^T R=10). A single inconsistent row refutes shared (a_y,b_y), but it does not by itself exclude the boundary identity (B) or alternative recurrences; all p19..p313 primary rows are independently inconsistent. 19*405*r=7695r is an operation estimate (conditional 12+7 breakdown), not a lower bound; exhaustive coefficient verification adds O(r^2) equations and cross-row aggregation adds 405(r-1) adds; H_max=150,203,614 is break-even (strict <r^2 needs H<=150,203,613); 100x threshold comparison is conditional on the 6837dcc baseline B=39r^2+27540 and comparable op units. p15 bounded probe outputs are all zero for slot triple (0,0,0) x 6 slot3 variants and are verified by two independent summation methods but are weak parity evidence. Provider 'no division used' is imprecise: the recurrence is division-free but the solver extracts (a,b) using modular inverses. C,dC come from the pinned check_formal.frames builder; v,w, perm/coeffs/tabs, rows, solver, direct parity and costs are independently rebuilt.

## 1. Primary actual-frame rows (x=h, y=j)

| curve | p/r | inconsistent | first row | rank A / aug | first bad | boundary mismatch | direct 405 parity |
|---|---:|---:|---:|---|---|---:|---|
| canonical_p19_r13 | 19/13 | 13/13 | 0 | 2/3 | x=0, value(2, 2, 2, 2) | 5009 | True |
| larger_p37_r31 | 37/31 | 31/31 | 0 | 2/3 | x=0, value(2, 2, 2, 2) | 12198 | True |
| larger_p67_r73 | 67/73 | 73/73 | 0 | 2/3 | x=0, value(2, 2, 2, 2) | 29075 | True |
| larger_p313_r349 | 313/349 | 349/349 | 0 | 2/3 | x=0, value(2, 2, 2, 2) | 140896 | True |

### p19 row 0 explicit pivot-independent certificate

- Pivot equations: `[0, 1]`; candidate `(a,b)=(0,0)`; first_bad flat index `80` (x=0, output 80 `value(2, 2, 2, 2)`); residual `18` mod 19.
- 3x3 augmented minor on rows `[0, 1, 80]` has det `10` mod 19; left-null witness `[[0, 4], [1, 0], [80, 10]]` satisfies `w^T A=0`, `w^T R=10`.

## 2. Secondary orientations (p19..p67)

| curve | orientation | inconsistent | first bad | boundary mismatch |
|---|---|---:|---|---:|
| canonical_p19_r13 | j | 13/13 | x=0, value(2, 2, 2, 2) | 5009 |
| canonical_p19_r13 | s1s3 | 13/13 | x=0, slot_value(2, 2, 2, 2) | 4566 |
| larger_p37_r31 | j | 31/31 | x=0, value(2, 2, 2, 2) | 12207 |
| larger_p37_r31 | s1s3 | 31/31 | x=0, slot_value(2, 2, 2, 2) | 11693 |
| larger_p67_r73 | j | 73/73 | x=0, value(2, 2, 2, 2) | 29085 |
| larger_p67_r73 | s1s3 | 73/73 | x=0, slot_value(2, 2, 2, 2) | 28844 |

## 3. p15, controls, provider

- p15 row0: consistent `False`, rank A/aug `2/3`, first_bad `value(2, 2, 2, 2)`; p15 bounded probe (slot triple (0,0,0) x 6 slot3 variants): direct `[0, 0, 0, 0, 0, 0]`, row `[0, 0, 0, 0, 0, 0]`, all_zero `True`, exact `True`.
- Controls: valid synthetic recurrence/boundary `True/True`; interior impulse invalidated `True`; constant-2 mod4 pass `True`; cancellation (B-holds-all-a-b / R-inconsistent) `True/True`; r=2,3,4 residual identity `True`.
- Provider: recurrence exact `True`, telescoping parity `True`; note: candidate provider note says 'no division used'; recurrence is division-free but solve_recurrence uses modular inverses to extract (a,b) from pivot equations.

## 4. Cost

| curve | r | 19*405r | r^2 | below r^2 | H_max break-even |
|---|---:|---:|---:|---|---:|
| canonical_p19_r13 | 13 | 100035 | 169 | False | -99866 |
| larger_p37_r31 | 31 | 238545 | 961 | False | -237584 |
| larger_p67_r73 | 73 | 561735 | 5329 | False | -556406 |
| larger_p313_r349 | 349 | 2685555 | 121801 | False | -2563754 |
| larger_p1033_r1087 | 1087 | 8364465 | 1181569 | False | -7182896 |
| p15_p16477_r16693 | 16693 | 128452635 | 278656249 | True | 150203614 |

- p15: B=39r^2+27540=`10867621251`, 100x threshold=`108676212.51`, 7695r=`128452635`, excess=`19776422.49`, B/7695r=`84.6041`, equations/row=`6759855`, all-row equations=`112842259515`, boundary output values=`27042660`.
- `7695r < r^2` iff `r > 7695` (equality at 7695); direct (B) evaluation bound `405(8r-1)`; strict integer headroom at p15 is `150203613`.

## 5. Advisor and receipt

- Advisor: `reports/s4_open_row_telescoping_verify_advisor.txt` SHA-256 `e6756a996bd6f19f1f5d27dbfe594b6636108fbac0025e16cebd462766017c7c`, session `01a29939-bcc0-7e13-9a05-5f06569a5a44`, model `gpt-6.3-astra`, provider `openai`, clean scratch `/tmp/astra-open-row-verify.7A5Bot`.
- Candidate replay: `{'returncode': 0, 'stdout_sha256': 'f6f9bf73181813c16e3f1411ade3a8b7cc1eb0c871fc1d9ef3f4a3d584ed4b1f', 'json_sha256': '3a64cf59e4313aa04bf55ed05db2e19a915d8226c339c5b2a114c459ff0099fa', 'stderr_tail': ''}`; non-timing equal `True`.
- Input SHA-256: candidate JSON `873540d3d58fe78e2d8729f5a49336a4bce38ebd0fbc84c3d4e01d9b58dbe3f3`, candidate script `bb24c3d44392e83985022d67fab1d526c0fc752c0c469b66f10ce0eb62a2afc7`, verifier script `57fc00089674890a913baedff946fa5a8fdeafbc92972fb53d87d16e1cadbb63`.
- Wall `81.545 s`; peak RSS `643848` KiB; checks all true `True`.
