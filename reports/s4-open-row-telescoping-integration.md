# s4-open-row-telescoping-integration

**Status:** Supported, not verified (independent replay pending): p19 row-0 rank A=2/rank [A|R]=3 witness refutes open-row recurrence; production seam wired and strict route parity rejects; advisor-corrected 8100r-405 + H cost evaluated; no active sub-r2/100x claim.

**Branch/base:** `work/brine-address-modulated-route` / `437e151`; Wren source `0ca1912 (cherry-picked c529591)`

## Inconsistency witness (stop at p19 row 0)

- p19 row 0 consistency: `False`, rank A=`2`, rank [A|R]=`3`, first bad x=`0`, output `value(2, 2, 2, 2)`.
- Compact 3-equation witness indices `[0, 1, 80]`, lambda `[4, 0, 10]`, lambda.A=0 `True`, lambda.R!=0 `True`, det=`10`, prefix consistent `True`.
- Provider p19 boundary-sum mismatches vs direct405: `388/405`; strict route parity rejected: `True` (`direct81 reference parity failed: canonical_p19_r13`).

## Cost accounting

- Corrected four-boundary cost: `14*405*r = 5670r` muls and `6*405*r-405 = 2430r-405` adds -> `8100r-405` ring ops plus `H`.
- Original 19-op bound `7695r` omitted `405(r-1)` cross-row accumulation adds; retaining it requires `H >= 405(r-1)`.
- Route contraction upper bound charged: `656,100` Fp muls; accepted direct81 p15 contraction is `27,540`.
- `H` explicitly includes setup, boundary addressing, coefficient discovery/provision/validation, inversions, contraction and conversion; generic vectorised verification costs `O(405r^2)` and cannot be hidden in a sub-r^2 claim.

## P15 full-route budget

- `r=16693`, `r^2=278,656,249`, `H=0` ring-op full route `135,868,995`; below r^2 `True`, `H_ring_max(r^2)=142,787,254`.
- 100x thresholds: box baseline `108,676,212.51` and production baseline `130,968,712.43`; H=0 ring-op cost meets them `False` / `False`; excess `27,192,782.49` / `4,900,282.57`.
- Pure-mul H=0 lower bound `95,305,410` would meet 100x only if `H_mul < 13,370,802.51` (39r^2) or `< 35,663,302.43` (47r^2); arithmetic only because recurrence is refuted.
- Conditional two-site reformulation (if recurrence held): `4050r-405` boundary ring ops, full-route H=0 proxy `68,262,345`.

## Baseline exact route

- Accepted direct81 baseline p19..p15 exact and zero legacy: `True`; p15 direct81 total `13,096,871,243`. Fresh p19/p37 quick replay: all 21-key/invariant checks exact and legacy zero.
- `canonical_p19_r13` p=19 r=13: K 323/328 `True/True`, B orth `True`, plane `[1, 3]`, t_hat `7`, t_hat.P=Q `True`, D analytic `True`, legacy zero `True`.
- `larger_p37_r31` p=37 r=31: K 323/328 `True/True`, B orth `True`, plane `[12, 14]`, t_hat `12`, t_hat.P=Q `True`, D analytic `True`, legacy zero `True`.

## Advisor preflight

- Official clean-scratch `gpt-6.3-astra` preflight (`reports/s4-open-row-telescoping-integration-advisor.txt`, sha256 `6a4ff1c554dfd5506e932839f0da4baedf416c63950da85e58c67c6000ce5e74`) corrected 19-op accounting to `8100r-405`, gave the two-site reformulation, and required H to include certification/setup.

## Limits

- The certificate is REFUTED at p19 row 0: rank A=2, rank [A|R]=3; explicit 3-equation witness lambda^T A=0, lambda^T R!=0.
- Wren direct405 parity on p19 is exact; the failure is the shared (a_y,b_y) recurrence, not the 405 construction.
- Advisor correction: four-boundary cost is 8100r-405 ring operations, not 7695r; original 19-op bound hides 405(r-1) cross-row adds in H.
- H is explicitly included in the model; any actual recurrence certification using vectorised all-row scans costs O(405r^2), defeating sub-r^2 unless a structural proof is supplied.
- At p15 corrected provider + route-contraction upper bound is 135,868,995 ring ops at H=0, missing the direct81 39r^2 100x threshold by 27,192,782.49 and the 47r^2 production threshold by 4,900,282.57.
- Under a pure Fp-mul model the p15 lower bound is 95,305,410 + H_mul (would meet 39r^2 100x only if H_mul<13,370,802.51), but the recurrence is refuted; this is arithmetic only.
- Active direct81 baseline remains exact with zero legacy counts; no sub-r2, 100x, Lp[1/2,O(1)], or 256-bit claim.

Peak RSS `280,108 KiB`; script wall `10.948 s`.
