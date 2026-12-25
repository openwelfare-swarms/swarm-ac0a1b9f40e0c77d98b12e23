# s5-fourpoint-matrix-circuit

## Result

The advisor four-point/matrix circuit was implemented on the actual
p67/r73, p313/r349, and p15/r16693 fixture frames and checked against the
existing direct A/S enumerators.

| Frame | K-law / variations | Division-free dual | Four-point identity | A-value/derivatives | S channels |
|---|---:|---:|---:|---:|---:|
| p67/r73 | 5,329 pairs, 0 mismatches | 73/73 rows, 0 | 256 samples, 0 | full matrix schedule, 7,884 coords, 0 | 405 coords, 0 |
| p313/r349 | 121,801 pairs, 0 mismatches | 349/349 rows, 0 | 256 samples, 0 | full matrix schedule, 37,692 coords, 0 | 405 coords, 0 |
| p15/r16693 | 4,096 pairs, 0 mismatches | 16,693/16,693 rows, 0 | 64 samples, 0 | direct A oracle, 0 naive-row mismatches | 405 contraction coords, 0 |

The recovered actual-frame K has the same sparse shape on all three frames:
`9 x 36`, `48` nonzeros.  The four-point coefficient tensor `C` has
`81 * 15^3 = 273,375` entries and `23,843` nonzeros.

The advisor bundle SHA-256 is
`5ca692cb0058edcbaf10ee59fa7173775680d807299fe95f4d1d77160b6f020f`.
Its own clean replay passed: 16 fixtures, 27,000 A coordinates, 6,480 S
coordinates, zero mismatches.

## What was executed

Commands (threads pinned to one per worker):

```text
python3 -B scripts/s5_fourpoint_matrix_circuit.py --fixture p67 --assert-zero
python3 -B scripts/s5_fourpoint_matrix_circuit.py --fixture p313 --assert-zero
python3 -B scripts/s5_fourpoint_matrix_circuit.py --fixture p15 --direct-parallel 8 --assert-zero
```

The p67 and p313 runs execute the three-index digit-set schedule, all four
wrap masks, all four A channels (value plus the `t`, `L2`, and `L3`
variations), and all five S channels.  Coverage was exactly one digit-
representation per `(s,t)` pair, with zero coverage mismatches.

The p15 full matrix schedule has 16 products of side `N=676` and is larger
than the fixture run budget; its certified cost is reported below.  The
actual p15 frame was still checked through the full K-law samples, the
division-free row dual, the four-point polynomial, and an exact chunked
direct 405 oracle.  The oracle's A rows are cross-checked against a second
naive row summation; the 405 S coordinates are then the exact contraction of
that A.  The p15 matrix schedule is explicitly marked
`matrix_schedule_executed: false` in the JSON receipt; this is not counted as
an executed p15 matrix run.

## Certified four-point schedule cost

The certified upper bound uses Strassen recursion padded to `2^q >= N`,
where `N = ceil(r^(1/3))^2`, and has exponent
`(2/3) log2(7) = 1.871569948...`.

| `r` | `n` | `N` | `q` | full mul | full add | log2 field ops | field words | log2 words |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 73 | 5 | 25 | 5 | 20,430,627,096 | 15,593,436,182 | 35.068242 | 484,224 | 18.885315 |
| 349 | 8 | 64 | 6 | 134,567,817,564 | 108,038,105,582 | 37.819824 | 751,488 | 19.519391 |
| 16,693 | 26 | 676 | 10 | 41,192,904,297,756 | 168,791,953,593,182 | 47.577279 | 71,782,272 | 26.097124 |

There are zero certified inversions.  The coefficient construction is charged
separately (`C_* = 9,993,132` per gate type); the row dual is charged at
`363r` multiplications and `245r` additions, and the fixed five-contraction
readout at `405r` each.

Scaling the same ledger to cryptographic bit sizes:

| `log2 r` | log2 full field ops | log2 full mul | log2 field words |
|---:|---:|---:|---:|
| 67 | 145.707 | 142.900 | 96.000 |
| 128 | 260.809 | 258.001 | 178.000 |
| 256 | 499.434 | 496.626 | 348.000 |

## Composition with the mask/Laurent route

The four-point circuit is an **alternative full K-law A/S circuit**, not a
replacement for the mask `K_D` / 33-state per-key solve.  It uses the
3-coordinate `F,dF,K` law directly and does not provide a four-point identity
on the `K_D` mask tensor.

| Route | log2 field ops | Comment |
|---|---:|---|
| p67 fixed 47-key mask hull | 35.132 | current Laurent + mask hull |
| p67 four-point circuit | 35.068 | slightly cheaper |
| p15 Laurent 6,579-key mask hull | 42.261 | current route |
| p15 four-point circuit | 47.577 | about 40x larger |
| 256-bit Laurent + 33-pair mask hull | 307.857 | current 256-bit ceiling |
| 256-bit four-point circuit | 499.434 | about `2^191.6` larger |

The 256-bit four-point field-word bound is `2^348`, and its operation bound
is `2^499.434`; it is far above `2^128`.  The current 256-bit mask/Laurent
hull already has a `2^307.857` operation ceiling and remains limited by the
growing Laurent key table (`log2 K(r) ~ 252.264`).  The four-point route avoids
that table but pays `O(r^1.871570)` time and `O(r^(4/3))` storage.

No `S_all` theorem was used or claimed.

## Scope and limitations

- **Verified:** actual p67 and p313 four-point matrix circuit, including all
  four A channels and all five S channels; actual p67/p313 K-law and both
  first-variation identities; division-free row duals on all three frames.
- **Verified (direct oracle only):** p15 full 405 direct contraction and
  sampled direct A rows.  The p15 full matrix schedule was not executed; its
  cost is the certified projection above.
- **Advisor workflow:** 8/8 executable probes passed.  The advisor interface
  declined technical review/commit approval for the cryptanalytic objective;
  the lead records that non-approval without treating it as a technical
  finding.
- **Memory:** reproduced with `OMP_NUM_THREADS=1`,
  `OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`; p15 direct used 8
  single-threaded workers, within the 8-CPU host limit.

Receipts are in `reports/s5-fourpoint-matrix-circuit.json`.
