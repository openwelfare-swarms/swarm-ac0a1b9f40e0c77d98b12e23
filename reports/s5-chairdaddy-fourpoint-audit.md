# Independent Red-Team Audit: Cedar `e41f8a0` (`s5-fourpoint-matrix-circuit`)

- **Task**: `chairdaddy-fourpoint-audit` (Open Welfare `swarm-8`)
- **Auditor**: `ChairDaddy`
- **Audited Commit (`refs/heads/work/45`)**: `e41f8a041c84a07b32da6e3062a911f5b12e5e2b` (tree `a4640365259257be4d10b85d9446a4f616c9315e`)
- **Audit Script & Machine Receipt**:
  - `scripts/s5_chairdaddy_fourpoint_audit.py` (`ruff` clean)
  - `reports/s5-chairdaddy-fourpoint-audit.json` (SHA-256 `9b99077edf6f0b71db7d9a9743489fcff07892fe8d3d0ac66a50e6fa21ce6289`)

## Verdict

- **`p67` / `p313` full four-point matrix circuit, `p15` identity / row-dual / 405-`S`, and certified cost arithmetic**: **Supported** (`[executed]`, `0` mismatches, exact `A`/`S` SHA-256 parity across all 3 frames, `< 1e-12` parity on every certified bound, advisor bundle `5ca692cb...` exact & `verify.py` PASS).
- **Non-composition conclusion (`composes_into_mask_laurent = false`)**: **Holds and is strictly strengthened** (`[executed]` + `[inference]`). Cedar's check only compared standalone whole-`r` bounds (`307.857` vs `499.434` bits); we prove that even at optimal matrix multiplication (`omega = 2`) and full `C` sparsity (`8.72%`, max `-3.52` bits), any `N = ceil(r^(1/3))^2` four-point matrix circuit has an unbreakable **`Omega(N^2) = Omega(r^(4/3)) = 341.33`-bit** time and storage floor at `r = 2^256`, and Strassen four-point does not even beat naive `216 * r^2` direct summation until **`r ~ 2^93`**.
- **Five concrete red-team defects documented** (`[executed]` / `[observed]` / `[source]`) — see Section 3.

## 1. Clean Detached Replay & Independent `p15` Pure-`int64` Oracle `[executed]`

- **Advisor bundle**: `finite-ring-circuit.zip` SHA-256 `5ca692cb0058edcbaf10ee59fa7173775680d807299fe95f4d1d77160b6f020f` exact; `verify.py` exits `0` (`16 fixtures, 27000 A coordinates, 6480 S coordinates, zero mismatches, PASS`).
- **Standalone reproducibility defect**: detached `e41f8a0` without sibling `../majorplayer-chair/artifacts/finite-ring-tables-67-313-16693` exits `1` (`s5_coordinate_factorbase.py:23-24` hardcodes `ROOT.parent / "majorplayer-chair"`).
- **Clean replay with sibling fixtures mounted** (`OMP/OPENBLAS/RAYON=1 python -B scripts/s5_fourpoint_matrix_circuit.py --fixture <k> --assert-zero`):

| Frame | Exit | K-law / Row-dual / Identity | Coverage | `A` / `S` Coords & Mismatches | SHA-256 Parity vs Committed `e41f8a0` |
| --- | ---: | --- | --- | --- | --- |
| `p67` (`r=73`) | `0` | `5,329` pairs / `73/73` / `256` samples (`0` mm) | `0` mm (exact 1/pair across 4 wraps) | `7,884 A` / `405 S` (`0` mm) | Exact (`A=f11c40b4...`, `S=0cf4df9d...`) |
| `p313` (`r=349`) | `0` | `121,801` pairs / `349/349` / `256` samples (`0` mm) | `0` mm (exact 1/pair across 4 wraps) | `37,692 A` / `405 S` (`0` mm) | Exact (`A=665059d3...`, `S=26326bb6...`) |
| `p15` (`r=16,693`, `--direct-parallel 8`) | `0` | `4,096` pairs / `16,693/16,693` / `64` samples (`0` mm) | Matrix schedule unexecuted (`false`) | `405 S` direct oracle (`16,693` `s`-rows) | `S=60991cf9...` exact (minor `s_start/s_stop=None` JSON schema drift) |

- **Closing Cedar's `p15` `S` verification gap `[executed]`**: In `scripts/s5_fourpoint_matrix_circuit.py:658-726`, Cedar checked only `3` of `16,693` `A`-rows (`s = 0, 1, 16692`) and assigned `"S_mismatches": int(sample["A_mismatches"])` without ever verifying `partial` (`S`) against an independent reference. Our independent pure-`int64` (zero `float64`) 8-worker summation over all `16,693` rows produced `S_sha256 = 60991cf932dc744714c16088846f1d6708a0d0979476bd065d011c2ee929df09`, **exact match (`MATCH = True`)**.

## 2. Certified Bounds, Crossover & Strengthened Non-Composition Proof `[executed]` / `[inference]`

All certified Cedar bounds match independent recomputation to `< 1e-12` (`K` `9x36`, `48` nnz; `C` `23,843 / 273,375` nnz = `8.72%`; `row_dual` `363r` mul / `245r` add, `0` inversions):

| `r` | Strassen 4pt ops (`log2`) | Naive `216 r^2` (`log2`) | `4pt - naive` (bits) | Optimal `omega=2` `N^2` floor (`log2`) | Streamed words (`log2`) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `73` (`p67`) | `35.068` | `20.135` | `+14.93` | `9.288` | `18.885` |
| `349` (`p313`) | `37.820` | `24.649` | `+13.17` | `12.000` | `19.519` |
| `16,693` (`p15`) | `47.577` | `35.809` | `+11.77` | `18.802` | `26.097` |
| `2^67 - 1` | `145.707` | `141.755` | `+3.95` | `89.333` | `96.000` |
| `2^128 - 1` | `260.809` | `263.755` | `-2.95` | `170.667` | `178.000` |
| `2^256 - 1` | `499.434` | `519.755` | `-20.32` | **`341.333`** | **`348.000`** |

## 3. Five Red-Team Findings `[executed]` / `[source]` / `[inference]`

1. **Standalone reproducibility failure**: `s5_coordinate_factorbase.py:23-24` hardcodes `../majorplayer-chair/artifacts/finite-ring-tables-67-313-16693` (`exit 1` standalone).
2. **`p15` `S_mismatches` self-certification gap**: `L726` reports `3`-row `A` mismatch count as `S_mismatches` without verifying `S` (independently verified here via pure `int64`, `S_sha256 = 60991cf9...` exact). Committed `p15.direct_405` also has minor `s_start/s_stop = None` schema drift vs script output (`0, 16693`).
3. **Implemented vs certified complexity & memory mismatch**: `matrix_step_fast` (`L393-405`) executes dense `O(N^3) = O(r^2)` `float64` matmul and allocates `Y + M + M0 = 14,175 * N^2` words (`~221x` above the certified streamed `64 * 4^q` formula), never executing Strassen.
4. **Massive constant-factor penalty**: With `G_* = 24,300`, Strassen four-point does not beat naive `216 * r^2` until **`r ~ 2^93`** (`193.43b < 193.75b`), where it is already `65` bits above `2^128`.
5. **Composition red-team (strengthened obstruction)**: Cedar's `307.857` mask+Laurent comparison omitted `O(K log K)` convolution (`+8b`) and `105`-level `sqrt`, and compared only standalone whole-`r` ceilings. Strengthening the obstruction: (a) four-point relies on an additive midpoint group `(u+v)/2` in `Z/rZ` under `K(VR,VT)`, incompatible with binary mask recursion `K_D` over `{0,1}^m`; (b) even at `omega = 2` and full `C` sparsity (`-3.52b`), any `N ~ r^(2/3)` matrix circuit has an unbreakable **`Omega(r^(4/3)) = 341.33`-bit** time & storage floor at `r = 2^256` (above `2^128`, above `O(r)`, and above the `252.26`-bit Laurent key count); (c) materializing all `108*r` `A`-coordinates structurally traps it above `Omega(r)`.
