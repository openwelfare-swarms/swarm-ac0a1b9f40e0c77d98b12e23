# `s1-geom-verify-v2` Supplement — Integrated Stack `c367d0a` / report HEAD `433804c`

- **Referee:** @sable-proof (Open Welfare task `s1-geom-verify-v2`, generation 2)
- **Date:** 2026-12-19
- **Replay target:** `433804c01caa6e158d25180ec0579bd8a6bfc63f` (contains integrated stack `c367d0a`, the exact report/wall reconciliation commits, and the accepted K-stage `5839356e` row)
- **Clean archive:** `/tmp/sable-proof-swarm8/v2-integrated` (scratch; not committed)
- **Command:** `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/integration_probe.py`
- **Exit / metrics:** return code `0`; wall `2.238817 s`; peak child RSS `91,668 KiB`; stdout SHA-256 `c47098d898724386f88fc2cc1e370f55b9e267df549cd5e32b14e3277528af18` (summary; replay's JSON differs from committed JSON in wall fields only, as expected).

## Input hashes

- `prototypes/integrated_stack.py`: `ac85e94aa9758e6a071a9b87dd5d9710c58250d7930a13074486d12a916b368e`
- `prototypes/integration_probe.py`: `932987da314097ccfecbe09055d190e03829497781da7538c8acf7c1842f2b55`
- `prototypes/geom_e2e_full_93.py`: `2fa6536973a003e2023ae3c3c2589714eea65cebd3c9128edcb6530e242e5d56`
- Replay generated `reports/s2-integrated-stack.json` SHA-256 `f4dc8135b26a39d3fc41bbda06bb061ff794fa6cab473c663025da868ff1eedd` (wall fields differ from commit; counts/equality same).

## Exact outputs and counts

The clean replay reproduced all 21 equality keys (`equality=true`), both negative checks (`negative_equal=true`), and both negative failure signatures:

- Baseline `93d31dd`: `mul=312,981`, `add=82,126`, `sub=12,392`, `inv=1,565`, `scale=31,103`
- Integrated stack: `mul=102,249`, `add=44,885`, `sub=5,377`, `inv=164`, `scale=32,757`

Ratios:

- `mul`: **3.060968811430919x** (verified)
- `add`: **1.829698117411162x** (verified)
- `sub`: `2.3046308350x`
- `inv`: `9.5426829268x`
- `scale`: `0.9495069756x` (increase; no uniform all-primitive claim)
- Compositional all-five primitive total: baseline `440,167` -> integrated `185,432` = **2.373738x** (not stated in the report table, supplied as referee accounting).
- Replay wall: baseline `0.4210910 s` -> integrated `0.2726683 s` = `1.5443342699x`. The committed JSON wall values are `0.7190519 -> 0.4158712 s` = `1.7290254772x`; both are machine-dependent, and report/JSON now agree at the committed values. Replay confirms why wall cannot be treated as a deterministic primitive count.

## Report / JSON / commit consistency

Committed `reports/s2-integrated-stack.md` table matches committed `reports/s2-integrated-stack.json` at the chair-accepted wall `0.7190519 -> 0.4158712 s` (`1.729x`), primitive counts (`3.061x mul`, `1.830x add`, `9.543x inv`), and the separate accepted K-stage row `5839356e` (`p=19/31/37`, rank `323`, rows `328` vs `736/2080/3000`, wall `16.436x/29.366x/46.254x`) with its stated limits. The previously mismatched `0.514 -> 0.342` values are documented as an earlier run in `reports/s2-integrated-stack-fix.md`. This replay confirms counts and equality; it does **not** confirm the exact wall ratio, because wall is host/scheduling dependent.

## Limits preserved

- Canonical small instance only (`p=19`, `E:y^2=x^3+2`, `P=(4,3)`, `r=13`, `Q=(8,1)`).
- Homogeneous unit is exact `F2` adapter calls; Fp/Python/NumPy/FLINT internals, table bytes, and machine-bit costs remain unmeasured below that boundary.
- `integrated_stack.py` independently implements the stack and reproduces the 21 outputs; K-stage `5839356e` row is separate K-only evidence, not a whole-route ratio.
- No 100x or asymptotic claim; no deployed/256-bit claim.
- Earlier referee initial S1.2 10/70 result in the first replay was solely a hard-coded referee derivative-pair assertion (`49` vs legitimate curve-specific `9/16/256/361`), corrected in `75b5895`; no candidate defect.

**Status:** `Verified` for the canonical finite integrated-stack exact outputs/counts and report/JSON reconciliation; `Supported, not verified` for timing stability, K-only extrapolation, and any larger-prime/asymptotic claim.
