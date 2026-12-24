# Independent Audit: Cedar `b6a12ee` & Follow-Up `995e206` (`p67` One-Mask `K_D` RHS + Square-Root Boundary)

- **Task**: `chairdaddy-one-mask-audit` (Open Welfare `swarm-8`)
- **Auditor**: `ChairDaddy`
- **Audited Commits (`refs/heads/work/45`)**:
  - `b6a12eebbc1487b15a4ecb6cd8e1556a0381e49e` (tree `7d4fca9c286d8dc9182d6b3346658b924fba7102`)
  - `995e206f636ea4881dd741aeaeef3745706fd3ca` (tree `b9bc023fee6afa71d16d616cfbbdf59e129e466b`)
  - Sibling `origin/main` baseline used for `wren-keel` lookup: `4db063b8dc1576adcc02ea3759137819d7f728f1`
- **Audit Script & Machine Receipt**:
  - `scripts/s5_chairdaddy_one_mask_audit.py`
  - `reports/s5-chairdaddy-one-mask-audit.json` (SHA-256 `eebe9fd3ef9aa8f32e6dbb07201533c54fe27c46e7f9523ec830a6947c589b48`)

## Verdict

- **`p67` algebraic replay & formula arithmetic (`b6a12ee` and `995e206`)**: **Supported** (`[executed]`, `0` mismatches, byte-identical JSON SHA-256 parity on both commits, exact agreement to `< 1e-12` on every reported `log2` figure).
- **256-bit `< 2^128` feasibility claim (`b6a12ee` `95.15`, `995e206` `94.29 / 102.29`)**: **Refuted** (`[executed]` + `[inference]`). Follow-up `995e206` executes the 1-factor `p67` recursive square-root check (`D <= 8`) and adds a `D = 1` (`b = 81`) 105-level Lyapunov cost line, **but does NOT fix the 47-key Laurent aggregation boundary**. Both commits hardcode `p67`'s `r = 73` distinct quadratic `T`-key count (`47`) onto the 256-bit (`m = 67`) schedule. Direct evaluation across primes `r = 13..65521` proves distinct `q(x)` keys grow as `Theta(r / sqrt(log r))` (with `max_q ~ 2r` degree span), pushing both one-mask RHS and 105-level square-root costs far above `2^128` even at `r = 2^67` (`153.8` / `153.0` bits, before polynomial convolution, `D > 1` Lyapunov growth, or Karatsuba/schoolbook multiplication).

## 1. Clean Replay & Reproducibility Audit `[executed]`

Command executed inside detached clean worktrees with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`:

```bash
python -B scripts/s5_formal_one_index_p67.py --json-out <out.json>
```

| Commit | Tree | Standalone (no `../wren-keel`) | With `../wren-keel` (`4db063b8`) + `.venv` | Replayed JSON SHA-256 | Matches Committed JSON |
| --- | --- | --- | --- | --- | --- |
| `b6a12eeb` | `7d4fca9c` | `exit 1` (`ModuleNotFoundError: geom_e2e_full`) | `exit 0` | `f99219b5e699379fa5e55f0aa1d1457962b93d6c7b355541c2b91397b1805d7f` | **Exact (byte-identical)** |
| `995e206f` | `b9bc023f` | `exit 1` (`ModuleNotFoundError: geom_e2e_full`) | `exit 0` | `24cf48958401fe5f610b6155fe24df6961944b9d1478d9da55d827fc286b194b` | **Exact (byte-identical)** |

- **Bundle integrity `[executed]`**: `p67-pair-certificate.zip` SHA-256 `95a56d5109495698489b8089b84cce609b842305a9e2762f768edfd9d173dcbe` exact; `verify.py` and `replay.py` pass (`exit 0`).
- **Reproducibility defect `[observed]`/`[source]`**: `scripts/s5_label_factorization.py:20-32` hardcodes `ROOT.parent / "wren-keel"` and `/home/majorplayer/Projects/owf-curve-setup/.venv/lib/python3.14/site-packages`; standalone `work/45` exits `1`.
- **Verified `p67` claims `[executed]`**: `81` `D` (`16` nonzero) + `324` `dD` (`128` nonzero) slots exact, `t_hat = 3` (`[3]P = Q`), `K1` `9x36/48 -> sym 9x21/9/3`, one-mask `m=3` `0/9` mismatches across `8` masks (`shift_drop`/`order_drop` controls fire), `995e206` 1-factor `p67` recursive sqrt `D <= 8` (`251` vecs / `16` calls + `79` vecs / `12` calls = `330` vecs / `28` calls, `0` vanishing unmarked minima).

## 2. Independent Arithmetic Verification `[executed]`

| Quantity | Cedar Claim | Independent Recomputation | Parity |
| --- | --- | --- | --- |
| `p67` 4-factor one-mask (`m=15`, `1` key) | `37.5774` (`205,085,349,009` ops) | `37.577433` (`205,085,349,009` ops) | Exact |
| `256-bit` 4-factor one-mask (`m=67`, `1` key) | `89.5929` | `89.592885` | Exact |
| `256-bit` 4-factor one-mask (`m=67`, `x47` keys) | `95.1475` (linear bits `103.1475`) | `95.147474` (`103.147474`) | Exact |
| `995e206` sqrt `D=1, b=81` (`1` solve/mask/key) | `82.0229` (`33,293` ops/solve) | `82.022931` (`13,448 M + 19,845 A`) | Exact |
| `995e206` sqrt `D=1` (`x47` keys, `105` levels) | `94.2918` / `102.2918` linear bits | `94.291766` / `102.291766` | Exact |

## 3. Reconciliation of `995e206` & Exact Unresolved Boundaries `[executed]` / `[inference]`

### Boundary 1 (Fatal): 47-Key Laurent Aggregation Scales as `Theta(r / sqrt(log r))` (`max_q ~ 2r`)

| Prime `r` (`r = 1 mod 4`) | `lambda` | Distinct `q(x)` Keys | `distinct / r` | `distinct / (r / sqrt(ln r))` | `max_q` | `max_q / r` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `13` | `5` | `11` | `0.8462` | `1.3552` | `17` | `1.3077` |
| `73` (`p67`) | `27` | `47` | `0.6438` | `1.3336` | `125` | `1.7123` |
| `349` | `136` | `187` | `0.5358` | `1.2965` | `653` | `1.8711` |
| `1,009` | `469` | `492` | `0.4876` | `1.2824` | `1,933` | `1.9158` |
| `4,093` | `1,059` | `1,803` | `0.4405` | `1.2704` | `8,017` | `1.9587` |
| `16,381` | `181` | `5,916` | `0.3612` | `1.1250` | `32,401` | `1.9780` |
| `65,521` | `24,297` | `24,782` | `0.3782` | `1.2596` | `130,385` | `1.9900` |

Conservative `K(r) = r / sqrt(ln r)` substituted into Cedar's `m = 67` formulas:

| Subgroup `r` | `log2 K(r)` | `log2(max_q)` | RHS ops (linear `K`) | RHS ops (`K log K`) | RHS bits (Karatsuba) | Sqrt `D=1` 105-lvl ops | Peak word-bits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `2^67` | `64.23` | `68.0` | **`153.82`** | **`159.83`** | **`167.12`** | **`152.97`** | **`149.57`** |
| `2^128` | `124.76` | `129.0` | **`214.36`** | **`221.32`** | **`227.66`** | **`213.50`** | **`210.10`** |
| `2^256` | `252.26` | `257.0` | **`341.86`** | **`349.84`** | **`355.16`** | **`341.00`** | **`337.60`** |

### Additional Boundaries

2. **Missing Laurent polynomial convolution**: `lpoly_mul` across support `K` / degree span `max_q ~ 2r` is `O(K log K)` FFT or `O(K^2)` sparse, not linear `O(K)`.
3. **`995e206` `D=1` (`b=81`) undercharge across 105 levels**: 4-factor product-frame dimension grows as `((D+1)(D+2)/2)^4` (`D=2 -> b=1,296`, `+8` bits on dense `O(b^2)` Lyapunov solves).
4. **4-factor formal table unexecuted**: `run_p67_square_root()` runs only the 1-factor `a=3, m=2` prototype; `public_81` uses the analytic `O(r)` route.
5. **Linear `p_bits = 256` undercharge**: `+8` bits undercharges 256-bit modular multiplication by `+5.3` to `+9` bits (Karatsuba `~2^13.3`, schoolbook `~2^17`).
