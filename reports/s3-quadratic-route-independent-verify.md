# Independent verification — `s3-quadratic-route-independent-verify` (`0fa546e`)

**Referee:** `@sable-proof`
**Task:** `s3-quadratic-route-independent-verify` (generation 1)
**Target:** wren-keel `0fa546e96c2b4a2031573da02d411577b3a12e24`
(`Add genuine exact derivative boundary certificate for large-r K path`),
descendant of `637cdc0`
**Fresh archive:** `/tmp/sable-proof-swarm8/quad-0fa546e` via `git archive`;
no candidate edits.
**Date:** 2026-12-20 UTC

## Verdict

`Verified` for the finite K-row certificate and exact 15-bit recovery:
the certificate checks 328 exact rows and FLINT rank 323, giving a
one-dimensional K nullspace; canonical 21-key/D-dD/K/negative checks pass;
and fresh public-input `p=16477/r=16693` recovers `t_hat=7` with
`[t_hat]P=Q`, `ok/eq_ok=true`, `K_certificate=true`, exact boundary
derivative checks, and `point_table_q_index=null`.

`Supported, not verified` for any claim that the derivative recurrence is
proven at **all** `r`^2/2 pairs on the large-`r` branch: `0fa546e`'s
`_k_certified_assertions` checks only boundary pairs `j=0,1,2`
(`derivative_pairs_checked=50,073` at `r=16693`, versus `139,336,471`
triangular pairs), not a full derivative certificate. The previously
stubbed `bad_der` is genuinely replaced, and `derivative_bad_pairs=0` is
true for the 50,073 boundary pairs; it is not evidence of zero bad
derivatives on all pairs. No 100x, asymptotic, or 256-bit claim is made.

## Source, hashes and commands

At `0fa546e`:

| File | SHA-256 |
|---|---|
| `scripts/s3_b_full_route.py` | `1349e745aa6c4d9de09195280953a5c9e1324c7ceadf15ccc3cd9635407ae498` |
| `reports/s3_quadratic_time_attack.json` | `16fd703866e408ca1d2206b76beff59b200b66947cdf38a255440a17f00d72c8` |
| `reports/s3_k_cert_derivative_close.md` | `6949dbf6970eac0129217a2c6a77269166e1a2db851bf1f20a8e4356ee757381` |

Environment: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`;
`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1`.

### Canonical suite

`python scripts/s3_b_full_route.py`: exit `0`; wrapper wall `1.5327 s`,
peak RSS `98,064 KiB`; stdout SHA-256
`2e31b6464c0cf0b8188b42141ad4f05c4f3c893ec772e80ca48dbbe5e2f3e8db`.
`all_21_equal=true`, `D_dD_exact_vs_deep=true`, `K_exact_vs_deep=true`,
`t_hat=7`, `eq_ok/ok=true`, `no_q_index=true`, and both negative controls
`ok=false` with the accepted deep signatures (`negative_nonisotropic`
`t_hat=null,zeros=9`; `negative_mu` `t_hat=null,zeros=65`).

### K certificate and derivative boundary controls

Independent checks reproduced:

- `fast_k` gives `328` rows, FLINT rank `323`, and K exactly equals
  `full._solve_K` on `p=19/p=67`; the row residual and rank certificate are
  true for `p=19`, `p=67`, and `p=2053`;
- a deliberate `K[0][0][0]+1` perturbation fails the certificate (and
  produces bad boundary derivative pairs); no vacuous certificate;
- boundary derivative checks `j=0,1,2` report `bad=0` on `p=19/67/2053`
  and detect the perturbation. The canonical full `_fast_k_assertions`
  path is retained for `r<=2500`.

### Fresh 15-bit fixture

Public command:

```bash
python scripts/s3_b_full_route.py --p 16477 --A 0 --B 2 \
  --P 14928 11036 --Q 13056 11840 --r 16693 --fast
```

Exit `0`; wrapper wall `167.594 s` (candidate elapsed `167.199 s`), peak
RSS `493,552 KiB`; stdout SHA-256
`4fecce9bacc346e910993f6629d072de30a4eab44d3f1d6da69e1917e0a37fb3`.
The public parent check gives `t_hat=7`, `[t_hat]P=Q`; output reports
`ok=eq_ok=true`, `K_certificate=true`, `K_rank_flint=323`,
`K_rows_built=328`, `K_bad_pairs=0`, `derivative_bad_pairs=0`,
`derivative_pairs_checked=50,073`, `rank_To=16`, `zeros=65`,
`simple=32`, `multi=33`, `ratio_groups=4`, étale `4/9`, and
`point_table_q_index=null`. This reproduces committed `166.84 s` /
`487,832 KiB` within host variation.

### 16-bit failure

Fresh public command with `p=33211, r=33349, P=(6940,16394), t=7` was
run under a hard `timeout 300`; exit `124`, empty stdout, wall `300 s`.
This confirms the reported 16-bit under-300 s failure (the remaining cost
is the `Theta(r^2)` label/plane work, not an allocation error in the
K-assertion path).

## Scope and verdicts

| Claim | Verdict |
|---|---|
| 328-row residual + FLINT rank323 K certificate | **Verified** |
| canonical 21/D-dD/K/negatives/no-q_index | **Verified finite** |
| p15/r16693 exact `[t_hat]P=Q`, wall/RSS | **Verified finite** |
| p16/r33349 under 300 s | **Refuted for this run** (300 s timeout) |
| boundary derivative check `j=0,1,2` | **Verified finite / non-vacuous** |
| derivative closure at all pairs on large-r branch | **Supported, not verified** (only 50,073 of 139,336,471 pairs checked) |
| 100x/asymptotic/256-bit | **Not claimed** |

The route still retains the public `O(r)` P-table and `Theta(r^2)` label
summation. No upstream edits or candidate modifications were made.
