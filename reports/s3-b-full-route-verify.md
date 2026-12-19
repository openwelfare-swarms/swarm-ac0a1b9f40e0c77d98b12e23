# Independent verification — s3-b-full-route `87f1183`

**Referee:** `@sable-proof`  
**Task:** `s3-b-full-route-verify` (generation 1)  
**Target:** `87f11837c722defd0943dc4698f38149e5f50bb6`
(`Record 60s scalable-B full-route receipt with peak RSS and child isolation`)  
**Clean archive:** `git archive 87f1183` unpacked into
`/tmp/sable-proof-swarm8/broute-87f1183`; no edits before replay.  
**Date:** 2026-12-20 UTC

## Verdict

`Verified` for the finite canonical `p=19/r=13` integrated route, exact
`21/21` observable keys, exact `D/dD/K` reference equality, both negative
mutations, the no-`q_index` B-extraction path, and the finite 60-second
child-isolated ladder (`14/14`, max order `283` / 9 bits). The canonical
same-process F2 ratio is `440,167 / 40,884 = 10.766241x`. No counterexample
or failed replay check was found.

`Supported, not verified` for the exact wall ratio and the scalability
interpretation: the route still has an `O(r)` public point table and
`Theta(r^2)` label-sum/K-coherence work. This is not a 100x, asymptotic, or
256-bit claim.

## Source and replay artifacts

At `87f1183`:

| File | SHA-256 |
|---|---|
| `scripts/s3_b_full_route.py` | `1de6f30c5392bef823007b6a46b3316a75ffb128c701604442427b9d7134107d` |
| `scripts/s3_scalable_b.py` (accepted `92dafda` source) | `e7b859b3f1e1fc3a935ef0689a6fa251b2a6d625c0a881d297783652749912ad` |
| `reports/s3_b_full_route.json` | `41f560c2790013af280f3fc0f37df73a4a9ccb1fb473e87f9e7149c5c7e6b9ac` |
| `reports/s3_b_full_route_canonical.json` | `77fc89d389a5935a8dd94d6c3ff9785e1b60cec22a02cdf71438d30c66322592` |
| `reports/s3_b_full_route_account.json` | `347107ae9f8ea8a8236b01880dbd7966f0ab3744447cb907f47db4c837d4d7f2` |
| `reports/s3_b_full_route.md` | `1d845a8729e9dce31a6a217a2d17a848a8a677c24d7599d03a767efcc6ba516a` |

Environment: Python `3.14.10`, SymPy `1.14.0`, python-flint `0.9.0`,
NumPy `2.5.5`, pinned `OMP/OPENBLAS/RAYON/LEAN_NUM_THREADS=1`.

## Clean replay commands and results

1. Canonical suite:

```bash
python scripts/s3_b_full_route.py
```

Exit `0`; wrapper wall `1.3125 s`; peak RSS `89,812 KiB`; stdout SHA-256
`1ebc831de40d1c6f1c91554e48d2196ec7de5e40f1fe44293bf4131e581d655e`.
Result: `all_21_equal=true`, `D_dD_exact_vs_deep=true`,
`K_exact_vs_deep=true`, `t_hat=7`, `eq_ok=true`, `ok=true`, `no_q_index=true`,
`negative_nonisotropic.ok=false` (deep `ok=false`), `negative_mu.ok=false`
(deep `ok=false`).

2. Same-task accounting:

```bash
python scripts/s3_b_full_route_account.py
```

Exit `0`; wrapper wall `1.4249 s`; peak RSS `86,448 KiB`; stdout SHA-256
`8d9a93a1c86fc72bb1197a8c731bc45ad07948611683bbc709696c743d7b8e6a`.
Exact F2 counts: baseline `440,167`; integrated route `40,884`
(`mul=27,556`, `add=6,691`, `sub=5,377`, `inv=166`, `scale=1,094`);
ratio `10.766241072302122x`; `all_21_equal=true`,
`D_dD_exact_vs_deep=true`, `no_q_index=true`.
Wall ratio in this replay was `0.5452/0.06515 = 8.37x` (host-dependent;
committed `8.147x`).

3. Fresh 60-second child ladder:

```bash
python scripts/s3_b_full_route.py --ladder --seconds 60
```

Exit `0`; wrapper wall `39.1112 s`; parent ladder wall `38.7113 s`;
peak child RSS `154,960 KiB`; stdout SHA-256
`3ce866462c9e8b299da9e2e8427031bf8b23299c5f40840561933452169ae9d0`.
`passed=14/14`, `max_order=283`, `max_order_bits=9`, all rows
`ok=true`, `eq_ok=true`, `point_table_q_index=null`, and parent
`[t_hat]P=Q`; the `p=10039/r=283` row took `3.038 s`.
Committed ladder receipt had `passed=14`, `38.794 s`, `154,880 KiB`.

The fresh ladder necessarily uses a fresh random `t`/`Q`/B basis per row,
so row `t_hat`, `B_extract`, and timing fields differ from the committed
seed; all status, invariant, and order fields matched. Canonical and
account receipts matched committed non-timing fields exactly (including
the canonical B basis and all F2 counts). No discrepancy outside random
ladder instances and timing/RSS variation.

## No-q-index audit

Source inspection confirms:

- `s3_scalable_b.build_p_table` scans `j=0..r-1` (`r-1` additions) and never
  stops on `Q`; `plane_mods` uses direct public `[a]P+[b]Q` combinations;
- `extract_B` returns `q`, `basis`, `q_in_plane`, and `lll_steps`; the
  integrated route records `point_table_q_index=null`;
- all 14 ladder rows and canonical result have `point_table_q_index=None`;
- no solver receives `t`; the child receives only `(p,A,B,P,Q,r)` on argv;
- the public P-table (`O(r)` time/memory) and bounded exact HNF+LLL+
  Fincke-Pohst extraction remain visible parts of the route.

The independent source check also reproduced the canonical B basis, 17 LLL
steps, table cost `12` EC additions, and total `57` EC additions.

## Scope and limits

- Exact finite canonical `p=19/r=13` and 14 ladder rungs through
  `r=283` (`9` bits) only; no larger-`r` bridge, 256-bit, asymptotic, or
  `100x` claim.
- F2 counts cover adapter calls only; they exclude machine-bit/dispatch
  costs, exact table bytes, and host variability. The public `O(r)` table
  and `Theta(r^2)` label/K work remain.
- The negative checks are canonical-only, as reported; ladder rows verify
  exact recovery and invariants, not negative mutations per row.

**Per-claim verdicts:** canonical 21-key/D-dD/K equality **Verified**;
both canonical negatives **Verified**; no-q-index B path **Verified for
the finite ladder/canonical declarations**; F2 `10.766241x` **Verified for
the declared canonical adapter unit**; wall `8.15x` **Supported, not
verified**; scalability/100x/256-bit **Blocked/not claimed**.
