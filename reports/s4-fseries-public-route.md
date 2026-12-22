# s4-fseries-public-route

Status: **Supported, not verified (independent replay pending): public full_box route wired to Fseries component provider; exact t_hat/keys/DdD/K/B on p19..p313,p1033,p15 with r2_plane_scan=plane_pairs=direct81=q_index=0; 64-bit attempt timeout/O(r) blocker; no sub-r^2 field-op claim.**

- Script: `scripts/s4_fseries_public_route.py` (sha256 `4dfccd625e5f5ac2a20b3fe2624e8bab32405e80a9150be33da33354a33727bc`)
- Advisor: `reports/s4-fseries-public-route-advisor.txt`
- Checks: `PASS`; driver wall `41.42s`; peak RSS `316052 KiB`

| curve | r | support/r^2 | fp2/r^2 | t_hat | verify | keys | D anal | K | B plane | r2=0/pairs=0/d81=0/qidx=0 |
|---|---:|---:|---:|---:|---|---|---|---|---|---|
| canonical_p19_r13 | 13 | 6/169 | 167 (0.988x) | 7 | True | True | True | 323/328 | True | 0/0/0/0 |
| larger_p37_r31 | 31 | 51/961 | 3284 (3.417x) | 12 | True | True | True | 323/328 | True | 0/0/0/0 |
| larger_p67_r73 | 73 | 223/5329 | 6669 (1.251x) | 3 | True | True | True | 323/328 | True | 0/0/0/0 |
| larger_p313_r349 | 349 | 5076/121801 | 162409 (1.333x) | 17 | True | True | True | 323/328 | True | 0/0/0/0 |
| larger_p1033_r1087 | 1087 | 49233/1181569 | 1476969 (1.250x) | 7 | True | True | True | 323/328 | True | 0/0/0/0 |
| p15_p16477_r16693 | 16693 | 11610678/278656249 | 348320319 (1.250x) | 7 | True | True | True | 323/328 | True | 0/0/0/0 |

- p1033/p15 scalar route parity: c/alpha/beta/DdD exact vs committed 4db063b
  receipt (`reports/s4-fseries-cross-orbit-aggregation.json`); p15 405 JSON
  hash matches Wren `7c5590d` (`9d621802...`).
- 64-bit attempt:
  `{'status': 'timeout', 'timeout_seconds': 15, 'wall_seconds': 15.046860100000004, 'blocker': 'cross-orbit Fseries setup has O(r) loops (build_p_table, cf.frames, lambda tables) with r=9223372043186831161 and int64 p^2 arrays; no 64-bit output before timeout', 'stdout_tail': '', 'stderr_tail': '', 'cmd': '/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python /home/majorplayer/Projects/owf-curve-research-worktrees/brine-loom/scripts/s4_quotientnative_vertical_route.py --p 9223372037854778803 --A 0 --B 2 --P 2956600822393573338 6122711628536858124 --Q 4020367408607334044 2958899958361699228 --r 9223372043186831161 --H 16 --domain full_box --fullbox-provider fseries --out /tmp/s4-fseries-64-k5_as_f5/route64.json'}`
- No 100x/sub-r^2/Lp/rho claim.
