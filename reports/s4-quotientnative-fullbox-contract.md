# s4-quotientnative-fullbox-contract

Status: **Supported, not verified: exact 405 diagonal-symmetry orbit contraction p19..p313 with plane_pairs=0 and exact log/cocycle derivative lift (p19 169->28 reps+origin; p37 480; p67 888; p313 20300); p15 orbit count 46,442,709 exact, tensor run skipped; advisor finite obstruction (no zero/13-term identity).**

| curve | r^2 | sym order | orbit reps | plane_pairs (value) | value exact | deriv scaling exact | 405 exact | wall |
|---|---:|---:|---:|---:|---|---|---|---:|
| canonical_p19_r13 | 169 | 6 | 28 | 0 | True | True | True | 0.021636s |
| larger_p37_r31 | 961 | 2 | 480 | 0 | True | True | True | 0.16161s |
| larger_p67_r73 | 5329 | 6 | 888 | 0 | True | True | True | 0.807057s |
| larger_p313_r349 | 121801 | 6 | 20300 | 0 | True | True | True | 25.296086s |
| p15_p16477_r16693 | 278656249 | 6 | (46442709 counted) | 0 | None | None | None | 0.295913s |

Advisor finite obstruction (p19): 169 ordered pairs reduce under the exact diagonal frame symmetry group to 28 nonzero orbits + origin = 29 terms; no zero-term or 13-term K-law identity is forced. Falsification oracle: p19 value has index0=5, indices 13,31,37,39,80=9, all others 0.
Naive derivative scaling obstruction at p19 c=3,u=1: dC(3u)=[8,14,1] != c^{-1}D_c dC(u)=[4,7,10]; the exact log/cocycle correction resolves it.

No O(r)/O(p) frame tables, cf.frames, plane_vmod_wmod, q_index, ambient 81/405, or direct81 in the production orbit contraction.
