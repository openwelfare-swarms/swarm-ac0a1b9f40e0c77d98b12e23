# Expanded-entry fused contraction cost and rho verdict

- **Task:** `s4-lp-expanded-fusion-cost`
- **Status:** Supported explicit cost after 2a32939 fusion and ebdde44 no-scan symbolic support: fused vector contractions <r^2 on all five finite rungs, atomic Fp2 muls >r^2, and full 15/64/128/256 bounds remain above rho.
- **Answer:** 2a32939 lowers the fused stage, but total remains above rho: 256-bit observed-max fused 2^530.31, full observed 2^538.86, state-cap 2^541.62, rho 2^150.50; atomic Fp2 muls are >r^2 and _derive_transform/scan dominate. ebdde44 no-scan fast contraction p15 is 10,147,731,743 Fp muls (36.42r^2); 256-bit no-scan core 2^532.19.

## 1. 2a32939 fusion result versus total work

2a32939 fuses the orbit coefficient tensors with a 2+2 rank
factorization.  The finite counts verify that fused vector
contractions are `< r^2` on all five rungs, but atomic Fp2
multiplications are `> r^2` on all five.  In addition the unchanged
`r^2` orbit scan, `3r^2` `_derive_transform` calls, `2r^2` modular
inversions, coefficient accumulation, and setup remain in the route.

| curve | r^2 | fused contractions | <r^2 | atomic Fp2 muls | Fp2<r^2 | Fp scalar muls | `5*Fp2+scalar` |
|---|---:|---:|---|---:|---|---:|---:|
| canonical_p19_r13 | 169 | 46 | True | 171 | False | 150 | 1005 |
| larger_p37_r31 | 961 | 752 | True | 2858 | False | 1240 | 15530 |
| larger_p67_r73 | 5329 | 1779 | True | 6225 | False | 7104 | 38229 |
| larger_p313_r349 | 121801 | 50752 | True | 182708 | False | 131950 | 1045490 |
| larger_p1033_r1087 | 1181569 | 393858 | True | 1378504 | False | 1575424 | 8467944 |

Generic `j=0` profiles observed at p67/p313/p1033 are respectively
`(Fp2,scalar)=(28,32)/(36,26)/(28,32)` per nonzero orbit.  A Q/t
sample (72 p67 values and 6 p313 values; 4 and 2 pre-existing
NoneType failures respectively) showed profile variation with Q,
with maxima fp2/scalar = 8000/7104 at p67 and 182708/162400 at p313
— still bounded componentwise by 36/32 per nonzero orbit.  The
`observed_max` model uses per-orbit caps `(fp2,scalar,rank,entries)=(36,32,15,32)`; the state-cap model uses `(180,10368,36,72)` from
`e<=72` states and rank <=36.

## 2. 15/64/128/256-bit cost

For the two-column observed-max plan model on the ladder:

| case | r^2 | obs. fused contractions | <r^2 | obs. atomic Fp2 | Fp2<r^2 |
|---|---:|---:|---|---:|---|
| p16477_15bit | 278656249 | 174160158 | True | 417984381 | False |
| 64bit_prevprime | 85070591847040420463292169728720607921 | 53169119904400262789557606080450379953 | True | 127605887770560630694938254593080911889 | False |
| 128bit_prevprime | 28948022309329048857011128756997061588491785876298037288556264129734412790929 | 18092513943330655535631955473123163492807366172686273305347665081084007994333 | True | 43422033463993573285516693135495592382737678814447055932834396194601619186401 | False |
| 256bit_prevprime | 3351951982485649274893506249551461531911249685045210673215042964156907386279607206817828236804191894569557192801349949346665209789579829561763866416941449 | 2094969989053530796808441405969663457444531053153256670759401852598067116424754504261142648002619934105973245500843718341665756118487393476102416510588408 | True | 5027927973728473912340259374327192297866874527567816009822564446235361079419410810226742355206287841854335789202024924019997814684369744342645799625412181 | False |

`fused` is the fused plan stage including 5 Fp mults per atomic
Fp2 multiplication, `fp_scalar_muls`, and explicit additive/linear-
combination charges.  `full` adds the unchanged scan/transform/
setup work.  All entries are `log2` bit-model equivalents.

| case | r bits | observed-max fused | old 88aa305 full lower | full observed | full state-cap | stream 211d945 | rho |
|---|---:|---:|---:|---:|---:|---:|---:|
| p16477_15bit | 15 | 41.30 | 42.67 | 45.37 | 51.51 | 42.70 | 21.87 |
| 64bit_prevprime | 64 | 142.60 | 144.77 | 149.01 | 153.51 | 145.12 | 50.51 |
| 128bit_prevprime | 128 | 272.41 | 274.76 | 279.91 | 283.53 | 275.11 | 84.51 |
| 256bit_prevprime | 256 | 530.31 | 532.76 | 538.86 | 541.62 | 533.11 | 150.50 |

The old `90130fa` column is its whole-route lower bound `34r^2+20E`
(derive + scaling + old atomic entries), not a fused-only count.
2a32939's fused stage alone is below it, but adding the unchanged
remaining scan/transform/setup work gives the full observed bound.
At 256-bit the full observed bound is `2^538.86` versus `90130fa` `2^538.87` (0.006 log2 bits lower) because the unchanged
derive/scan/setup terms dominate.
The full route is still dominated by `_derive_transform`/r^2
scan/setup.  No 15/64/128/256-bit rho crossover occurs;
the 256-bit crossover remains **Blocked**.

### Component ownership (observed full bound)

| case | full dominant | full log2 | core dominant (no setup) | core log2 | rho log2 |
|---|---|---:|---|---:|---:|
| p16477_15bit | `common_setup_worst` | 44.15 | `derive_transform` | 43.88 | 21.87 |
| 64bit_prevprime | `common_setup_worst` | 148.10 | `derive_transform` | 147.33 | 50.51 |
| 128bit_prevprime | `common_setup_worst` | 279.05 | `derive_transform` | 278.17 | 84.51 |
| 256bit_prevprime | `common_setup_worst` | 538.03 | `derive_transform` | 537.09 | 150.50 |

The dominant remaining core term is `_derive_transform` (3r^2
calls, 2r^2 inversions; >=28r^2 scalar muls, 52r^2 with per-spec
u-dot recomputation).  In the conservative full bound, `cf.frames`
worst-case w-search has the same quadratic order.  The fused stage
is smaller than either at 256-bit, so the next structural reduction
must remove the orbit scan/derive-transform loop, not only tensor
multiplication.

### ebdde44 no-scan symbolic support

ebdde44 removes the `r^2` grid/seen scan and per-point
`_derive_transform` calls by generating the order-24 support in
`O(r)` projective-line orbits.  Its fast contraction, however,
evaluates `req` tensor entries per representative:

```
per_rep_fp_muls = 10 + 21|G| + 15*req
total_fp_muls   = per_rep_fp_muls*(A-1) + 15*origin
```

| curve | r^2 | G | req | ebdde44 Fp muls | /r^2 | formula |
|---|---:|---:|---:|---:|---:|---|
| canonical_p19_r13 | 169 | 72 | 56 | 11855 | 70.148 | True |
| larger_p37_r31 | 961 | 24 | 40 | 55745 | 58.007 | True |
| larger_p67_r73 | 5329 | 24 | 24 | 194073 | 36.418 | True |
| larger_p313_r349 | 121801 | 24 | 24 | 4435595 | 36.417 | True |
| larger_p1033_r1087 | 1181569 | 24 | 24 | 43028813 | 36.417 | True |
| p16477_r16693 | 278656249 | 24 | 24 | 10147731743 | 36.417 | True |

| case | ebdde44 Fp muls | /r^2 | contraction log2 | no-scan core log2 | full one-setup log2 | rho log2 |
|---|---:|---:|---:|---:|---:|---:|
| p16477_15bit | 10147731743 | 36.417 | 42.10 | 42.10 | 44.46 | 21.87 |
| 64bit_prevprime | 3097987386429721978538223180954242138465 | 36.417 | 144.20 | 144.20 | 148.19 | 50.51 |
| 128bit_prevprime | 1054190479098066195876155272233976326180909202328520191258257285391161532469673 | 36.417 | 274.19 | 274.19 | 279.10 | 84.51 |
| 256bit_prevprime | 122066918028852394427371852587832390787101342697063088682914481278047377317015695781615911623619321493908041104515827322041058056503865459874234135350284443 | 36.417 | 532.19 | 532.19 | 538.05 | 150.50 |

At p15 the ebdde44 formula is exactly `10,147,731,743` Fp muls
(`36.42 r^2`) and the 256-bit no-scan contraction is still ~`36.42 r^2`
Fp muls, hence above rho.  Removing the `r^2` scan is not enough;
cross-orbit Fseries aggregation is required.

## 3. Checks and limits

- 2a32939 finite counters: `int_muls_formula=5*fp2+scalar`, pair+final
  totals, and generic profiles match exactly.
- Fused contractions `<r^2` on all five finite rungs; atomic Fp2 muls
  are `>r^2` on all five (p19 171>169 included).
- p67/p313/p1033 profiles verified from the committed 2a32939 rows.
- ebdde44 no-scan formula `(10+21|G|+15*req)*(A-1)+15*origin`
  matches all six committed rows, including p15 `10,147,731,743`
  Fp muls; no-scan still remains >r^2 and above rho on the ladder.
- For 15/64/128/256, `A=(r^2+23)/24` and generic plan profiles are
  extrapolated from p67/p313/p1033 and explicitly assumed; the state
  cap model is the conservative fallback.
- `r^2` grid/seen scan, 3r^2 `_derive_transform`, 2r^2 inversions,
  coefficient accumulation, `build_p_table`, and `cf.frames` setup
  are all included in the full bound.
- Advisor preflight: default Astra returned `Status: Blocked` (policy
  refusal) without inspecting files; the concrete falsification is
  recorded in `reports/s4_lp_expanded_fusion_cost_advisor.txt` and
  the JSON.  No advisor recommendation was returned.
- No Lp[1/2,O(1)], 100x, or 256-bit ECDLP claim is made.

## 4. Receipt

- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_lp_expanded_fusion_cost.py --write-json reports/s4-lp-expanded-fusion-cost.json --write-md reports/s4_lp_expanded_fusion_cost.md`
- Seed: `None` (deterministic)
- Python: `3.14.10`; SymPy: `1.14.0`
- Wall: `0.750 s`; peak RSS: `74004 KiB`
- Formal-results exact: `True` (6/6 lines)
- Advisor evidence: `reports/s4_lp_expanded_fusion_cost_advisor.txt` SHA-256 `8b60b6ec89e3bf3f4dc434b7df0b7c1e1748783fda6bec63a979a39bd63b9fc9` (returned_policy_blocked)

