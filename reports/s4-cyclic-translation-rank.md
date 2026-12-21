# s4-cyclic-translation-rank

Status: **Supported, not verified (independent replay pending)**

## Cyclic translation rank d = deg((z^r-1)/gcd(F,z^r-1))

| curve | p/r | n | t | d (6 comps, identical all 4 slots) | gcd degree | dense? |
|---|---:|---:|---:|---|---|---|
| canonical_p19_r13 | 19/13 | 4 | 10 | [12, 12, 13, 12, 13, 12] | [1, 1, 0, 1, 0, 1] | True |
| larger_p37_r31 | 37/31 | 6 | 26 | [30, 30, 31, 30, 31, 30] | [1, 1, 0, 1, 0, 1] | True |
| larger_p67_r73 | 67/73 | 9 | 3 | [72, 72, 73, 72, 73, 72] | [1, 1, 0, 1, 0, 1] | True |
| larger_p313_r349 | 313/349 | 19 | 255 | [348, 348, 349, 348, 349, 348] | [1, 1, 0, 1, 0, 1] | True |
| larger_p1033_r1087 | 1033/1087 | 33 | 375 | [1086, 1086, 1087, 1086, 1087, 1086] | [1, 1, 0, 1, 0, 1] | True |
| p15_p16477_r16693 | 16477/16693 | 130 | 815 | [16692, 16692, 16693, 16692, 16693, 16692] | [1, 1, 0, 1, 0, 1] | True |

- All 24 tables (4 slots x 6 components) have the same `[1,1,0,1,0,1]` gcd-degree pattern; the only root is `zeta=1` whenever `g=1`.
- Therefore `d = r-1` on sum-zero components and `d = r` otherwise; no table has `d=o(r)`.
- For `g=1`, `z^{r-1} mod Q = -sum_{i<r-1} z^i`; every `H_i` has at most two nonzero entries (one delta term plus one dense-origin term at `x_d`).

## Exact contraction parity (405 outputs p19..p313; p15 bounded 6 outputs)

| curve | exact | modes/405 | literal main fp muls | r^2 | sign-rev mismatches | drop-dense mismatches | wall |
|---|---|---:|---:|---:|---:|---:|---:|
| canonical_p19_r13 | True (0/405) | 4,995 | 158,418 | 169 | 74 | 267 | 0.025s |
| larger_p37_r31 | True (0/405) | 12,285 | 930,186 | 961 | 199 | 252 | 0.037s |
| larger_p67_r73 | True (0/405) | 29,295 | 5,225,778 | 5,329 | 76 | 264 | 0.098s |
| larger_p313_r349 | True (0/405) | 141,075 | 120,344,274 | 121,801 | 72 | 270 | 2.013s |
| larger_p1033_r1087 | True (0/405) | 439,965 | 1,169,009,802 | 1,181,569 | 76 | 270 | 18.488s |
| p15_p16477_r16693 | True (6/6 probe) | 6,760,395 | 275,858,268,498 | 278,656,249 | 1/6 | 6/6 | 58.351s |

## 100x gate at p15/r16693

- Accepted Direct81 baseline (6837dcc): `39r^2+27,540 = 10,867,621,251` fp muls.
- 100x threshold: `108,676,212.51`; allowed length-r modes: `6,510.29`.
- Single output modes: `d=16,692` = `2.56x` allowance; even one output's nominal length-r work is `2.56x` the whole 100x threshold.
- Literal 405-output mode visits: `6,760,395` = `1038.42x` allowance; nominal length-r work `112,851,273,735` = `1038.42x` threshold.
- Literal implementation muls (including each W and all c3 contractions): `275,858,268,498` = `2538.35x` threshold.

## Controls

- `F = 1 + delta_0` on p19/r13: gcd degree `0`, `d=13`, full rank `True`, 6-output parity `True`.
- Reversed translation sign `z^{+t x}` mismatches direct on both small frames and p15 probe.
- Dropping the `s=d` dense remainder term mismatches direct on both small frames and p15 probe.

Advisor preflight: `after-block-rank-refutation` (`/home/majorplayer/.codex/sessions/2026/12/22/rollout-2026-12-22T02-13-43-01a298bc-8c64-7140-a046-09f6d4f2e8bb.jsonl`).

Peak RSS: 462868 KiB; wall: 79.021s.
