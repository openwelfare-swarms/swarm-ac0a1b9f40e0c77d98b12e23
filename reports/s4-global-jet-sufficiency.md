# s4-global-jet-sufficiency

Status: **Supported, not verified: exact common-lift J/O rank test on p19/p37/p67 (plus p313/p15): 57/61 singleton buckets linearly sufficient; four merge buckets have exact deficit 4 each (total 16), repaired by 16 minimal raw-W features; assembled global [P;A;O] gives im P=S, gap_PA=0, block-state gap 16->0, no output cancellation, and shared-state-sum gap 72 (cross-bucket cancellation); pointwise J is injective, so obstruction is linear-span only; F3/Z4 controls fail recovery.**

## Exact result

Common lifted feature vector phi in F_p^46: [C, raw W (12), reg, W/C (12), pure stats (20)]. Compressed state J = A phi in F_p^33; dense 5x81 output O = B phi in F_p^405. On S = span_{F_p} phi(V_b), a linear decoder D with D A = B exists iff rank([A;B]|S) = rank(A|S), equivalently ker A subset ker B on S.

## Curve results

| curve | p/r | buckets (single/merge) | raw terms | bucket deficit | mask deficits | global deficit | global augmented deficit | p19 exhaustive | wall |
|---|---:|---:|---:|---:|---|---:|---:|---|---:|
| canonical_p19_r13 | 19/13 | 57/4 | 145 | 16 | [4, 4, 4, 4] | 16 | 0 | exact=True, Jinj=True | 27.99s |
| larger_p37_r31 | 37/31 | 57/4 | 145 | 16 | [4, 4, 4, 4] | 16 | 0 | n/a | 7.23s |
| larger_p67_r73 | 67/73 | 57/4 | 145 | 16 | [4, 4, 4, 4] | 16 | 0 | n/a | 6.94s |
| larger_p313_r349 | 313/349 | 57/4 | 145 | 16 | [4, 4, 4, 4] | 16 | 0 | n/a | 7.19s |
| p15_p16477_r16693 | 16477/16693 | 57/4 | 145 | 16 | [4, 4, 4, 4] | 16 | 0 | n/a | 14.40s |

## Merge-bucket exact structures

| curve | bucket | mask | terms | V/U/LW | Lf ranks | S_reg/S_sing/S | rA | rAB | deficit | missing raw-W | witness O nonzero | decoder aug exact |
|---|---:|---|---:|---:|---|---:|---:|---:|---:|---|---:|---|
| canonical_p19_r13 | 0 | (0, 0) | 15 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 13 | 17 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 1 | True |
| canonical_p19_r13 | 14 | (0, 1) | 29 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 81 | True |
| canonical_p19_r13 | 30 | (1, 0) | 29 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 81 | True |
| canonical_p19_r13 | 48 | (1, 1) | 15 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 81 | True |
| larger_p37_r31 | 0 | (0, 0) | 15 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 13 | 17 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 1 | True |
| larger_p37_r31 | 14 | (0, 1) | 29 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 54 | True |
| larger_p37_r31 | 30 | (1, 0) | 29 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 54 | True |
| larger_p37_r31 | 48 | (1, 1) | 15 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 81 | True |
| larger_p67_r73 | 0 | (0, 0) | 15 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 13 | 17 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 1 | True |
| larger_p67_r73 | 14 | (0, 1) | 29 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 81 | True |
| larger_p67_r73 | 30 | (1, 0) | 29 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 81 | True |
| larger_p67_r73 | 48 | (1, 1) | 15 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 81 | True |
| larger_p313_r349 | 0 | (0, 0) | 15 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 13 | 17 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 1 | True |
| larger_p313_r349 | 14 | (0, 1) | 29 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 81 | True |
| larger_p313_r349 | 30 | (1, 0) | 29 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 81 | True |
| larger_p313_r349 | 48 | (1, 1) | 15 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 81 | True |
| p15_p16477_r16693 | 0 | (0, 0) | 15 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 13 | 17 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 1 | True |
| p15_p16477_r16693 | 14 | (0, 1) | 29 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 81 | True |
| p15_p16477_r16693 | 30 | (1, 0) | 29 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 81 | True |
| p15_p16477_r16693 | 48 | (1, 1) | 15 | 5/4/4 | [1, 1, 1, 1] | 10/8/18 | 14 | 18 | 4 | [[0, 0], [1, 0], [2, 0], [3, 0]] | 81 | True |

## Assembled global [P;A;O] compatibility check

Common source index: all actual raw-term lifts (145) plus all certified bucket generators (186), embedded in the global 61x46 block feature space (ambient dim 2,806). P is the map from these 331 source inputs into the lifted feature space S; A maps the same source inputs to the assembled global state; O maps them to the shared 405-coordinate output. Checks: im P = S, rank[P;A] = rank P (ker P subset ker A), rank[A;O] = rank A (ker A subset ker O).

| curve | P rank/dim S | imP=S | P reg-only rank (neg) | block state unaug gap_PA/gap_AO | block state aug gap_PA/gap_AO | shared-sum unaug gap_PA/gap_AO | shared-sum aug gap_PA/gap_AO | merge kernel images combined/local | cross-bucket output cancel |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|
| canonical_p19_r13 | 186/186 | True | 154 | 0/16 | 0/0 | 0/76 | 0/72 | 16/16 | False |
| larger_p37_r31 | 186/186 | True | 154 | 0/16 | 0/0 | 0/76 | 0/72 | 16/16 | False |
| larger_p67_r73 | 186/186 | True | 154 | 0/16 | 0/0 | 0/76 | 0/72 | 16/16 | False |
| larger_p313_r349 | 186/186 | True | 154 | 0/16 | 0/0 | 0/76 | 0/72 | 16/16 | False |
| p15_p16477_r16693 | 186/186 | True | 154 | 0/16 | 0/0 | 0/76 | 0/72 | 16/16 | False |

- The actual stored 61-jet table keeps the canonical value-factor buckets as separate jets (block-separated state, 2013 coords unaugmented / 2029 after 16 minimal raw-W additions) while the 405 output coordinates are shared by summation. Its global check is exact: im P=S (rank 186), ker P subset ker A (gap_PA=0), and ker A subset ker O has gap_AO=16 unaugmented and 0 augmented.
- Cross-bucket output cancellation is explicitly absent for block-separated states: the four merge-bucket kernel images have local dimensions 4,4,4,4 and combined rank 16 in the shared 405 output space, equal to the global unaugmented gap 16.
- Summing state coordinates across distinct value-factor buckets into one shared 33/37-vector destroys decoding: gap_AO=76 unaugmented and 72 augmented (rank A=29/33 vs rank [A;O]=105). This is an exact cross-bucket state-cancellation counterexample to naive state summation; it does not describe the actual block-separated 61-jet table.

## Local vs global verdict

- Every singleton bucket (term_count=1) has rank(A|S)=rank([A;B]|S)=S_dim and an exact linear decoder from the 33-coordinate compressed state.
- Every merge bucket (the four multi-term canonical value factors, one per parity mask) has exact deficit 4, with an explicit span witness A v = 0, B v != 0.
- Minimal missing features: the greedy/rank-increment-minimal raw-W additions are 4 coordinates per merge bucket; for the measured instances they select [0,3,6,9] = W_f[0] for f=0,1,2,3 (flat raw-W indices), and adding them gives an exact augmented decoder (405 x 37).
- In the actual block-separated state assembly, aggregated over all four parity masks, the un-augmented 61-jet table has total exact deficit 16 (4 per mask, 4 per merge bucket); adding the 16 minimal raw-W features makes the global 405-output decoder exact (deficit 0), and the assembled global [P;A;O] check confirms gap_PA=0, gap_AO=16 unaugmented / 0 augmented, with no cross-bucket output cancellation.
- Per final table entry (each entry carries its own 405-value output): 46/50 entries are linearly sufficient with deficit 0; the four deficient entries are exactly the 1-jet entries holding the four merge keys:
  - canonical_p19_r13: {'0': 46, '4': 4}, deficient=['((0, 0),(0, 0))', '((0, 1),(0, 1))', '((1, 0),(0, 1))', '((1, 1),(0, 2))']
  - larger_p37_r31: {'0': 46, '4': 4}, deficient=['((0, 0),(0, 0))', '((0, 1),(0, 1))', '((1, 0),(0, 1))', '((1, 1),(0, 2))']
  - larger_p67_r73: {'0': 46, '4': 4}, deficient=['((0, 0),(0, 0))', '((0, 1),(0, 1))', '((1, 0),(0, 1))', '((1, 1),(0, 2))']
  - larger_p313_r349: {'0': 46, '4': 4}, deficient=['((0, 0),(0, 0))', '((0, 1),(0, 1))', '((1, 0),(0, 1))', '((1, 1),(0, 2))']
  - p15_p16477_r16693: {'0': 46, '4': 4}, deficient=['((0, 0),(0, 0))', '((0, 1),(0, 1))', '((1, 0),(0, 1))', '((1, 1),(0, 2))']
- Pointwise, J determines z (recover W=C*(W/C) if C!=0; recover W_f=scale*u_f in the pure branch), so there is no pointwise J(x)=J(y), O(x)!=O(y) collision; the obstruction is strictly to a linear decoder on the lifted span S, as required by the advisor.

## Controls

- F3 x/x: inputs=[1, 2], J=[1, 1], O=[1, 2], collision=True, O_distinct=True, recovery_fails=True.
- Z/4 *2: inputs=[0, 2], J=[0, 0], O=[0, 2], collision=True, O_distinct=True, recovery_fails=True.
- canonical_p19_r13 bucket 0 corrupt-raw-W materialize control detected: True.
- canonical_p19_r13 bucket 14 corrupt-raw-W materialize control detected: True.
- canonical_p19_r13 bucket 30 corrupt-raw-W materialize control detected: True.
- canonical_p19_r13 bucket 48 corrupt-raw-W materialize control detected: True.
- larger_p37_r31 bucket 0 corrupt-raw-W materialize control detected: True.
- larger_p37_r31 bucket 14 corrupt-raw-W materialize control detected: True.
- larger_p37_r31 bucket 30 corrupt-raw-W materialize control detected: True.
- larger_p37_r31 bucket 48 corrupt-raw-W materialize control detected: True.
- larger_p67_r73 bucket 0 corrupt-raw-W materialize control detected: True.
- larger_p67_r73 bucket 14 corrupt-raw-W materialize control detected: True.
- larger_p67_r73 bucket 30 corrupt-raw-W materialize control detected: True.
- larger_p67_r73 bucket 48 corrupt-raw-W materialize control detected: True.
- larger_p313_r349 bucket 0 corrupt-raw-W materialize control detected: True.
- larger_p313_r349 bucket 14 corrupt-raw-W materialize control detected: True.
- larger_p313_r349 bucket 30 corrupt-raw-W materialize control detected: True.
- larger_p313_r349 bucket 48 corrupt-raw-W materialize control detected: True.
- p15_p16477_r16693 bucket 0 corrupt-raw-W materialize control detected: True.
- p15_p16477_r16693 bucket 14 corrupt-raw-W materialize control detected: True.
- p15_p16477_r16693 bucket 30 corrupt-raw-W materialize control detected: True.
- p15_p16477_r16693 bucket 48 corrupt-raw-W materialize control detected: True.
- Pure-branch materialize parity: on every merge bucket, each singular factor direction z=(0,d_f in slot f) lies in V_b and satisfies B phi(z) = materialize_jets on the pure CP jet; all such checks are exact.

## Cost / scope

- canonical_p19_r13: H=16, r=13, r^2=169, final entries=50, final jets=61 (277 channel-equiv), raw terms=145, canonical buckets=61 (57 singleton, 4 merge).
- larger_p37_r31: H=16, r=31, r^2=961, final entries=50, final jets=61 (277 channel-equiv), raw terms=145, canonical buckets=61 (57 singleton, 4 merge).
- larger_p67_r73: H=16, r=73, r^2=5329, final entries=50, final jets=61 (277 channel-equiv), raw terms=145, canonical buckets=61 (57 singleton, 4 merge).
- larger_p313_r349: H=16, r=349, r^2=121801, final entries=50, final jets=61 (277 channel-equiv), raw terms=145, canonical buckets=61 (57 singleton, 4 merge).
- p15_p16477_r16693: H=16, r=16693, r^2=278656249, final entries=50, final jets=61 (277 channel-equiv), raw terms=145, canonical buckets=61 (57 singleton, 4 merge).
- The recurrence runs H=16 at the declared-ball support (the same 50 final entries / 61 jets as the accepted 47755f8/ead964e table); the sufficiency test is exact per canonical value-factor span. It is not a total-work or asymptotic sub-r^2 claim.
- p313/r349 and p15/r16693 are included exact with the fast K provider (K1/K2/K4 parity vs cf.get_tensor is exact on p19..p313; p15 uses the same sparse K provider because cf.get_tensor's r^2 arrays are too large).
- p15_p16477_r16693 K parity caveat: `k_d124_parity_vs_cf=null`; cf.get_tensor allocates r^2 frame-product arrays for r>1087. The recurrence uses the accepted sparse K provider.
- No 100x, no 256-bit, no rho and no Lp[1/2,O(1)] claim; no direct81/Delta/plane fallback is used.

## Advisor preflight

- Session: `/home/majorplayer/.codex/sessions/2026/12/22/rollout-2026-12-22T19-49-46-01a29c83-64bd-7fc2-ac27-968a659e7cfc.jsonl` (sha256 `571b94c2b8b45bfdb164a62c41b476cc9e3c40de6ccf1d0edaa978f59bfe66c0`); model `gpt-6.3-astra`.
- Advice: use a common lifted phi with J=A phi, O=B phi; restrict to S=span_R phi(V); linear decoder exists iff ker A subset ker B (stacked rank equality over fields); nonlinear normalization invalidates naive pre-normalization ranks; include F3 x/x and Z/4 *2 collapse controls.
- Resolution: constructed the 46-coordinate lift including nonlinear normalization/pure branches, tested exact rank/kernel equality on structured generators, retained span witnesses, and added the minimal raw-W features; both collapse controls fail recovery as required.

## Receipt

- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_global_jet_sufficiency.py`
- Script sha256: `4272b7b8b9e78bba59e4115b5418192bf293ed286a6b3ac8eb731e5f2425502a`
- Tools: `{'python': '3.14.10', 'numpy': '2.5.5', 'python_flint': '0.9.0', 'platform': 'Linux-7.3.6-arch1-2-x86_64-with-glibc2.44'}`
- Peak RSS: 741096 KiB; wall: 63.761 s
- Formal results sha256: `0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc` (unchanged)

