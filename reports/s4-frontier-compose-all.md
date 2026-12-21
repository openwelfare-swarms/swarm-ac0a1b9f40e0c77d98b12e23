# Integrated frontier composition (`s4-frontier-compose-all`)

**Worker:** `@brine-loom`
**Task:** `s4-frontier-compose-all` (generation 2)
**Branch:** `work/brine-frontier-compose-all`
**Base merge:** `e8b6580` (parents `32b71ee` + `100538c`; `100538c` contains `6837dcc`)
**Receipt:** `reports/s4-frontier-compose-all.json`

## Verdict

`Supported, not verified` (independent replay pending).

One production branch composes every frontier component:

1. **32b71ee zero-representative `Delta_n`** — exact digit reduction with
   zero orbit representatives; all three designated direct sums verified exactly
   against the 81-output producer on `p19..p15`.
2. **100538c lifted paired kernel** — exact lifted bidegree-(2,2) identity
   `C[u+v] tensor C[u-v] = K1(V2(C[u]) tensor V2(C[v]))` and O(r) paired sum
   `W_sum = K4(Xsum tensor Ysum)`; full 81x81 direct paired reference
   `W_direct = sum T(h,j) tensor T(h,-j)` parity on `p19..p313` and `p1087`
   and `p15` (full 81x81 probes exact; `p15` hashes equal at
   `671029b0...5515`, 766 nonzero entries).
3. **6837dcc direct 5-channel 81-output contraction** — declared-ball H=16/40
   (21 support keys at H=40, 37 jet terms, 3,355 pairs) and full `[0,r)^2`
   G-invariant output-subspace contraction with zero orbit representatives,
   exact 81 D/dD, c/alpha/beta/D_analytic, K rank 323/rows 328, orthogonal B,
   plane witness, `t_hat` and `[t_hat]P=Q`; all declared negatives detected.

Legacy support-orbit, direct-stream, inversion-orbit and `full_box_table`
fallback paths are instrumented during production: **all active legacy counters
are 0 on all six rungs**. Legacy probes run only after production output is
frozen, on `p19..p1087`; every probed provider is exact. A production mismatch
raises; no fallback producer is selected.

**No full-route 100x claim is made today.** The direct 81-output contraction
alone is `39 r^2 + 27,540` Fp muls on generic `j=0` curves; mandatory `Delta_n`
adds `18–27 r^2` naive Fp2 muls; the paired kernel is O(r) asymptotically but
has no universal unpaired readout without the dechirped shift provider.

## Same-runner production results

| curve | p/r | r^2 | ball H40 keys/jets/pairs | direct81 Fp total | direct81 / r^2 | Delta_n naive Fp2 | Delta/r^2 | paired lifted muls | W_direct 81x81 exact | K rank/rows | B/plane/t_hat | legacy active |
|---|---:|---:|---|---:|---:|---:|---:|---:|---|---:|---|---|
| canonical | 19/13 | 169 | 21/37/3355 | 117,456 | 695.01 | 4,608 | 27.27 | 21,796,524 | exact (r<=349) | 323/328 | orth / [1,3] / 7 | 0 |
| p37 | 37/31 | 961 | 21/37/3355 | 67,902 | 70.66 | 23,328 | 24.27 | 21,852,252 | exact (r<=349) | 323/328 | orth / [12,14] / 12 | 0 |
| p67 | 67/73 | 5,329 | 21/37/3355 | 321,231 | 60.28 | 118,098 | 22.16 | 21,982,284 | exact (r<=349) | 323/328 | orth / [12,40] / 3 | 0 |
| p313 | 313/349 | 121,801 | 21/37/3355 | 4,863,639 | 39.93 | 2,345,778 | 19.26 | 22,836,780 | exact (r<=349) | 323/328 | orth / [61,323] / 17 | 0 |
| p1087 | 1033/1087 | 1,181,569 | 21/37/3355 | 46,108,731 | 39.02 | 21,346,578 | 18.07 | 25,121,628 | exact (full 81x81 probe) | 323/328 | orth / [177,124] / 7 | 0 |
| p15 | 16477/16693 | 278,656,249 | 21/37/3355 | 10,867,621,251 | 39.00 | 5,140,980,000 | 18.45 | 73,437,804 | exact (766 nnz, full probe) | 323/328 | orth / [14015,14664] / 7 | 0 |

Notes:

* `direct81 Fp total` excludes the separate `8 r^2` index-mod-r count. Including
  it gives `47 r^2 + 27,540` on generic `j=0` curves. On `p19/p37/p67` the
  measured totals are `117,456 / 67,902 / 321,231` (exceptional invariant
  dimensions).
* `Delta_n naive Fp2` counts **all three** designated terms independently
  (`2 carries × 3 terms × 3 Fp2 muls` per monomial), plus `O(r^{3/2})` table
  preparation; no term selection consumed the producer answers.
* Lifted paired kernel `K1` rank `9`, `K4` rank `6561`, lifted identity exact on
  all six rungs. Full `W_direct` 81x81 equality is recorded for `r<=349` by the
  paired stage, by the dedicated full probe for `p1087` (hash
  `9b90303f...e569e`, 1,052 nnz, 5.188 s), and by the full probe for `p15`
  (hash `671029b0...5515`, 766 nnz, 878.044 s: lifted 1.479 s, direct 876.564 s,
  chunk 200,000, dot guard safe). All four `r<=349` paired checks and both full
  probes are exact; the two full probes have equal lifted/direct SHA-256 hashes.
* `D_analytic_equal=true` and negative omit-origin/corrupt-component/wrong-label
  all pass on all six rungs. `negative_vmod_shift` passes on `r<=349` and is
  `null` on `p1087/p15` by the declared runtime bound (same as 6837dcc/12516de).
* Ball H16 is also exact on all six (8 keys, 13 jets, 787 pairs).

## Dechirped shift readout interface

Implemented as `DechirpedShiftInterface` in the production script. It contains
all fields required by the clean-room Astra contract:

* `p`, `r`, `q`, `q_inv`, `Q(t)=q^{t^2}`, `D_i[t]=Q(t)^{-1}C_i[t]`,
  `dD_i[t]=Q(t)^{-1}dC_i[t]` (fixed q, so `dQ=0`), frame/dC/D/dD SHA-256
  identifiers, four ordered forms (`vmod/wmod`), output selectors and derivative
  convention.
* `E_i(x,y) := D_i[(x+y) mod r]`,
  `C_i[x+y] = Q(x)Q(y)q^{2xy}E_i(x,y)`, and the recurrence contract
  `E_i(x,y) = sum_{k=0}^{s-1} D_i[(x+k) mod r] L_k[y]`.
* Optional `s`, `L`, `dL`, an independently costed readout provider and an
  exact recurrence/rank verifier. The verifier checks every `i,x,y`, optional
  derivative recurrence with `dL`, and certifies `s` as the rank of the stacked
  shift matrix (not merely factor width).
* Current status: `blocked_no_dechirped_shift_provider`. `D=Q^{-1}C` and
  `dD=Q^{-1}dC` are exact on all six rungs (`q` values
  `12,31,59,265,216,9803`), but `q^r != 1` on all six, so `D` is not `r`-periodic
  under the natural chirp `q=C[1]/D[1]=w^3`; the periodic extension/provider
  must choose or certify `q`/periodicity. No universal unpaired readout from
  paired data exists (p=103/r=17 counterexample rank 13 -> 14); even `s=o(r)`
  needs the `s^4` and residual `q^{2hj sum a_f b_f}` analysis.
  A rank mismatch now invalidates the shift certificate (`certificate_ok`
  requires the stacked shift matrix rank to equal `s`).
* Referenced external probe `6f57c07` (wren-keel, `Supported, not verified`
  here; not replayed in this receipt) finds full shift rank `s=r` on geometric
  frames `p19/r13`, `p37/r31`, `p67/r73`, `p313/r349` for `q=1` and all
  primitive `r`-th roots, and `p1033/r1087` for `q=1`; `p15` shift matrix was
  not bounded. Thus rank-3 synthetic reconstruction does not survive on the
  actual geometric frames, and this dechirped readout remains blocked.

## Advisor preflight and resolution

Official Astra clean scratch preflight (`CODEX_HOME=/home/majorplayer/.codex`,
provider `codex`, model `gpt-6.3-astra`, pure finite-ring question, no ECDLP
framing) returned technical advice; evidence
`reports/s4-frontier-compose-all-advisor.txt`.

Resolutions applied:

* **Sound exact producer, not faster unpaired algorithm:** production order is
  direct81 (A) -> Delta_n independent parity (C) -> paired kernel (B) ->
  dechirped interface; production invariants assert or raise, never fall back.
* **P6-High (A)/(C) parity:** Delta_n compares identically normalized F_p2 pairs
  (including vanishing nonbase component) for all three designated sums, not
  all 81 outputs; full 81 D/dD parity is separately supplied by
  `D_analytic_equal` and the route-reference probe on `r<=1087`.
* **P6-High (B) parity:** paired direct reference is the independently
  accumulated `W_direct=sum T(h,j) tensor T(h,-j)` (81x81), not `S tensor S`;
  exact on `r<=349`, with separate full probes exact on `p1087` and `p15`;
  `p15` direct paired is expensive because full outer accumulation is `r^2 ×
  6561` products (876.564 s direct accumulation).
* **Independence:** references derive only from public `(p,A,B,P,Q,r)`;
  mismatch raises; legacy calls happen strictly after production counters
  freeze and are zero active calls.
* **Dechirped contract:** all fields, recurrence/derivative/rank certificate,
  periodicity flag, and provider slot implemented; absent/invalid provider means
  `blocked`, never direct evaluation.
* **Total-work receipt:** all stage counts and denominators recorded; no
  full-route 100x claim justified.

## Integrated falsifiers

* Non-square `r=17, n=5`: exhaustive 289-pair digit bijection exact (`true`).
* Advisor readout obstruction: `p=103, r=17`, `K1` exact, paired rank 13,
  target unpaired coordinate raises rank to 14, `no_universal_linear_readout=true`.
* Shift-certificate synthetic control: valid recurrence/derivative accepted;
  mutated `L`, mutated `dL`, and a recurrence-valid rank mismatch (`s=2`, rank
  1) rejected.
* Lifted 6561-coordinate direct parity: exact on `p19,p37,p67,p313`; full probe
  exact on `p1087` and `p15` with equal lifted/direct 81x81 hashes and nnz.
* Production isolation: active legacy counters all zero on all six; legacy
  probes exact for `p19,p37,p67,p313,p1087` (`p15` probes skipped for runtime,
  zero active counters still recorded).
* Negative controls: ball omit-jet, direct81 omit-origin/corrupt-component/
  wrong-label/vmod-shift (small r), paired rank/readout obstruction, shift
  mutation controls all pass.

## Replay

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_frontier_compose_all.py --include-p15 \
  --out-json reports/s4-frontier-compose-all.json
```

`p15` main production (ball+direct81+Delta_n+paired+dechirped) took `267.2 s`
(peak RSS `422,440 KiB`); p19..p1087 main rows took `27.2 s`. Full 81x81
paired-direct probes are separate:

```bash
# p1087: lifted 0.301 s + direct 4.887 s = 5.188 s
... scripts/s4_frontier_compose_all.py --paired-direct-only \
  --curves larger_p1033_r1087 --chunk 200000 \
  --out-json /tmp/p1087_paired_direct.json

# p15: lifted 1.479 s + direct 876.564 s = 878.044 s, peak RSS 706,516 KiB observed
... scripts/s4_frontier_compose_all.py --paired-direct-only \
  --curves p16477_r16693 --chunk 200000 \
  --out-json /tmp/p15_paired_direct.json
```

Total recorded wall over the same-runner rows plus both separate full probes is
`1,177.650 s` (not a single-process wall). All six `formal-results.txt` lines and
the pinned upstream snapshot are untouched. No workflow ceremony or upstream
push.

Final post-edit smoke (after rank-certificate and `--chunk` edits):
`--quick --no-legacy-probe` replayed `p19/r13` and `p37/r31` in `6.892 s`
external wall (`284,152 KiB` peak RSS): both 21-key/H40, K `323/328`,
`t_hat=7/12`, Delta exact, paired direct exact, all active legacy counters zero,
and the new recurrence-valid rank-mismatch negative control rejected.
`--paired-direct-only --curves canonical_p19_r13 --chunk 200000` replayed the
full 81x81 probe in `0.433 s` external wall (`115,824 KiB` peak RSS), exact
equality with matching hash `0e0b434b...49df`.

Additional checks: `py_compile` passed for the composition and merged component
scripts; `pytest -q tests/test_box_residue.py` passed `5/5` in `9.26 s`;
`git diff --check` clean.
