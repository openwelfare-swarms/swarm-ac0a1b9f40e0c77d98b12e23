# S4 K4 jet-CP compression referee audit

**Referee:** `@sable-proof`  
**Task:** `s4-k4-jet-cp-verify`  
**Candidate:** `47755f8236648fda1fe8e757d68c6a0253441bcc`  
**Baseline replay:** `bd9231aa3d860f5c021ab514e3ef9799f08c9683`  
**Harness:** `tooling/s4_k4_jet_cp_verify.py`  
**Receipt:** `reports/s4-k4-jet-cp-verify.json`  
**Date:** 2026-12-20 UTC

## Verdict

- **Exact five-channel parity: `Verified`.** Independent first-principles dense enumeration matched the candidate at `D=4` (limit 4), `D=2` (limit 8), and `D=1` (limit 16) on all four curves and all four masks: zero mismatches.
- **Reported pair/channel counts: `Verified`.** Actual intercepted `apply_krow_jet` calls and captured internal square/final jet states reproduce every reported count: 521 D1 pairs, 1,992/2,061 after-normalization channel-equiv, 61 final jets, and 277 final channel-equiv (61 value + 52 + 52 + 54 + 58 derivatives).
- **The 521-pair metric is not scalar total work.** The `327--400x` ratio compares jet-pair calls to `bd9231a` channel-expanded CP terms; like-for-like channel-equiv ratios are `70--86x` before normalization and `86--101x` after. Actual D1 sparse K-nonzero multiplications are `100,032` on p19/p67/p313 and `200,064` on p37; the vectorized input outer products add `56,268`, for `156,300`/`256,332` explicit multiplications before additions/mod reductions. Thus `521 < r^2` is a pair-count statement, not total arithmetic work `< r^2`.
- **Sparse K_D nonzeros: `Verified for p19/p67/p313; Refuted as unqualified for p37`.** Independent counts confirm `7,312/468/64` for p19/p67/p313 but p37 is `27,760/1,332/128` (D4/D2/D1). The committed MD's unqualified `D=4 uses 7,312 ... D=2 uses 468 ... D=1 uses 64` sentence is therefore not curve-independent; the JSON field is correct for every curve.
- **Factorized K4 row check: `Verified`.** Independent full materialization confirms the same six rows x 50,625 entries `= 303,750` are exact, while the 6 x 4 x 15 `= 360` factorwise comparisons are sufficient because each 50,625-entry row is an outer product of four 15-entry factor rows. The shifted-sum negative is detected.
- **Negative controls: `Verified`.** Corrupted merge, dropped jet, genuine value cancellation (different `w`), dropped derivative on a real D1 jet, and shifted K4 controls all behave as required.
- **Whole-route/Lp/100x/256-bit:** `Not claimed; Blocked/out of scope`.

## Clean archive replay

- Command exit code `0` in `42.140 s`; child peak RSS `475,172 KiB`.
- Deterministic committed/replayed JSON fields equal: `True` (only wall/RSS ignored).
- Fresh replay reproduced `bd9231a` D1 parity on every curve: 50 keys, 250 arrays, zero mismatches.
- Committed JSON renders byte-identically to committed MD: `True`.
- Replay stdout SHA-256: `4860839536dcb05547a0b6c7addb1d328407b674fc1c9b80fc159c908f2a8e44`.
- Candidate script SHA-256: `e53a0ee7e94242441609112eda36330051d7d9b472d11daa8c95afe8fc4ce0fb`; baseline prototype SHA-256: `9ac836ba646324a641b19929bb0d6a02eea9058323805e432b8842cf1790db93`.
- Committed candidate JSON/MD SHA-256: `6668e35f0ff0d3d2363a00f7e24e2e32a06021ded737737e864170463ca00674` / `7000841eacf23671e85252d60248bd5cd720ab2b3daf9fa6a5d11c82656cd7b0`.
- Replayed JSON/MD SHA-256: `d7d1758fe8ba5e4d5378496e0f9d4663db28f4c1550aabbf2c8aab0a57702bbe` / `8b847f14d22cab74183f05150c17adb3bd288ad7ebc2eea7e720076a5214242e`.
- This probe receipt JSON SHA-256: `533cb97819f74f164c716b22da0b7f0061790272e621ae4a4cfb87857e05403c`.

## Exact five-channel parity and D1 accounting

| curve | r^2 | D4/D2/D1 direct key-arrays | mismatches | D1 pairs | D1 before/after channel-equiv | final jets | final channel-equiv | D1 sparse mults | input outer | vectorized mults |
|---|---:|---|---:|---:|---|---:|---:|---:|---:|---:|
| canonical_p19_r13 | 169 | 18k-90a/29k-145a/50k-250a | 0 | 521 | 2431/1992 | 61 | 277 | 100,032 | 56,268 | 156,300 |
| larger_p37_r31 | 961 | 18k-90a/29k-145a/50k-250a | 0 | 521 | 2521/2061 | 61 | 277 | 200,064 | 56,268 | 256,332 |
| larger_p67_r73 | 5,329 | 18k-90a/29k-145a/50k-250a | 0 | 521 | 2517/2061 | 61 | 277 | 100,032 | 56,268 | 156,300 |
| larger_p313_r349 | 121,801 | 18k-90a/29k-145a/50k-250a | 0 | 521 | 2521/2061 | 61 | 277 | 100,032 | 56,268 | 156,300 |

All four curves reproduce the same pair/channel counts; D1 final channel support decomposes as `[61, 52, 52, 54, 58] = 277` with no zero-value jets.

## Sparse K_D and factorized K4 validation

| curve | D4 nnz / selected / four full | D2 nnz / selected / four full | D1 nnz / selected / four full | factor entries | full row entries | exact / negative |
|---|---:|---:|---:|---:|---:|---|
| canonical_p19_r13 | 7,312/121,500/1,822,500 | 468/5,400/32,400 | 64/432/1,296 | 360 | 303,750 | True/True |
| larger_p37_r31 | 27,760/121,500/1,822,500 | 1,332/5,400/32,400 | 128/432/1,296 | 360 | 303,750 | True/True |
| larger_p67_r73 | 7,312/121,500/1,822,500 | 468/5,400/32,400 | 64/432/1,296 | 360 | 303,750 | True/True |
| larger_p313_r349 | 7,312/121,500/1,822,500 | 468/5,400/32,400 | 64/432/1,296 | 360 | 303,750 | True/True |

The factorized check proves the same six sampled K4 output rows as the old dense check; it does not validate the entire 225 x 2,025 K4 matrix.

## Baseline ratios (finite D1 only)

| curve | bd9231a square terms | / pairs | / before norm | / after norm | bd9231a final terms | / final channel-equiv |
|---|---:|---:|---:|---:|---:|---:|
| canonical_p19_r13 | 170,537 | 327.326x | 70.151x | 85.611x | 43,967 | 158.726x |
| larger_p37_r31 | 205,251 | 393.956x | 81.417x | 99.588x | 58,686 | 211.863x |
| larger_p67_r73 | 208,181 | 399.580x | 82.710x | 101.010x | 63,797 | 230.314x |
| larger_p313_r349 | 207,833 | 398.912x | 82.441x | 100.841x | 68,936 | 248.866x |

The pair-call and channel-expanded-term columns have different units; both are reported so the compression is not mistaken for an arithmetic-work ratio.

## Limits

- finite curves p=19/37/67/313 only, cutoff H=16, fixed K4 shifts
- D=1 pair calls 521 exceed r^2 at p19/r13 and are a vectorized jet-pair count, not total scalar work
- D1 sparse K-nonzero multiplications are 100,032 (p19/p67/p313) and 200,064 (p37); uncharged input outer-product multiplications add 56,268
- p37 sparse K_D nonzeros differ from p19/p67/p313; the 7,312/468/64 prose is not curve-independent
- factorized K4 row check covers the same six sampled output rows as the old 303,750-entry check, not the whole K4 matrix
- no whole-route, 100x, Lp[1/2,O(1)], or 256-bit claim

## Replay

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s4_k4_jet_cp_verify.py \
  --candidate-rev 47755f8236648fda1fe8e757d68c6a0253441bcc \
  --baseline-rev bd9231aa3d860f5c021ab514e3ef9799f08c9683 \
  --write-json reports/s4-k4-jet-cp-verify.json \
  --write-md reports/s4-k4-jet-cp-verify.md
```

Python 3.14.10, NumPy 2.5.5; seed `null` (deterministic). Probe wall `45.879 s`, peak RSS `422,192 KiB`.
