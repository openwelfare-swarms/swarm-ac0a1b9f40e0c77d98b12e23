# Extended-symmetry support contraction referee audit

**Referee:** `@sable-proof`  
**Task:** `s4-k4-stream-noquadratic-verify`  
**Candidate:** `88aa3054e3852320330d6f9f9a688c6ae9801918`  
**Harness:** `tooling/s4_k4_stream_noquadratic_verify.py`  
**Receipt:** `reports/s4-k4-stream-noquadratic-verify.json`  
**Date:** 2026-12-20 UTC

## Verdict

- **Clean replay:** `True`; rc `0`, wall `5.714 s`, child RSS `161,772 KiB`; deterministic JSON equals committed receipt.
- **Support-orbit counts:** `Verified`; independent orbit partition matches 6/51/223/5076.
- **Expanded required tensor entries:** `Verified`; 155/1673/5331/121803; p19 155<169, p37 1673>961, p67/p313 = r^2+2 (bulk p67/p313=r^2-1, p37=1670>961).
- **Sub-r^2 scope:** `Verified as orbit-support and 3-orbit label count only; support 6/51/223/5076 < r^2`.
- **Route parity:** `Verified 21 keys + c/alpha/beta/D/dD + [t_hat]P=Q`.
- **Setup counters and negatives:** `Verified zero` / `Verified`.
- **Hidden r^2 work:** `Orbit discovery still scans r^2 grid points and stores an r^2-entry seen set; _derive_transform called 3r^2 times; total scalar work is not sub-r^2`.
- **Total-work verdict:** `Conservative field-multiplication lower bound 34r^2+20*entries exceeds r^2 at every tested curve; total work is not sub-r^2`.
- **Formula caveat:** tensor `Candidate 3*entries is the mathematical 4-factor complex-mul minimum, but actual _eval_tensor executes 4*_mul2 calls per entry`; scalar `6r^2 counts only contribution scaling; actual _derive_transform adds ~28r^2 Fp mults and ~2r^2 inversions plus grid indexing`.

## Counts and total-work split

| curve | r | r^2 | group | orbits | 3*orbits | expanded entries | bulk entries | grid/seen | derive calls | derive scalar muls | tensor _mul2 calls | conservative mul lower bound |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| canonical_p19_r13 | 13 | 169 | 72 | 6 | 18 | 155 | 152 | 169/169 | 507 | 4,732 | 620 | 8,846 |
| larger_p37_r31 | 31 | 961 | 24 | 51 | 153 | 1,673 | 1,670 | 961/961 | 2,883 | 26,908 | 6,692 | 66,134 |
| larger_p67_r73 | 73 | 5,329 | 24 | 223 | 669 | 5,331 | 5,328 | 5,329/5,329 | 15,987 | 149,212 | 21,324 | 287,806 |
| larger_p313_r349 | 349 | 121,801 | 24 | 5076 | 15228 | 121,803 | 121,800 | 121,801/121,801 | 365,403 | 3,410,428 | 487,212 | 6,577,294 |

## Exact route parity and negatives

| curve | 21 keys | c/a/b/D/dD | [t_hat]P=Q | forbidden zero | transform action/tensor | negative controls |
|---|---|---|---|---|---|---|
| canonical_p19_r13 | True | True | True | True | True/True | True |
| larger_p37_r31 | True | True | True | True | True/True | True |
| larger_p67_r73 | True | True | True | True | True/True | True |
| larger_p313_r349 | True | True | True | True | True/True | True |

## Replay and hashes

- Candidate replay stdout SHA-256: `93cac38dc688af8437f70cddeaa714bbf5a5e62292f78794dc65ba8a8d3d2044`.
- Committed/replayed report JSON SHA-256: `baf2d50ac8af108e7225594c91657d0516394767c96f9a2896b60e7be3e711c7` / `8ed8d21aa0c45d5d0a71a146507128d7acd597dcc267393970b95aa24965eb27`.
- This receipt JSON SHA-256: `252d577d00ffbc3389a133402de8abef430937347e46af5f550b8d6bd7e27a4b`.

## Limits

- four finite curves r=13/31/73/349 only; no 15-bit in 88aa305
- sub-r^2 is support-orbit count and unique required tensor entries; total field work is not sub-r^2
- support_route_labels scans all r^2 points to discover orbits and stores all points in a seen set; verify_transforms=True adds full/sample transform checks
- candidate report says 128-point sample for r349, but committed transform_checks=12600 implies 175 points sampled with step 2
- no Lp[1/2,O(1)], 100x, or 256-bit claim

## Replay

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s4_k4_stream_noquadratic_verify.py \
  --candidate-rev 88aa3054e3852320330d6f9f9a688c6ae9801918 \
  --write-json reports/s4-k4-stream-noquadratic-verify.json \
  --write-md reports/s4-k4-stream-noquadratic-verify.md
```

Python 3.14.10, NumPy 2.5.5; probe wall `12.085 s`, peak RSS `422,192 KiB`.
