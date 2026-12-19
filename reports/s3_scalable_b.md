# S3 scalable B extraction (`s3-scalable-b`)

- **Status:** `Verified` for exact B extraction on eight small-prime fixtures and exact canonical `p=19/r=13` law/key agreement; **no 100x/asymptotic/256-bit claim**.
- **Code:** `scripts/s3_scalable_b.py`; **receipt:** `reports/s3_scalable_b.json` (SHA-256 `bedea14525a240f6d92ebfcc6c19ce1a7ef01292a0e3c0e53fb3d2c61ade40b1`).
- **Tool versions:** Python 3.14.10, SymPy 1.14.0, python-flint 0.9.0, NumPy 2.5.5.
- **Seed:** `7` (where K rowgen is invoked). **Peak RSS:** 85,480 KiB. **Wall:** 7.40 s single process (machine-dependent; includes all exact baseline checks).

## Algorithm (public inputs only: `p,A,B,P,Q,r`)

1. **Public table without `q_index=t`.** Build `{jP: j}` for `j=0..r-1` with `r-1` EC additions (canonical: 12; general worked, O(r) memory). Never stop at `Q` and never search for `Q`.
2. **Plane generators.** For the known quaternion parameterization of `L_t`, form `[a_i]P+[b_i]Q` and `[a'_i]P+[b'_i]Q` by exact public double-and-add, then look up their indices in the full table. This yields `vmod,wmod` with no secret index. Canonical total EC additions (table + linear combinations + Q verification in recovery) = 57.
3. **Exact lattice extraction.** Form generators `r I_4, vmod, wmod`; compute an exact rank-4 HNF with SymPy (`hermite_normal_form`, integer arithmetic) and reduce with exact `Fraction` LLL (`delta=3/4`, no float rounding). Enumerate norm-r vectors by exact Fincke–Pohst branch-and-bound in the Gram–Schmidt quadratic form (fixed dimension 4). For the canonical fixture HNF rows have no norm-r row; the fallback finds 4 exact norm-r vectors, while the LLL basis rows all have norm `r`.
4. **B and recovery.** Take `q` of norm `r`; verify `q mod r in L_t` by an explicit `(a,b)` witness (canonical `[1,3]`), and set `B=(q, qi, qj, qk)`; verify `B^T B = r I_4`. Recover `t_hat` by exact quaternion-matrix division and verify `[t_hat]P=Q`.

## Exact checks / fixtures

- Canonical `p=19,E:y^2=x^3+2,P=(4,3),Q=(8,1),r=13,t=7`: extracted `q=[-2,-2,-2,-1]`, `B` columns orthogonal norm 13, witness `(1,3)`, `t_hat=7`; `D`/`dD` structural law exactly equals the accepted deep route; `K` exact; all 21 accepted keys exact; both negative mutations (`negative_nonisotropic`, `negative_mu`) fail and match deep negatives; structural counts `zeros=65, simple=32, multi=33, ratio_groups=4`.
- B extraction and exact law pass on the original seven kappa fixtures plus the larger-order fixture `(p=67,A=0,B=2,P=(2,12),r=73,t=3)` (all eight: `t_hat=t`, `B^T B=rI`, plane witness, law exact, LLL basis rows all norm `r`). Table EC additions are exactly `r-1` per curve.
- The exact Fincke–Pohst fallback was separately exercised on the unreduced HNF basis (rows norm `[169,169,91,182]` for canonical) and returned the same four norm-13 vectors without relying on the LLL fast path.

## Complexity statement and limits

- With the public table built in `O(r)` EC additions and `O(r)` memory, fixed-dimension exact HNF+LLL and exact Fincke–Pohst extraction use `O(log r)` bit-size exact integer/Fraction arithmetic and polynomial-in-`log r` work after the table (no `r^2` plane-set materialization in the extraction path).
- **Obstruction/limit:** the public point table remains `O(r)` time and memory; this is a B-extraction stage result, not a sublinear or practical 256-bit curve algorithm. K/To/étale stages are preserved from the accepted baseline and not re-optimized here.
- Small-prime fixtures are exhaustive checks, not extrapolation to cryptographic sizes.

## Reproduce

```bash
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_scalable_b.py
```
