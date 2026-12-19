# S3 non-generic structure attack (`s3-nongeneric-structure-attack`)

- **Status:** `Verified` exact j=0 CM endomorphism relation on all four fixtures; **constant `√3` speedup only**, no sub-`√r` exact algebraic index formula found; no `100x`/`256-bit` claim.
- **Probe:** `prototypes/nongeneric_structure_probe.py`; receipt `reports/s3-nongeneric-structure-attack.json`.

## Algebraic facts tested

All fixtures have `A=0` (`j=0`, CM by `Z[ω]`, `ω^3=1 mod p`). The known
endomorphism

```
φ(x,y) = (ω x, y)
```

satisfies `φ(P)=[λ]P` and `φ(Q)=[λ]Q`, where `λ^2+λ+1=0 mod r` is recovered
by one modular square root. Both relations are independent of the secret
`t`; across 9 sampled fresh `t` values per curve, `p,r,trace,ω,λ` are unchanged
while `Q` changes. Thus `φ(Q)=λQ` adds no equation distinguishing `t`.

## Curves tested (canonical + 3 larger)

| curve | p bits | r bits | λ mod r | φ(P)=λP | φ(Q)=λQ | MOV embedding degree (≤200k search) |
|---|---:|---:|---:|---|---|---:|
| p19/r13 | 5 | 4 | 3 | true | true | 12 |
| p97/r13 | 7 | 4 | 9 | true | true | 12 |
| p33211/r33349 | 16 | 16 | 1197 | true | true | 8337 |
| p64/r64 | 64 | 64 | 9171119278720122049 | true | true | none |

Negative controls: changing `ω` by +1 breaks the endomorphism; using
`λ+1` fails `φ(P)=λP`. Both negative controls fail as required.

## Obstruction and cost

- Using three CM automorphism orbits in Pollard-rho reduces expected group
  operations from `√r` to `√r/√3` — a constant `1.732×` improvement, not
  sub-`√r`.
- `p,r,trace,ω,λ` are public and t-independent. Any nonconstant plane index
  remains an affine injective map of `t` (`v_i=av_i+bv_i t`), so recovering it
  is equivalent to `Q=[t]P`; the generic-group `Ω(√r)` barrier remains.
- For the 16-bit and 64-bit fixtures, the searched embedding degree is large
  (8337 and >200000), so the small-`k` MOV route is unavailable. For the
  canonical 5-bit fixtures, `k=12` is small but this is finite-instance only
  and not a general 256-bit route.
- No sub-`√r` exact algebraic index formula is demonstrated; no 100x or
  256-bit implications are claimed.

## Receipt

`peak_rss=81,668 KiB`, wall `0.054 s`; receipt SHA-256
`c917e5fdd28c0492c05db0a58bab39f8ca907d7fb1ac82db12071b2c014a8ce3`.

## Reproduce

```bash
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/nongeneric_structure_probe.py
```
