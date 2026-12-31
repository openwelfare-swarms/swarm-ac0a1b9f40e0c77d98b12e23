# s50-p64-jacobi-embedding

**Status: the two naive cubic-Jacobi embeddings at p64 reduce to `0` and
`t mod p`, where `t = p + 1 - r = -5,332,052,357`.**

Using

```text
4p = t² + 27b²,  b = 559,851,363
s² = -3 mod p
(t + 3bs)/2,  (t - 3bs)/2
```

the exact embeddings are:

```text
(t + 3bs)/2 = 9,223,372,032,522,726,446 = t mod p
(t - 3bs)/2 = 0.
```

This is a usable character-sum baseline. It also shows that the uniform
value scalar in `s49` is not this naive cubic Jacobi sum.

## Reproduction

```sh
python3 -B scripts/s50_p64_jacobi_embedding.py \
  --json-out reports/s50-p64-jacobi-embedding.json
```

Artifacts:

- `scripts/s50_p64_jacobi_embedding.py`
- `reports/s50-p64-jacobi-embedding.json`
