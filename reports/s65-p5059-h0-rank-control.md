# s65-p5059-h0-rank-control

**Status: on the exact signed-K control \(p=5059,r=5179\), the exposed
\(H_0\) block is full rank in every one of the 81 output coordinates and
its Walsh transform is dense.**

The control has base-64 digits

```text
r = 5179 = [59, 16, 1]_64.
```

Its \(q=1\) compact root begins at 4,096 and has length
\(16\cdot64=1,024\). Therefore \(H_0\) is a genuine \(16\times16\) array
of 81-dimensional output vectors, and each cell sums a full \(64\times64\)
lower box. The total executed support is

```text
16 * 16 cells * 64 * 64 points = 1,048,576 points.
```

The signed K tensor, frame recurrence, four normalized forms, and K law
were checked before forming \(H_0\).

## Rank result

For the 81 value coordinates:

```text
coordinate rank histogram   {16: 81}
row unfolding rank          16
column unfolding rank       16
coordinate unfolding rank   81
tensor mode ranks           (16, 16, 81)
```

Thus every output coordinate, and the combined row space of all 81
coordinates, has the maximum possible rank 16. The third unfolding also
has the maximum possible rank 81, so the four-form output coordinates
themselves do not collapse linearly.

For coordinate 80, the two-dimensional Walsh transform over the leading
digits was also full:

```text
Walsh entries               256
nonzero entries             256
Walsh rank                   16
```

Consequently, the exposed \(H_0\) tensor has no single-mode linear
compression in either leading-digit mode or in its 81-coordinate mode,
and its character transform is dense. Compression must occur before
exposing the block or must be nonlinear.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p5059_h0_rank_control.py
```

Artifacts:

- `scripts/s65_p5059_h0_rank_control.py`
- `reports/s65-p5059-h0-rank-control.json`
