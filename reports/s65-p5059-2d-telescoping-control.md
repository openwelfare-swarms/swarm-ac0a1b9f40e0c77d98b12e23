# s65-p5059-2d-telescoping-control

**Status: a discrete two-dimensional telescoping identity
\(E(s,h)=C+\Delta_sG+\Delta_hH\) is inconsistent on the exact
p5059/r5179 control for affine total degrees 1, 2, and 3.**

Such an identity would reduce a root-box sum from area to boundary
work. The potentials \(G,H\) were allowed to be arbitrary polynomials of
total degree at most \(d\) in the four affine curve coordinates of
\(F(s)\) and \(F(h)\).

Using a fixed necessary subsystem (sample seed 1):

| Degree \(d\) | Monomials per potential | Sample rows | Coefficient rank | Augmented rank |
|---:|---:|---:|---:|---:|
| 1 | 5 | 51 | 5 | 6 |
| 2 | 15 | 71 | 19 | 20 |
| 3 | 35 | 111 | 49 | 50 |

The augmented rank is larger by one at every degree, so every sampled
system is inconsistent. Any full-plane identity would satisfy these
rows; hence no supported two-dimensional polynomial telescope exists
through degree 3.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p5059_2d_telescoping_control.py
```

Artifacts:

- `scripts/s65_p5059_2d_telescoping_control.py`
- `reports/s65-p5059-2d-telescoping-control.json`
