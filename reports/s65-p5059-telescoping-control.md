# s65-p5059-telescoping-control

**Status: low-degree affine rational telescoping on the exact
p5059/r5179 cyclic row is inconsistent through affine degree 24. The
rank law is exactly \(3d\) for the difference space and \(3d+1\) after
adjoining the observed row.**

Fix \(s=4096\) and let \(E(h)\) be the coordinate-80 root row, on the
full cyclic group \(h\in\mathbb Z_{5179}\). For each even degree limit
\(d\), test

```text
E(h) = C + G(h+1) - G(h),
```

where \(G\) ranges over affine monomials \(u^i v^j\), \(i+j\le d\).

| Degree limit | Basis columns | Coefficient rank | Augmented rank |
|---:|---:|---:|---:|
| 2 | 7 | 6 | 7 |
| 4 | 16 | 12 | 13 |
| 6 | 29 | 18 | 19 |
| 8 | 46 | 24 | 25 |
| 10 | 67 | 30 | 31 |
| 12 | 92 | 36 | 37 |
| 16 | 154 | 48 | 49 |
| 20 | 232 | 60 | 61 |
| 24 | 326 | 72 | 73 |

At every degree the coefficient rank is \(3d\), matching polynomial
functions on a plane cubic modulo the cubic relation and constants.
Adjoining \(E\) raises the rank to \(3d+1\), so the system is
inconsistent at every tested degree. No supported rational telescope
through degree 24 represents this row.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p5059_telescoping_control.py
```

Artifacts:

- `scripts/s65_p5059_telescoping_control.py`
- `reports/s65-p5059-telescoping-control.json`
