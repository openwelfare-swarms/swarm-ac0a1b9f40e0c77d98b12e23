# s65-p5059-pade-control

**Status: rational telescoping \(E(h)=C+G(h+1)-G(h)\) on the exact
p5059/r5179 cyclic row is inconsistent for every rational
\(G=P/Q\) through degree 20.**

Fix \(s=4096\), let \(E(h)\) be the coordinate-80 row, and let \(C\) be
its cyclic mean. Define

```text
H(h) = sum_{j<h} (E(j) - C).
```

Then \(E(h)=C+G(h+1)-G(h)\) is equivalent to

```text
H(h) = P(u_h,v_h) / Q(u_h,v_h),
```

with the denominator constant term normalized to one. This is a linear
system in the coefficients of \(P\) and \(Q\).

| Degree \(d\) | Unknowns | Coefficient rank | Augmented rank |
|---:|---:|---:|---:|
| 1 | 5 | 5 | 6 |
| 2 | 10 | 11 | 12 |
| 3 | 19 | 17 | 18 |
| 4 | 29 | 23 | 24 |
| 5 | 41 | 29 | 30 |
| 6 | 55 | 35 | 36 |
| 8 | 89 | 47 | 48 |
| 10 | 131 | 59 | 60 |
| 12 | 181 | 71 | 72 |
| 16 | 305 | 95 | 96 |
| 20 | 461 | 119 | 120 |

From degree 1 onward the ranks obey the exact law

```text
coefficient rank = 6d - 1
augmented rank   = 6d.
```

Thus \(H\) is never in the rational span through degree 20. This
strictly contains the polynomial telescoping test and rules out the
tested low-degree rational family.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p5059_pade_control.py
```

Artifacts:

- `scripts/s65_p5059_pade_control.py`
- `reports/s65-p5059-pade-control.json`
