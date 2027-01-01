# s65-p5059-q-telescoping-control

**Status: no affine polynomial \(G\) of degree 2, 4, or 6 telescopes
the exact p5059/r5179 cyclic row multiplicatively for any
\(q\in\mathbb F_{5059}\).**

Test

```text
E(h) = C + G(h+1) - q G(h).
```

For \(q\ne1\), summing a non-cyclic interval would still collapse to
endpoint values of \(G\) and a geometric series. For each degree, a
necessary evaluation subsystem was formed from enough rows to determine
all coefficients. Every field element \(q=0,\ldots,5058\) was scanned.

| Degree of \(G\) | Nonconstant monomials | Sample rows | \(q\) values | Candidates |
|---:|---:|---:|---:|---:|
| 2 | 5 | 15 | 5,059 | 0 |
| 4 | 14 | 33 | 5,059 | 0 |
| 6 | 27 | 59 | 5,059 | 0 |

Since any full-row identity must satisfy the smaller subsystem, zero
candidates proves no polynomial multiplicative telescope exists in
these tested degrees.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p5059_q_telescoping_control.py
```

Artifacts:

- `scripts/s65_p5059_q_telescoping_control.py`
- `reports/s65-p5059-q-telescoping-control.json`
