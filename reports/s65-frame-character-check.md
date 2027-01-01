# s65-frame-character-check

**Status: the value and tangent character actions used by the 19-orbit
complete-period reduction execute exactly on the p64 K/seed pair.**

The ordered first-variation law consists of half-sum and half-difference
identities.  For the sum-output tangent,

```text
dF(a+b) tensor F(a-b)
  = (K(dV(a),V(b)) + K(V(a),dV(b))) / 2.
```

Using this law, a value+tangent Lucas ladder was executed over the p64
field.  For four independent indices, eight identity checks pass:

- `F(omega*x) = diag(1,rho,1) F(x)`;
- `dF(omega*x) = diag(rho^-1,1,rho^-1) dF(x)`;
- `F(-x) = diag(-1,-1,1) F(x)`;
- `dF(-x) = diag(1,1,-1) dF(x)`.

Here `rho=2041472731235713554` and `omega` is the index-field primitive
cube root.  Failures: 0.

Charging the corrected half-sum recurrence gives:

```text
per bit:   42 features + 5*40 K slices + 6 extraction = 248 gates
per frame: 64 * 248 = 15,872 gates
```

This updates compact-WHT frame capacity from 27,849 to **28,635**
independently evaluated value+tangent frame points.  Four-row block cost
drops to 4,063.25 gates/frame and covers all 90,113 norm-slice rows with
**88,344,885 gates** left.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_frame_character_check.py
```
