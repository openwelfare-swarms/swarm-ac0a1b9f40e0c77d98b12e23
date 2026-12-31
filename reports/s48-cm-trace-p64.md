# s48-cm-trace-p64

**Status: exact CM/Frobenius trace data is computed for the p64 curve.**

```text
p = 9,223,372,037,854,778,803
r = 9,223,372,043,186,831,161
t = p + 1 - r = -5,332,052,357
4p = t² + 27·b²,  b = 559,851,363.
```

The three conjugate trace parameters are

```text
t,
(t + 9b)/2 = -146,695,045,
(t - 9b)/2 = -5,185,357,312.
```

Their signs give the six sextic-twist trace values.  This supplies the
exact CM character-sum data needed for the closed-form uniform-target
evaluation, while remaining distinct from evaluating the 405 tensor.

## Reproduction

```sh
python3 -B scripts/s48_cm_trace_p64.py \
  --json-out reports/s48-cm-trace-p64.json
```

Artifacts:

- `scripts/s48_cm_trace_p64.py`
- `reports/s48-cm-trace-p64.json`
