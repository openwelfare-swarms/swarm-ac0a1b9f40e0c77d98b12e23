#!/usr/bin/env python3
"""Clean-process public-input scalar verifier for s69.

Receives only public curve data and a candidate scalar; checks [t]P = Q and
the scalar range.  No solver imports, no hidden state.
"""
from __future__ import annotations

import json
import sys


def ec_add(p, A, X, Y):
    if X is None:
        return Y
    if Y is None:
        return X
    x, y = X
    u, v = Y
    if x == u:
        if (y + v) % p == 0:
            return None
        m = (3 * x * x + A) * pow(2 * y, -1, p) % p
    else:
        m = (v - y) * pow(u - x, -1, p) % p
    z = (m * m - x - u) % p
    return z, (m * (x - z) - y) % p


def ec_mul(p, A, k, T):
    out = None
    q = T
    while k:
        if k & 1:
            out = ec_add(p, A, out, q)
        q = ec_add(p, A, q, q)
        k >>= 1
    return out


def on_curve(p, A, B, T):
    if T is None:
        return True
    return (T[1] * T[1] - (T[0] ** 3 + A * T[0] + B)) % p == 0


def main():
    d = json.loads(sys.argv[1])
    p = int(d["p"])
    A = int(d["A"])
    B = int(d["B"])
    P = (int(d["P"][0]), int(d["P"][1]))
    Q = (int(d["Q"][0]), int(d["Q"][1]))
    t = int(d["t"])
    lo, hi = int(d["range"][0]), int(d["range"][1])
    T = ec_mul(p, A, t, P)
    out = {
        "t": str(t),
        "range_ok": bool(lo <= t < hi),
        "P_on_curve": bool(on_curve(p, A, B, P)),
        "Q_on_curve": bool(on_curve(p, A, B, Q)),
        "tP_equals_Q": bool(T == Q),
        "ok": bool(lo <= t < hi and on_curve(p, A, B, P)
                   and on_curve(p, A, B, Q) and T == Q),
    }
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
