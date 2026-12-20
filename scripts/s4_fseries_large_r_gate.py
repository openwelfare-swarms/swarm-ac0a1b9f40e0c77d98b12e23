#!/usr/bin/env python3
"""Larger-r Fseries / tensor-doubling support gate (s4-fseries-large-r-gate).

This focused independent gate has three exact checks:

1. Section 4.2 terminal nonnegative-ball counts from the exact W_j ladder,
   including the first r where the *unrestricted* nonnegative cone count is
   strictly below r^2.
2. The actual Section-4 plane-box support from ``plane_interval_weights``
   (the 0e2c3f7 recursion, using the local exact ``box_residue`` module),
   showing that its support is still r^2 even where W_l < r.
3. The m=2 Fdouble vector table support from ``check_formal.py``'s pinned
   formal theta machinery, compared against direct lattice enumeration at
   every mask and level, for canonical p=19/r=13 and larger p=313/r=349.

The 4db063b route parity for 935cdb6 is verified by a separate fresh-archive
replay recorded in reports/s4-fseries-large-r-gate.json; it is not the
contracted 81-coordinate plane-sum Fseries algorithm.  No Lp/100x/256-bit
claim is made.
"""
from __future__ import annotations

import hashlib
import json
import resource
import sys
import time
from itertools import product
from math import isqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "src"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
]

import box_residue as br
import check_formal as cf


def terminal_support(r: int, p: int) -> dict:
    """Exact Section 4.2 unrestricted nonnegative terminal count vs r^2."""
    B = r
    l = br.default_steps(B)
    W = [2 * B]
    for _ in range(l):
        W.append(br._next_W(W[-1]))
    W_l = W[-1]
    R = isqrt(2 * W_l * W_l)
    cnt = sum(isqrt(2 * W_l * W_l - x * x) + 1 for x in range(R + 1))
    restricted_box = sum(
        1 for x in range(r) for y in range(r) if x * x + y * y <= 2 * W_l * W_l
    )
    return {
        "r": r,
        "p": p,
        "l": l,
        "W_seq": W,
        "W_l": W_l,
        "terminal_nonnegative_points": cnt,
        "restricted_box_points": restricted_box,
        "r_squared": r * r,
        "terminal_smaller_than_r2": cnt < r * r,
        "r2_over_terminal": (r * r) / cnt,
        "restricted_box_smaller_than_r2": restricted_box < r * r,
    }


def plane_box_support(r: int, p: int, mode: str = "standard") -> dict:
    """Exact Section-4 plane-box residue support for [0,r)^2."""
    d = 2
    B = r
    W0 = 2 * B
    l = br.default_steps(B)
    W_seq = [W0]
    for _ in range(l):
        W_seq.append(br._next_W(W_seq[-1]))
    memo: dict = {}
    rc: dict = {}
    R = isqrt(d * B * B)
    weights: dict[tuple[int, int], int] = {}
    ball_points = 0
    ind_calls = 0
    for x0 in range(-R, R + 1):
        for x1 in range(-R, R + 1):
            if x0 * x0 + x1 * x1 > d * B * B:
                continue
            ball_points += 1
            for a0, a1 in product((0, r), repeat=2):
                sign = -1 if ((a0 == r) ^ (a1 == r)) else 1
                y = (x0 - a0, x1 - a1)
                ind = br.expand_indicator(y, p, W_seq, mode, 0, memo, rc)
                ind_calls += 1
                if ind:
                    key = (x0 % r, x1 % r)
                    weights[key] = weights.get(key, 0) + sign * ind
    support = {k: v % p for k, v in weights.items() if v % p}
    return {
        "r": r,
        "p": p,
        "l": l,
        "W_seq": W_seq,
        "W_l": W_seq[-1],
        "support_nnz": len(support),
        "r_squared": r * r,
        "support_strictly_less_than_r2": len(support) < r * r,
        "ball_points": ball_points,
        "indicator_calls": ind_calls,
        "memo_states": len(memo),
        "sum_weights_mod_p": sum(support.values()) % p,
        "expected_sum_mod_p": (r * r) % p,
    }


def fdouble_support(curve, W, phase, n, shifts, cutoff) -> dict:
    """Exact m=2 Fdouble vector-table support and parity vs direct enumeration."""
    p, a, b, P, r = curve
    C, dC = cf.frames(p, a, b, P, r)
    K = cf.get_tensor(C, p)
    inv2r = cf.inverse(2, r)
    inv2p = cf.inverse(2, p)
    m = len(W)
    masks = list(product((0, 1), repeat=m))
    mu = {h: sum(v * w for v, w in zip(h, W)) for h in masks}
    seen = 0
    cancelled = 0

    def raw(u, D):
        j = sum(x * y for x, y in zip(n, u)) * inv2r % r
        h = sum(x * y for x, y in zip(shifts, u)) * inv2p % p
        return cf.monomials(C[j], dC[j] * h % p, D, p)

    def direct(mask, D, limit):
        tab = {}
        bounds = [cf.isqrt((mu[mask] + limit) // w) for w in W]
        ranges = [
            [x for x in range(-B0, B0 + 1) if x % 2 == hh]
            for B0, hh in zip(bounds, mask)
        ]
        for u in product(*ranges):
            i = sum(w * x * x for x, w in zip(u, W)) - mu[mask]
            if i > limit:
                continue
            q = (
                (u[0] + 2 * u[1]) ** 2 + (u[-1] - u[0]) ** 2
                if len(u) > 1
                else (2 * u[0]) ** 2
            )
            key = (i, sum(u))
            tab[key] = (tab.get(key, 0) + raw(u, D) * pow(phase, q * D, p)) % p
        return {k: v for k, v in tab.items() if v.any()}

    def square_root(mask, D, limit, square):
        X = direct(mask, D, 0)
        top = sum(mask)
        A0 = X[0, top]
        pivot = next(i for i, c in enumerate(A0[0]) if c)
        inv = cf.inverse(A0[0, pivot], p)
        inv2 = inv * inv2p % p

        def reduce_value(V):
            y0 = V[0, pivot, pivot] * inv2 % p
            w0 = (V[0, pivot] - A0[0] * y0) * inv % p
            dv = (V[1] - np.outer(A0[1], w0) - np.outer(w0, A0[1])) % p
            y1 = dv[pivot, pivot] * inv2 % p
            w1 = (dv[pivot] - A0[0] * y1) * inv % p
            out = np.array([w0, w1])
            assert np.array_equal(
                (cf.termwise(A0, out) + cf.termwise(out, A0)) % p, V % p
            )
            return out

        for k in range(1, limit + 1):
            row = {j: v.copy() for (i, j), v in square.items() if i == k}

            def subtract(j, M):
                v = (row.get(j, 0) - M) % p
                if v.any():
                    row[j] = v
                else:
                    row.pop(j, None)

            for (i, j), u in X.items():
                for (l, h), v in X.items():
                    if i + l == k:
                        subtract(j + h, cf.termwise(u, v))
            while row:
                h = max(row)
                Y = reduce_value(row[h])
                for (i, j), U in X.items():
                    if i == 0:
                        subtract(h - top + j, cf.termwise(U, Y) + cf.termwise(Y, U))
                X[k, h - top] = Y
                assert not row or max(row) < h
        return X

    def build(D, limit):
        nonlocal seen, cancelled
        if limit < 4:
            return {h: direct(h, D, 0) for h in masks}
        high = build(2 * D, limit // 2)
        tensor = K(D)
        out = {}
        for mask in masks:
            square = {}
            for c in masks:
                a_mask = tuple(s ^ t for s, t in zip(c, mask))
                sh = 2 * (mu[c] + mu[a_mask] - mu[mask])
                if sh > limit:
                    continue
                for (i, j), U in high[a_mask].items():
                    for (l, h), V in high[c].items():
                        kk = sh + 2 * (i + l)
                        if kk > limit:
                            continue
                        M = cf.termwise(U, V).reshape(2, -1) @ tensor.T % p
                        M = M.reshape(2, len(cf.labels(D)), -1)
                        key = (kk, 2 * j)
                        square[key] = (square.get(key, 0) + M) % p
            tab = square_root(mask, D, limit, square)
            exp = direct(mask, D, limit)
            assert set(tab) == set(exp), (mask, D, len(tab), len(exp))
            assert all(np.array_equal(tab[k], exp[k]) for k in tab)
            seen += len(tab)
            v = sum(V for (i, j), V in tab.items() if i == 0)
            cancelled += int(not (v[0] % p).any())
            out[mask] = tab
        return out

    t0 = time.perf_counter()
    res = build(1, cutoff)
    tab = res[(0,) * m]
    R = cf.isqrt(cutoff // 4)
    direct_ball = sum(
        1
        for x in range(-R, R + 1)
        for y in range(-R, R + 1)
        if 4 * (x * x + y * y) <= cutoff
    )
    return {
        "p": p,
        "r": r,
        "m": m,
        "cutoff": cutoff,
        "support_keys": len(tab),
        "T_values": len({k[0] for k in tab}),
        "Y_values": len({k[1] for k in tab}),
        "direct_ball_points": direct_ball,
        "support_reduction_direct_over_table": direct_ball / len(tab) if tab else None,
        "seen_coefficient_vectors": seen,
        "cancelled_unmarked_minima": cancelled,
        "wall_seconds": time.perf_counter() - t0,
    }


def main() -> int:
    started = time.perf_counter()
    terminal = [
        terminal_support(r, p)
        for r, p in [
            (13, 19),
            (31, 37),
            (73, 67),
            (137, 1000003),
            (150, 1000003),
            (174, 1000003),
            (200, 1000003),
            (283, 313),
            (349, 313),
            (1087, 1033),
            (16693, 16477),
        ]
    ]
    first_shrink = next(
        x["r"] for x in terminal if x["terminal_smaller_than_r2"]
    )

    plane = []
    for r, p in [
        (13, 19),
        (31, 37),
        (73, 67),
        (137, 1000003),
        (200, 1000003),
    ]:
        t0 = time.perf_counter()
        row = plane_box_support(r, p)
        row["wall_seconds"] = time.perf_counter() - t0
        plane.append(row)

    fseries = []
    for curve, label in [
        ((19, 0, 2, (4, 3), 13), "canonical_p19_r13"),
        ((313, 0, 10, (1, 18), 349), "larger_p313_r349"),
    ]:
        for H in (20, 40):
            row = fdouble_support(curve, (1, 1), 2, (2, 3), (4, 1), H)
            row["name"] = label
            fseries.append(row)

    out = {
        "gate": "s4-fseries-large-r-gate",
        "status": (
            "Verified finite gate: m=2 Fdouble table support < direct ball; "
            "unrestricted Section 4.2 terminal count first < r^2 at r=174; "
            "actual plane_interval_weights support remains r^2 through r=200; "
            "935cdb6 route parity replayed separately; no contracted 81-coord "
            "plane-sum or Lp/100x/256-bit claim"
        ),
        "operation_model": (
            "exact integer Section-4 W ladder, exact Python/FLINT-free box residue "
            "over F_p, exact F_p/F_p2 check_formal Fdouble with T,Y marks; wall/RSS "
            "measured on one host with single-thread BLAS"
        ),
        "first_unrestricted_terminal_shrink_r": first_shrink,
        "first_restricted_box_shrink_r": next(
            x["r"] for x in terminal if x["restricted_box_smaller_than_r2"]
        ),
        "terminal_support": terminal,
        "plane_box_support": plane,
        "fdouble_support": fseries,
        "audited_parity_pointer": {
            "commit": "935cdb6859c091ed0bce43d7c8fb43f43f3f78a6",
            "report": "reports/s4-formal-fseries-support.json",
            "fresh_replay": (
                "wren fresh git-archive replay: deterministic non-timing fields "
                "equal to 935cdb6; 4 curves p19/r13,p37/r31,p67/r73,p313/r349 "
                "route parity D/dD/K/B/plane/t_hat exact, negatives fail, no_q_index; "
                "fresh script wall 28.78s, peak RSS 1,213,164 KiB"
            ),
            "independent_referee": "reports/s4-fseries-support-independent-verify.md (91ea31a)",
            "no_hidden_r2_audit": "reports/s4-fseries-no-hidden-r2.md (2de82bc)",
        },
        "limits": [
            "m=2 Fdouble is a table-support test, not the full 81-coordinate plane sum",
            "terminal support is an output cardinality from the exact Section 4.2 ball, not a contracted plane-sum algorithm",
            "actual 0e2c3f7 plane_interval_weights support remains r^2 through r=200",
            "4db063b parity in 935cdb6 uses the direct r^2 route comparator",
            "no Lp[1/2,O(1)], 100x, or 256-bit claim",
        ],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
        "input_sha256": {
            "artifacts/prime-field-formal-source/check_formal.py": hashlib.sha256(
                (ROOT / "artifacts/prime-field-formal-source/check_formal.py").read_bytes()
            ).hexdigest(),
            "src/box_residue.py": hashlib.sha256(
                (ROOT / "src/box_residue.py").read_bytes()
            ).hexdigest(),
        },
    }
    assert first_shrink == 174
    assert all(not x["support_strictly_less_than_r2"] for x in plane)
    assert all(x["support_keys"] < x["direct_ball_points"] for x in fseries)
    out_path = ROOT / "reports" / "s4-fseries-large-r-gate.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(
        json.dumps(
            {
                "status": out["status"],
                "first_unrestricted_terminal_shrink_r": first_shrink,
                "first_restricted_box_shrink_r": out["first_restricted_box_shrink_r"],
                "plane_r2_through_200": all(
                    not x["support_strictly_less_than_r2"] for x in plane
                ),
                "fdouble_rows": len(fseries),
                "peak_rss_kib": out["peak_rss_kib"],
                "wall_seconds": out["wall_seconds"],
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
