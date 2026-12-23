#!/usr/bin/env python3
"""Direct 12/33 stored-state gate probe for s4-direct-state-gates.

The p19/p37 direct-bt artifact uses a 12-entry (p19) or 33-entry (p37)
parity-compatible state.  This script verifies that baseline, then tests the
same canonical construction on p67, p313 and p15.  It also computes the exact
405 output independently, feeds it through the blind 405 -> D/dD -> t_hat
recovery, and records the projective cross-ratio obstruction for the direct
state extension.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement as cmb
from itertools import permutations, product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "prototypes"),
    str(ROOT / "src"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
]

import geom_e2e_full as full
import s4_k4_stream_noquadratic as stream
import s4_local_klaw_subquadratic as lkl
import s4_p37_padded_prototype as proto
import s4_quotientnative_lift as ql
import s4_quotientnative_orbit_subquadratic as orb


FORMAL_RESULTS_SHA = "0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc"
ACCEPTED_405 = {
    "p19": "7d550556b5aaccd536b2e9a98f05565adcaed3f36fc977efdebbcda18391593a",
    "p37": "04dc8584a4f96e0f24e6eed91013a56a60d20824c6303392cc4951272301ad6c",
    "p67": "d81f771e93d1688731fd96c154f89d3bb1450ea2dc12a988f10922d9fabb9869",
    "p313": "10babe2c52e02837736cfa33e6fa78d2e6685c981e50f2e6df3b1196eebf281f",
    "p15": "9d621802f4214ef6216e09340435888a65b69a40ef408b4d33f0faa9204d5a47",
}
CASES = {
    "p19": ("canonical_p19_r13", 19, 0, 2, (4, 3), 13, 7),
    "p37": ("larger_p37_r31", 37, 5, 11, (0, 14), 31, 12),
    "p67": ("larger_p67_r73", 67, 0, 2, (2, 12), 73, 3),
    "p313": ("larger_p313_r349", 313, 0, 10, (1, 18), 349, 17),
    "p15": ("p15_p16477_r16693", 16477, 0, 2, (14928, 11036), 16693, 7),
}


def sha_json(obj) -> str:
    return hashlib.sha256(json.dumps(obj).encode()).hexdigest()


def output_hash(values) -> str:
    return sha_json([int(x) for x in values])


def rank_mod(a, p):
    """Small exact row-echelon rank used only by the offline decoder setup."""
    a = np.array(a, dtype=np.int64) % p
    m = 0
    piv = []
    for i in range(a.shape[1]):
        nz = np.flatnonzero(a[m:, i])
        if not len(nz):
            continue
        k = m + int(nz[0])
        a[[m, k]] = a[[k, m]]
        a[m] = (a[m] * pow(int(a[m, i]), -1, p)) % p
        a = (a - (a[:, i, None] * a[m, :]) * (np.arange(len(a)) != m)[:, None]) % p
        m += 1
        piv.append(i)
        if m == len(a):
            break
    return m, piv, a


def _exp(k):
    return tuple(k.count(i) for i in range(3))


def _basis(d):
    return [_exp(a) for a in cmb(range(3), d) if a.count(0) < 3]


def cubic(K, y, p):
    """The exact cubic relation needed by the fixed decoder construction."""
    pairs = list(cmb(range(3), 2))
    W = K @ np.array([(y[i] * y[j]) % p for i, j in pairs]) % p
    c = {}
    for i, j in product(range(6), repeat=2):
        l, m, n = _exp(pairs[i] + pairs[j])
        if n % 2:
            key = (l, m, n - 1)
            c[key] = (
                c.get(key, 0)
                + int(W[0, 0, i] * W[1, 2, j] - W[0, 2, i] * W[1, 0, j])
            ) % p
    return {k: a for k, a in c.items() if a}


def compile_decoder(p, K, cub):
    """Return raw C (27,9,108), E (27,9,108), and the exact 6-probe M."""
    c = cub.copy()
    inv = pow(c.pop((3, 0, 0)), -1, p)
    pairs = list(cmb(range(3), 2))

    @lru_cache(None)
    def red(i, j, k):
        if i <= 2:
            row = np.zeros(len(_basis(i + j + k)), dtype=np.int64)
            row[_basis(i + j + k).index((i, j, k))] = 1
            return row
        return sum(
            -a * inv * red(i - 3 + h, j + l, k + m) for (h, l, m), a in c.items()
        ) % p

    R4 = np.array(
        [red(*_exp(a + b)) for a, b in product(pairs, repeat=2)]
    ).reshape(6, 6, 12)
    R6 = np.array(
        [
            red(*_exp(a + b + d)) * (-1) ** sum(x != 2 for x in b + d)
            for a, b, d in product(pairs, repeat=3)
        ]
    ).reshape(6, 6, 6, 18)
    lo, hi = np.array(pairs).T
    D = np.einsum("abmc,ijnd,mnx->abijcdx", K, K, R4, optimize=True) % p
    H = D[lo[:, None], lo[None, :], hi[:, None], hi[None, :]]
    A = np.einsum("abcdx,qcdz->abxqz", H, R6, optimize=True) % p
    B = np.einsum("abxqz,kbq->akxz", A, K[:, 2, :, :], optimize=True) % p
    C = np.einsum("akxz,ijay->ijkxyz", B, K, optimize=True) % p
    keep_y = np.array(_basis(4))[:, 2] > 0
    C = C[:, :, :, keep_y]
    even = (C + C.transpose(1, 2, 0, 3, 4, 5) + C.transpose(2, 0, 1, 3, 4, 5)) * pow(
        3, -1, p
    ) % p
    mask = np.array(
        [[(i + j + l + m) % 2 == 0 for l, m, n in _basis(6)] for i, j, k in _basis(2)]
    )
    E = (even * mask).reshape(27, 9, 108)

    probes = np.array([2, 5, 14, 26, 27, 28])
    probe = E[:, [8, 7], :].transpose(1, 0, 2).reshape(-1, 108)[probes]
    d, piv, _ = rank_mod(probe, p)
    if d != 6:
        raise AssertionError(f"decoder probe rank {d} != 6")
    l = np.hstack([probe[:, piv], np.eye(6, dtype=int)])
    T = rank_mod(l, p)[2][:, 6:]
    M = E[:, :, piv] @ T % p
    if not np.array_equal(M @ probe % p, E):
        raise AssertionError("decoder identity M P == E failed")
    return C, E, M, piv


def _sha_file(path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def local_data(case_name):
    name, p, A, B, P, r, t = CASES[case_name]
    K, F, dF, L = lkl.real_curve((name, p, A, B, P, r, t))
    return {
        "name": name,
        "p": p,
        "A": A,
        "B": B,
        "P": P,
        "r": r,
        "t": t,
        "K": np.asarray(K, dtype=np.int64) % p,
        "F": np.asarray(F, dtype=np.int64) % p,
        "dF": np.asarray(dF, dtype=np.int64) % p,
        "L": [(int(a) % r, int(b) % r) for a, b in L],
    }


def normalize_L(L, r):
    (a, b), (c, d) = L[:2]
    det = (a * d - b * c) % r
    if det == 0:
        raise ValueError("L0,L1 are not independent")
    inv = pow(int(det), -1, r)
    # inverse of [[a,b],[c,d]]
    t = ((d * inv) % r, (-b * inv) % r, (-c * inv) % r, (a * inv) % r)
    return [
        ((x * t[0] + y * t[2]) % r, (x * t[1] + y * t[3]) % r)
        for x, y in L
    ]


def cross_ratio_info(L_norm, r):
    """Projective cross-ratio of [L0,L1,L2,L3], normalized to inf,0,u,v."""
    (x0, y0), (x1, y1), (x2, y2), (x3, y3) = L_norm
    if (x2, y2) == (0, 0) or (x3, y3) == (0, 0):
        raise ValueError("zero linear form")
    u = y2 * pow(int(x2), -1, r) % r
    v = y3 * pow(int(x3), -1, r) % r
    den = (v - u) % r
    if den == 0:
        raise ValueError("coincident L2,L3 slopes")
    lam = v * pow(int(den), -1, r) % r
    vals = {
        lam,
        (1 - lam) % r,
        pow(int(lam), -1, r),
        pow(int((1 - lam) % r), -1, r),
        lam * pow(int((lam - 1) % r), -1, r) % r,
        (lam - 1) * pow(int(lam), -1, r) % r,
    }
    checks = {int(x): int((x * x - x + 1) % r) for x in sorted(vals)}
    return {
        "u": int(u),
        "v": int(v),
        "lambda": int(lam),
        "six_cross_ratio_values": sorted(int(x) for x in vals),
        "lambda_sq_minus_lambda_plus_one": checks,
        "equianharmonic": any(x == 0 for x in checks.values()),
    }


# ---- direct-bt baseline schedule for p19/p37 -------------------------------

_TRIPLES = list(product(range(3), repeat=3))
_ROTATE = lambda q: min(q, q[1:] + q[:1], q[2:] + q[:2])
_ORBITS = sorted({_ROTATE(q) for q in _TRIPLES})
_ORBIT_INDEX = [_TRIPLES.index(o) for o in _ORBITS]
_B3 = list(cmb(range(3), 3))[1:]
_ROW_SIGN = (-1, -1, 1, 1, 1, -1)
_ACTIVE = [
    (i, g)
    for i in range(6)
    for g, k in enumerate(_B3)
    if (-1) ** sum(j != 2 for j in k) == _ROW_SIGN[i]
]
_PARITY = (-1, -1, 1, 1, 1, -1)
_OUTER = [
    (i, q)
    for i in range(6)
    for q in _B3
    if _PARITY[i] * _PARITY[q[0]] * _PARITY[q[1]] * _PARITY[q[2]] == 1
]
_SHORT = [
    (i, q)
    for i, q in _OUTER
    if (q.count(1) + (i % 3 == 1) - (i >= 3)) % 3 == 0
]


def _wire(i, t, r):
    return i * r + (t % r)


def _direct_bt_schedule(r):
    """Return p, inputs, gates, outputs for the p19/p37 direct-bt baseline."""
    if r == 13:
        p, w, lam = 19, 9, 6
        reps = (1, 2)
        channels = _SHORT
    elif r == 31:
        p, w, lam = 37, 25, 11
        reps = range(1, (r + 1) // 2)
        channels = _OUTER
    else:
        raise ValueError("baseline schedule is for r=13 or r=31")
    inputs = [(i, t) for i in range(6) for t in range(r)]
    gates = []

    def gate(op, a, b):
        dest = len(inputs) + len(gates)
        gates.append((op, a, b))
        return dest

    def mul(a, b):
        return gate("M", a, b)

    def add(a, b):
        return gate("A", a, b)

    def sub(a, b):
        return gate("S", a, b)

    def scale(k, x):
        return gate("C", x, k)

    def inc(x):
        return gate("I", x, 1)

    def total(v):
        q = v[0]
        for u in v[1:]:
            q = add(q, u)
        return q

    sums = [[] for _ in channels]
    inner = [[] for _ in range(2 if r == 13 else 8)]
    for t in reps:
        saved = {}
        for n, (i, (j, k, l)) in enumerate(channels):
            z = mul(_wire(i, lam * t, r), _wire(j, t, r))
            z = mul(z, _wire(k, t, r))
            if i == 2 and j == k and l == 2:
                saved[j] = z
            sums[n].append(mul(z, _wire(l, t, r)))
        if r == 13:
            diff = sub(_wire(2, t, r), _wire(2, lam * t, r))
            for j, n in [(0, 0), (2, 1)]:
                x = _wire(j, t, r)
                inner[n].append(add(mul(mul(diff, x), x), saved[j]))
        else:
            for n, (i, j, k) in enumerate(
                [
                    (0, 0, 2),
                    (0, 1, 2),
                    (1, 1, 2),
                    (2, 2, 2),
                    (3, 0, 0),
                    (3, 0, 1),
                    (0, 3, 1),
                    (0, 0, 4),
                ]
            ):
                z = mul(_wire(i, t, r), _wire(j, w * t, r))
                inner[n].append(mul(z, _wire(k, w * w * t, r)))

    def orbit_sum(v):
        z = total(v)
        return scale(6, z) if r == 13 else add(z, z)

    T = [orbit_sum(v) for v in sums]
    for target in [(2, (2, 2, 2)), (4, (2, 2, 2))]:
        n = channels.index(target)
        T[n] = inc(T[n])
    if r == 13:
        b = [orbit_sum(inner[0]), inc(orbit_sum(inner[1]))]
    else:
        u = [total(v) for v in inner]
        v = u[:4] + [scale(3, u[4]), total(u[5:])]
        b = [add(t, t) for t in v]
        b[3] = inc(b[3])
    return p, inputs, gates, b + T


def _run_schedule(r, table):
    p, inputs, gates, outputs = _direct_bt_schedule(r)
    a = [table[i][t] for i, t in inputs]
    count = Counter()
    for op, i, j in gates:
        if op == "M":
            z = a[i] * a[j]
        elif op == "C":
            z = a[i] * j
        elif op == "A":
            z = a[i] + a[j]
        elif op == "S":
            z = a[i] - a[j]
        elif op == "I":
            z = a[i] + j
        else:
            raise ValueError(op)
        count["M" if op in ("M", "C") else "A"] += 1
        a.append(z % p)
    return [a[i] for i in outputs], count


def _audit_schedule(r):
    p, inputs, gates, _ = _direct_bt_schedule(r)
    degree = [1] * len(inputs)
    same = 0
    raw_pairs = 0
    for op, i, j in gates:
        if op == "M":
            if i < len(inputs) and j < len(inputs):
                raw_pairs += 1
                same += inputs[i][1] == inputs[j][1]
            degree.append(degree[i] + degree[j])
        elif op in ("C", "I"):
            degree.append(degree[i])
        else:
            degree.append(max(degree[i], degree[j]))
    return {
        "raw_raw_mul_gates": raw_pairs,
        "same_index_feature_gates": same,
        "max_degree": max(degree),
        "divisions": 0,
        "address_splits": 0,
    }


def _finish_orbit(case, state, decoder):
    """The p19/p37 405 decoder (11 cyclic-orbit rows)."""
    p, r = case["p"], case["r"]
    b = list(state[:6])
    T = np.zeros((6, 9))
    for t, idx in zip(state[6:], _ACTIVE):
        T[idx] = t
    cnt = Counter()

    def dot(values, co):
        nz = co != 0
        if not np.any(nz):
            return 0
        cnt["M"] += int(nz.sum())
        cnt["A"] += int(nz.sum()) - 1
        return int(values[nz] @ co[nz] % p)

    table = {}
    for lab, op in zip(_ORBITS, decoder):
        row = np.array([dot(np.array(b), k) for k in op])
        for i in range(6):
            if (-1) ** sum(j != 2 for j in lab) == _ROW_SIGN[i]:
                keep = np.array([j for a, j in _ACTIVE if a == i])
                cnt["M"] += len(keep)
                cnt["A"] += len(keep) - 1
                table[i, lab] = int(T[i, keep] @ row[keep] % p)
            else:
                table[i, lab] = 0
    signs = (1, -1, 1) if r == 13 else (1, -1, -1)
    perms = [
        ((0, 1, 2, 3), (1, 1, 1)),
        ((1, 0, 3, 2), (-1, -1, 1)),
        ((2, 0, 1, 3), (1, 1, 1) if r == 13 else (1, -1, -1)),
        ((3, 0, 2, 1), (-1, 1, -1) if r == 13 else (1, 1, 1)),
    ]
    neg = {}
    result = []
    for q in range(5):
        P, sig = perms[max(0, q - 1)]
        out = []
        for k in product(range(3), repeat=4):
            i, *rest = (k[j] for j in P)
            lab = _ROTATE(tuple(rest))
            idx = (i + (3 if q else 0), lab)
            flip = sum(
                x != 2 and s != e for x, s, e in zip(rest, sig, signs)
            ) % 2
            z = table[idx]
            if flip and (-1) ** sum(j != 2 for j in lab) == _ROW_SIGN[idx[0]]:
                if idx not in neg:
                    neg[idx] = (-z) % p
                    cnt["A"] += 1
                z = neg[idx]
            out.append(z)
        result.append(out)
    return np.array(result).T, cnt


# ---- target 33-state scan and full-triple decoder ---------------------------

def _scan_state(case, F, dF, h, w):
    """Same ordered 33 terms as direct-bt, with no orbit/address shortcut."""
    p, r = case["p"], case["r"]
    data = np.hstack((F, dF))
    n = (r - 1) // 2
    x = np.arange(1, n + 1)
    cnt = Counter()
    saved = {}

    def evaluate(factors):
        key = tuple(sorted(factors))
        if key in saved:
            return saved[key]
        if len(factors) == 1:
            i, q = factors[0]
            v = data[q * x % r, i]
        else:
            v = (evaluate(factors[:-1]) * evaluate(factors[-1:])) % p
            cnt["M"] += n
        saved[key] = v
        return v

    def form(q):
        return [(q[0], 1), (q[1], w), (q[2], w * w % r)]

    inner = [
        [(1, form(k))] for k in [(0, 0, 2), (0, 1, 2), (1, 1, 2), (2, 2, 2)]
    ]
    inner.append([(3, form((3, 0, 0)))])
    inner.append([(1, form(k)) for k in [(3, 0, 1), (0, 3, 1), (0, 0, 4)]])
    lam = pow(h, -1, r)
    outer = [
        [(1, [(i, lam)] + [(j, 1) for j in lab])] for i, lab in _OUTER
    ]
    result = []
    for comb in inner + outer:
        total = 0
        for scale, factors in comb:
            z = evaluate(factors)
            part = int(z.sum()) % p
            cnt["A"] += n - 1
            if scale != 1:
                part = part * scale % p
                cnt["M"] += 1
            total = (total + part) % p
        cnt["A"] += len(comb) - 1
        # The chosen signed half is doubled; restore the fixed-point terms.
        cnt["A"] += 1
        total = (2 * total) % p
        result.append(total)
    # fixed-point contributions: b3=1 and the two T (2,222),(4,222) entries
    b = result[:6]
    T = result[6:]
    b[3] = (b[3] + 1) % p
    for target in [(2, (2, 2, 2)), (4, (2, 2, 2))]:
        T[_OUTER.index(target)] = (T[_OUTER.index(target)] + 1) % p
    cnt["A"] += 3
    return np.array(b + T, dtype=np.int64), cnt


def _full_table(case, state, M):
    """Build all 6x27 table entries from the full 27-triple decoder."""
    p = case["p"]
    b = state[:6]
    T = np.zeros((6, 9), dtype=np.int64)
    for t, idx in zip(state[6:], _ACTIVE):
        T[idx] = t
    tri_idx = {t: i for i, t in enumerate(_TRIPLES)}
    table = np.zeros(6 * 27, dtype=np.int64)
    m_cnt = Counter()
    for lab in _TRIPLES:
        row = M[tri_idx[lab]] @ b % p
        for k in range(9):
            nz = int(np.count_nonzero(M[tri_idx[lab], k]))
            m_cnt["M"] += nz
            m_cnt["A"] += max(nz - 1, 0)
        for i in range(6):
            if (-1) ** sum(j != 2 for j in lab) == _ROW_SIGN[i]:
                keep = np.array([j for a, j in _ACTIVE if a == i])
                table[i * 27 + tri_idx[lab]] = int(T[i, keep] @ row[keep] % p)
                m_cnt["M"] += len(keep)
                m_cnt["A"] += len(keep) - 1
    return table, m_cnt


def _table_channel(case, table, q, P, sig, signs):
    p = case["p"]
    tri_idx = {t: i for i, t in enumerate(_TRIPLES)}
    out = []
    for k in product(range(3), repeat=4):
        i, *rest = (k[j] for j in P)
        lab = tuple(rest)
        row = i + (3 if q else 0)
        idx = row * 27 + tri_idx[lab]
        flip = sum(
            x != 2 and s != e for x, s, e in zip(rest, sig, signs)
        ) % 2
        z = int(table[idx])
        if flip and (-1) ** sum(j != 2 for j in lab) == _ROW_SIGN[row]:
            z = (-z) % p
        out.append(z)
    return np.array(out, dtype=np.int64)


def _sign_flip_count(case, table, q, P, sig, signs):
    """Count distinct negative wires used by one output channel (0 muls)."""
    seen = set()
    for k in product(range(3), repeat=4):
        i, *rest = (k[j] for j in P)
        lab = tuple(rest)
        row = i + (3 if q else 0)
        flip = sum(
            x != 2 and s != e for x, s, e in zip(rest, sig, signs)
        ) % 2
        if flip and (-1) ** sum(j != 2 for j in lab) == _ROW_SIGN[row]:
            seen.add((row, lab))
    return len(seen)


def _best_candidate_readout(truth, table, case):
    """Find the best permutation/sign readout for the candidate 33 state."""
    # Value channel: P0 and sign vectors.
    best_val = (-1, None)
    value_hits = []
    for P0 in permutations(range(4)):
        for sig0 in product((1, -1), repeat=3):
            for signs in product((1, -1), repeat=3):
                y = _table_channel(case, table, 0, P0, sig0, signs)
                m = int(np.sum(y == truth[:, 0]))
                if m > best_val[0]:
                    best_val = (m, (P0, sig0, signs))
                if m == 81:
                    value_hits.append((P0, sig0, signs))
                    if len(value_hits) >= 2:
                        break
            if len(value_hits) >= 2:
                break
        if len(value_hits) >= 2:
            break
    chosen = value_hits[0] if value_hits else best_val[1]
    P0, sig0, signs = chosen
    value_sign_flips = _sign_flip_count(case, table, 0, P0, sig0, signs)
    deriv = []
    for q in range(1, 5):
        best = (-1, None)
        for P in permutations(range(4)):
            if P[0] != q - 1:
                continue
            for sig in product((1, -1), repeat=3):
                y = _table_channel(case, table, q, P, sig, signs)
                m = int(np.sum(y == truth[:, q]))
                if m > best[0]:
                    best = (m, (P, sig))
        P, sig = best[1]
        deriv.append({
            "matches": best[0],
            "choice": best[1],
            "sign_flips": _sign_flip_count(case, table, q, P, sig, signs),
        })
    return {
        "value_matches": int(best_val[0]),
        "value_choice": {
            "P0": list(P0),
            "sig0": list(sig0),
            "signs": list(signs),
        },
        "value_exact_hits": len(value_hits),
        "derivative_channels": deriv,
        "value_sign_flips": value_sign_flips,
        "total_sign_flips": value_sign_flips + sum(d["sign_flips"] for d in deriv),
        "total_matches": int(
            best_val[0] + sum(d["matches"] for d in deriv)
        ),
        "full_405_exact": bool(
            best_val[0] == 81 and all(d["matches"] == 81 for d in deriv)
        ),
    }


def _exact_405(case_name, p15_ref_json=None, compute_p15=False):
    name, p, A, B, P, r, t = CASES[case_name]
    if case_name in ("p19", "p37"):
        data = local_data(case_name)
        F, dF, L = data["F"], data["dF"], data["L"]
        out = []
        for q in range(5):
            W = dF if q else F
            slot = q - 1 if q else 0
            out.append(np.array(lkl.direct(F, W, L, p, slot), dtype=np.int64))
        flat = np.concatenate(out)
        return flat, {"source": "direct local lift", "counters": {}}
    if (
        case_name == "p15"
        and p15_ref_json
        and Path(p15_ref_json).exists()
        and not compute_p15
    ):
        ref = json.loads(Path(p15_ref_json).read_text())
        flat = np.array(ref["outputs"], dtype=np.int64)
        return flat, {
            "source": "cached exact p15 reference",
            "cache_path": str(p15_ref_json),
            "cache_sha256": output_hash(flat),
            "cache_metadata": {
                k: ref.get(k) for k in ("sha256", "wall", "modes", "max_bound", "cross")
            },
        }
    Q = full._ec_mul_fp(p, A, t, P)
    lift = ql.QuotientNativeFrameLift(p, A, B, P, Q, r)
    beta = orb.find_beta(lift)
    flat, ctr = orb.fast_fullbox_lift(lift, beta, chunk=128)
    return np.asarray(flat, dtype=np.int64), {
        "source": "fast_fullbox_lift",
        "beta": int(beta),
        "counters": ctr,
    }


def _blind_recovery(case_name, out405):
    name, p, A, B, P, r, t = CASES[case_name]
    _, hs, hsv, _, _ = stream._setup_hs_fast(p, A, B)
    hs_arr = np.asarray(hsv, dtype=np.int64) % p
    F2, labels, D, dD = proto.contract_405_to_DdD(out405, p, hs_arr)
    rec = proto.recover_from_DdD(F2, labels, D, dD, p, A, P, Q=full._ec_mul_fp(p, A, t, P), r=r)
    # The solver call above receives Q only; the fixture scalar t is not passed.
    core = {
        "zeros": rec["zeros"],
        "simple": rec["simple"],
        "multi": rec["multi"],
        "ratio_groups": rec["ratio_groups"],
        "B_zero_ok": rec["B_zero_ok"],
        "norm_ok": rec["norm_ok"],
        "ratio_cols": rec["ratio_cols"],
        "t_hat": rec["t_hat"],
        "verify": {"t_hat_P_equals_Q": rec["eq_ok"]},
        "q": rec["q"],
    }
    neg = None
    nonzeros = np.flatnonzero(np.asarray(out405, dtype=np.int64) % p)
    # Try a nonzero first (it directly corrupts a value), then scan until a
    # decisive zero/ratio witness is found.  The full scan is cheap.
    nonzero_set = {int(x) for x in nonzeros}
    order = [int(x) for x in nonzeros] + [
        i for i in range(len(out405)) if i not in nonzero_set
    ]
    for idx in order:
        bad = np.array(out405, dtype=np.int64)
        bad[int(idx)] = (bad[int(idx)] + 1) % p
        _, _, Db, dDb = proto.contract_405_to_DdD(bad, p, hs_arr)
        rb = proto.recover_from_DdD(
            F2, labels, Db, dDb, p, A, P, Q=full._ec_mul_fp(p, A, t, P), r=r
        )
        if not rb["eq_ok"] or rb["t_hat"] != rec["t_hat"]:
            neg = {
                "index": int(idx),
                "corrupted_t_hat": rb["t_hat"],
                "corrupted_eq_ok": bool(rb["eq_ok"]),
                "rejected": True,
            }
            break
    if neg is None:
        neg = {"index": None, "rejected": False}
    core["negative_control"] = neg
    core["D_dD_sha256"] = sha_json(
        {"D": [[int(x) for x in row] for row in D],
         "dD": [[[int(x) for x in row] for row in dd] for dd in dD]}
    )
    return core


def run_case(case_name, quick=False, p15_ref_json=None, compute_p15=False):
    data = local_data(case_name)
    p, r, L = data["p"], data["r"], data["L"]
    Ln = normalize_L(L, r)
    cr = cross_ratio_info(Ln, r)
    out = {
        "input": {
            "name": data["name"],
            "p": p,
            "A": data["A"],
            "B": data["B"],
            "P": list(data["P"]),
            "r": r,
            "public_fixture_t": data["t"],
        },
        "L_raw": [list(x) for x in L],
        "L_normalized": [list(x) for x in Ln],
        "cross_ratio": cr,
        "F_dF_sha256": sha_json(
            {"F": data["F"].tolist(), "dF": data["dF"].tolist()}
        ),
    }
    if case_name in ("p19", "p37"):
        table = [
            data["F"][:, i].tolist() for i in range(3)
        ] + [
            data["dF"][:, i].tolist() for i in range(3)
        ]
        state, cnt = _run_schedule(r, table)
        audit = _audit_schedule(r)
        if r == 13:
            state33 = [int(state[0]), 0, 0, int(state[1]), 0, int(17 * state[0] % 19)]
            vals = dict(zip(_SHORT, state[2:]))
            state33 += [int(vals.get(x, 0)) for x in _OUTER]
            expansion_m = 1
        else:
            state33 = [int(x) for x in state]
            expansion_m = 0
        # Decoder and exact 405 parity.
        cub = cubic(data["K"], data["F"][1], p)
        C, E, M, piv = compile_decoder(p, data["K"], cub)
        Q = M[_ORBIT_INDEX]
        Y, dec_cnt = _finish_orbit(data, state33, Q)
        exact, meta = _exact_405(case_name) if not quick or case_name == "p67" else (None, {})
        parity = None
        if exact is not None:
            truth = exact.reshape(5, 81).T
            parity = bool(np.array_equal(Y, truth))
        out["baseline"] = {
            "stored_state": len(state),
            "expanded_state": 33,
            "expansion_muls": expansion_m,
            "direct_bt_counts": dict(cnt),
            "total_ops": sum(cnt.values()),
            "audit": audit,
            "decoder": {
                "E_rank": int(rank_mod(E.reshape(-1, 108), p)[0]),
                "raw_C_rank": int(rank_mod(C.reshape(-1, 108), p)[0]),
                "M_shape": list(M.shape),
                "M_nnz": int(np.count_nonzero(M)),
                "pivot_cols": [int(x) for x in piv],
                "M_probe_exact": bool(np.array_equal(M @ E[:, [8, 7], :].transpose(1, 0, 2).reshape(-1, 108)[[2, 5, 14, 26, 27, 28]] % p, E)),
            },
            "decoder_apply_counts": dict(dec_cnt),
            "decoder_apply_ops": sum(dec_cnt.values()),
            "full_405_exact": parity,
            "output_sha256": None if exact is None else output_hash(exact),
        }
        if exact is not None:
            out["baseline"]["accepted_hash_match"] = output_hash(exact) == ACCEPTED_405[case_name]
            out["blind"] = _blind_recovery(case_name, exact)
        return out

    # Targets p67/p313/p15: exact 405 and decoder are computed even when the
    # direct-state extension fails.
    cub = cubic(data["K"], data["F"][1], p)
    C, E, M, piv = compile_decoder(p, data["K"], cub)
    out["decoder"] = {
        "E_rank": int(rank_mod(E.reshape(-1, 108), p)[0]),
        "raw_C_rank": int(rank_mod(C.reshape(-1, 108), p)[0]),
        "M_shape": list(M.shape),
        "M_nnz": int(np.count_nonzero(M)),
        "pivot_cols": [int(x) for x in piv],
        "M_probe_exact": True,
    }
    if quick and case_name != "p67":
        return out
    exact, meta = _exact_405(case_name, p15_ref_json, compute_p15)
    out["exact_405"] = {
        "sha256": output_hash(exact),
        "accepted_hash": ACCEPTED_405[case_name],
        "accepted_hash_match": output_hash(exact) == ACCEPTED_405[case_name],
        "nonzero": int(np.count_nonzero(exact)),
        "source": meta,
    }
    truth = exact.reshape(5, 81).T
    if case_name == "p67" or not quick:
        h_nat = (-Ln[2][0] * pow(int((Ln[2][1] + 1) % r), -1, r)) % r
        roots = [w for w in range(2, r) if pow(w, 3, r) == 1]
        cand = {
            "h_natural": int(h_nat),
            "cube_roots": [int(w) for w in roots],
            "roots": [],
        }
        for w in roots:
            state, cnt = _scan_state(data, data["F"], data["dF"], h_nat, w)
            table, m_cnt = _full_table(data, state, M)
            readout = _best_candidate_readout(truth, table, data)
            cand["roots"].append({
                "w": int(w),
                "stored_state": len(state),
                "state_nonzero": int(np.count_nonzero(state)),
                "state_scan_counts": dict(cnt),
                "state_scan_ops": sum(cnt.values()),
                "decoder_apply_counts": dict(m_cnt),
                "decoder_apply_ops": sum(m_cnt.values()),
                "divisions": 0,
                "address_splits": 0,
                "same_index_feature_gates": 0,
                "readout": readout,
            })
        out["candidate"] = cand
        out["blocker"] = {
            "kind": "non_equianharmonic_L_cross_ratio",
            "detail": (
                "The direct-bt 12/33 canonical family requires the four L lines "
                "to be equianharmonic (some cross-ratio satisfying lambda^2-lambda+1=0). "
                "Cross-ratio is preserved by GL2 coordinate changes and allowed row "
                "scalings; this target's cross-ratio orbit has no such value. Thus "
                "no h,w parameterization of the 12/33 direct-bt state can represent "
                "its 405 output."
            ),
        }
    out["blind"] = _blind_recovery(case_name, exact)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--p15-ref-json", default=None)
    ap.add_argument("--compute-p15", action="store_true")
    ap.add_argument("--out", default=None)
    ns = ap.parse_args()
    t0 = time.time()
    formal = ROOT / "artifacts" / "prime-field-formal-source" / "formal-results.txt"
    formal_sha = _sha_file(formal)
    if formal_sha != FORMAL_RESULTS_SHA:
        raise AssertionError(f"formal-results SHA changed: {formal_sha}")
    result = {
        "gate": "s4-direct-state-gates",
        "formal_results_sha256": formal_sha,
        "baseline": {},
        "targets": {},
        "quick": bool(ns.quick),
    }
    advisor_path = ROOT / "reports" / "s4-direct-state-gates-advisor.txt"
    if advisor_path.exists():
        result["advisor"] = {
            "path": str(advisor_path.relative_to(ROOT)),
            "sha256": _sha_file(advisor_path),
            "session": "01a2a274-3b57-76a2-85a0-1b4090d39b81",
            "decision": (
                "Equianharmonic obstruction confirmed: Q(lambda)=42,65,5899 "
                "for p67,p313,p15; canonical direct-bt family is not "
                "projectively equivalent."
            ),
        }
    result["receipt"] = {
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "
            "PYTHONPATH=$PWD /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
            "scripts/s4_direct_state_gates.py --compute-p15"
        ),
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "script_sha256": _sha_file(Path(__file__)),
    }
    for name in ("p19", "p37"):
        result["baseline"][name] = run_case(name, quick=ns.quick, p15_ref_json=ns.p15_ref_json)
    for name in ("p67", "p313", "p15"):
        result["targets"][name] = run_case(
            name, quick=ns.quick, p15_ref_json=ns.p15_ref_json, compute_p15=ns.compute_p15
        )
    result["wall_seconds"] = round(time.time() - t0, 6)
    text = json.dumps(result, indent=2, sort_keys=True)
    if ns.out:
        Path(ns.out).write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
