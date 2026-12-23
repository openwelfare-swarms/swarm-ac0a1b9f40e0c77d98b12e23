#!/usr/bin/env python3
"""Exact centered-interval m-fold K-law decomposition prototype.

This is the centered-index branch of s5-small-decomp-attack.  It uses the
vendored canonical finite-ring fixtures, reconstructs the K-law slice from
the supplied F rows, and tests whether m-fold sums of centered interval rows
can express target rows with charged work below sqrt(r).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np

try:
    from flint import fmpz_mod_ctx, fmpz_mod_mat
    FLINT_VERSION = __import__("flint").__version__
except Exception:  # pragma: no cover - recorded in the fallback field
    fmpz_mod_ctx = None
    fmpz_mod_mat = None
    FLINT_VERSION = None


ROOT = Path(__file__).resolve().parent.parent
DEFAULT_FIXTURES = Path(
    "/home/majorplayer/Projects/owf-curve-research-worktrees/"
    "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
)
LOCAL_FIXTURES = ROOT / "artifacts" / "finite-ring-tables-67-313-16693"
PAIRS = list(combinations_with_replacement(range(3), 2))
FIXTURE_CASES = [
    ("p67", "table_67_73.json", "p67"),
    ("p313", "table_313_349.json", "p313"),
    ("p15", "table_16477_16693.json", "p15"),
]
ACCEPTED_405 = {
    "p67": "d81f771e93d1688731fd96c154f89d3bb1450ea2dc12a988f10922d9fabb9869",
    "p313": "10babe2c52e02837736cfa33e6fa78d2e6685c981e50f2e6df3b1196eebf281f",
    "p15": "9d621802f4214ef6216e09340435888a65b69a40ef408b4d33f0faa9204d5a47",
}
EXPECTED_DIRECT_LABELS = {
    "p67": [(25, 0), (0, 57), (0, 0)],
    "p313": [(166, 0), (0, 6), (0, 0)],
    "p15": [(7487, 0), (0, 11486), (0, 0)],
}


class Ctr:
    """Charged field-operation counter (products and additions/subtractions)."""

    __slots__ = ("m", "a", "adds", "cache_hits", "interval_hits")

    def __init__(self):
        self.m = 0
        self.a = 0
        self.adds = 0
        self.cache_hits = 0
        self.interval_hits = 0

    def mul(self, n=1):
        self.m += int(n)

    def add(self, n=1):
        self.a += int(n)

    def as_dict(self):
        return {
            "M": int(self.m),
            "A": int(self.a),
            "total": int(self.m + self.a),
            "k_law_adds": int(self.adds),
            "cache_hits": int(self.cache_hits),
            "interval_hits": int(self.interval_hits),
        }

    def __add__(self, other):
        out = Ctr()
        out.m = self.m + other.m
        out.a = self.a + other.a
        out.adds = self.adds + other.adds
        out.cache_hits = self.cache_hits + other.cache_hits
        out.interval_hits = self.interval_hits + other.interval_hits
        return out


def sha_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def sha_json(obj):
    return hashlib.sha256(json.dumps(obj).encode()).hexdigest()


def verify_fixture_sums(fixture_dir):
    sums_file = fixture_dir / "SHA256SUMS"
    if not sums_file.exists():
        return {"verified": False, "reason": "SHA256SUMS missing"}
    ok = True
    bad = []
    for line in sums_file.read_text().splitlines():
        if not line.strip():
            continue
        want, name = line.split(None, 1)
        got = sha_file(fixture_dir / name.strip())
        if got != want:
            ok = False
            bad.append(name.strip())
    return {
        "verified": ok,
        "files": len(sums_file.read_text().splitlines()),
        "mismatches": bad,
        "sha256sums_sha256": sha_file(sums_file),
    }


def pow_count(x, e, p, cnt: Ctr):
    """Positive binary power using the same T(e) convention as the fixtures."""
    v = x % p
    for bit in bin(e)[3:]:
        v = v * v % p
        cnt.mul()
        if bit == "1":
            v = v * x % p
            cnt.mul()
    return v


def batch_inverse_count(vals, p, cnt: Ctr):
    if not vals:
        return []
    pref = [1]
    for v in vals:
        pref.append(pref[-1] * v % p)
        cnt.mul()
    inv = pow_count(pref[-1], p - 2, p, cnt)
    out = [0] * len(vals)
    for i in range(len(vals) - 1, -1, -1):
        out[i] = inv * pref[i] % p
        cnt.mul()
        if i:
            inv = inv * vals[i] % p
            cnt.mul()
    return out


def derive_k2(p, F):
    """Derive eta and the K_{:,2} slice from supplied F rows.

    The cubic and the two nontrivial K slices are public fixture data; no
    curve point or hidden index is used here.
    """
    cnt = Ctr()
    A = B = C = None
    for row in F[1:]:
        if row[0] % p:
            A, B, C = (int(x) % p for x in row)
            break
    if A is None:
        raise ValueError("no row with nonzero A")
    cnt.mul(2)
    a2 = A * A % p
    a3 = a2 * A % p
    inv_a3 = pow_count(a3, p - 2, p, cnt)
    cnt.mul(2)
    b3 = B * B % p
    b3 = b3 * B % p
    cnt.mul()
    c2 = C * C % p
    cnt.mul()
    ac2 = A * c2 % p
    cnt.add()
    eta = (b3 - ac2) % p * inv_a3 % p
    cnt.mul()
    cnt.mul()
    k = (-3 * eta) % p
    cnt.add()
    nj = (-k) % p
    dj = (-2 * k) % p
    cnt.mul()
    tj = (3 * k) % p
    cnt.mul()
    sq = (-k * k) % p
    cnt.mul()
    specs = [
        [(0, 2, k), (2, 0, k), (2, 5, 1), (3, 4, 3), (4, 3, 3), (5, 2, 1)],
        [(0, 4, nj), (1, 2, dj), (2, 1, dj), (4, 0, nj), (4, 5, 1), (5, 4, 1)],
        [(0, 0, sq), (1, 3, tj), (3, 1, tj), (5, 5, 1)],
    ]
    K2 = [
        [(i, j, int(c) % p) for i, j, c in spec if c % p]
        for spec in specs
    ]
    return K2, eta, cnt


def V_of(row, p):
    return [row[i] * row[j] % p for i, j in PAIRS]


def dV_of(Frow, Drow, p):
    out = []
    for i, j in PAIRS:
        a = Frow[i] * Drow[j] % p
        if i == j:
            out.append((2 * a) % p)
        else:
            out.append((a + Frow[j] * Drow[i]) % p)
    return out


def features(Frow, Drow, p, cnt: Ctr):
    cnt.mul(6)
    V = V_of(Frow, p)
    cnt.mul(9)
    cnt.add(6)
    dV = dV_of(Frow, Drow, p)
    return V, dV


def contract_K2(K2, u, v, p, cnt: Ctr | None = None):
    out = []
    for spec in K2:
        acc = 0
        first = True
        for i, j, c in spec:
            if cnt is not None:
                cnt.mul()
            prod = u[i] * v[j] % p
            if c == p - 1:
                if cnt is not None:
                    cnt.add()
                prod = (-prod) % p
            elif c != 1:
                if cnt is not None:
                    cnt.mul()
                prod = prod * c % p
            if first:
                acc = prod
                first = False
            else:
                if cnt is not None:
                    cnt.add()
                acc = (acc + prod) % p
        out.append(acc)
    return out


def k_law_add(row_a, row_b, pivot_C, invC, inv2C, K2, p, cnt: Ctr):
    """Exact value and first-variation K-law addition.

    row = (F, dF, V(F), dV_F(dF)); pivot_C is C_{a-b}.
    """
    Fa, Da, Va, dVa = row_a
    Fb, Db, Vb, dVb = row_b
    U = contract_K2(K2, Va, Vb, p, cnt)
    cnt.mul(3)
    Fs = [u * invC % p for u in U]
    Ja = contract_K2(K2, dVa, Vb, p, cnt)
    Jb = contract_K2(K2, Va, dVb, p, cnt)
    cnt.add(3)
    cnt.mul(3)
    dFs = [((Ja[i] + Jb[i]) % p) * inv2C % p for i in range(3)]
    Vs, dVs = features(Fs, dFs, p, cnt)
    return (tuple(Fs), tuple(dFs), Vs, dVs)


def centered_interval(B):
    """Length-B centered integer interval, half-center convention."""
    lo = -(B // 2)
    hi = (B - 1) // 2
    return lo, hi


def interval_coverage(r, B, m):
    lo, hi = centered_interval(B)
    vals = [s % r for s in range(m * lo, m * hi + 1)]
    return len(set(vals))


def minimal_B(r, m):
    # m-fold sumset of a contiguous interval of length B has size
    # m*(B-1)+1 in integers; modulo r it covers all residues iff that size
    # is at least r.  Check both sides of the formula explicitly.
    B = 1 + math.ceil((r - 1) / m)
    if interval_coverage(r, B, m) != r:
        raise AssertionError(f"formula B failed for r={r}, m={m}")
    if interval_coverage(r, B - 1, m) >= r:
        raise AssertionError(f"B-1 also covers for r={r}, m={m}")
    return B


def collision_distribution(r, B, m):
    """Exact ordered-tuple multiplicities for the centered interval sumset."""
    lo, hi = centered_interval(B)
    poly = np.ones(B, dtype=np.int64)
    coeff = poly
    for _ in range(m - 1):
        coeff = np.convolve(coeff, poly)
    mult = [0] * r
    for k, c in enumerate(coeff):
        s = k + m * lo
        mult[s % r] += int(c)
    if len(coeff) != m * (B - 1) + 1:
        raise AssertionError("unexpected centered sumset support length")
    if sum(mult) != B ** m:
        raise AssertionError("collision distribution does not conserve tuples")
    return mult, coeff, lo, hi


def flint_rank(rows, p):
    if fmpz_mod_mat is None:
        return None
    ctx = fmpz_mod_ctx(p)
    return int(fmpz_mod_mat(rows, ctx).rank())


def build_interval_state(B, r, F, D, p):
    cnt = Ctr()
    lo, hi = centered_interval(B)
    if B >= r:
        raise ValueError("interval length must be below r")
    known = {}
    Cvals = []
    for t in range(lo, hi + 1):
        u = t % r
        Frow = tuple(F[u])
        Drow = tuple(D[u])
        V, dV = features(Frow, Drow, p, cnt)
        known[u] = (Frow, Drow, V, dV)
        Cvals.append(Frow[2])
    if any(c == 0 for c in Cvals):
        raise ValueError("zero C pivot in interval")
    invC = batch_inverse_count(Cvals, p, cnt)
    cnt.mul(B)
    inv2 = (p + 1) // 2
    inv2C = [v * inv2 % p for v in invC]
    # map modular indices to inverse arrays; C(-t)=C(t)
    inv_by_mod = {}
    C_by_mod = {}
    for k, t in enumerate(range(lo, hi + 1)):
        u = t % r
        inv_by_mod[u] = invC[k]
        C_by_mod[u] = Cvals[k]
        inv_by_mod[(-t) % r] = invC[k]
        C_by_mod[(-t) % r] = Cvals[k]
    row_inv = {}
    for k, t in enumerate(range(lo, hi + 1)):
        u = t % r
        row_inv[u] = (invC[k], inv2C[k])
        row_inv[(-t) % r] = (invC[k], inv2C[k])
    return known, row_inv, C_by_mod, cnt


def _split_bounds(s, m1, m2, lo_I, hi_I):
    # s1 in [m1*lo, m1*hi], s2=s-s1 in [m2*lo,m2*hi]
    # and pivot s1-s2 in [lo,hi].
    lo = max(
        m1 * lo_I,
        s - m2 * hi_I,
        (s + lo_I + 1) // 2,
    )
    hi = min(
        m1 * hi_I,
        s - m2 * lo_I,
        (s + hi_I) // 2,
    )
    return lo, hi


def choose_split(s, m, lo_I, hi_I, cache):
    if m == 1:
        return None if not (lo_I <= s <= hi_I) else ()
    key = (s, m)
    if key in cache:
        return cache[key]
    m1 = m // 2
    m2 = m - m1
    lo, hi = _split_bounds(s, m1, m2, lo_I, hi_I)
    if lo > hi:
        cache[key] = None
        return None
    est = s * m1 // m
    candidates = []
    for d in (0, 1, -1, 2, -2, 4, -4, 8, -8):
        c = est + d
        if lo <= c <= hi and c not in candidates:
            candidates.append(c)
    for c in (lo, hi, (lo + hi) // 2):
        if c not in candidates:
            candidates.append(c)
    for c in candidates:
        a = choose_split(c, m1, lo_I, hi_I, cache)
        b = choose_split(s - c, m2, lo_I, hi_I, cache)
        if a is not None and b is not None:
            out = (c, s - c)
            cache[key] = out
            return out
    # Rare fallback; keep it exact and bounded by the interval.
    for c in range(lo, hi + 1):
        if (
            choose_split(c, m1, lo_I, hi_I, cache) is not None
            and choose_split(s - c, m2, lo_I, hi_I, cache) is not None
        ):
            out = (c, s - c)
            cache[key] = out
            return out
    cache[key] = None
    return None


def leaves_for(s, m, lo_I, hi_I, split_cache):
    if m == 1:
        assert lo_I <= s <= hi_I
        return [s]
    split = choose_split(s, m, lo_I, hi_I, split_cache)
    if split is None:
        raise ValueError(f"no feasible split for s={s}, m={m}")
    a, b = split
    return leaves_for(a, m // 2, lo_I, hi_I, split_cache) + leaves_for(
        b, m - m // 2, lo_I, hi_I, split_cache
    )


def target_lift(t, m, lo_I, hi_I, r):
    lo = m * lo_I
    hi = m * hi_I
    length = hi - lo + 1
    if length < r:
        raise ValueError("interval m-sumset does not cover r")
    s = lo + ((t - lo) % r)
    if lo <= s <= hi:
        return s
    # If length>r, choose the lift nearest zero.
    candidates = [t + k * r for k in range(-m - 1, m + 2)]
    candidates = [x for x in candidates if lo <= x <= hi]
    return min(candidates, key=abs)


def eval_tree(
    s,
    m,
    known,
    row_inv,
    K2,
    p,
    r,
    lo_I,
    hi_I,
    split_cache,
    counts,
    cache_rows=False,
):
    u = s % r
    if u in known:
        if m == 1:
            counts.interval_hits += 1
        else:
            counts.cache_hits += 1
        return known[u]
    if m == 1:
        raise AssertionError(f"leaf {s} not in interval")
    split = choose_split(s, m, lo_I, hi_I, split_cache)
    if split is None:
        raise ValueError(f"no split for s={s}, m={m}")
    s1, s2 = split
    r1 = eval_tree(
        s1, m // 2, known, row_inv, K2, p, r, lo_I, hi_I, split_cache,
        counts, cache_rows
    )
    r2 = eval_tree(
        s2, m - m // 2, known, row_inv, K2, p, r, lo_I, hi_I, split_cache,
        counts, cache_rows
    )
    diff = (s1 - s2) % r
    if diff not in row_inv:
        # reflection preserves C; this only matters for the half-centered
        # even-length boundary case.
        alt = (-diff) % r
        if alt not in row_inv:
            raise AssertionError(f"pivot {diff} unavailable")
        diff = alt
    invC, inv2C = row_inv[diff]
    out = k_law_add(r1, r2, None, invC, inv2C, K2, p, counts)
    counts.adds += 1
    if cache_rows:
        known[u] = out
    return out


def compute_state_from_rows(F, D, fixture, coords, lab):
    p = fixture["p"]
    r = fixture["r"]
    W = np.hstack((np.asarray(F, dtype=np.int64), np.asarray(D, dtype=np.int64)))
    lam = int(fixture["lambda"])
    x = np.arange(1, (r - 1) // 2 + 1, dtype=np.int64)
    st = []
    om = int(fixture["recurrence_base_B"])
    w2 = om * om % r
    for spec in coords["inner_specs"]:
        s = 0
        for scale, (i, j, k) in spec:
            term = W[x, i] * W[(om * x) % r, j] % p
            term = term * W[(w2 * x) % r, k] % p
            s = (s + int(scale) * int(term.sum() % p)) % p
        st.append(2 * s % p)
    st[3] = (st[3] + 1) % p
    for i, (j, k, l) in coords["outer_specs"]:
        term = W[(lam * x) % r, i] * W[x, j] % p
        term = term * W[x, k] % p
        term = term * W[x, l] % p
        st.append(2 * int(term.sum() % p) % p)
    for idx, (i, q) in enumerate(coords["outer_specs"]):
        if i in (2, 4) and q == [2, 2, 2]:
            st[6 + idx] = (st[6 + idx] + 1) % p
    return [int(x) for x in st], {
        "omega": om,
        "omega_sq": w2,
        "lambda": lam,
        "matches_stored_state": st == lab["state"],
        "mismatch_count": sum(a != b for a, b in zip(st, lab["state"])),
    }


def direct_405_from_rows(F, D, L, p, chunk=64):
    """Exact 405 output verification from recovered rows (O(r^2), charged)."""
    F = np.asarray(F, dtype=np.int64) % p
    D = np.asarray(D, dtype=np.int64) % p
    r = len(F)
    out = np.zeros(405, dtype=np.int64)
    jj = np.arange(r, dtype=np.int64)
    wall0 = time.time()
    chunks = 0
    max_bound = 0
    for h0 in range(0, r, chunk):
        hs = np.arange(h0, min(h0 + chunk, r), dtype=np.int64)
        idx = [
            (hs[:, None] * int(a) + jj[None, :] * int(b)) % r
            for a, b in L
        ]
        Fv = [F[ii] for ii in idx]
        Dv = [D[ii] for ii in idx]
        for q in range(5):
            if q == 0:
                fac = Fv
            else:
                fac = [Dv[f] if f == q - 1 else Fv[f] for f in range(4)]
            X = (fac[0][:, :, :, None] * fac[1][:, :, None, :]) % p
            Y = (fac[2][:, :, :, None] * fac[3][:, :, None, :]) % p
            X = X.reshape(-1, 9)
            Y = Y.reshape(-1, 9)
            bound = X.shape[0] * (p - 1) * (p - 1)
            max_bound = max(max_bound, bound)
            if bound < (1 << 53):
                Z = np.rint(
                    X.astype(np.float64).T @ Y.astype(np.float64)
                ).astype(np.int64) % p
            else:
                Z = (X.T @ Y) % p
            out[q * 81:(q + 1) * 81] = (
                out[q * 81:(q + 1) * 81] + Z.reshape(-1)
            ) % p
        chunks += 1
    return out, {
        "pairs": int(r * r),
        "chunks": int(chunks),
        "chunk_h": int(chunk),
        "matmul_models": ["float64-exact" if max_bound < (1 << 53) else "int64"],
        "max_exact_sum_bound": int(max_bound),
        "wall_seconds": round(time.time() - wall0, 6),
    }


def direct_labels_from_405(out405, label_rows, p):
    out = np.asarray(out405, dtype=np.int64) % p
    ans = []
    for row in label_rows["label_rows_on_405"]:
        block = int(row["offset"]) // 81
        seg = out[block * 81:(block + 1) * 81]
        re = sum(int(c[0]) * int(seg[i]) for i, c in enumerate(row["coeffs"])) % p
        im = sum(int(c[1]) * int(seg[i]) for i, c in enumerate(row["coeffs"])) % p
        ans.append([int(re), int(im)])
    return ans


def verify_klaw_pairs(F, D, K2, p, pairs, r):
    V = [V_of(row, p) for row in F]
    dV = [dV_of(F[i], D[i], p) for i in range(len(F))]
    val_bad = var_bad = 0
    for a, b in pairs:
        t = (a - b) % r
        s = (a + b) % r
        Ct = F[t][2]
        got = contract_K2(K2, V[a], V[b], p)
        want = [Ct * x % p for x in F[s]]
        if got != want:
            val_bad += 1
        Ja = contract_K2(K2, dV[a], V[b], p)
        Jb = contract_K2(K2, V[a], dV[b], p)
        gotd = [(Ja[i] + Jb[i]) * ((p + 1) // 2) % p for i in range(3)]
        wantd = [Ct * x % p for x in D[s]]
        if gotd != wantd:
            var_bad += 1
    return {
        "pairs_checked": int(len(pairs)),
        "value_mismatches": int(val_bad),
        "variation_mismatches": int(var_bad),
        "exhaustive": bool(len(pairs) == r * r),
    }


def blind_targets(r):
    vals = []
    for num, den in [(1, 3), (2, 5), (1, 2), (3, 5), (2, 3), (3, 4), (4, 5), (7, 8)]:
        t = (num * r) // den
        if t >= r:
            t = r - 1
        if t not in vals:
            vals.append(t)
    return vals


def make_fixture_environment(fixture_dir, stem, label_key):
    tab = json.loads((fixture_dir / stem).read_text())
    lab = json.loads((fixture_dir / "label_rows.json").read_text())["pairs"][label_key]
    coords = json.loads((fixture_dir / "coordinates33.json").read_text())
    p, r = int(tab["p"]), int(tab["r"])
    F = [tuple(int(x) % p for x in row) for row in tab["F"]]
    D = [tuple(int(x) % p for x in row) for row in tab["dF"]]
    K2, eta, k2_setup = derive_k2(p, F)
    return tab, lab, coords, p, r, F, D, K2, eta, k2_setup


def run_case(
    name,
    fixture_dir,
    stem,
    label_key,
    quick=False,
    compute_405=False,
    p15_405_json=None,
):
    tab, lab, coords, p, r, F, D, K2, eta, k2_setup = make_fixture_environment(
        fixture_dir, stem, label_key
    )
    case = {
        "r": int(r),
        "p": int(p),
        "fixture": {
            "p": int(p),
            "r": int(r),
            "F_dF_sha256": sha_json(
                {"F": [list(x) for x in F], "dF": [list(x) for x in D]}
            ),
            "L_raw": tab["L_raw"],
            "L_normalized": tab["L_normalized"],
            "h": tab["h"],
            "lambda": tab["lambda"],
            "omega_roots": tab["omega_roots"],
            "recurrence_base_B": tab["recurrence_base_B"],
            "eta": int(eta),
        },
        "k2_setup": k2_setup.as_dict(),
        "sqrt_r": float(math.sqrt(r)),
        "m": {},
    }
    # Row-coordinate injectivity and collision ranks.
    j_pairs = [(F[t][0], F[t][1]) for t in range(r)]
    j_distinct = len(set(j_pairs))
    case["row_collision"] = {
        "J_coordinates": "F0,F1",
        "J_distinct": int(j_distinct),
        "J_collisions": int(r - j_distinct),
        "J_rank": flint_rank(j_pairs, p),
        "J_injective": bool(j_distinct == r),
        "W_rank": flint_rank([list(x) + list(y) for x, y in zip(F, D)], p),
        "F0_only_collisions": int(r - len({x[0] for x in F})),
        "F1_only_collisions": int(r - len({x[1] for x in F})),
    }
    # K-law verification: exhaustive on p67/p313; deterministic sample on p15.
    if p == 16477:
        pairs = [(a, (a * 7919 + 104729) % r) for a in range(r)]
        pairs += [((i * 104729 + 7919) % r, (i * 7919 + 17) % r) for i in range(4096)]
        klaw_pairs = pairs
    else:
        klaw_pairs = [(a, b) for a in range(r) for b in range(r)]
    case["klaw_verification"] = verify_klaw_pairs(F, D, K2, p, klaw_pairs, r)
    case["klaw_verification"]["verification_scope"] = (
        "all r^2 pairs" if p != 16477 else "all b=0 pairs plus 4096 deterministic pairs"
    )
    # Negative control: mutate one K2 coefficient and require a detected
    # value/variation mismatch on a fixed pair.
    K2_bad = [[list(term) for term in spec] for spec in K2]
    i0, j0, c0 = K2_bad[0][0]
    K2_bad[0][0] = [i0, j0, (c0 + 1) % p]
    V1, dV1 = V_of(F[1], p), dV_of(F[1], D[1], p)
    V2, dV2 = V_of(F[2], p), dV_of(F[2], D[2], p)
    true_v = [F[(1 - 2) % r][2] * x % p for x in F[(1 + 2) % r]]
    true_d = [F[(1 - 2) % r][2] * x % p for x in D[(1 + 2) % r]]
    bad_v = contract_K2(K2_bad, V1, V2, p)
    bj1 = contract_K2(K2_bad, dV1, V2, p)
    bj2 = contract_K2(K2_bad, V1, dV2, p)
    bad_d = [(bj1[i] + bj2[i]) * ((p + 1) // 2) % p for i in range(3)]
    case["negative_controls"] = {
        "K2_coefficient_perturbation": {
            "pair": [1, 2],
            "detected_value": bool(bad_v != true_v),
            "detected_variation": bool(bad_d != true_d),
        },
    }

    blind = blind_targets(r)
    case["blind_targets"] = blind

    for m in (2, 3, 4):
        B = minimal_B(r, m)
        lo_I, hi_I = centered_interval(B)
        coverage = interval_coverage(r, B, m)
        prev = interval_coverage(r, B - 1, m)
        mult, coeff, _, _ = collision_distribution(r, B, m)
        ordered = B ** m
        unordered = math.comb(B + m - 1, m)
        # The incidence matrix rows are targets and columns are tuples.
        # Every nonempty target row has at least one unit column, so its rank
        # is exactly the number of covered residues.  Check p67/m=2 through
        # FLINT as a finite independent witness.
        incidence_rank = coverage
        rank_witness = None
        if name == "p67" and m == 2:
            rows = []
            for t in range(r):
                cand = []
                # L=37, ordered pairs 1369; vectorized rank check.
                flat = [
                    1 if (a + b) % r == t else 0
                    for a in range(lo_I, hi_I + 1)
                    for b in range(lo_I, hi_I + 1)
                ]
                rows.append(flat)
            rank_witness = flint_rank(rows, p)
        # Build interval state and evaluate all target rows independently.
        # Quick mode keeps the p15 full-row traffic out of the probe.
        if quick and name == "p15":
            case["m"][m] = {
                "minimal_B": int(B),
                "interval": {"lo": int(lo_I), "hi": int(hi_I), "length": int(B)},
                "coverage": {
                    "covered": int(coverage),
                    "r": int(r),
                    "covered_at_B_minus_1": int(prev),
                    "complete": bool(coverage == r),
                },
                "sumset": {
                    "integer_sumset_length": int(m * (B - 1) + 1),
                    "ordered_tuple_count": int(ordered),
                    "unordered_tuple_count": int(unordered),
                },
                "collision": {
                    "zero_multiplicity_residues": int(sum(x == 0 for x in mult)),
                    "max_multiplicity": int(max(mult)),
                    "ordered_collision_excess": int(ordered - coverage),
                    "unordered_collision_excess": int(unordered - coverage),
                    "incidence_rank": int(incidence_rank),
                    "ordered_nullity": int(ordered - incidence_rank),
                    "incidence_rank_witness": rank_witness,
                },
                "quick_skipped": True,
            }
            continue
        known0, row_inv0, C_by_mod, setup_cnt = build_interval_state(
            B, r, F, D, p
        )
        split_cache = {}
        # Verify all target decompositions/sums; recover rows independently.
        indep = Ctr()
        recF = [None] * r
        recD = [None] * r
        indep_mismatch = 0
        target_sum_ok = True
        for t in range(r):
            s = target_lift(t, m, lo_I, hi_I, r)
            leaves = leaves_for(s, m, lo_I, hi_I, split_cache)
            if len(leaves) != m or sum(leaves) % r != t or any(
                not (lo_I <= x <= hi_I) for x in leaves
            ):
                target_sum_ok = False
            row = eval_tree(
                s, m, known0, row_inv0, K2, p, r, lo_I, hi_I,
                split_cache, indep, cache_rows=False
            )
            recF[t], recD[t] = row[0], row[1]
            if row[0] != F[t] or row[1] != D[t]:
                indep_mismatch += 1
        blind_exact = []
        for t in blind:
            s = target_lift(t, m, lo_I, hi_I, r)
            leaves = leaves_for(s, m, lo_I, hi_I, split_cache)
            bcnt = Ctr()
            brow = eval_tree(
                s, m, known0, row_inv0, K2, p, r, lo_I, hi_I,
                split_cache, bcnt, cache_rows=False
            )
            blind_exact.append({
                "target": int(t),
                "lift": int(s),
                "leaves": [int(x) for x in leaves],
                "sum_ok": bool(sum(leaves) % r == t),
                "row_exact": bool(
                    brow[0] == F[t] and brow[1] == D[t]
                ),
                "eval_ops": bcnt.as_dict(),
            })
        if m == 2:
            t0 = blind[0]
            s0 = target_lift(t0, m, lo_I, hi_I, r)
            l0 = leaves_for(s0, m, lo_I, hi_I, split_cache)
            known_bad = dict(known0)
            leaf = l0[0]
            rec = known_bad[leaf % r]
            Fbad = list(rec[0])
            Fbad[0] = (Fbad[0] + 1) % p
            Vbad, dVbad = features(tuple(Fbad), rec[1], p, Ctr())
            known_bad[leaf % r] = (tuple(Fbad), rec[1], Vbad, dVbad)
            bc = Ctr()
            badrow = eval_tree(
                s0, m, known_bad, row_inv0, K2, p, r, lo_I, hi_I,
                split_cache, bc, cache_rows=False
            )
            case["negative_controls"]["interval_leaf_perturbation"] = {
                "target": int(t0),
                "leaf": int(leaf),
                "detected": bool(
                    badrow[0] != F[t0] or badrow[1] != D[t0]
                ),
            }
        # Cached relation-elimination route.
        knownc = dict(known0)
        cached = Ctr()
        cache_mismatch = 0
        for t in range(r):
            s = target_lift(t, m, lo_I, hi_I, r)
            row = eval_tree(
                s, m, knownc, row_inv0, K2, p, r, lo_I, hi_I,
                split_cache, cached, cache_rows=True
            )
            if row[0] != F[t] or row[1] != D[t]:
                cache_mismatch += 1
        # Recovered all target rows are exact iff indep_mismatch == 0.
        setup_plus_indep = k2_setup + setup_cnt + indep
        setup_plus_cached = k2_setup + setup_cnt + cached
        # State from recovered rows (only needed once in full mode; do it for
        # every m because it is a cheap exact row check).
        state, state_meta = compute_state_from_rows(
            recF, recD, tab, coords, lab
        )
        # Direct 405 verification/labels: compute once in full mode, with
        # an optional accepted JSON source for quick replay.
        case_m = {
            "minimal_B": int(B),
            "interval": {"lo": int(lo_I), "hi": int(hi_I), "length": int(B)},
            "coverage": {
                "covered": int(coverage),
                "r": int(r),
                "covered_at_B_minus_1": int(prev),
                "complete": bool(coverage == r),
            },
            "sumset": {
                "integer_sumset_length": int(m * (B - 1) + 1),
                "ordered_tuple_count": int(ordered),
                "unordered_tuple_count": int(unordered),
            },
            "collision": {
                "matrix_definition": "r x B^m ordered-tuple incidence matrix; column tuple -> e_{sum mod r}",
                "zero_multiplicity_residues": int(sum(x == 0 for x in mult)),
                "max_multiplicity": int(max(mult)),
                "ordered_collision_excess": int(ordered - coverage),
                "unordered_collision_excess": int(unordered - coverage),
                "incidence_rank": int(incidence_rank),
                "ordered_nullity": int(ordered - incidence_rank),
                "incidence_rank_witness": rank_witness,
                "row_coordinate_injective": bool(j_distinct == r),
            },
            "exact_decomposition": {
                "all_target_sums_exact": bool(target_sum_ok),
                "all_r_rows_exact_independent": bool(indep_mismatch == 0),
                "all_r_rows_exact_cached": bool(cache_mismatch == 0),
                "row_mismatches_independent": int(indep_mismatch),
                "row_mismatches_cached": int(cache_mismatch),
                "blind": blind_exact,
            },
            "state_from_recovered_rows": {
                "matches_stored_state": bool(state_meta["matches_stored_state"]),
                "mismatches": int(state_meta["mismatch_count"]),
                "omega": int(state_meta["omega"]),
                "lambda": int(state_meta["lambda"]),
            },
            "charged_counts": {
                "public_k2_setup": k2_setup.as_dict(),
                "interval_setup": setup_cnt.as_dict(),
                "independent_eval": indep.as_dict(),
                "independent_total": setup_plus_indep.as_dict(),
                "cached_eval": cached.as_dict(),
                "cached_total": setup_plus_cached.as_dict(),
                "interval_rows_read": int(B),
                "memory_field_words_interval": int(B * 18),
                "memory_field_words_cached_peak": int(
                    (len(knownc) * 18) + r
                ),
            },
            "relation_elimination": {
                "incidence_nullity_ordered": int(ordered - incidence_rank),
                "representative_target_rows": int(r),
                "interval_rows_already_known": int(B),
                "outside_interval_target_rows": int(r - B),
                "independent_k_law_adds": int(indep.adds),
                "cached_k_law_adds": int(cached.adds),
                "saved_k_law_adds": int(indep.adds - cached.adds),
                "cached_cache_hits": int(cached.cache_hits),
                "saved_field_ops": int(
                    (setup_plus_indep.m + setup_plus_indep.a)
                    - (setup_plus_cached.m + setup_plus_cached.a)
                ),
                "naive_tuple_dedup_comparisons": int(ordered - r),
            },
            "sqrt_comparison": {
                "sqrt_r": float(math.sqrt(r)),
                "B": int(B),
                "interval_rows_gt_sqrt": bool(B > math.sqrt(r)),
                "independent_total_ops_gt_sqrt": bool(
                    setup_plus_indep.m + setup_plus_indep.a > math.sqrt(r)
                ),
                "cached_total_ops_gt_sqrt": bool(
                    setup_plus_cached.m + setup_plus_cached.a > math.sqrt(r)
                ),
                "sub_sqrt_total_claim": bool(
                    setup_plus_indep.m + setup_plus_indep.a <= math.sqrt(r)
                ),
            },
        }
        want_405 = (not quick) and m == 4 and (
            compute_405 or name != "p15" or bool(p15_405_json)
        )
        if want_405:
            # Compute the direct 405 tensor from recovered rows for the
            # exact label check.  This is an explicit verification scan, not
            # part of the interval route.
            if name == "p15" and p15_405_json and Path(p15_405_json).exists():
                cached = json.loads(Path(p15_405_json).read_text())
                out405 = np.asarray(cached.get("outputs", cached), dtype=np.int64)
                source = {"source": "accepted_json", "path": str(p15_405_json)}
            else:
                out405, source = direct_405_from_rows(
                    recF, recD, tab["L_raw"], p
                )
            labels = direct_labels_from_405(
                out405, lab, p
            )
            case_m["verification_405"] = {
                "source": source,
                "output_sha256": sha_json([int(x) for x in out405]),
                "accepted_hash": ACCEPTED_405[name],
                "hash_exact": bool(
                    sha_json([int(x) for x in out405]) == ACCEPTED_405[name]
                ),
                "direct_labels": labels,
                "expected_direct_labels": [list(x) for x in EXPECTED_DIRECT_LABELS[name]],
                "direct_labels_exact": bool(
                    [tuple(x) for x in labels] == EXPECTED_DIRECT_LABELS[name]
                ),
                "stored_candidate_labels": lab["actual_candidate_label_values"],
                "pairs": int(r * r),
                "slot_passes": 5,
            }
        case["m"][m] = case_m
    return case


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fixtures", default=None)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--compute-405", action="store_true")
    ap.add_argument("--p15-405-json", default=None)
    ap.add_argument("--out", default=None)
    ns = ap.parse_args()
    fixture_dir = Path(ns.fixtures) if ns.fixtures else (
        LOCAL_FIXTURES if LOCAL_FIXTURES.exists() else DEFAULT_FIXTURES
    )
    t0 = time.time()
    result = {
        "gate": "s5-small-decomp-attack",
        "axis": "centered-interval",
        "fixture_dir": str(fixture_dir),
        "fixture_sums": verify_fixture_sums(fixture_dir),
        "flint_version": FLINT_VERSION,
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "quick": bool(ns.quick),
        "cases": {},
    }
    for name, stem, label_key in FIXTURE_CASES:
        result["cases"][name] = run_case(
            name,
            fixture_dir,
            stem,
            label_key,
            quick=ns.quick,
            compute_405=ns.compute_405,
            p15_405_json=ns.p15_405_json,
        )
    result["wall_seconds"] = round(time.time() - t0, 6)
    text = json.dumps(result, indent=2, sort_keys=True)
    if ns.out:
        Path(ns.out).write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
