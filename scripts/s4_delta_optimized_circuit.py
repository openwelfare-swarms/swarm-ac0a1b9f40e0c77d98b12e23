#!/usr/bin/env python3
"""Optimized Delta_n bucket/collision circuit and 405-output parity.

Task: s4-delta-optimized-circuit.

Implements the official-Astra clean-scratch reconstruction:
  * bucket (u,b) hash for n=130 (a = 26*g + u): 1066 buckets, max size 8,
    125 private buckets of aggregate width 897, 42 paired buckets, 399
    singletons; exhaustive partition of all 26*130 pairs;
  * bucketed four-index Delta_n: P_H = sum_{(w,j) in H} X_{wjd} Y_{wcd},
    multiply by Z, subtract the off-target collisions, dot against D;
  * 405-output reuse: 27 ordinary triples + 81 single-replacement triples
    dotted against 6 / 3 fourth-factor variants = 162 + 243 = 405 dots;
  * exact digit reduction X,Y <-> (a,b,c,d,k) and parity vs direct plane sums
    on actual frames p19..p313, plus a bounded p15 probe;
  * negative controls: collision-subtraction omission, missing-row overlap
    removal, table perturbation, dropped derivative replacement, and the
    all-ones uncorrected count.

No 100x / 256-bit claim.  Finite p15 schoolbook counts remain > r^2; the
r^(553/288+o(1)) = r^(1.920139+o(1)) exponent is the advisor's asymptotic
rectangular-MM bound, not a measured finite reduction.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import resource
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import check_formal as cf
import geom_e2e_full as full
import s3_scalable_b as sb

CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    {"name": "larger_p1033_r1087", "p": 1033, "A": 0, "B": 5, "P": (1, 218), "r": 1087, "t": 7},
    {"name": "p15_p16477_r16693", "p": 16477, "A": 0, "B": 2, "P": (14928, 11036), "r": 16693, "t": 7},
]


# ---------------------------------------------------------------------------
# direction normalization and scaling (vendor of accepted brine 32b71ee)
# ---------------------------------------------------------------------------

def _solve_2x2(col0, col1, target, r):
    a0, b0 = col0
    a1, b1 = col1
    t0, t1 = target
    det = (a0 * b1 - a1 * b0) % r
    if det == 0:
        return None
    iv = pow(int(det), -1, r)
    return (int((t0 * b1 - t1 * a1) * iv % r), int((a0 * t1 - b0 * t0) * iv % r))


def normalize_directions(vmod, wmod, r):
    dirs = [(int(vmod[i]) % r, int(wmod[i]) % r) for i in range(4)]
    pair = None
    for i in range(4):
        for j in range(i + 1, 4):
            if (dirs[i][0] * dirs[j][1] - dirs[i][1] * dirs[j][0]) % r:
                pair = (i, j)
                break
        if pair:
            break
    assert pair is not None, "all four directions proportional"
    i0, i1 = pair
    rest = [i for i in range(4) if i not in pair]
    i2, i3 = rest[0], rest[1]
    A2, B2 = _solve_2x2(dirs[i0], dirs[i1], dirs[i2], r)
    A3, B3 = _solve_2x2(dirs[i0], dirs[i1], dirs[i3], r)
    assert A2 % r and A3 % r, "direction has zero X coefficient"
    s2 = B2 * pow(A2, -1, r) % r
    s3 = B3 * pow(A3, -1, r) % r
    delta = (s3 - s2) % r
    assert delta != 0, "proportional directions"
    n = math.isqrt(r)
    if n * n < r:
        n += 1
    lam = n * pow(delta, -1, r) % r
    s2p = lam * s2 % r
    s3p = lam * s3 % r
    t = (-s3p) % r
    assert (s2p + t + n) % r == 0
    assert (s3p + t) % r == 0
    inv_lam = pow(lam, -1, r)
    perm = (i0, i1, i2, i3)
    coeffs = (inv_lam % r, 1 % r, (A2 * inv_lam) % r, (A3 * inv_lam) % r)
    return perm, coeffs, int(t), int(n)


def scaled_tables(C, dC, perm, coeffs, r, p):
    """Slot-order scaled tables: [slot][component 0..5] (0..2 val, 3..5 deriv)."""
    xs = np.arange(r, dtype=np.int64)
    tabs = []
    for s in range(4):
        f = perm[s]
        idx = (xs * int(coeffs[s])) % r
        slot = []
        for i in range(3):
            slot.append(np.array(C[idx, i], dtype=np.int64) % p)
        for i in range(3):
            slot.append(np.array(dC[idx, i], dtype=np.int64) % p)
        tabs.append(slot)
    return tabs


# ---------------------------------------------------------------------------
# direct comparators
# ---------------------------------------------------------------------------

def direct_plane_scalar(T0, T1, T2, T3, r, p, t, n):
    """Direct sum over all X,Y in F_r for four slot tables (no digit reduction)."""
    X = np.arange(r, dtype=np.int64)[:, None]
    Y = np.arange(r, dtype=np.int64)[None, :]
    W = (X - (t + n) * Y) % r
    Z = (X - t * Y) % r
    v = T0[X] * T1[Y] % p
    v = v * T2[W] % p
    v = v * T3[Z] % p
    return int(v.sum() % p)


def direct_405(C, dC, vmod, wmod, r, p, chunk=200000):
    """Reference 5-channel x 81-coordinate direct full-box outputs (chunked)."""
    S_val = np.zeros(81, dtype=np.int64)
    Sd = [np.zeros(81, dtype=np.int64) for _ in range(4)]
    rows = max(1, chunk // r)
    jj_all = np.arange(r, dtype=np.int64)
    for h0 in range(0, r, rows):
        h_arr = np.arange(h0, min(r, h0 + rows), dtype=np.int64)
        hh = np.repeat(h_arr, r)
        jj = np.tile(jj_all, len(h_arr))
        us = np.stack([(hh * int(vmod[f]) + jj * int(wmod[f])) % r for f in range(4)], axis=1)
        for ch in range(5):
            arrs = [dC[us[:, f]] if ch == f + 1 else C[us[:, f]] for f in range(4)]
            T = arrs[0]
            for f in range(1, 4):
                T = np.einsum("...i,...j->...ij", T, arrs[f]).reshape(len(hh), -1) % p
            sacc = T.sum(axis=0, dtype=np.int64) % p
            if ch == 0:
                S_val = (S_val + sacc) % p
            else:
                Sd[ch - 1] = (Sd[ch - 1] + sacc) % p
    return S_val.reshape(3, 3, 3, 3), [x.reshape(3, 3, 3, 3) for x in Sd]


def direct_p15_multi_D(tabs, slot_index, D_variants, perm, coeffs, r, p, t, n, chunk_y=128):
    """Direct r^2 plane sums for a fixed triple in slot order and D variants.

    tabs: [slot][component 0..5]; slot_index = (c0,c1,c2); D_variants list of
    (slot3 component, output key) where output key is ('v',i3) or ('d',s3,i3).
    Returns (dict key->int, n_points).
    """
    c0, c1, c2 = slot_index
    T0 = tabs[0][c0]
    T1 = tabs[1][c1]
    T2 = tabs[2][c2]
    T3s = [tabs[3][c3] for (c3, _key) in D_variants]
    sums = [0 for _ in D_variants]
    Yall = np.arange(r, dtype=np.int64)
    for y0 in range(0, r, chunk_y):
        ys = Yall[y0:min(r, y0 + chunk_y)]
        X = np.arange(r, dtype=np.int64)[None, :]
        Y = ys[:, None]
        W = (X - (t + n) * Y) % r
        Z = (X - t * Y) % r
        base = T0[X] * T1[Y] % p
        base = base * T2[W] % p
        for j, T3 in enumerate(T3s):
            sums[j] = (sums[j] + int((base * T3[Z] % p).sum() % p)) % p
    return {key: sums[j] for j, (_c3, key) in enumerate(D_variants)}, r * r


# ---------------------------------------------------------------------------
# advisor n=130 hash and generic collision hash
# ---------------------------------------------------------------------------

def _v_of_b(b):
    d = [(b // 25) % 5, (b // 5) % 5, b % 5]
    return d + [(-sum(d)) % 5]


def build_advisor_hash_130():
    """Reconstructed shy-hash for n=130: a = 26*g + u, g<5, u<26."""
    n = 130
    M = 26
    G = 5
    buckets = []
    # shared non-matching keys (sum(k) != 0)
    shared = defaultdict(list)
    for b in range(125):
        v = _v_of_b(b)
        for u in range(20):
            i, x = divmod(u, 5)
            if x != v[i]:
                k = list(v)
                k[i] = x
                shared[tuple(k)].append((u, b))
    for k, items in sorted(shared.items()):
        buckets.append(sorted(items))
    # private buckets per column b < 125
    private_buckets = []
    for b in range(125):
        v = _v_of_b(b)
        priv = [5 * i + v[i] for i in range(4)]
        if b % 2 == 0:
            priv += [20, 21, 22]
        else:
            priv += [23, 24, 25]
        if b < 22:
            priv.append(23 - 3 * (b % 2))
        items = sorted((u, b) for u in priv)
        buckets.append(items)
        private_buckets.append(items)
    # paired remaining rows across consecutive even/odd columns 22..49
    def remaining_rows_20_25(b):
        v = _v_of_b(b)
        priv = set(5 * i + v[i] for i in range(4))
        if b % 2 == 0:
            priv |= {20, 21, 22}
        else:
            priv |= {23, 24, 25}
        if b < 22:
            priv.add(23 - 3 * (b % 2))
        return [u for u in range(20, 26) if u not in priv]

    placed = set()
    for items in buckets:
        placed |= set(items)
    pair_buckets = []
    for b in range(22, 50, 2):
        re = remaining_rows_20_25(b)
        ro = remaining_rows_20_25(b + 1)
        for ue in re:
            for uo in ro:
                if ue % 3 == uo % 3:
                    items = sorted([(ue, b), (uo, b + 1)])
                    buckets.append(items)
                    pair_buckets.append(items)
                    placed |= set(items)
    # remaining rows in b<125 are singletons
    singletons = []
    for b in range(125):
        for u in remaining_rows_20_25(b):
            if (u, b) not in placed:
                buckets.append([(u, b)])
                singletons.append((u, b))
                placed.add((u, b))
    # b >= 125: all singleton
    for b in range(125, n):
        for u in range(26):
            buckets.append([(u, b)])
            singletons.append((u, b))
            placed.add((u, b))
    assert len(placed) == 26 * n, f"hash coverage {len(placed)} != {26*n}"
    # no duplicates
    flat = [it for H in buckets for it in H]
    assert len(flat) == len(set(flat)) == 26 * n
    sizes = Counter(len(H) for H in buckets)
    metrics = {
        "n": n, "M": M, "G": G,
        "buckets": len(buckets),
        "pairs": len(flat),
        "max_bucket_size": max(len(H) for H in buckets),
        "size_histogram": {str(k): int(v) for k, v in sorted(sizes.items())},
        "private_buckets": len(private_buckets),
        "private_width_sum": int(sum(len(H) for H in private_buckets)),
        "paired_buckets": len(pair_buckets),
        "singletons": len(singletons),
        "sum_H_size": int(sum(len(H) for H in buckets)),
        "sum_H_size_sq": int(sum(len(H) ** 2 for H in buckets)),
        "ordered_offtarget_pairs": int(sum(len(H) * (len(H) - 1) for H in buckets)),
        "advisor_hint_buckets": 1066,
        "advisor_hint_width": 897,
        "matches_hint": bool(len(buckets) == 1066 and sum(len(H) for H in private_buckets) == 897
                             and max(len(H) for H in buckets) == 8),
    }
    return M, G, buckets, metrics


def build_generic_hash(n, mode="pair_b"):
    """Generic partition for small n: M=n, G=1, rows u=a.

    mode='singleton': no collisions (control).
    mode='pair_b': buckets {(u,2j),(u,2j+1)} (size 2, tests collision correction).
    mode='pair_u': buckets {(2i,b),(2i+1,b)} (size 2).
    """
    M = n
    G = 1
    buckets = []
    if mode == "singleton":
        for u in range(n):
            for b in range(n):
                buckets.append([(u, b)])
    elif mode == "pair_b":
        for u in range(n):
            for b in range(0, n, 2):
                buckets.append([(u, b), (u, b + 1)] if b + 1 < n else [(u, b)])
    elif mode == "pair_u":
        for u in range(0, n, 2):
            for b in range(n):
                buckets.append([(u, b), (u + 1, b)] if u + 1 < n else [(u, b)])
    else:
        raise ValueError(mode)
    buckets = [sorted(H) for H in buckets]
    metrics = {
        "n": n, "mode": mode, "M": M, "G": G,
        "buckets": len(buckets),
        "pairs": sum(len(H) for H in buckets),
        "max_bucket_size": max(len(H) for H in buckets),
        "ordered_offtarget_pairs": int(sum(len(H) * (len(H) - 1) for H in buckets)),
    }
    assert metrics["pairs"] == n * n and len(set(it for H in buckets for it in H)) == n * n
    return M, G, buckets, metrics


# ---------------------------------------------------------------------------
# bucketed Delta_n scalar circuit (one triple, both carries)
# ---------------------------------------------------------------------------

def bucketed_delta_scalar(S0, S1, S2, S3, n, r, p, t, M, G, buckets,
                          skip_correction=False, drop_pair=None, counts=False):
    """Exact Delta_n for four slot tables via bucket/correction circuit.

    S0(X), S1(Y), S2(W), S3(Z) are length-r tables.  Returns (value, counts).
    drop_pair: optional (u,b) removed from the bucket partition (overlap-removal
    negative control).
    """
    # guard for int64 accumulation: every intermediate sum is at most a bucket
    # size (<=8) of products; n=130 and p<=16477 is far below 2^63.
    assert p * p * max(8, n) < (1 << 63), "int64 overflow guard"
    ua = np.arange(M, dtype=np.int64)
    ba = np.arange(n, dtype=np.int64)
    ca = np.arange(n, dtype=np.int64)
    da = np.arange(n, dtype=np.int64)
    # precompute index grids for one (M,n,n) X/Y/D and (n,n,n) Z
    ux = ua[:, None, None]; bx = ba[None, :, None]; dx = da[None, None, :]
    uy = ua[:, None, None]; cy = ca[None, :, None]; dy = da[None, None, :]
    bz = ba[:, None, None]; cz = ca[None, :, None]; dz = da[None, None, :]
    ud = ua[:, None, None]; bd = ba[None, :, None]; cd = ca[None, None, :]
    cnt = {"P": 0, "stage2": 0, "corr": 0, "dot": 0}
    total = 0
    for k in (0, 1):
        ell_idx = cz + dz - k * n  # (1,n,n)
        valid_ell = (ell_idx >= 0) & (ell_idx < n)
        for g in range(G):
            abase = M * g
            argX = (abase + ux - n * (dx - k * n) - (t + n) * n * bx) % r
            X = S2[argX] % p
            argY = (abase + uy + n * cy + t * (cy + dy - k * n)) % r
            Y = S0[argY] % p
            Y = np.where((abase + uy + n * cy) < r, Y, 0)
            Yall = n * bz + ell_idx
            validZ = valid_ell & (Yall < r)
            Z = np.where(validZ, S1[Yall % r] % p, 0)
            D = S3[(abase + ud + n * cd - t * n * bd) % r] % p
            for H0 in buckets:
                H = H0
                if drop_pair is not None:
                    H = [it for it in H0 if it != drop_pair]
                    if not H:
                        continue
                # P[c,d]
                P = np.zeros((n, n), dtype=np.int64)
                for (w, j) in H:
                    P = (P + X[w, j, :][None, :] * Y[w, :, :]) % p
                    cnt["P"] += n * n
                for (u0, b0) in H:
                    T = np.einsum("cd,cd->c", P, Z[b0, :, :]) % p
                    cnt["stage2"] += n * n
                    if not skip_correction:
                        for (w, j) in H:
                            if (w, j) == (u0, b0):
                                continue
                            corr = np.einsum("d,cd,cd->c", X[w, j, :], Y[w, :, :], Z[b0, :, :])
                            T = (T - corr) % p
                            cnt["corr"] += n * n
                    total = (total + int(np.dot(T, D[u0, b0, :]) % p)) % p
                    cnt["dot"] += n
    return int(total), cnt


def bucketed_delta_multi_D(S0, S1, S2, D_list, n, r, p, t, M, G, buckets,
                           skip_correction=False, counts=False):
    """Bucketed Delta_n for one triple and several fourth-factor D variants.

    Computes T once and dots against each D variant in D_list (length r).
    Returns (list of values, counts).
    """
    assert p * p * max(8, n) < (1 << 63), "int64 overflow guard"
    ua = np.arange(M, dtype=np.int64)
    ba = np.arange(n, dtype=np.int64)
    ca = np.arange(n, dtype=np.int64)
    da = np.arange(n, dtype=np.int64)
    ux = ua[:, None, None]; bx = ba[None, :, None]; dx = da[None, None, :]
    uy = ua[:, None, None]; cy = ca[None, :, None]; dy = da[None, None, :]
    bz = ba[:, None, None]; cz = ca[None, :, None]; dz = da[None, None, :]
    ud = ua[:, None, None]; bd = ba[None, :, None]; cd = ca[None, None, :]
    cnt = {"P": 0, "stage2": 0, "corr": 0, "dot": 0}
    totals = [0 for _ in D_list]
    for k in (0, 1):
        ell_idx = cz + dz - k * n
        valid_ell = (ell_idx >= 0) & (ell_idx < n)
        for g in range(G):
            abase = M * g
            X = S2[(abase + ux - n * (dx - k * n) - (t + n) * n * bx) % r] % p
            Y = S0[(abase + uy + n * cy + t * (cy + dy - k * n)) % r] % p
            Y = np.where((abase + uy + n * cy) < r, Y, 0)
            Yall = n * bz + ell_idx
            Z = np.where(valid_ell & (Yall < r), S1[Yall % r] % p, 0)
            Ds = [D[(abase + ud + n * cd - t * n * bd) % r] % p for D in D_list]
            for H in buckets:
                P = np.zeros((n, n), dtype=np.int64)
                for (w, j) in H:
                    P = (P + X[w, j, :][None, :] * Y[w, :, :]) % p
                    cnt["P"] += n * n
                for (u0, b0) in H:
                    T = np.einsum("cd,cd->c", P, Z[b0, :, :]) % p
                    cnt["stage2"] += n * n
                    if not skip_correction:
                        for (w, j) in H:
                            if (w, j) == (u0, b0):
                                continue
                            corr = np.einsum("d,cd,cd->c", X[w, j, :], Y[w, :, :], Z[b0, :, :])
                            T = (T - corr) % p
                            cnt["corr"] += n * n
                    for vi, D in enumerate(Ds):
                        totals[vi] = (totals[vi] + int(np.dot(T, D[u0, b0, :]) % p)) % p
                        cnt["dot"] += n
    return [int(v) for v in totals], cnt


# ---------------------------------------------------------------------------
# 405 outputs: 27 ordinary + 81 replacement triples, 162+243 dots
# ---------------------------------------------------------------------------

def triple_table():
    """Return list of (kind, c0, c1, c2, p_combo, d_variants)."""
    # P combos are (c0,c2): 0..2 val, 3..5 deriv.
    p_list = []
    for c0 in range(3):
        for c2 in range(3):
            p_list.append((c0, c2))
    for c0 in range(3, 6):
        for c2 in range(3):
            p_list.append((c0, c2))
    for c0 in range(3):
        for c2 in range(3, 6):
            p_list.append((c0, c2))
    p_index = {pc: i for i, pc in enumerate(p_list)}
    triples = []
    # ordinary
    for c0 in range(3):
        for c1 in range(3):
            for c2 in range(3):
                triples.append((0, c0, c1, c2, p_index[(c0, c2)]))
    # replacement slot1 (deriv on slot1)
    for c0 in range(3):
        for c1 in range(3, 6):
            for c2 in range(3):
                triples.append((1, c0, c1, c2, p_index[(c0, c2)]))
    # replacement slot0
    for c0 in range(3, 6):
        for c1 in range(3):
            for c2 in range(3):
                triples.append((2, c0, c1, c2, p_index[(c0, c2)]))
    # replacement slot2
    for c0 in range(3):
        for c1 in range(3):
            for c2 in range(3, 6):
                triples.append((3, c0, c1, c2, p_index[(c0, c2)]))
    return triples, p_list


def compute_405_bucketed(tabs, n, r, p, t, M, G, buckets,
                         skip_correction=False, drop_pair=None,
                         limit_triples=None, counts_out=None):
    """Compute all 405 outputs in slot order with bucketed Delta_n.

    tabs: tabs[slot][component 0..5] length-r tables.
    Returns dict with out_val (3,3,3,3), out_deriv_slot (4,3,3,3,3) and counts.
    """
    triples, p_list = triple_table()
    if limit_triples is not None:
        triples = triples[:limit_triples]
    out_val = np.zeros((3, 3, 3, 3), dtype=np.int64)
    out_deriv = np.zeros((4, 3, 3, 3, 3), dtype=np.int64)
    counts = {"P": 0, "stage2": 0, "corr": 0, "dot": 0, "triples": 0, "dots": 0}
    ua = np.arange(M, dtype=np.int64)
    ba = np.arange(n, dtype=np.int64)
    ca = np.arange(n, dtype=np.int64)
    da = np.arange(n, dtype=np.int64)
    ux = ua[:, None, None]; bx = ba[None, :, None]; dx = da[None, None, :]
    uy = ua[:, None, None]; cy = ca[None, :, None]; dy = da[None, None, :]
    bz = ba[:, None, None]; cz = ca[None, :, None]; dz = da[None, None, :]
    ud = ua[:, None, None]; bd = ba[None, :, None]; cd = ca[None, None, :]
    # Precompute for each carry/g: Z for all 6 slot1 tables, D for all 6 slot3 tables
    for k in (0, 1):
        ell_idx = cz + dz - k * n
        valid_ell = (ell_idx >= 0) & (ell_idx < n)
        Yall = n * bz + ell_idx
        validZ = valid_ell & (Yall < r)
        Zarg = Yall % r
        for g in range(G):
            abase = M * g
            Xarg = (abase + ux - n * (dx - k * n) - (t + n) * n * bx) % r
            Yarg = (abase + uy + n * cy + t * (cy + dy - k * n)) % r
            Ybase = (abase + uy + n * cy) < r
            Darg = (abase + ud + n * cd - t * n * bd) % r
            # gather per slot table: X by slot2 comp c2, Y by slot0 comp c0, Z, D
            # compute all 27 P combos per bucket
            for H0 in buckets:
                H = H0
                if drop_pair is not None:
                    H = [it for it in H0 if it != drop_pair]
                    if not H:
                        continue
                s = len(H)
                # Xe[r, c2, d] for entries in H (w,j)
                w_idx = np.array([w for (w, j) in H], dtype=np.int64)
                j_idx = np.array([j for (w, j) in H], dtype=np.int64)
                Xe = np.stack([tabs[2][c2][Xarg[w_idx, j_idx, :]] % p for c2 in range(6)], axis=1)
                # Ye[r, c0, c, d]
                Ye = np.stack([
                    np.where(Ybase[w_idx, :, 0][:, :, None],
                             tabs[0][c0][Yarg[w_idx, :, :]] % p, 0)
                    for c0 in range(6)
                ], axis=1)
                # Precompute P for all 27 combos
                P_all = np.zeros((len(p_list), n, n), dtype=np.int64)
                for pc, (c0, c2) in enumerate(p_list):
                    P = np.zeros((n, n), dtype=np.int64)
                    for rr in range(s):
                        P = (P + Xe[rr, c2, :][None, :] * Ye[rr, c0, :, :]) % p
                    P_all[pc] = P
                    counts["P"] += s * n * n
                counts["triples"] += len(triples)
                for (u0, b0) in H:
                    # target index
                    tr = next(rr for rr, it in enumerate(H) if it == (u0, b0))
                    # Z target for all 6 slot1 comps
                    Zt = np.stack([
                        np.where(validZ[b0], tabs[1][c1][Zarg[b0]] % p, 0)
                        for c1 in range(6)
                    ], axis=0)  # (6,n,n)
                    # D target for all 6 slot3 comps
                    Dt = np.stack([tabs[3][c3][Darg[u0, b0, :]] % p for c3 in range(6)], axis=0)
                    for (kind, c0, c1, c2, pc) in triples:
                        # stage2
                        T = np.einsum("cd,cd->c", P_all[pc], Zt[c1]) % p
                        counts["stage2"] += n * n
                        if not skip_correction:
                            for rr in range(s):
                                if rr == tr:
                                    continue
                                corr = np.einsum("d,cd,cd->c", Xe[rr, c2, :], Ye[rr, c0, :, :], Zt[c1])
                                T = (T - corr) % p
                                counts["corr"] += n * n
                        if kind == 0:
                            # value channel: slot3 val comp 0..2
                            for i3 in range(3):
                                out_val[c0, c1, c2, i3] = (out_val[c0, c1, c2, i3] + int(np.dot(T, Dt[i3]) % p)) % p
                                counts["dot"] += n
                            # derivative slot3: slot3 deriv comp 3..5
                            for i3 in range(3):
                                out_deriv[3, c0, c1, c2, i3] = (out_deriv[3, c0, c1, c2, i3] + int(np.dot(T, Dt[3 + i3]) % p)) % p
                                counts["dot"] += n
                        elif kind == 1:
                            for i3 in range(3):
                                out_deriv[1, c0, c1 - 3, c2, i3] = (out_deriv[1, c0, c1 - 3, c2, i3] + int(np.dot(T, Dt[i3]) % p)) % p
                                counts["dot"] += n
                        elif kind == 2:
                            for i3 in range(3):
                                out_deriv[0, c0 - 3, c1, c2, i3] = (out_deriv[0, c0 - 3, c1, c2, i3] + int(np.dot(T, Dt[i3]) % p)) % p
                                counts["dot"] += n
                        else:
                            for i3 in range(3):
                                out_deriv[2, c0, c1, c2 - 3, i3] = (out_deriv[2, c0, c1, c2 - 3, i3] + int(np.dot(T, Dt[i3]) % p)) % p
                                counts["dot"] += n
            # end buckets
    counts["dots"] = counts["dot"]  # convenience
    return {"out_val_slot": out_val, "out_deriv_slot": out_deriv, "counts": counts}


def remap_slot_to_orig(out_val_slot, out_deriv_slot, perm):
    """Map slot-order outputs to original factor order."""
    out_val = np.zeros_like(out_val_slot)
    out_deriv = np.zeros_like(out_deriv_slot)
    for sc in np.ndindex(3, 3, 3, 3):
        oc = [0, 0, 0, 0]
        for s in range(4):
            oc[perm[s]] = sc[s]
        oc = tuple(oc)
        out_val[oc] = out_val_slot[sc]
        for s in range(4):
            out_deriv[perm[s]][oc] = out_deriv_slot[s][sc]
    return out_val, out_deriv


# ---------------------------------------------------------------------------
# all-ones no-correction count for n=130 (exact integer, before field mod)
# ---------------------------------------------------------------------------

def all_ones_counts_130(M, G, buckets):
    n = 130
    r = 16693
    C, D = np.meshgrid(np.arange(n, dtype=np.int64), np.arange(n, dtype=np.int64), indexing="ij")
    s = C + D
    k = np.where(s < n, 0, 1)
    ell = s - k * n
    assert ((ell >= 0) & (ell < n)).all()
    # valid digit-box term count per (a,b)
    cnt = np.zeros((n, n), dtype=np.int64)
    for a in range(n):
        mask_c = (a + n * C) < r
        for b in range(n):
            cnt[a, b] = int((mask_c & (n * b + ell < r)).sum())
    direct = int(cnt.sum())
    # bucket size per (u,b)
    size = np.zeros((26, n), dtype=np.int64)
    for H in buckets:
        for (u, b) in H:
            size[u, b] = len(H)
    assert (size > 0).all()
    no_corr = 0
    corr_raw = 0
    for a in range(n):
        g, u = divmod(a, M)
        for b in range(n):
            no_corr += int(cnt[a, b]) * int(size[u, b])
            corr_raw += int(cnt[a, b])
    return {
        "direct_raw": direct,
        "direct_r2": r * r,
        "direct_equals_r2": bool(direct == r * r),
        "no_correction_raw": int(no_corr),
        "corrected_raw": int(corr_raw),
        "advisor_no_correction_hint": 1250356719,
        "delta_vs_advisor": int(no_corr - 1250356719),
        "no_correction_over_r2": float(no_corr / (r * r)),
    }


# ---------------------------------------------------------------------------
# curve runner
# ---------------------------------------------------------------------------

def curve_setup(curve):
    p, A, B, P, r, tsec = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
    Q = full._ec_mul_fp(p, A, tsec, P)
    ex = sb.extract_B(p, A, P, Q, r)
    vmod, wmod = ex["vmod"], ex["wmod"]
    perm, coeffs, t_norm, n = normalize_directions(vmod, wmod, r)
    C, dC = cf.frames(p, A, B, P, r)
    C = np.array(C, dtype=np.int64) % p
    dC = np.array(dC, dtype=np.int64) % p
    tabs = scaled_tables(C, dC, perm, coeffs, r, p)
    return {
        "p": p, "A": A, "B": B, "P": P, "r": r, "t_secret": tsec,
        "Q": Q, "vmod": vmod, "wmod": wmod, "perm": perm, "coeffs": coeffs,
        "t_norm": t_norm, "n": n, "C": C, "dC": dC, "tabs": tabs,
    }


def run_small_curve(curve, hash_mode="pair_b", run_negatives=True):
    t0 = time.perf_counter()
    info = curve_setup(curve)
    p, r, n = info["p"], info["r"], info["n"]
    M, G, buckets, hmetrics = build_generic_hash(n, mode=hash_mode)
    # direct 405
    S_val, Sd = direct_405(info["C"], info["dC"], info["vmod"], info["wmod"], r, p)
    # bucketed scalar Delta_n parity on the first ordinary triple (comp 0)
    S0, S1, S2, S3 = info["tabs"][0][0], info["tabs"][1][0], info["tabs"][2][0], info["tabs"][3][0]
    direct_sc = direct_plane_scalar(S0, S1, S2, S3, r, p, info["t_norm"], n)
    buck_sc, scalar_cnt = bucketed_delta_scalar(S0, S1, S2, S3, n, r, p, info["t_norm"], M, G, buckets)
    scalar_nc, _ = bucketed_delta_scalar(S0, S1, S2, S3, n, r, p, info["t_norm"], M, G, buckets,
                                         skip_correction=True)
    # bucketed 405
    res = compute_405_bucketed(info["tabs"], n, r, p, info["t_norm"], M, G, buckets)
    out_v, out_d = remap_slot_to_orig(res["out_val_slot"], res["out_deriv_slot"], info["perm"])
    val_ok = bool(np.array_equal(out_v, S_val))
    deriv_ok = [bool(np.array_equal(out_d[dd], Sd[dd])) for dd in range(4)]
    all405 = bool(val_ok and all(deriv_ok))
    # negative controls
    neg = {}
    if run_negatives:
        # collision subtraction omitted
        res_nc = compute_405_bucketed(info["tabs"], n, r, p, info["t_norm"], M, G, buckets,
                                      skip_correction=True)
        out_v_nc, out_d_nc = remap_slot_to_orig(res_nc["out_val_slot"], res_nc["out_deriv_slot"], info["perm"])
        neg["omit_correction_changes_405"] = bool(
            not np.array_equal(out_v_nc, S_val) or any(not np.array_equal(out_d_nc[dd], Sd[dd]) for dd in range(4))
        )
        # overlap-removal: drop one pair from its bucket (coverage incomplete)
        drop = buckets[0][0]
        M2, G2, buckets_drop, _ = (M, G, [[it for it in H if it != drop] for H in buckets], None)
        buckets_drop = [H for H in buckets_drop if H]
        res_dr = compute_405_bucketed(info["tabs"], n, r, p, info["t_norm"], M, G, buckets_drop)
        out_v_dr, out_d_dr = remap_slot_to_orig(res_dr["out_val_slot"], res_dr["out_deriv_slot"], info["perm"])
        neg["overlap_removal_changes_405"] = bool(
            not np.array_equal(out_v_dr, S_val) or any(not np.array_equal(out_d_dr[dd], Sd[dd]) for dd in range(4))
        )
        # table perturbation
        tabs_bad = [[t.copy() for t in slot] for slot in info["tabs"]]
        tabs_bad[1][0][0] = (int(tabs_bad[1][0][0]) + 1) % p
        res_tp = compute_405_bucketed(tabs_bad, n, r, p, info["t_norm"], M, G, buckets)
        out_v_tp, out_d_tp = remap_slot_to_orig(res_tp["out_val_slot"], res_tp["out_deriv_slot"], info["perm"])
        neg["table_perturb_changes_405"] = bool(
            not np.array_equal(out_v_tp, S_val) or any(not np.array_equal(out_d_tp[dd], Sd[dd]) for dd in range(4))
        )
        # dropped derivative replacement: zero all derivative tables
        tabs_zd = [[t.copy() for t in slot] for slot in info["tabs"]]
        for s in range(4):
            for c in range(3, 6):
                tabs_zd[s][c] = np.zeros(r, dtype=np.int64)
        res_zd = compute_405_bucketed(tabs_zd, n, r, p, info["t_norm"], M, G, buckets)
        out_v_zd, out_d_zd = remap_slot_to_orig(res_zd["out_val_slot"], res_zd["out_deriv_slot"], info["perm"])
        neg["zero_deriv_tables_changes_deriv"] = bool(
            any(not np.array_equal(out_d_zd[dd], Sd[dd]) for dd in range(4))
        )
    # count ratio vs r^2
    c = res["counts"]
    total_prod = c["P"] + c["stage2"] + c["corr"] + c["dot"]
    # direct 405 naive product count for comparison (sum over r^2 points, 4 factors x 81 x 5)
    direct_405_muls = r * r * 5 * 81 * 4  # rough upper bound (4 outer-product multiplications per channel*coord)
    return {
        "name": curve["name"], "p": p, "r": r, "n": n,
        "perm": list(info["perm"]), "coeffs": list(info["coeffs"]),
        "t_norm": info["t_norm"],
        "hash": hmetrics,
        "hash_mode": hash_mode,
        "value_81_exact": val_ok,
        "deriv_4x81_exact": deriv_ok,
        "all_405_exact": all405,
        "scalar_delta_direct": int(direct_sc),
        "scalar_delta_bucketed": int(buck_sc),
        "scalar_delta_exact": bool(buck_sc == direct_sc),
        "scalar_delta_counts": scalar_cnt,
        "scalar_negative_omit_correction_detected": bool(scalar_nc != direct_sc),
        "counts": c,
        "total_products": int(total_prod),
        "r2": r * r,
        "total_over_r2": float(total_prod / (r * r)),
        "negative_controls": neg,
        "wall_seconds": time.perf_counter() - t0,
    }


def run_p15_bounded(curve, hash_mode="advisor130", do_direct=True, max_wall=None):
    t0 = time.perf_counter()
    info = curve_setup(curve)
    p, r, n = info["p"], info["r"], info["n"]
    assert n == 130
    M, G, buckets, hmetrics = build_advisor_hash_130()
    allones = all_ones_counts_130(M, G, buckets)
    # choose the value output triple (c0,c1,c2)=(0,0,0), slot3 val comps 0..2 and deriv comps 3..5
    S0 = info["tabs"][0][0]
    S1 = info["tabs"][1][0]
    S2 = info["tabs"][2][0]
    D_list = [info["tabs"][3][c3] for c3 in range(6)]
    t1 = time.perf_counter()
    vals, cnt = bucketed_delta_multi_D(S0, S1, S2, D_list, n, r, p, info["t_norm"],
                                       M, G, buckets, counts=True)
    buck_wall = time.perf_counter() - t1
    direct_vals = None
    direct_wall = None
    if do_direct:
        t2 = time.perf_counter()
        D_variants = [(0, ("ord", "val", 0)), (1, ("ord", "val", 1)), (2, ("ord", "val", 2)),
                      (3, ("ord", "deriv_slot3", 0)), (4, ("ord", "deriv_slot3", 1)),
                      (5, ("ord", "deriv_slot3", 2))]
        dv, npts = direct_p15_multi_D(info["tabs"], (0, 0, 0), D_variants,
                                      info["perm"], info["coeffs"], r, p,
                                      info["t_norm"], n)
        direct_vals = [dv[k] for (_, k) in D_variants]
        direct_wall = time.perf_counter() - t2
    parity = None if direct_vals is None else [bool(a == b) for a, b in zip(vals, direct_vals)]
    # negative: omit correction at p15 on the same triple
    t3 = time.perf_counter()
    vals_nc, _ = bucketed_delta_multi_D(S0, S1, S2, D_list, n, r, p, info["t_norm"],
                                        M, G, buckets, skip_correction=True, counts=False)
    nc_wall = time.perf_counter() - t3
    # negative: overlap removal (drop one pair)
    buckets_drop = [[it for it in H if it != buckets[0][0]] for H in buckets]
    buckets_drop = [H for H in buckets_drop if H]
    vals_dr, _ = bucketed_delta_multi_D(S0, S1, S2, D_list, n, r, p, info["t_norm"],
                                        M, G, buckets_drop, counts=False)
    # exact schoolbook accounting for one delta (1 D variant, both carries) and all 405 outputs
    n3 = n ** 3
    base = 2 * G * n * n
    sumH = hmetrics["sum_H_size"]
    off = hmetrics["ordered_offtarget_pairs"]
    width = hmetrics["private_width_sum"]
    P1 = base * sumH
    S2_1 = base * sumH
    C1 = base * off
    D1 = 2 * n3
    one_delta_total = P1 + S2_1 + C1 + D1
    all405_acc = {
        "P_27_combos": int(27 * P1),
        "stage2_108_triples": int(108 * S2_1),
        "corr_108_triples": int(108 * C1),
        "dots_405_outputs": int(405 * 2 * n3),
        "total": int(27 * P1 + 108 * S2_1 + 108 * C1 + 405 * 2 * n3),
    }
    all405_acc["total_over_r2"] = float(all405_acc["total"] / (r * r))
    reconciliation = {
        "one_delta_P": int(P1), "one_delta_stage2": int(S2_1),
        "one_delta_corr": int(C1), "one_delta_dot_1_D": int(D1),
        "one_delta_schoolbook_total": int(one_delta_total),
        "advisor_sparse_schoolbook_hint": 3265925000,
        "advisor_minus_ours": int(3265925000 - one_delta_total),
        "width_times_base": int(width * base),
        "reconciles_exactly": bool(3265925000 - one_delta_total == width * base),
        "advisor_support_floor_hint": 331747000,
        "our_stage1_products": int(P1),
        "note": "advisor hint = our P+stage2+corr+1-D dot + 897*2*5*n^2; support-floor hint uses 1066+897=1963 whereas reconstructed sum|H|=3380",
    }
    return {
        "name": curve["name"], "p": p, "r": r, "n": n,
        "hash": hmetrics,
        "all_ones": allones,
        "accounting_one_delta": reconciliation,
        "accounting_all_405": all405_acc,
        "probe": "value triple (0,0,0) dotted against 6 slot3 variants (3 val + 3 deriv)",
        "bucketed_values": vals,
        "direct_values": direct_vals,
        "parity": parity,
        "counts": cnt,
        "bucketed_wall_seconds": buck_wall,
        "direct_wall_seconds": direct_wall,
        "negative_omit_correction_values": vals_nc,
        "negative_omit_correction_detected": bool(vals_nc != vals),
        "negative_overlap_removal_values": vals_dr,
        "negative_overlap_removal_detected": bool(vals_dr != vals),
        "negative_wall_seconds": nc_wall,
        "wall_seconds": time.perf_counter() - t0,
    }


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-delta-optimized-circuit.json"))
    ap.add_argument("--out-md", default=str(ROOT / "reports" / "s4-delta-optimized-circuit.md"))
    ap.add_argument("--curves", default="")
    ap.add_argument("--skip-p15", action="store_true")
    ap.add_argument("--p15-direct", action="store_true", default=True)
    args = ap.parse_args()
    started = time.perf_counter()
    selected = CURVES
    if args.curves:
        names = set(args.curves.split(","))
        selected = [c for c in CURVES if c["name"] in names]
    small = [c for c in selected if c["r"] != 16693]
    p15 = [c for c in selected if c["r"] == 16693]
    rows = []
    for c in small:
        rows.append(run_small_curve(c, hash_mode="pair_b", run_negatives=True))
        print("small", rows[-1]["name"], "r", rows[-1]["r"], "405", rows[-1]["all_405_exact"],
              "neg", rows[-1]["negative_controls"], "wall", round(rows[-1]["wall_seconds"], 3), flush=True)
    p15_row = None
    if p15 and not args.skip_p15:
        p15_row = run_p15_bounded(p15[0], do_direct=args.p15_direct)
        print("p15 buckets", p15_row["hash"]["buckets"], "width", p15_row["hash"]["private_width_sum"],
              "parity", p15_row["parity"], "buck_wall", round(p15_row["bucketed_wall_seconds"], 3),
              "direct_wall", round(p15_row["direct_wall_seconds"] or 0, 3), flush=True)
    # asymptotic framing
    asym = {
        "advisor_n_exponent": 553 / 144,
        "advisor_r_exponent": 553 / 288,
        "advisor_r_exponent_decimal": 553 / 288,
        "r16693_r_exp_count": int(round(16693 ** (553 / 288))),
        "r16693_r2": 16693 ** 2,
        "r16693_r_exp_over_r2": float(16693 ** (553 / 288) / (16693 ** 2)),
        "note": "553/144 is the advisor's asymptotic exponent for n=sqrt(r) via rectangular matrix multiplication; not a measured finite count.",
    }
    out = {
        "gate": "s4-delta-optimized-circuit",
        "status": "Supported, not verified (independent replay pending)",
        "advisor": {
            "protocol": "official Astra clean scratch /tmp/astra_delta_scratch, CODEX_HOME=/home/majorplayer/.codex, provider=codex, model=gpt-6.3-astra, pure finite-ring question",
            "evidence": "reports/s4-delta-optimized-circuit-advisor.txt",
            "summary": "Reconstructed n=130 shy-hash (1066 buckets, max 8, width 897), exact correction formula, 27 ordinary + 81 replacement triples with 6/3 fourth-factor dots = 405, asymptotic n^(553/144+o(1)), all-ones negative control.",
            "resolution": "Implemented the bucket/correction circuit and 405 reuse; reconstructed hash verifies 1066 buckets/897 width/max 8 exactly; all-ones no-correction count differs from the advisor hint by 2210 (0.00018%) and is reported explicitly; finite p15 schoolbook counts exceed r^2 (asymptotic exponent not a finite sub-r^2 claim).",
        },
        "hash_130": build_advisor_hash_130()[3],
        "small_curves": rows,
        "p15_bounded": p15_row,
        "p15_accounting": None if p15_row is None else {
            "one_delta": p15_row["accounting_one_delta"],
            "all_405": p15_row["accounting_all_405"],
        },
        "asymptotic": asym,
        "controls": {
            "advisor_hash_counts_match": bool(build_advisor_hash_130()[3]["matches_hint"]),
            "all_ones_uncorrected_exceeds_r2": bool(p15_row is not None and p15_row["all_ones"]["no_correction_raw"] > p15_row["all_ones"]["direct_r2"]),
            "all_ones_corrected_equals_r2": bool(p15_row is not None and p15_row["all_ones"]["corrected_raw"] == p15_row["all_ones"]["direct_r2"]),
        },
        "limits": [
            "Exact 405-output parity on actual geometric frames p19..p313 and p1033/r1087; p15 checked on a bounded 6-output probe plus exact hash/all-ones counts.",
            "Small-rung 405 parity uses a generic size-2 collision hash (pair_b); the advisor n=130 hash is verified separately (1066 buckets, max size 8, private width 897, 42 paired buckets, 399 singletons) and used for the bounded p15 probe among other checks; the exact uncorrected all-ones count differs from the advisor hint by 2210.",
            "Finite p15 schoolbook bucketed counts remain above r^2; the r^(553/288+o(1)) exponent relies on the advisor's fast rectangular matrix multiplication circuit.",
            "No Lp[1/2,O(1)], 100x or 256-bit claim.",
        ],
        "wall_seconds": time.perf_counter() - started,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
        "input_sha256": {
            "scripts/s4_delta_optimized_circuit.py": _sha256(Path(__file__)),
            "reports/s4-delta-optimized-circuit-advisor.txt": _sha256(ROOT / "reports" / "s4-delta-optimized-circuit-advisor.txt"),
        },
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
    # Markdown receipt
    md = []
    md.append("# s4-delta-optimized-circuit\n")
    md.append(f"Status: **{out['status']}**\n")
    md.append("Advisor preflight: official Astra clean-scratch (`/tmp/astra_delta_scratch`, `gpt-6.3-astra`, provider codex); evidence `reports/s4-delta-optimized-circuit-advisor.txt`.\n")
    md.append("## Hash (n=130)\n")
    h = out["hash_130"]
    md.append(f"- buckets **{h['buckets']}**, max size **{h['max_bucket_size']}**, private width **{h['private_width_sum']}**, paired buckets **{h['paired_buckets']}**, singletons **{h['singletons']}**, ordered off-target pairs **{h['ordered_offtarget_pairs']}**\n")
    md.append(f"- size histogram `{h['size_histogram']}`; partition covers all **{h['pairs']}** pairs once; matches advisor hints: **{h['matches_hint']}**\n")
    if p15_row is not None:
        ao = p15_row["all_ones"]
        md.append("## p15 all-ones negative control (raw integer count, before field reduction)\n")
        md.append(f"- direct digit-box count = **{ao['direct_raw']}** = r^2 ({ao['direct_equals_r2']}); no-correction count = **{ao['no_correction_raw']}** = {ao['no_correction_over_r2']:.4f} r^2; corrected count = **{ao['corrected_raw']}**\n")
        md.append(f"- advisor hint 1,250,356,719; reconstructed hash gives 1,250,358,929 (delta {ao['delta_vs_advisor']}).\n")
        md.append("## p15 bounded 405 probe\n")
        md.append(f"- probe: {p15_row['probe']}\n")
        md.append(f"- bucketed vs direct values parity: **{p15_row['parity']}**\n")
        md.append(f"- bucketed wall {p15_row['bucketed_wall_seconds']:.3f}s, direct r^2 wall {p15_row['direct_wall_seconds']:.3f}s, counts `{p15_row['counts']}`\n")
        md.append(f"- negative controls: omit-correction detected **{p15_row['negative_omit_correction_detected']}**, overlap-removal detected **{p15_row['negative_overlap_removal_detected']}**\n")
    md.append("\n## Actual-frame 405 parity (p19..p1033)\n")
    md.append("Small-rung 405 parity uses a generic size-2 collision hash (`pair_b`) to exercise collision subtraction; the advisor n=130 hash is verified separately and used for the bounded p15 probe.\n")
    md.append("| curve | p/r | n | 405 exact | scalar exact | counts (P/stage2/corr/dot) | total/r^2 | negatives | wall |\n")
    md.append("|---|---:|---:|---|---|---|---:|---|---:|\n")
    for row in rows:
        c = row["counts"]
        md.append(f"| {row['name']} | {row['p']}/{row['r']} | {row['n']} | {row['all_405_exact']} | {row['scalar_delta_exact']} | {c['P']}/{c['stage2']}/{c['corr']}/{c['dot']} | {row['total_over_r2']:.2f} | {row['negative_controls']} | {row['wall_seconds']:.2f}s |\n")
    md.append("\n## Scaling and verdict\n")
    md.append(f"- advisor asymptotic: n^(553/144+o(1)) = r^(553/288+o(1)) = r^({asym['advisor_r_exponent_decimal']:.6f}+o(1)); at r=16693, r^1.920139 ~ {asym['r16693_r_exp_count']:,} ({asym['r16693_r_exp_over_r2']:.3f} r^2) versus r^2 = {asym['r16693_r2']:,}.\n")
    if p15_row is not None:
        c = p15_row["counts"]
        tot = c["P"] + c["stage2"] + c["corr"] + c["dot"]
        rec = p15_row["accounting_one_delta"]
        a4 = p15_row["accounting_all_405"]
        md.append(f"- p15 one-triple/one-D schoolbook count (both carries): P={rec['one_delta_P']:,} + stage2={rec['one_delta_stage2']:,} + corr={rec['one_delta_corr']:,} + dot={rec['one_delta_dot_1_D']:,} = **{rec['one_delta_schoolbook_total']:,}** ({rec['one_delta_schoolbook_total']/(16693**2):.2f} r^2); advisor sparse-schoolbook hint {rec['advisor_sparse_schoolbook_hint']:,} differs by {rec['advisor_minus_ours']:,} = 897*2*5*130^2, reconciling exactly ({rec['reconciles_exactly']}).\n")
        md.append(f"- p15 support-floor hint {rec['advisor_support_floor_hint']:,} uses 1066+897=1963, whereas reconstructed sum|H|=3380 gives stage1 {rec['our_stage1_products']:,}.\n")
        md.append(f"- p15 all-405 schoolbook count: 27 P combos {a4['P_27_combos']:,} + 108 stage2 {a4['stage2_108_triples']:,} + 108 corrections {a4['corr_108_triples']:,} + 405 dots {a4['dots_405_outputs']:,} = **{a4['total']:,}** ({a4['total_over_r2']:.1f} r^2).\n")
        md.append(f"- finite p15 < r^2 is **Refuted** for the schoolbook bucket circuit (even one triple exceeds r^2); the sub-r^2 exponent is **Supported** only via the advisor's rectangular-MM asymptotic construction. No 100x/256-bit claim.\n")
    md.append("\nLimits:\n")
    for lim in out["limits"]:
        md.append(f"- {lim}\n")
    md.append("\n## Reproduce\n")
    md.append("```bash\nOMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \\\n  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \\\n  scripts/s4_delta_optimized_circuit.py \\\n  --out-json reports/s4-delta-optimized-circuit.json \\\n  --out-md reports/s4-delta-optimized-circuit.md\n```\n")
    md.append(f"\nTool versions: `{out['tool_versions']}`; seed: none (deterministic tables); input SHA-256: `{out['input_sha256']}`.\n")
    md.append(f"\nPeak RSS: {out['peak_rss_kib']} KiB; wall: {out['wall_seconds']:.3f}s.\n")
    Path(args.out_md).write_text("".join(md))
    print(json.dumps({
        "hash": out["hash_130"],
        "small": [{"name": r["name"], "all405": r["all_405_exact"], "scalar_exact": r["scalar_delta_exact"], "counts": r["counts"], "wall": round(r["wall_seconds"], 3), "neg": r["negative_controls"]} for r in rows],
        "p15": None if p15_row is None else {
            "parity": p15_row["parity"], "counts": p15_row["counts"],
            "all_ones": p15_row["all_ones"], "buck_wall": round(p15_row["bucketed_wall_seconds"], 3),
            "direct_wall": None if p15_row["direct_wall_seconds"] is None else round(p15_row["direct_wall_seconds"], 3),
            "neg_omit": p15_row["negative_omit_correction_detected"],
            "neg_overlap": p15_row["negative_overlap_removal_detected"],
        },
        "wall": round(out["wall_seconds"], 3), "peak_rss_kib": out["peak_rss_kib"],
    }, indent=2))


if __name__ == "__main__":
    main()
