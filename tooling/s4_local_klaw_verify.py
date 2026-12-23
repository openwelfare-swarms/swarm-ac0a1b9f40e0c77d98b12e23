#!/usr/bin/env python3
"""Independent replay harness for the local K-law block/CRT construction.

Implements the advisor dc82d89 finite-ring fixture and the local K-law
recurrence with four seeds, pivot selection, auxiliary-prime grouping and
exact integer CRT reconstruction.  It is independent of Wren's implementation
and records exact arithmetic counters, bounds and negative controls.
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
from collections import Counter
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np

COORDS = range(3)
PAIRS = list(combinations_with_replacement(COORDS, 2))
E_LABELS = (0, 1, -1)


def V2(x, mod):
    x = [int(v) % mod for v in x]
    return [(x[i] * x[j]) % mod for i, j in PAIRS]


def outer(A, B):
    return [a * b for a in A for b in B]


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def successive_primes(bound, p):
    primes = []
    modulus = 1
    q = 2
    while modulus <= bound:
        if q != p and is_prime(q):
            primes.append(q)
            modulus *= q
        q += 1
    return primes, modulus


def make_advisor_fixture(p, r, c=1):
    """Construct the finite-ring fixture used by the dc82d89 advisor probe."""
    zetas = [a for a in range(2, p) if pow(a, r, p) == 1]
    if not zetas:
        raise ValueError("no nontrivial r-th root of unity")
    zeta = zetas[0]
    if pow(zeta, r, p) != 1 or zeta == 1:
        raise ValueError("bad zeta")
    F = [
        [pow(zeta, (c * i * i + x * i) % r, p) for x in E_LABELS]
        for i in range(r)
    ]
    F = [[int(v) % p for v in row] for row in F]

    def mono_idx(target):
        for k, (a, b) in enumerate(PAIRS):
            if E_LABELS[a] + E_LABELS[b] == target:
                return k
        raise ValueError(f"no monomial for {target}")

    K = [[[[0] * 6 for _ in range(6)] for _ in range(3)] for _ in range(3)]
    for ii in range(3):
        for jj in range(3):
            m = mono_idx(E_LABELS[ii] + E_LABELS[jj])
            n = mono_idx(E_LABELS[ii] - E_LABELS[jj])
            K[ii][jj][m][n] = 1

    # Verify the K-law for every pair of table indices.
    for u in range(r):
        for v in range(r):
            vu = V2(F[u], p)
            vv = V2(F[v], p)
            got = [[
                sum(K[i][j][m][n] * vu[m] * vv[n]
                    for m in range(6) for n in range(6)) % p
                for j in range(3)
            ] for i in range(3)]
            exp = [[
                F[(u + v) % r][i] * F[(u - v) % r][j] % p
                for j in range(3)
            ] for i in range(3)]
            if got != exp:
                raise AssertionError(f"K-law failed at u={u}, v={v}")
    return zeta, F, K


def setup_table(K, F, v, p):
    """Return T[j][i][m] = sum_n K[i][j][m][n] * V2(F[v])[n] mod p."""
    y = V2(F[v], p)
    return [[
        tuple(sum(int(K[i][j][m][n]) * y[n] for n in range(6)) % p for m in range(6))
        for i in range(3)
    ] for j in range(3)]


def direct_sum(F, W, L, p, slot=0):
    r = len(F)
    out = [0] * 81
    muls = 0
    adds = 0
    for h in range(r):
        for j in range(r):
            vecs = [
                (W if i == slot else F)[(h * L[i][0] + j * L[i][1]) % r]
                for i in range(4)
            ]
            p0 = outer(vecs[0], vecs[1])
            p1 = outer(vecs[2], vecs[3])
            term = outer(p0, p1)
            muls += 9 + 9 + 81
            for k in range(81):
                out[k] = (out[k] + term[k]) % p
                adds += 1
    return out, {"muls": muls, "adds": adds, "total_ops": muls + adds}


def permute(out, slot, p):
    """Map internal frozen-slot-first order back to original slot order."""
    ans = []
    for inds in product(range(3), repeat=4):
        w = inds[slot]
        x, y, z = inds[:slot] + inds[slot + 1:]
        ans.append(out[27 * w + 9 * x + 3 * y + z] % p)
    return ans


def block_crt(K, F, W, L, p, B, slot=0, corrupt_inv=False,
              skip_tail=False, crt_prefix_len=None):
    r = len(F)
    if B < 2 or (B & (B - 1)) or B * B > r:
        raise ValueError("B must be a power of two, >=2, and B^2 <= r")
    if not all(any(F[t]) for t in range(r)):
        raise ValueError("zero frame entry unsupported in this fixture path")
    rest = [i for i in range(4) if i != slot]
    a, b = L[slot]
    dx, dy = ((-b) % r, a % r) if (a % r or b % r) else (0, 1)
    ex, ey = (1, 0) if dy else (0, 1)
    if (a * dx + b * dy) % r != 0:
        raise AssertionError("kernel direction not in kernel")
    slope = [(L[i][0] * dx + L[i][1] * dy) % r for i in rest]
    cross = [(L[i][0] * ex + L[i][1] * ey) % r for i in rest]

    pivots = []
    seeds = []
    for x in F:
        piv = next(i for i, v in enumerate(x) if v)
        inv = pow(x[piv], -1, p)
        if corrupt_inv and len(seeds) == 0:
            inv = (inv + 1) % p
        pivots.append(piv)
        seeds.append((piv, x[0], x[1], x[2], inv))

    corners = [0, 1, B, B + 1]
    shifts = [u + B * v for v in range(B // 2) for u in range(B // 2) if u or v]
    H = [{d: setup_table(K, F, (d * s) % r, p) for d in shifts} for s in slope]
    Hsize = sum(len(h) for h in H)

    plan = []
    for t in range(B * B):
        u, v = t % B, t // B
        if u > 1 or v > 1:
            d = u // 2 + B * (v // 2)
            e_val = (u % 2) + B * (v % 2)
            e_idx = (u % 2) + 2 * (v % 2)
            if e_val != t - 2 * d or corners[e_idx] != e_val:
                raise AssertionError("bad recurrence seed mapping")
            plan.append((t, t - d, d, e_idx))
    if len(plan) != B * B - 4:
        raise AssertionError("bad plan length")

    tail = [0] * 81
    blocks = []
    full_stop = r - (r % (B * B))
    for j in range(r):
        weight = W[(a * ex + b * ey) * j % r]
        for start in range(0, full_stop, B * B):
            origins = [(j * cross[c] + start * slope[c]) % r for c in range(3)]
            indices = [
                [(x + t * slope[c]) % r for t in corners]
                for c, x in enumerate(origins)
            ]
            blocks.append((indices, weight))
        if not skip_tail:
            for t in range(full_stop, r):
                x, y, z = [
                    F[(j * cross[c] + t * slope[c]) % r] for c in range(3)
                ]
                term = outer(outer(weight, x), outer(y, z))
                for k in range(81):
                    tail[k] = (tail[k] + term[k]) % p
    N = len(blocks)
    R = 0 if skip_tail else r * (r % (B * B))
    if N != r * (r // (B * B)):
        raise AssertionError("block count mismatch")

    bound = r * r * p * pow(6 * p ** 3, 3 * B)
    primes, final_mod = successive_primes(bound, p)
    if crt_prefix_len is not None:
        primes = primes[:crt_prefix_len]

    out = [0] * 81
    mod = 1
    # Counted construction costs: H setup (330 muls, 270 adds each), tail
    # (99 muls, 81 adds each), plus the initial 81 additions.
    M = 330 * Hsize + 99 * R
    A = 270 * Hsize + 81 * R + 81
    I = r
    crt_M = 0
    crt_S = 0
    crt_I = 0
    Q = 0
    U = 0
    group_counts = []
    for q in primes:
        ss = [
            (j, x % q, y % q, z % q, inv % q)
            for j, x, y, z, inv in seeds
        ]
        hq = [
            {
                d: [[[c % q for c in row] for row in mat] for mat in table]
                for d, table in tab.items()
            }
            for tab in H
        ]
        groups = {}
        for indices, weight in blocks:
            key = tuple(tuple(ss[i] for i in col) for col in indices)
            w = groups.setdefault(key, [0, 0, 0])
            for k in range(3):
                w[k] = (w[k] + weight[k]) % q
        A += 3 * N
        residues = [0] * 81
        group_counts.append(len(groups))
        Q += 1
        U += len(groups)
        for key, w in groups.items():
            columns = []
            for col, table in zip(key, hq):
                values = [None] * (B * B)
                for t, seed in zip(corners, col):
                    values[t] = list(seed[1:4])
                for t, s, d, e_idx in plan:
                    pivot_j, _, _, _, inv = col[e_idx]
                    x = V2(values[s], q)
                    mat = table[d][pivot_j]
                    values[t] = [
                        (inv * sum(mat[i][m] * x[m] for m in range(6))) % q
                        for i in range(3)
                    ]
                    M += 27
                    A += 15
                columns.append(values)
            acc = [0] * 27
            for x, y, z in zip(*columns):
                term = outer(outer(x, y), z)
                for k in range(27):
                    acc[k] = (acc[k] + term[k]) % q
                M += 36
                A += 27
            term = outer(w, acc)
            for k in range(81):
                residues[k] = (residues[k] + term[k]) % q
            M += 81
            A += 81
        inv_mod = pow(mod, -1, q)
        for k in range(81):
            out[k] += mod * (((residues[k] - out[k]) * inv_mod) % q)
        mod *= q
        crt_M += 81
        crt_S += 81
        crt_I += 1

    total_m = M + crt_M
    total_a = A + crt_S
    total_i = I + crt_I
    final = permute([(out[k] + tail[k]) % p for k in range(81)], slot, p)
    stats = {
        "B": B, "Hsize": Hsize, "N": N, "R": R, "Q": Q, "U": U,
        "groups_per_prime": group_counts,
        "M_main": M, "A_main": A, "I_main": I,
        "crt_M": crt_M, "crt_S": crt_S, "crt_I": crt_I,
        "total_muls": total_m, "total_adds": total_a, "total_inversions": total_i,
        "crt_mod": mod, "crt_mod_gt_bound": mod > bound,
        "crt_bits": mod.bit_length(), "bound_bits": bound.bit_length(),
        "max_reconstructed": max(out) if out else 0,
        "max_reconstructed_le_bound": max(out) <= bound if out else True,
        "pivots": pivots,
        "pivots_nonzero": all(F[t][pivots[t]] % p for t in range(r)),
        "corrupt_inv": corrupt_inv, "skip_tail": skip_tail,
        "crt_prefix_len": crt_prefix_len,
    }
    return final, stats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default="/tmp/s4_local_klaw_verify_baseline.json")
    args = ap.parse_args()
    started = time.perf_counter()
    p, r, B = 103, 17, 4
    L = [(1, 0), (0, 1), (2, 3), (5, 7)]
    zeta, F, K = make_advisor_fixture(p, r, c=1)
    W = [[(u + 1) % p, (u * u + 3) % p, pow(2, u, p)] for u in range(r)]

    ref, dref = direct_sum(F, F, L, p, slot=0)
    out, stats = block_crt(K, F, F, L, p, B, slot=0)
    exact = out == ref

    slot_checks = {}
    for slot in range(4):
        dref_s, dcount = direct_sum(F, W, L, p, slot=slot)
        out_s, stats_s = block_crt(K, F, W, L, p, B, slot=slot)
        slot_checks[str(slot)] = {
            "exact": out_s == dref_s,
            "direct": dcount,
            "block": {k: stats_s[k] for k in (
                "Q", "U", "total_muls", "total_adds", "total_inversions",
                "crt_bits", "crt_mod_gt_bound"
            )},
        }

    bad_inv, bad_inv_stats = block_crt(K, F, F, L, p, B, corrupt_inv=True)
    bad_tail, bad_tail_stats = block_crt(K, F, F, L, p, B, skip_tail=True)
    early, early_stats = block_crt(
        K, F, F, L, p, B, crt_prefix_len=max(1, stats["Q"] // 2)
    )
    controls = {
        "corrupt_inv_detected": bad_inv != ref,
        "corrupt_inv_mismatches": sum(a != b for a, b in zip(bad_inv, ref)),
        "skip_tail_detected": bad_tail != ref,
        "skip_tail_mismatches": sum(a != b for a, b in zip(bad_tail, ref)),
        "early_crt_bound_violated": early_stats["crt_mod_gt_bound"] is False,
        "early_crt_detected": early != ref,
        "early_crt_mismatches": sum(a != b for a, b in zip(early, ref)),
    }
    expected = {
        "total_muls": 1337805,
        "total_adds": 869472,
        "total_inversions": 65,
        "direct_total_ops": 52020,
        "crt_bits": 289,
    }
    checks = {
        "advisor_fixture_k_law": True,
        "value_exact_81": exact,
        "value_direct_total_ops_match": dref["total_ops"] == expected["direct_total_ops"],
        "value_counts_match_advisor": (
            stats["total_muls"] == expected["total_muls"]
            and stats["total_adds"] == expected["total_adds"]
            and stats["total_inversions"] == expected["total_inversions"]
            and stats["crt_bits"] == expected["crt_bits"]
        ),
        "all_four_slot_variations_exact": all(v["exact"] for v in slot_checks.values()),
        "all_controls_pass": all([
            controls["corrupt_inv_detected"],
            controls["skip_tail_detected"],
            controls["early_crt_bound_violated"],
        ]),
        "pivots_nonzero": stats["pivots_nonzero"],
        "crt_mod_gt_bound": stats["crt_mod_gt_bound"],
        "max_reconstructed_le_bound": stats["max_reconstructed_le_bound"],
    }
    result = {
        "gate": "s4-local-klaw-verify-baseline",
        "status": "Baseline independent replay of dc82d89 advisor fixture complete; awaiting Wren commit for cross-check.",
        "fixture": {"p": p, "r": r, "B": B, "c": 1, "L": L, "zeta": zeta},
        "files": {
            "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        },
        "value": {
            "out_hash": hashlib.sha256(json.dumps(out).encode()).hexdigest(),
            "exact": exact,
            "direct": dref,
            "stats": stats,
        },
        "slot_variations": slot_checks,
        "negative_controls": controls,
        "checks": checks,
        "all_checks_pass": all(checks.values()),
        "resources": {
            "wall_seconds": round(time.perf_counter() - started, 3),
            "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
            "python": platform.python_version(),
            "numpy": np.__version__,
        },
    }
    Path(args.out_json).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "all_checks_pass": result["all_checks_pass"],
        "value_stats": {k: stats[k] for k in (
            "B", "N", "R", "Q", "U", "total_muls", "total_adds",
            "total_inversions", "crt_bits", "crt_mod_gt_bound"
        )},
        "direct": dref,
        "controls": controls,
        "wall_seconds": result["resources"]["wall_seconds"],
        "peak_rss_kib": result["resources"]["peak_rss_kib"],
    }, indent=2))
    return 0 if result["all_checks_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
