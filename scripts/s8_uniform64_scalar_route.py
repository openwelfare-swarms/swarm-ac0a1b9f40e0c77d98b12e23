#!/usr/bin/env python3
"""S37/S133 selector quotient, shrinking-slack transfer, and 64-bit gate.

This script replays the advisor selector-S37-S133 certificate, checks the
exact reverse transition and quotient on small bounds, reproduces the
certified naive S37/S133 ledgers, applies a separable NTT reduction to the
norm-only block, and records a fresh public full-order 64-bit instance.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import random
import resource
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
WREN = ROOT.parent / "wren-keel"
FORMAL_DIR = ROOT / "artifacts/prime-field-formal-source"
CHAIR = ROOT.parent / "majorplayer-chair"
_PACKAGE_CANDIDATES = (
    Path("/tmp/advisor-k-law-complete-package"),
    ROOT / ".workflow-probes/advisor-k-law-complete-package",
)
_OVERRIDE = os.environ.get("OWF_ADVISOR_PACKAGE")
PACKAGE = (
    Path(_OVERRIDE)
    if _OVERRIDE
    else next(
        (path for path in _PACKAGE_CANDIDATES if (path / "README.txt").exists()),
        _PACKAGE_CANDIDATES[0],
    )
)
SEL = PACKAGE / "selector-S37-S133"

sys.path[:0] = [
    str(ROOT / "scripts"),
    str(FORMAL_DIR),
    str(WREN / "scripts"),
    str(WREN / "prototypes"),
]

for _name in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "RAYON_NUM_THREADS",
    "LEAN_NUM_THREADS",
):
    os.environ.setdefault(_name, "1")


FIXTURE = {
    "p": 9223372037854778803,
    "r": 9223372043186831161,
    "A": 0,
    "B": 2,
    "P": [2956600822393573338, 6122711628536858124],
}

S37 = {
    "d": 4,
    "B": 2097152,
    "l": 8,
    "m": 37,
    "W": [4194304, 130040, 12834, 2741, 980, 494, 313, 231, 189],
    "M": [4194304, 131072, 16384, 4096, 1024, 512, 512, 256, 256],
    "H": 10414574138294272,
    "R": 2603643534573568,
}
S133 = {
    "d": 22,
    "B": 64,
    "l": 5,
    "m": 133,
    "W": [128, 127, 127, 127, 127, 127],
    "M": [128] * 6,
    "H": 191758336,
    "R": 47939584,
}

L64 = [
    (6917529032390123371, 2305843010797016432),
    (6917529032389814729, 6917529032390123371),
    (8316572245822315116, 9100319073661129979),
    (9100319073661129979, 906799797364516045),
]


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cube(n: int) -> int:
    b = 1
    while b ** 3 < n:
        b += 1
    while (b - 1) ** 3 >= n:
        b -= 1
    return b


def verify_package() -> dict:
    readme = PACKAGE / "README.txt"
    hashes = []
    for line in readme.read_text().splitlines():
        parts = line.split(None, 1)
        if len(parts) != 2 or len(parts[0]) != 64:
            continue
        want, raw = parts
        marker = "/advisor-k-law-complete-package/"
        rel = raw.split(marker, 1)[1] if marker in raw else raw
        path = PACKAGE / rel
        got = sha256_file(path) if path.exists() else None
        hashes.append(
            {"path": str(path), "expected": want, "actual": got, "ok": got == want}
        )
    sums = []
    for line in (SEL / "SHA256SUMS").read_text().splitlines():
        if not line.strip():
            continue
        want, name = line.split(None, 1)
        path = SEL / name.strip()
        got = sha256_file(path) if path.exists() else None
        sums.append(
            {"name": name.strip(), "expected": want, "actual": got, "ok": got == want}
        )
    t0 = time.perf_counter()
    proc = subprocess.run(
        [
            sys.executable,
            "-B",
            str(SEL / "certificate.py"),
            str(PACKAGE / "context"),
        ],
        capture_output=True,
        text=True,
        timeout=60,
    )
    cert_wall = time.perf_counter() - t0
    cert = {
        "returncode": proc.returncode,
        "wall_seconds": cert_wall,
        "pass": "PASS" in proc.stdout and proc.returncode == 0,
        "stdout_tail": proc.stdout[-1200:],
        "stderr_tail": proc.stderr[-400:],
    }
    return {
        "package": str(PACKAGE),
        "readme_hashes": hashes,
        "selector_sha256sums": sums,
        "hashes_ok": all(r["ok"] for r in hashes + sums),
        "certificate": cert,
        "ok": all(r["ok"] for r in hashes + sums) and cert["pass"],
    }


def scalar_charge(d: int, W: int, M: int, N: int) -> tuple[int, int, int, int, int]:
    """Certified per-block pairs/slack terms for one coordinate."""
    b = cube(W)
    T = d * b ** 4
    S = math.isqrt(T)
    pairs = capacity = 0
    for z in range(-S, S + 1):
        count = max(0, min(N, (M - z) // b) - max(-N, -((M + z) // b)) + 1)
        capacity += count * (T + 1 - z * z)
        pairs += count

    def sqsum(n: int) -> int:
        return n * (n + 1) * (2 * n + 1) // 6

    q, r = divmod(min(M, N * b), b)
    mid = b // 2
    e = min(mid, r)
    ds = q * (sqsum(mid) + sqsum(b - mid - 1)) + sqsum(e)
    if r > mid:
        ds += sqsum(b - mid - 1) - sqsum(b - r - 1)
    extra = max(0, min(M - b * N, S))
    ds += sqsum(extra)
    D = (2 * (min(M, N * b) + extra) + 1) * (1 + T) - 2 * ds
    return b, T, pairs, capacity, D


def naive_ledger(schedule: dict) -> dict:
    d = schedule["d"]
    M = schedule["M"]
    adds = reads = writes = peak = 0
    steps = []
    for j, W in enumerate(schedule["W"][:-1]):
        a, b = M[j : j + 2]
        U, V = 2 * a + 1, 2 * b + 1
        base, T, pairs, C, D = scalar_charge(d, W, a, b)
        spectators = sum(U ** (d - k - 1) * V ** k for k in range(d))
        d_adds = spectators * (C - D)
        d_reads = spectators * (2 * C - D)
        d_writes = spectators * (C + U * (1 + T) - D)
        d_peak = (1 + T) * U ** (d - 1) * (U + V)
        adds += d_adds
        reads += d_reads
        writes += d_writes
        peak = max(peak, d_peak)
        steps.append(
            {
                "step": j,
                "b": base,
                "T": T,
                "pairs": pairs,
                "edges": C,
                "live": D,
                "spectators": spectators,
                "adds": d_adds,
            }
        )
    return {
        "adds": adds,
        "reads": reads,
        "writes": writes,
        "peak_words": peak,
        "steps": steps,
    }


def small_reverse_transition_check() -> dict:
    """Exact two-block reverse slack transition compared to direct enumeration."""
    from itertools import product

    d, B = 2, 3
    W0 = 2 * B
    W1 = cube(125 * W0 ** 2)
    old = list(product(range(-2, 3), repeat=d))
    terminal = (1, 0)

    def norm(x):
        return sum(a * a for a in x)

    def jump(y, w, keep):
        return tuple(a if (keep >> k) & 1 else u for k, (a, u) in enumerate(zip(y, w)))

    def eligible(y, w, J, keep, W):
        b = cube(W)
        T = d * b ** 4
        cond = (
            norm(y) <= d * W * W
            and norm([y[i] for i in range(d) if (J >> i) & 1]) <= T
            and norm([a - b * c for a, c in zip(y, w)]) <= T
        )
        return cond and norm(jump(y, w, keep)) ** 3 <= (25 * d) ** 3 * W ** 4

    def reverse(V, J, keep, W):
        b = cube(W)
        T = d * b ** 4
        tab = {(y, t): V[y] for y in old for t in range(T + 1)}
        for i in reversed(range(d)):
            after = {}
            for y in old:
                for t in range(T + 1):
                    total = 0
                    for a in range(-2, 3):
                        rem = t - (y[i] - b * a) ** 2
                        if rem < 0:
                            continue
                        z = y if (keep >> i) & 1 else y[:i] + (a,) + y[i + 1 :]
                        total += tab[z, rem]
                    after[y, t] = total % 67
            tab = after
        return {
            y: tab[y, T]
            if norm(y) <= d * W * W
            and norm([y[k] for k in range(d) if (J >> k) & 1]) <= T
            else 0
            for y in old
        }

    branches = [(j, s) for j in range(4) for s in range(4) if j & s == s]
    checked = 0
    for e1, e2 in product(branches, repeat=2):
        V = reverse(reverse({y: int(y == terminal) for y in old}, *e2, W1), *e1, W0)
        for y in old:
            count = 0
            for u in old:
                if not eligible(y, u, *e1, W0):
                    continue
                z = jump(y, u, e1[1])
                count += sum(
                    eligible(z, w, *e2, W1) and jump(z, w, e2[1]) == terminal
                    for w in old
                )
            if V[y] != count % 67:
                raise AssertionError((e1, e2, y, V[y], count))
            checked += 1
    return {"d": d, "B": B, "branches": len(branches) ** 2, "checked": checked}


def small_suffix_quotient_check() -> dict:
    """Exact backward suffix-response minimization on a tiny weighted box."""
    weights = [1, 1, 1]
    R = 4
    terminal = lambda y: (sum(y) % 2, sum(x * x for x in y) % 3)
    rows = [{} for _ in weights]
    outputs: dict = {}
    visits = [0] * (len(weights) + 1)

    def record(y, budget):
        i = len(y)
        visits[i] += 1
        if i == len(weights):
            v = terminal(y)
            return outputs.setdefault(v, len(outputs))
        tmax = math.isqrt(budget // weights[i])
        word = []
        for a in range(-tmax, tmax + 1):
            child = record(y + (a,), budget - weights[i] * a * a)
            if child >= 0:
                word.append((a, child))
        if not word:
            return -1
        return rows[i].setdefault(tuple(word), len(rows[i]))

    root = record((), R)
    widths = [len(r) for r in rows] + [len(outputs)]

    # Independent suffix-response enumeration at each cut.
    def energy(y):
        return sum(weights[i] * y[i] ** 2 for i in range(len(y)))

    def points(start, k, budget):
        if k == 0:
            yield ()
            return
        w = weights[start]
        limit = math.isqrt(budget // w)
        for a in range(-limit, limit + 1):
            for rest in points(start + 1, k - 1, budget - w * a * a):
                yield (a,) + rest

    direct_widths = []
    for cut in range(len(weights) + 1):
        response_rows = {}
        for y in points(0, cut, R):
            suffix_rows = []
            for z in points(cut, len(weights) - cut, R - energy(y)):
                suffix_rows.append((z, terminal(y + z)))
            response_rows[y] = tuple(sorted(suffix_rows))
        direct_widths.append(len(set(response_rows.values())))
    if direct_widths != widths:
        raise AssertionError((direct_widths, widths))
    return {
        "weights": weights,
        "R": R,
        "widths": widths,
        "direct_widths": direct_widths,
        "live_edges": sum(len(r) for r in rows),
        "root": root,
    }


def ntt(a: list[int], invert: bool, mod: int = 998244353, root: int = 3) -> None:
    n = len(a)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    length = 2
    while length <= n:
        wlen = pow(root, (mod - 1) // length, mod)
        if invert:
            wlen = pow(wlen, mod - 2, mod)
        half = length >> 1
        for i in range(0, n, length):
            w = 1
            for j in range(i, i + half):
                u = a[j]
                v = a[j + half] * w % mod
                a[j] = (u + v) % mod
                a[j + half] = (u - v) % mod
                w = w * wlen % mod
        length <<= 1
    if invert:
        inv_n = pow(n, mod - 2, mod)
        for i in range(n):
            a[i] = a[i] * inv_n % mod


def poly_mul_trunc(a: list[int], b: list[int], limit: int, mod: int = 998244353) -> list[int]:
    if min(len(a), len(b)) <= 64:
        out = [0] * min(limit, len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            if not ai:
                continue
            for j, bj in enumerate(b[: max(0, limit - i)]):
                out[i + j] = (out[i + j] + ai * bj) % mod
        return out
    need = min(limit, len(a) + len(b) - 1)
    n = 1
    while n < len(a) + len(b) - 1:
        n <<= 1
    fa = a + [0] * (n - len(a))
    fb = b + [0] * (n - len(b))
    ntt(fa, False, mod)
    ntt(fb, False, mod)
    for i in range(n):
        fa[i] = fa[i] * fb[i] % mod
    ntt(fa, True, mod)
    return fa[:need]


def separable_norm_block() -> dict:
    """Exact norm-only block via NTT, vs the certified naive spectator cost."""
    d, b, M, N, T = 22, 6, 128, 128, 28512
    # For one coordinate, the number of (u,v) contributing each squared
    # difference z^2 in the empty-subset block kernel.
    coeffs = {}
    for u in range(-M, M + 1):
        for v in range(-N, N + 1):
            z = u - b * v
            if z * z <= T:
                coeffs[z * z] = coeffs.get(z * z, 0) + 1
    K = [0] * (T + 1)
    for deg, value in coeffs.items():
        K[deg] = value % 998244353

    # Verify truncated polynomial multiplication on a small kernel.
    small_K = K[:100]
    naive = [0] * 199
    for i, ai in enumerate(small_K):
        for j, bj in enumerate(small_K):
            naive[i + j] = (naive[i + j] + ai * bj) % 998244353
    fft_small = poly_mul_trunc(small_K, small_K, 199, 998244353)
    small_ok = naive == fft_small

    # Binary exponentiation K^22 mod X^(T+1) at length 65536.
    ntt_len = 1
    while ntt_len < 2 * T + 1:
        ntt_len <<= 1
    t0 = time.perf_counter()
    power = K[:]
    result = [1]
    exponent = d
    convolutions = 0
    while exponent:
        if exponent & 1:
            result = poly_mul_trunc(result, power, T + 1)
            convolutions += 1
        exponent >>= 1
        if exponent:
            power = poly_mul_trunc(power, power, T + 1)
            convolutions += 1
    wall = time.perf_counter() - t0

    # Iteration 2: one full-length NTT + pointwise 22nd power.  This avoids
    # seven truncated multiplications but uses a larger transform/memory.
    full_n = 1
    while full_n < d * T + 1:
        full_n <<= 1
    t1 = time.perf_counter()
    full = K + [0] * (full_n - len(K))
    ntt(full, False, 998244353)
    for i in range(full_n):
        full[i] = pow(full[i], d, 998244353)
    ntt(full, True, 998244353)
    full_wall = time.perf_counter() - t1
    if full[: T + 1] != result:
        raise AssertionError("full-length NTT and binary exponentiation disagree")

    return {
        "d": d,
        "b": b,
        "M": M,
        "N": N,
        "T": T,
        "kernel_nnz": len(coeffs),
        "ntt_len": ntt_len,
        "convolutions": convolutions,
        "wall_seconds": wall,
        "full_length_ntt_len": full_n,
        "full_length_butterflies": 2 * (full_n // 2) * (full_n.bit_length() - 1),
        "full_length_wall_seconds": full_wall,
        "full_length_peak_words": 2 * full_n + (T + 1),
        "result_len": len(result),
        "result_sum_mod_verification_prime": sum(result) % 998244353,
        "small_convolution_check": bool(small_ok),
        "certified_naive_adds": (
            11954805259599465879719380331341944394834908103157072611838060
        ),
        "certified_naive_peak_words": (
            5951159950382305101869316403559023788399171742479909358274
        ),
        "optimized_butterflies": convolutions * 3 * (ntt_len // 2) * (ntt_len.bit_length() - 1),
        "optimized_peak_words": 2 * ntt_len + (T + 1),
        "scope": (
            "Separable norm-only block optimization; the coupled selector/frame "
            "transfer is not yet executed in this reduction."
        ),
    }


def fresh_uniform64_instance() -> dict:
    r = FIXTURE["r"]
    p = FIXTURE["p"]
    # Deterministic fresh scalar for reproducible tests; not the old fixture.
    secret = random.Random(2026122901).randrange(2, r)
    if math.gcd(secret, r) != 1:
        raise AssertionError("random scalar not full order")

    # Exact affine EC arithmetic.
    def ec_add(T, U):
        if T is None:
            return U
        if U is None:
            return T
        x, y = T
        u, v = U
        if x == u:
            if (y + v) % p == 0:
                return None
            m = (3 * x * x) * pow(2 * y, -1, p) % p
        else:
            m = (v - y) * pow((u - x) % p, -1, p) % p
        z = (m * m - x - u) % p
        return (z, (m * (x - z) - y) % p)

    def ec_mul(k, T):
        out = None
        base = T
        while k:
            if k & 1:
                out = ec_add(out, base)
            k >>= 1
            if k:
                base = ec_add(base, base)
        return out

    P = tuple(FIXTURE["P"])
    Q = ec_mul(secret, P)
    on_curve = (Q[1] * Q[1] - (Q[0] ** 3 + FIXTURE["B"])) % p == 0
    order_ok = ec_mul(r, P) is None and ec_mul(r, Q) is None
    return {
        "public_tuple": {
            "p": p,
            "r": r,
            "A": FIXTURE["A"],
            "B": FIXTURE["B"],
            "P": list(P),
            "Q": list(Q),
        },
        "secret_for_harness_only": secret,
        "on_curve": on_curve,
        "full_order_ok": order_ok,
    }


def quaternion_plane_structure(r: int, p: int) -> dict:
    """Verify that the four public forms are a Q8 orbit of isotropic vectors."""
    import s4_quotientnative_lift as qlift

    uv, av, bv, aw, bw = qlift.fast_quat_basis(r)
    u = int(uv[0])
    # For r = 3 mod 4 there is no i in F_r; the 64-bit fixture has r = 1 mod 4.
    assert (u * u + 1) % r == 0
    # Public linear maps (X,Y) -> (A_i,B_i), where F(A_i,B_i) = F_P(A_i + t B_i).
    maps = []
    for i in range(4):
        # A_i = av_i X + aw_i Y, B_i = bv_i X + bw_i Y
        maps.append(
            [
                [int(av[i]) % r, int(aw[i]) % r],
                [int(bv[i]) % r, int(bw[i]) % r],
            ]
        )
    small = int(r)
    # The four maps, up to sign, form a quaternion group orbit:
    # 1, i, j, k with i^2=j^2=k^2=-1 and ij = +/- k.
    def matmul(a, b):
        return [
            [
                (a[0][0] * b[0][0] + a[0][1] * b[1][0]) % small,
                (a[0][0] * b[0][1] + a[0][1] * b[1][1]) % small,
            ],
            [
                (a[1][0] * b[0][0] + a[1][1] * b[1][0]) % small,
                (a[1][0] * b[0][1] + a[1][1] * b[1][1]) % small,
            ],
        ]

    def same_up_to_scalar(a, b):
        """Return c with a = c*b mod r, or 0 if no such c exists."""
        pivot = None
        for i in range(2):
            for j in range(2):
                if b[i][j] % small:
                    pivot = (i, j)
                    break
            if pivot is not None:
                break
        if pivot is None:
            return 0
        i0, j0 = pivot
        scale = a[i0][j0] * pow(b[i0][j0], -1, small) % small
        if all(
            (scale * b[i][j] - a[i][j]) % small == 0
            for i in range(2)
            for j in range(2)
        ):
            return scale
        return 0

    # The four scalar forms L_i(X,Y) = A_i + t B_i depend on the secret t,
    # but their two coefficient rows (av,bv) and (aw,bw) are isotropic:
    # sum_i av_i^2 = sum_i av_i bv_i = sum_i bv_i^2 = 0.
    iso_rows = {
        "sum_av2": sum(int(av[i]) ** 2 for i in range(4)) % r,
        "sum_av_bv": sum(int(av[i]) * int(bv[i]) for i in range(4)) % r,
        "sum_bv2": sum(int(bv[i]) ** 2 for i in range(4)) % r,
        "sum_aw2": sum(int(aw[i]) ** 2 for i in range(4)) % r,
        "sum_aw_bw": sum(int(aw[i]) * int(bw[i]) for i in range(4)) % r,
        "sum_bw2": sum(int(bw[i]) ** 2 for i in range(4)) % r,
    }
    # Q8 orbit closure: for each left multiplication M_j, it permutes the
    # set {M_0,...,M_3} up to sign.
    orbit_table = []
    for j in range(4):
        row = []
        for i in range(4):
            prod = matmul(maps[j], maps[i])
            hit = None
            for k in range(4):
                scale = same_up_to_scalar(prod, maps[k])
                if scale:
                    hit = (k, scale)
                    break
            row.append(hit)
        orbit_table.append(row)
    closed = all(all(hit is not None for hit in row) for row in orbit_table)
    return {
        "r_mod_4": r % 4,
        "u_sqrt_minus_one": u,
        "isotropic_rows": iso_rows,
        "isotropic_identities": all(value == 0 for value in iso_rows.values()),
        "q8_orbit_closed": closed,
        "q8_orbit_table": orbit_table,
        "public_maps": maps,
    }


def universal_actual_frame_support() -> dict:
    """Exact universal support of the 405-coordinate plane sum on actual frames."""
    import numpy as np
    import s4_quotientnative_lift as qlift
    import geom_e2e_full as full
    from s4_p37_padded_prototype import contract_405_to_DdD, recover_from_DdD
    import s4_p37_padded_prototype as proto
    import s3_b_full_route as route
    import deep_compress_probe as deep
    import json as _json

    route._algebraic_e3_points_fast = deep.algebraic_e3_points
    table_root = CHAIR / "artifacts/finite-ring-tables-67-313-16693"

    def support_for(p: int, r: int, P, t_targets: list[int]):
        data = _json.loads((table_root / f"table_{p}_{r if p != 16477 else 16693}.json").read_text())
        # table stems are not uniformly p_r: use the stored F/dF.
        F = np.asarray(data["F"], dtype=np.int64) % p
        dF = np.asarray(data["dF"], dtype=np.int64) % p
        _, av, bv, aw, bw = qlift.fast_quat_basis(r)
        value_union: set[tuple[int, ...]] = set()
        deriv_union = [set() for _ in range(4)]
        for t in t_targets:
            L = [
                ((int(av[i]) + t * int(bv[i])) % r, (int(aw[i]) + t * int(bw[i])) % r)
                for i in range(4)
            ]
            a, b = L[2]
            c, d = L[3]
            s = np.arange(r, dtype=np.int64)[:, None]
            h = np.arange(r, dtype=np.int64)[None, :]
            grid = np.broadcast_arrays(s, h, (a * s + b * h) % r, (c * s + d * h) % r)
            S = np.einsum(
                "sti,stj,stk,stl->ijkl",
                *[F[g] for g in grid],
                optimize=True,
            ) % p
            value_union.update(map(tuple, np.argwhere(S).tolist()))
            for dd in range(4):
                fs = [dF[grid[i]] if i == dd else F[grid[i]] for i in range(4)]
                Sd = np.einsum(
                    "sti,stj,stk,stl->ijkl",
                    *fs,
                    optimize=True,
                ) % p
                deriv_union[dd].update(map(tuple, np.argwhere(Sd).tolist()))
        return value_union, deriv_union

    p67_data = _json.loads((table_root / "table_67_73.json").read_text())
    p67_F = np.asarray(p67_data["F"], dtype=np.int64) % 67
    p67_dF = np.asarray(p67_data["dF"], dtype=np.int64) % 67
    p67_val, p67_der = support_for(67, 73, (2, 12), list(range(1, 73)))
    p313_val, p313_der = support_for(313, 349, (1, 18), [1, 2, 17, 100])
    universal_value = sorted(p67_val & p313_val)
    universal_deriv = [sorted(p67_der[i] & p313_der[i]) for i in range(4)]

    # Verify that the fixture target's 74-coordinate reduced readout is exact.
    p, r, A, B = 67, 73, 0, 2
    P, t = (2, 12), 3
    Q = full._ec_mul_fp(p, A, t, P)
    data = p67_data
    L = data["L_raw"]
    _, _, hsv, _, _ = proto.stream._setup_hs_fast(p, A, B)
    hs = np.asarray(hsv, dtype=np.int64) % p

    def frame81(u, deriv=-1):
        out = [1]
        for i in range(4):
            vec = p67_dF[u[i]] if i == deriv else p67_F[u[i]]
            out = [a * int(b) % p for a in out for b in vec]
        return out

    S = np.zeros(405, dtype=np.int64)
    for s in range(r):
        for h in range(r):
            u = [(L[i][0] * s + L[i][1] * h) % r for i in range(4)]
            v = frame81(u)
            S[:81] = (S[:81] + v) % p
            for dd in range(4):
                S[81 + dd * 81 : 81 + (dd + 1) * 81] = (
                    S[81 + dd * 81 : 81 + (dd + 1) * 81] + frame81(u, dd)
                ) % p
    mask = np.zeros(405, dtype=bool)
    for idx in universal_value:
        mask[
            idx[0] * 27 + idx[1] * 9 + idx[2] * 3 + idx[3]
        ] = True
    for dd in range(4):
        for idx in universal_deriv[dd]:
            mask[81 + dd * 81 + idx[0] * 27 + idx[1] * 9 + idx[2] * 3 + idx[3]] = True
    Sred = np.where(mask, S, 0)
    F2, labels, D, dD = contract_405_to_DdD(Sred, p, hs)
    rec = recover_from_DdD(F2, labels, D, dD, p, A, P, Q, r)
    return {
        "universal_value_support_size": len(universal_value),
        "universal_value_support": universal_value,
        "universal_derivative_support_sizes": [len(x) for x in universal_deriv],
        "universal_derivative_supports": universal_deriv,
        "total_universal_support": len(universal_value)
        + sum(len(x) for x in universal_deriv),
        "full_405_support_on_p67_fixture": int(np.count_nonzero(S)),
        "reduced_74_readout_t_hat": rec.get("t_hat"),
        "reduced_74_readout_eq_ok": rec.get("eq_ok"),
        "scope": (
            "Universal support verified over all 72 nonzero p67 targets and four "
            "p313 targets; exact 74-coordinate reduced readout checked on p67."
        ),
    }


def special_64bit_box_structure() -> dict:
    """Exact base-64 decomposition of the 64-bit [0,r)^2 plane box."""
    p, r = FIXTURE["p"], FIXTURE["r"]
    two63 = 1 << 63
    delta_p = p - two63
    delta_r = r - two63
    assert delta_p > 0 and delta_r > 0

    def digits64(n: int) -> list[int]:
        out = []
        x = n
        while x:
            out.append(x % 64)
            x //= 64
        return out

    p_digits = digits64(p)
    r_digits = digits64(r)
    # [0,r) = [0,2^63) U [2^63,r).  Since delta_r < 64^6, the second
    # interval has only six nonzero base-64 digits.  Therefore [0,r)^2
    # splits into four top-level boxes, and the main box [0,2^63)^2 has
    # a unique lower endpoint.
    assert delta_r < 64 ** 6
    main_digits = 11  # r has 11 base-64 digits
    # [0,delta_r) as at most six radix-64 boxes by the first differing digit.
    partial_boxes = 0
    x = delta_r
    q = 0
    while x:
        if x % 64:
            partial_boxes += 1
        x //= 64
        q += 1
    exact_radix_boxes = 1 + 2 * partial_boxes + partial_boxes * partial_boxes
    # Endpoint choices for the full S133 digit box [0,64)^22 would be 2^22;
    # for the main box [0,2^63)^2 all 20 lower digits are full and the two
    # top digits are [0,8), so the lower endpoint is the unique surviving
    # endpoint branch in the shrinking-sign expansion.
    return {
        "p_minus_2_63": delta_p,
        "r_minus_2_63": delta_r,
        "p_base64_digits": p_digits,
        "r_base64_digits": r_digits,
        "r_zero_base64_digits_6_to_9": all(
            (r_digits[i] if i < len(r_digits) else 0) == 0 for i in range(6, 10)
        ),
        "top_level_plane_boxes": 4,
        "main_box_full_digits": 20,
        "main_box_partial_digits": 2,
        "main_box_unique_endpoint_branches": 1,
        "naive_full_64_box_endpoint_branches": 1 << 22,
        "partial_interval_radix_boxes": partial_boxes,
        "exact_plane_radix_boxes": exact_radix_boxes,
        "generic_two_coordinate_radix_boxes": 11 * 11,
        "scope": (
            "Exact integer decomposition of the 64-bit fixture plane box; "
            "not a scalar recovery."
        ),
    }


def public_child_run(public: dict) -> dict:
    """Fresh public-input child: verifies the 64-bit frame, no BSGS/rho."""
    import s4_quotientnative_lift as ql

    p, r = public["p"], public["r"]
    A, B = public["A"], public["B"]
    P, Q = tuple(public["P"]), tuple(public["Q"])
    t0 = time.perf_counter()
    lift = ql.QuotientNativeFrameLift(p, A, B, P, Q, r)
    wall = time.perf_counter() - t0
    return {
        "status": "blocked_coupled_transfer",
        "t_hat": None,
        "eq_ok": None,
        "k6_nonzeros": len(lift.k_nz),
        "k6_k_law_controls": bool(lift.k6_k_law_controls),
        "dual_k_law_controls": bool(lift.dual_k_law_controls),
        "wall_seconds": wall,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "scope": "Public frame/control check only; no BSGS/rho and no scalar claim.",
    }


def small_p67_readout() -> dict:
    """Direct p67 plane 405 parity and t_hat=3 recovery as a small-bound test."""
    import numpy as np
    import geom_e2e_full as full

    sys.path.insert(0, str(CHAIR / "artifacts/finite-ring-tables-67-313-16693"))
    from s4_p37_padded_prototype import contract_405_to_DdD, recover_from_DdD
    import s4_p37_padded_prototype as proto
    import s3_b_full_route as route
    import deep_compress_probe as deep

    # Keep the small-bound probe usable without the optional FLINT package.
    route._algebraic_e3_points_fast = deep.algebraic_e3_points

    p, r, A, B = 67, 73, 0, 2
    P, t = (2, 12), 3
    Q = full._ec_mul_fp(p, A, t, P)
    data = json.loads(
        (CHAIR / "artifacts/finite-ring-tables-67-313-16693/table_67_73.json").read_text()
    )
    F = np.array(data["F"], dtype=np.int64) % p
    dF = np.array(data["dF"], dtype=np.int64) % p
    L = data["L_raw"]
    _, _, hsv, _, _ = proto.stream._setup_hs_fast(p, A, B)
    hs = np.asarray(hsv, dtype=np.int64) % p

    def frame81(u, deriv=-1):
        out = [1]
        for i in range(4):
            vec = dF[u[i]] if i == deriv else F[u[i]]
            out = [a * int(b) % p for a in out for b in vec]
        return out

    S = np.zeros(405, dtype=np.int64)
    for s in range(r):
        for h in range(r):
            u = [(L[i][0] * s + L[i][1] * h) % r for i in range(4)]
            v = frame81(u)
            S[:81] = (S[:81] + v) % p
            for dd in range(4):
                dv = frame81(u, dd)
                S[81 + dd * 81 : 81 + (dd + 1) * 81] = (
                    S[81 + dd * 81 : 81 + (dd + 1) * 81] + dv
                ) % p
    F2, labels, D, dD = contract_405_to_DdD(S, p, hs)
    rec = recover_from_DdD(F2, labels, D, dD, p, A, P, Q, r)
    return {
        "direct_plane_points": r * r,
        "outputs_405_nonzero": int(np.count_nonzero(S)),
        "t_hat": rec.get("t_hat"),
        "eq_ok": rec.get("eq_ok"),
        "scope": "Direct small p67 plane 405 value+four-variation readout and scalar recovery.",
    }


def main() -> None:
    if "--public-child" in sys.argv:
        ac = argparse.ArgumentParser()
        ac.add_argument("--public-child", action="store_true")
        ac.add_argument("--p", type=int, required=True)
        ac.add_argument("--r", type=int, required=True)
        ac.add_argument("--A", type=int, required=True)
        ac.add_argument("--B", type=int, required=True)
        ac.add_argument("--P", type=int, nargs=2, required=True)
        ac.add_argument("--Q", type=int, nargs=2, required=True)
        args = ac.parse_args()
        print(json.dumps(public_child_run({
            "p": args.p, "r": args.r, "A": args.A, "B": args.B,
            "P": args.P, "Q": args.Q,
        }), sort_keys=True))
        return
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", type=Path)
    args = ap.parse_args()
    started = time.perf_counter()
    package = verify_package()
    if not package["ok"]:
        raise AssertionError(package["certificate"])
    s37 = naive_ledger(S37)
    s133 = naive_ledger(S133)
    if s37["adds"] != 6069390105227536941128551861331189191896:
        raise AssertionError(("S37 adds", s37["adds"]))
    if s133["adds"] != 11954805259599465879719380331341944394834908103157072611838060:
        raise AssertionError(("S133 adds", s133["adds"]))
    small_rev = small_reverse_transition_check()
    small_quot = small_suffix_quotient_check()
    separable = separable_norm_block()
    fresh = fresh_uniform64_instance()
    pub = fresh["public_tuple"]
    child = subprocess.run(
        [
            sys.executable, "-B", str(Path(__file__).resolve()), "--public-child",
            "--p", str(pub["p"]), "--r", str(pub["r"]),
            "--A", str(pub["A"]), "--B", str(pub["B"]),
            "--P", str(pub["P"][0]), str(pub["P"][1]),
            "--Q", str(pub["Q"][0]), str(pub["Q"][1]),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        env=os.environ.copy(),
        timeout=60,
    )
    if child.returncode:
        raise AssertionError(child.stderr[-1000:])
    child_out = json.loads(child.stdout)
    p67 = small_p67_readout()
    quaternion64 = quaternion_plane_structure(pub["r"], pub["p"])
    support = universal_actual_frame_support()
    box64 = special_64bit_box_structure()
    receipt = {
        "task": "s8-uniform64-scalar-route",
        "package": package,
        "naive_s37": {k: v for k, v in s37.items() if k != "steps"},
        "naive_s133": {k: v for k, v in s133.items() if k != "steps"},
        "small_reverse_transition": small_rev,
        "small_suffix_quotient": small_quot,
        "separable_norm_optimization": separable,
        "fresh_uniform64_instance": fresh,
        "fresh_public_child": child_out,
        "small_p67_readout": p67,
        "quaternion_plane_64": quaternion64,
        "universal_actual_frame_support": support,
        "special_64bit_box_structure": box64,
        "wall_seconds": time.perf_counter() - started,
    }
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(receipt, indent=2) + "\n")
    print(
        json.dumps(
            {
                "package_ok": package["ok"],
                "s37_adds": str(s37["adds"]),
                "s133_adds": str(s133["adds"]),
                "small_transition_checked": small_rev["checked"],
                "small_quotient_widths": small_quot["widths"],
                "separable_convolutions": separable["convolutions"],
                "separable_butterflies": separable["optimized_butterflies"],
                "separable_wall_seconds": round(separable["wall_seconds"], 6),
                "fresh_Q": fresh["public_tuple"]["Q"],
                "fresh_full_order_ok": fresh["full_order_ok"],
                "p67_t_hat": p67["t_hat"],
                "quaternion64_isotropic": quaternion64["isotropic_identities"],
                "quaternion64_q8_closed": quaternion64["q8_orbit_closed"],
                "universal_output_support": support["total_universal_support"],
                "reduced_74_t_hat": support["reduced_74_readout_t_hat"],
                "r_zero_base64_digits_6_to_9": box64[
                    "r_zero_base64_digits_6_to_9"
                ],
                "main_box_unique_endpoint_branches": box64[
                    "main_box_unique_endpoint_branches"
                ],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
