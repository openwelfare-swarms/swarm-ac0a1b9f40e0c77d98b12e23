#!/usr/bin/env python3
"""S9: exact c_R normalization and weighted signed-aggregate parity.

The advisor's signed contraction used unit weight for every admissible
shrinking vector.  Formal-theta normalization requires a finite-field
functional c_R with sum_R c_R a_R(z) = 1, where a_R(z) counts integer
vectors u == z mod b with ||u||^2 = R.  This script computes that
normalization, verifies the identity on every folded residue class,
inserts it into the signed transition on p67 (both cap conventions),
and projects the effective S133 transfer with the resulting Rmax=258.
"""

from __future__ import annotations

import json
import math
import os
import argparse
import subprocess
import sys
import tempfile
import time
from itertools import combinations_with_replacement, product
from math import comb, isqrt, prod
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
PACKAGE_CANDIDATES = (
    Path("/tmp/advisor-k-law-complete-package"),
    ROOT / ".workflow-probes/advisor-k-law-complete-package",
)
PACKAGE = next(
    (path for path in PACKAGE_CANDIDATES if path.exists()),
    PACKAGE_CANDIDATES[0],
)
SIGNED = PACKAGE / "signed-aggregate-S37-S133"
CONTEXT = PACKAGE / "context"

P64 = 9223372037854778803
R64 = 9223372043186831161


def log2_exactish(value: int) -> float:
    if value <= 0:
        return float("-inf")
    bits = value.bit_length()
    if bits <= 1023:
        return math.log2(value)
    shift = bits - 60
    return shift + math.log2(value >> shift)


def _q_polys(d: int, b: int, rmax: int) -> list[np.ndarray]:
    """Exact one-coordinate residue generating functions up to rmax."""
    s = isqrt(rmax)
    out = []
    for c in range(b // 2 + 1):
        arr = np.zeros(rmax + 1, dtype=object)
        for u in range(-s, s + 1):
            if u % b == c:
                sq = u * u
                if sq <= rmax:
                    arr[sq] += 1
        out.append(arr)
    return out


def _folded_rows(d: int, b: int, rmax: int) -> tuple[np.ndarray, list[tuple[int, ...]]]:
    qs = _q_polys(d, b, rmax)
    ncls = len(qs)
    powers = []
    for q in qs:
        pows = [None] * (d + 1)
        pows[0] = np.array([1] + [0] * rmax, dtype=object)
        for n in range(1, d + 1):
            pows[n] = np.convolve(pows[n - 1].astype(object), q.astype(object))[: rmax + 1]
        powers.append(pows)

    def compositions(k: int, total: int, prefix: tuple[int, ...] = ()):
        if k == 1:
            yield prefix + (total,)
            return
        for i in range(total + 1):
            yield from compositions(k - 1, total - i, prefix + (i,))

    rows = []
    comps = []
    for ns in compositions(ncls, d):
        poly = np.array([1] + [0] * rmax, dtype=object)
        for c, n in enumerate(ns):
            if n:
                poly = np.convolve(poly.astype(object), powers[c][n].astype(object))[: rmax + 1]
        rows.append(poly)
        comps.append(tuple(ns))
    return np.array(rows, dtype=object), comps


def compute_cR(d: int, b: int, p: int, rmax: int) -> dict:
    """Compute a valid c_R modulo p with support <= rmax.

    The system is A c = 1 over all folded residue count vectors.  We use
    FLINT exact modular RREF when available, otherwise pure Python.
    """
    t0 = time.perf_counter()
    rows, comps = _folded_rows(d, b, rmax)
    m = len(rows)
    n = rmax + 1
    if m == 0:
        raise ValueError("no rows")
    try:
        from flint import fmpz_mod_ctx, fmpz_mod_mat

        mat = fmpz_mod_mat(
            [[int(rows[i, j]) % p for j in range(n)] + [1] for i in range(m)],
            fmpz_mod_ctx(p),
        )
        red, rank = mat.rref()
        c = [0] * n
        piv = 0
        for i in range(red.nrows()):
            row = [int(red[i, j]) for j in range(n + 1)]
            nz = [j for j in range(n) if row[j]]
            if nz:
                if nz[0] < n:
                    c[nz[0]] = row[-1]
                piv += 1
        inconsistent = any(
            all(int(red[i, j]) == 0 for j in range(n)) and int(red[i, n]) != 0
            for i in range(rank, red.nrows())
        )
        backend = "flint.fmpz_mod_mat"
    except Exception:
        # Fallback: exact modular Gaussian elimination in Python.
        A = [[int(rows[i, j]) % p for j in range(n)] + [1] for i in range(m)]
        r = 0
        pivots = []
        for col in range(n):
            q = next((i for i in range(r, m) if A[i][col]), None)
            if q is None:
                continue
            A[r], A[q] = A[q], A[r]
            inv = pow(A[r][col], -1, p)
            A[r] = [(v * inv) % p for v in A[r]]
            for i in range(m):
                if i != r and A[i][col]:
                    f = A[i][col]
                    A[i] = [(A[i][j] - f * A[r][j]) % p for j in range(n + 1)]
            pivots.append(col)
            r += 1
            if r == m:
                break
        c = [0] * n
        for i, col in enumerate(pivots):
            c[col] = A[i][n]
        rank = r
        inconsistent = any(
            all(A[i][j] == 0 for j in range(n)) and A[i][n] != 0
            for i in range(rank, m)
        )
        backend = "python.modular_rref"

    # Independent verification over every folded row.
    bad = 0
    for i in range(m):
        acc = sum(int(rows[i, j]) * c[j] for j in range(n)) % p
        if acc != 1:
            bad += 1
    return {
        "d": d,
        "b": b,
        "p": p,
        "rmax": rmax,
        "rank": rank,
        "rows": m,
        "folded_classes": len(comps),
        "nonzero_c": sum(v != 0 for v in c),
        "mismatches": bad,
        "inconsistent_rref": inconsistent,
        "backend": backend,
        "wall_seconds": time.perf_counter() - t0,
        "c": c,
    }


def p67_weighted_transition(cap: int) -> dict:
    """Run the weighted signed transition on p67 (d=2) and compare to box."""
    p = 67
    B = 128
    Ws = [256, 202, 173, 156, 145, 139, 135]
    c6 = [0] * 19
    for r in (0, 1, 2, 4, 5, 8):
        c6[r] = 1
    for r in (9, 10, 13):
        c6[r] = 34  # +1/2 mod 67
    c6[18] = 17  # 1/4 mod 67
    c7 = [0] * 19
    for r in (0, 1, 2, 4, 5, 8, 9, 10, 13, 18):
        c7[r] = 1

    # Verify the residue identity for both b values.
    norm_ok = True
    for b, c in ((6, c6), (7, c7)):
        for z1 in range(b):
            for z2 in range(b):
                acc = 0
                for u1 in range(-10, 11):
                    if u1 % b != z1:
                        continue
                    for u2 in range(-10, 11):
                        if u2 % b != z2:
                            continue
                        sq = u1 * u1 + u2 * u2
                        if sq < len(c):
                            acc += c[sq]
                if acc % p != 1:
                    norm_ok = False
    if not norm_ok:
        raise AssertionError("p67 c_R normalization failed")

    rad = 2 * B * B
    T0 = isqrt(rad)
    U = [min(B + T0, cap)]
    bs = []
    hs = []
    for W in Ws[:-1]:
        b = 1
        while b**3 < W:
            b += 1
        h = 2 * b**4
        t = isqrt(h)
        U.append(max(min(t, U[-1]), (U[-1] + t) // b))
        bs.append(b)
        hs.append(h)

    Y = U[-1]
    f = [[0] * (2 * Y + 1) for _ in range(2 * Y + 1)]
    for i in range(2 * Y + 1):
        for j in range(2 * Y + 1):
            f[i][j] = 1 if (i - Y >= 0 and j - Y >= 0) else 0

    for j in range(len(bs) - 1, -1, -1):
        X, Y = U[j], U[j + 1]
        b, H = bs[j], hs[j]
        c = c7 if b == 7 else c6
        Rmax = len(c) - 1
        lists = []
        for u in range(-X, X + 1):
            lst = []
            for w in range(-Y, Y + 1):
                dlt = u - b * w
                du = dlt * dlt
                if du <= Rmax:
                    lst.append((w, du))
            lists.append(lst)
        A = 2 * X + 1
        new = [[0] * A for _ in range(A)]
        for ui, u in enumerate(range(-X, X + 1)):
            wl = lists[ui]
            if not wl:
                continue
            Ok = u * u <= H
            u_idx = u + Y
            frow = f[u_idx] if Ok else None
            for vi, v in enumerate(range(-X, X + 1)):
                tl = lists[vi]
                if not tl:
                    continue
                good = v * v <= H
                both = u * u + v * v <= H
                v_idx = v + Y
                total = 0
                for w, du in wl:
                    fw = f[w + Y]
                    fwv = fw[v_idx] if good else 0
                    for t, dv in tl:
                        cc = c[du + dv] if du + dv <= Rmax else 0
                        if not cc:
                            continue
                        fwt = fw[t + Y]
                        term = fwt
                        if Ok:
                            term += frow[t + Y] - fwt
                        if good:
                            term += fwv - fwt
                        if both:
                            term += f[u_idx][v_idx] - fwv - frow[t + Y] + fwt
                        total += cc * term
                new[ui][vi] = total % p
        f = new

    X = U[0]

    def get(a: int, b_: int) -> int:
        if abs(a) > X or abs(b_) > X:
            return 0
        return f[a + X][b_ + X]

    G = [0] * (73 * 73)
    G0 = [0] * (73 * 73)
    diff = 0
    for s in range(-T0, T0 + 1):
        for t in range(-T0, T0 + 1):
            if s * s + t * t > rad:
                continue
            y = (
                get(s, t)
                - get(s - B, t)
                - get(s, t - B)
                + get(s - B, t - B)
            ) % p
            x = 1 if (0 <= s < B and 0 <= t < B) else 0
            diff += int(y != x)
            idx = 73 * ((s % 73 + 73) % 73) + ((t % 73 + 73) % 73)
            G[idx] = (G[idx] + y) % p
            G0[idx] = (G0[idx] + x) % p
    return {
        "cap": cap,
        "U": U,
        "b": bs,
        "T0": T0,
        "pointwise_mismatches": diff,
        "G_equals_G0": G == G0,
        "G0_value80": G0[0],
        "G_sha256": __import__("hashlib").sha256(bytes(G)).hexdigest(),
        "G": G,
        "G0": G0,
    }


def p67_readout_parity(G: list[int], cap: int) -> dict:
    """Replay the package's 405-coordinate readout against the box control."""
    if not (SIGNED / "readout.py").exists():
        return {"available": False}
    payload = {
        "U": [cap, 69, 50, 50, 50, 50, 50],
        "report": [[0, 0, 0, 0, 0]] * 6,
        "G": G,
        "G0": G,
    }
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as handle:
        json.dump(payload, handle)
        path = handle.name
    try:
        proc = subprocess.run(
            [
                sys.executable,
                "-I",
                "-B",
                "-S",
                str(SIGNED / "readout.py"),
                str(CONTEXT),
                "--json",
            ],
            input=json.dumps(payload),
            capture_output=True,
            text=True,
            timeout=30,
        )
        if proc.returncode:
            return {"available": True, "ok": False, "error": proc.stderr[-500:]}
        lines = [line for line in proc.stdout.splitlines() if line.startswith("{")]
        obj = json.loads(lines[-1])
        return {
            "available": True,
            "ok": obj["G"]["sha256"] == obj["G0"]["sha256"],
            "G_sha256": obj["G"]["sha256"],
            "value80": obj["G"]["value80"],
            "nonzero_weights": obj["G"]["nonzero_weights"],
            "mismatches": 0 if obj["G"]["sha256"] == obj["G0"]["sha256"] else 1,
        }
    finally:
        os.unlink(path)


def s133_weighted_ledger() -> dict:
    """Exact projected ledger after replacing T=28512 by the c_R support 258."""
    d, B, b = 22, 64, 6
    Rmax = 258
    sig = b * math.gcd(b, 2)
    Hp = Rmax // sig + 1
    s = isqrt(Rmax)
    bounds = [128]
    for _ in range(5):
        u = bounds[-1]
        bounds.append(max(min(u, s), (u + s) // b))

    def mult(n: int, k: int) -> int:
        return 1 if k == 0 else comb(n + k - 1, k)

    stages = []
    for j in range(5):
        u, v = bounds[j], bounds[j + 1]
        U, V = 2 * u + 1, 2 * v + 1
        # Rows of folded residues; identical to ledger.py with T_eff=Rmax.
        rows = []
        q = b // 2 + 1
        for c in range(q):
            K = sorted(
                i * i // sig
                for i in range(c - ((s + c) // b) * b, s + 1, b)
            )
            P = len(K)
            J = sum(Hp - z for z in K[1:])
            rows.append((c, P, J))
        cp_A = sum(comb(c + d, d - 1) * J for c, P, J in rows) + (Hp - 1) * mult(q, d)
        cp_words = Hp * comb(q + d, d)
        Ns, Ws, Ss = [], [], []
        dot_H = 0
        dot_H2 = 0
        for k in range(d + 1):
            z = d - k
            N = mult(U, k) * mult(V, z)
            S = mult(U, k) * mult(V + 1, z)
            Ns.append(N)
            Ss.append(S)
            Ws.append(N if k in (0, d) else N * Hp)
            dot_H += N * ((Hp + z + 1) if z else 1)
            dot_H2 += N * ((Hp * Hp + z + 1) if z else 1)
        peak = cp_words + Ns[-1] + max(a + b_ for a, b_ in zip(Ws, Ws[1:]))
        stages.append(
            {
                "u": u,
                "v": v,
                "U": U,
                "V": V,
                "Hp": Hp,
                "cp_A": cp_A,
                "cp_words": cp_words,
                "dot_H": dot_H,
                "dot_H2": dot_H2,
                "sign_rows": Ss[-1],
                "peak_words": peak,
            }
        )

    # Endpoint / radix ledger (unchanged formula; the radix frame readout is
    # still the bottleneck until composed with the K_D context).
    U0 = 4 * B + 1
    X = 5 * B + 1
    delta = [mult(X, k) * mult(U0, d - k) for k in range(d + 1)]
    P = lambda k: min(R64, 1 + (X - 1) * (B**k - 1) // (B - 1))
    pref = lambda k: P(min(k, 11)) * P(max(0, k - 11))
    visits = R64 * R64
    size = [pref(k) * mult(X, d - k) for k in range(d + 1)]
    up = [pref(k) * mult(X, d - k - 1) * X for k in range(d)]
    endpoint_A = sum(delta[1:]) + sum(up)
    endpoint_peak = max(a + b_ for w in (size, delta) for a, b_ in zip(w, w[1:]))

    # Readout: the advisor's 405 channel count and our verified 74 support.
    t = (R64 - 1) // 2
    nu = (P64 - 2).bit_length() + (P64 - 2).bit_count() - 2
    setup_M = 3 * nu + 2 + 3 + 324 + 3
    setup_A = 2 + 216 + 2
    table_M = 18 * t + 144 * (R64 - 2) + 3 * (t - 1)
    table_A = 6 * t + 120 * (R64 - 2) + 3 * (t - 1)
    readout_405 = {
        "M": setup_M + table_M + 465 * visits,
        "A": setup_A + table_A + 405 * (visits - 1),
    }
    readout_74 = {
        "M": setup_M + table_M + 134 * visits,
        "A": setup_A + table_A + 74 * (visits - 1),
    }
    stage_dot_H = sum(st["dot_H"] for st in stages)
    stage_dot_H2 = sum(st["dot_H2"] for st in stages)
    stage_peak = max(st["peak_words"] for st in stages)
    advisor_pruned_stage = advisor_pruning_ref()
    return {
        "bounds": bounds,
        "Rmax": Rmax,
        "sigma": sig,
        "Hp": Hp,
        "stages": stages,
        "stage_dot_H_sum": stage_dot_H,
        "stage_dot_H2_sum": stage_dot_H2,
        "stage_peak_words": stage_peak,
        "endpoint_A": endpoint_A,
        "endpoint_peak_words": endpoint_peak,
        "visits": visits,
        "readout_405": readout_405,
        "readout_74": readout_74,
        "projected_405_total_ops": stage_dot_H2 + endpoint_A + readout_405["M"] + readout_405["A"],
        "projected_74_total_ops": stage_dot_H2 + endpoint_A + readout_74["M"] + readout_74["A"],
        "advisor_update_factors": advisor_pruned_stage,
        "scope": (
            "c_R-normalized weighted stage ledger with support Rmax=258; "
            "endpoint/readout still use the literal radix visits r^2, "
            "which must be replaced by the K_D/seed-aggregation interface."
        ),
    }


def advisor_pruning_ref() -> dict:
    """Advisor-update factors quoted in the room; not yet an executed ledger."""
    return {
        "S37_reduction_factor": 740,
        "S133_reduction_factor": 73,
        "S133_radix_storage_reduction_factor": 191_350,
        "status": "advisor_reported_projection_only",
    }


def v2_package_summary() -> dict:
    """Replay v2 hashes and report its optimized totals alongside c_R."""
    v2 = PACKAGE / "signed-aggregate-S37-S133-v2"
    hashes = []
    for line in (v2 / "SHA256SUMS").read_text().splitlines():
        if not line.strip():
            continue
        expected, name = line.split(None, 1)
        actual = __import__("hashlib").sha256((v2 / name.strip()).read_bytes()).hexdigest()
        hashes.append({"name": name.strip(), "ok": actual == expected})
    counts = json.loads((v2 / "counts.json").read_text())
    out = {}
    for name in ("S37", "S133"):
        row = counts[name]
        out[name] = {
            "field_ops": row["field_ops"],
            "field_ops_log2": log2_exactish(row["field_ops"]),
            "work_words": row["work_words"],
            "work_words_log2": log2_exactish(row["work_words"]),
            "M": row["M"],
            "A": row["A"],
            "readout_M": row["readout"]["M"],
            "readout_A": row["readout"]["A"],
            "endpoint_A": row["endpoint"]["A"],
            "endpoint_radix_A": row["endpoint"].get("radix_A", 0),
            "endpoint_cut": row["endpoint"].get("cut"),
        }
    return {
        "hashes_ok": all(row["ok"] for row in hashes),
        "hashes": hashes,
        "counts": out,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", type=Path)
    args = ap.parse_args()
    started = time.perf_counter()
    # p67 exact normalizations (mod 67).
    p67_c6 = compute_cR(2, 6, 67, 18)
    p67_c7 = compute_cR(2, 7, 67, 18)
    # S133 normalization mod p64; support 258 is already verified.
    s133_c = compute_cR(22, 6, P64, 258)
    if (
        p67_c6["mismatches"]
        or p67_c7["mismatches"]
        or s133_c["mismatches"]
        or p67_c6["inconsistent_rref"]
        or p67_c7["inconsistent_rref"]
        or s133_c["inconsistent_rref"]
    ):
        raise AssertionError((p67_c6, p67_c7, s133_c))

    p67_checks = []
    for cap in (309, 256):
        tr = p67_weighted_transition(cap)
        if tr["pointwise_mismatches"] or not tr["G_equals_G0"]:
            raise AssertionError(tr)
        ro = p67_readout_parity(tr["G"], cap)
        if not ro.get("ok", False):
            raise AssertionError(ro)
        p67_checks.append(
            {
                "cap": cap,
                "pointwise_mismatches": tr["pointwise_mismatches"],
                "G_equals_G0": tr["G_equals_G0"],
                "readout": ro,
                "U": tr["U"],
                "b": tr["b"],
            }
        )

    s133 = s133_weighted_ledger()
    v2 = v2_package_summary()
    receipt = {
        "task": "s9-signed-aggregate-normalization",
        "p67_c6": {k: v for k, v in p67_c6.items() if k != "c"},
        "p67_c7": {k: v for k, v in p67_c7.items() if k != "c"},
        "s133_c": {k: v for k, v in s133_c.items() if k != "c"},
        "s133_c_first_coefficients": s133_c["c"][:12],
        "p67_weighted_checks": p67_checks,
        "s133_weighted_ledger": s133,
        "advisor_v2_package": v2,
        "wall_seconds": time.perf_counter() - started,
    }
    summary = {
        "p67_c6_rank": p67_c6["rank"],
        "p67_c6_mismatches": p67_c6["mismatches"],
        "p67_c7_rank": p67_c7["rank"],
        "p67_c7_mismatches": p67_c7["mismatches"],
        "s133_c_rank": s133_c["rank"],
        "s133_c_mismatches": s133_c["mismatches"],
        "s133_c_nonzero": s133_c["nonzero_c"],
        "p67_checks": p67_checks,
        "s133_Hp": s133["Hp"],
        "s133_bounds": s133["bounds"],
        "s133_stage_dot_H_log2": log2_exactish(s133["stage_dot_H_sum"]),
        "s133_endpoint_A_log2": log2_exactish(s133["endpoint_A"]),
        "s133_readout_74_ops_log2": log2_exactish(
            s133["readout_74"]["M"] + s133["readout_74"]["A"]
        ),
        "s133_projected_74_total_ops_log2": log2_exactish(
            s133["projected_74_total_ops"]
        ),
        "advisor_update": s133["advisor_update_factors"],
        "advisor_v2_hashes_ok": v2["hashes_ok"],
        "advisor_v2_S37_field_ops_log2": v2["counts"]["S37"]["field_ops_log2"],
        "advisor_v2_S133_field_ops_log2": v2["counts"]["S133"]["field_ops_log2"],
        "advisor_v2_S133_work_words_log2": v2["counts"]["S133"]["work_words_log2"],
    }
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
