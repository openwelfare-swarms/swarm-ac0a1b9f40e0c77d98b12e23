#!/usr/bin/env python3
"""Section 4 diagonal-weight Fseries/interval contraction gate.

Tests whether the Section 4.2 diagonal-weight construction can actually
contract the real 405 full-box output below r^2.

The script computes:

  * exact Section 4 W_j ladders, terminal nonnegative counts, and Section 4.2
    diagonal M_i / w_i / H values for p313/r349, p1033/r1087, p15/r16693;
  * an exact distinct-key witness for the literal diagonal-weight Fseries:
    the admissible vectors (x_*=1, x_1=a, x_2=-b, all others 0), with
    0 <= a,b <= 2r, already give (2r+1)^2 distinct (T,Y) keys, strictly
    above r^2 at all three targets;
  * exact 405 reference outputs for p313, p1033 and p15 (the latter against
    the committed 7c5590d output hash), with zero hidden plane-pair rounding;
  * the constant-sequence terminal-only negative control.

The outcome is a termination witness for the literal m-dimensional diagonal
Fseries table (terminal list < r^2 is not the table support), plus an exact
callable reference provider for parity.  No sub-r^2 or 100x claim is made.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import resource
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [
    os.path.join(ROOT, "prototypes"),
    os.path.join(ROOT, "scripts"),
    os.path.join(ROOT, "artifacts", "prime-field-formal-source"),
    os.path.join(ROOT, "src"),
]

import geom_e2e_full as full
import s4_quotientnative_fullbox_contract as fc
import s4_quotientnative_lift as ql
from s4_mixed_cut_contraction import shared_pair_contraction
from s4_quotientnative_orbit_subquadratic import fast_fullbox_lift, find_beta, symmetry_rows

CURVES = [
    ("p313_r349", 313, 0, 10, (1, 18), 349, 17),
    ("p1033_r1087", 1033, 0, 5, (1, 218), 1087, 7),
    ("p15_r16693", 16477, 0, 2, (14928, 11036), 16693, 7),
]


def next_power_of_two(n: int) -> int:
    return 1 << (n - 1).bit_length() if n > 1 else 1


def section4_ladder(r: int):
    """Exact W_j ladder, terminal count and Section 4.2 diagonal weights."""
    W = [2 * r]
    bit = (2 * r - 1).bit_length()
    l = 0
    while (2 ** l) * bit > 3 ** l:
        w = W[-1]
        # ceil_cuberoot(125*w^2), integer arithmetic
        lo, hi = 0, 1
        while hi ** 3 < 125 * w * w:
            hi *= 2
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if mid ** 3 < 125 * w * w:
                lo = mid
            else:
                hi = mid
        W.append(hi)
        l += 1
    d = 2
    m = 1 + d * (l + 1)
    # Section 4.2: initial y^(0) uses W_0; w^(j) uses W_{j+1};
    # all bounds round up to a power of two; z_* has M=1.
    M = [1] + [next_power_of_two(W[0])] * d
    for j in range(l):
        M += [next_power_of_two(W[j + 1])] * d
    M0p = max(M)
    weights = tuple((M0p // x) ** 2 for x in M)
    H = 4 * m * d * M0p * M0p
    Wl = W[-1]
    rad2 = d * Wl * Wl
    R = math.isqrt(rad2)
    terminal = sum(
        math.isqrt(rad2 - x * x) + 1 for x in range(R + 1)
    )
    return {
        "r": r,
        "W_seq": W,
        "l": l,
        "d": d,
        "m": m,
        "M0_prime": M0p,
        "M": M,
        "diagonal_weights": list(weights),
        "H_section4_2": H,
        "terminal_nonnegative_points": terminal,
        "terminal_less_than_r2": terminal < r * r,
        "r2": r * r,
    }


def fixed_star_ball_count(n: int, t: int) -> int:
    """Exact B(n,t) count of Z^n vectors with squared norm <= t."""
    dp = [0] * (t + 1)
    dp[0] = 1
    for _ in range(n):
        ndp = [0] * (t + 1)
        for s, val in enumerate(dp):
            if val:
                for a in range(-math.isqrt(t - s), math.isqrt(t - s) + 1):
                    ndp[s + a * a] += val
        dp = ndp
    return sum(dp)


def fseries_key_witness(r: int, diag: dict):
    """Exact distinct (T,Y) key lower bound for the literal Fseries table.

    Use admissible vectors with z_*=1, y^(0)=(a,-b), all other variables 0,
    for 0 <= a,b <= 2r.  For fixed a-b, T is strictly increasing in b, so
    the pair (T,Y)=(..., 2*(1+a-b)) is injective.  All these vectors lie
    inside the Section 4.2 norm bound because M0' >= 2r and m*d >= 30.
    """
    M0p = diag["M0_prime"]
    m, d = diag["m"], diag["d"]
    bound_lhs = M0p * M0p + 2 * (2 * r) ** 2
    bound_rhs = m * d * M0p * M0p
    admissible = bool(bound_lhs <= bound_rhs)
    count = (2 * r + 1) ** 2
    # Small exhaustive witness check where feasible; formula proof for all.
    checked_distinct = None
    if r <= 349:
        seen = set()
        for a in range(2 * r + 1):
            for b in range(2 * r + 1):
                T = 4 * (M0p * M0p + a * a + b * b)
                Y = 2 * (1 + a - b)
                seen.add((T, Y))
        checked_distinct = len(seen) == count
    return {
        "admissible_for_all_0_to_2r": admissible,
        "distinct_TY_keys_lower_bound": count,
        "r2": r * r,
        "keys_over_r2": count / (r * r),
        "exhaustive_injectivity_r_le_349": checked_distinct,
        "injectivity_proof": (
            "fix a-b; a^2+b^2 is strictly increasing in b>=0, so T distinct"
        ),
    }


def streaming_ops(p: int, r: int):
    """Advisor's row-factored reference provider exact field-op counts."""
    return {
        "multiplications": 135 * r * r + 405 * r,
        "additions": 108 * r * (r - 1) + 405 * (r - 1),
        "field_element_storage": 6 * r + 541,
        "r2_plane_pairs": r * r,
    }


def terminal_only_control(p: int, r: int, terminal: int):
    return {
        "terminal_mod_p": terminal % p,
        "r2_mod_p": (r * r) % p,
        "unweighted_terminal_equals_box": terminal % p == (r * r) % p,
    }


def exact_405_parity(name, p, A, B, P, r, t):
    """Compute exact 405 via the lift and independent pair contraction."""
    Q = full._ec_mul_fp(p, A, t, P)
    lift = ql.QuotientNativeFrameLift(p, A, B, P, Q, r)
    beta = find_beta(lift)
    F = [lift._fdual(u, 0)[0] for u in range(r)]
    dF = [lift._fdual(u, 0)[1] for u in range(r)]
    rows = symmetry_rows(r, beta, None)
    if r <= 1087:
        out, ops, _ = shared_pair_contraction(p, r, F, dF, rows)
        fast, fctr = fast_fullbox_lift(lift, beta, chunk=128)
        parity = bool(np.array_equal(out, fast))
        out_hash = hashlib.sha256(json.dumps([int(x) for x in out]).encode()).hexdigest()
        return out, out_hash, parity, ops, fctr
    # p15: fast_fullbox_lift was already verified against 7c5590d; compare hash.
    fast, fctr = fast_fullbox_lift(lift, beta, chunk=128)
    out_hash = hashlib.sha256(json.dumps([int(x) for x in fast]).encode()).hexdigest()
    # committed 7c5590d p15 output hash for exact parity
    prev_json = json.load(open(os.path.join(ROOT, "reports", "s4-quotientnative-orbit-subquadratic.json")))
    prev_hash = next(
        row["output_sha256"] for row in prev_json["rows"]
        if row["curve"] == "p15_p16477_r16693"
    )
    return fast, out_hash, bool(out_hash == prev_hash), None, fctr


def main():
    t_all = time.perf_counter()
    rows_out = []
    for name, p, A, B, P, r, t in CURVES:
        t0 = time.perf_counter()
        diag = section4_ladder(r)
        keys = fseries_key_witness(r, diag)
        fixed_star = fixed_star_ball_count(diag["m"] - 1, 2 * diag["m"] - 1)
        terminal_ctrl = terminal_only_control(p, r, diag["terminal_nonnegative_points"])
        out, out_hash, parity, sp_ops, fctr = exact_405_parity(name, p, A, B, P, r, t)
        row = {
            "curve": name, "p": p, "r": r, "r2": r * r,
            "section4": diag,
            "terminal_only_control": terminal_ctrl,
            "fseries_key_witness": keys,
            "fixed_star_lattice_lower_bound": fixed_star,
            "fixed_star_exceeds_r2": fixed_star > r * r,
            "exact_405_hash": out_hash,
            "exact_405_parity": parity,
            "shared_pair_ops": sp_ops,
            "fast_fullbox_counters": fctr,
            "streaming_reference_ops": streaming_ops(p, r),
            "wall_seconds": round(time.perf_counter() - t0, 3),
        }
        rows_out.append(row)
        print(
            f"[fseries-fullbox] {name}: terminal={diag['terminal_nonnegative_points']} "
            f"keys_lb={keys['distinct_TY_keys_lower_bound']} r2={r*r} "
            f"fixed_star={fixed_star} parity={parity} wall={row['wall_seconds']}s",
            flush=True,
        )
        if r > 1087:
            # release the large p15 chunk arrays before report assembly
            del out
            import gc
            gc.collect()

    result = {
        "gate": "s4-fseries-fullbox-contraction",
        "status": (
            "Supported, not verified: exact 405 parity p313/p1033/p15 and "
            "exact Section 4.2 diagonal-weight Fseries key witness.  Terminal "
            "list is < r^2, but the literal m-dimensional Fseries table has "
            "at least (2r+1)^2 distinct (T,Y) keys > r^2; concrete termination "
            "witness, no sub-r^2 provider claim."
        ),
        "rows": rows_out,
        "conclusion": {
            "terminal_list_below_r2": True,
            "literal_diagonal_fseries_table_below_r2": False,
            "witness": "admissible vectors z_*=1, y0=(a,-b), a,b<=2r",
            "terminal_only_unweighted_control_fails": all(
                not row["terminal_only_control"]["unweighted_terminal_equals_box"]
                for row in rows_out
            ),
            "exact_reference_provider": "streaming row-factored S81/Sd81 (still O(r^2) scan)",
            "no_r2_plane_scan_sub_r2_claim": False,
            "no_100x_rho_256b_claim": True,
        },
        "advisor": {
            "evidence": "reports/s4-fseries-fullbox-contraction-advisor.txt",
            "summary": (
                "Advisor: terminal v list is not the m-dimensional Fseries "
                "table; diagonal norm lattice volume exceeds r^2; exact "
                "streaming provider is needed for parity; fixed-star lower "
                "bound and constant-sequence controls are decisive."
            ),
        },
        "receipt": {
            "command": (
                "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "
                "RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 "
                "/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
                "scripts/s4_fseries_fullbox_contraction.py"
            ),
            "script_sha256": hashlib.sha256(open(__file__, "rb").read()).hexdigest(),
            "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
            "wall_seconds": round(time.perf_counter() - t_all, 3),
        },
    }
    out_json = os.path.join(ROOT, "reports", "s4-fseries-fullbox-contraction.json")
    out_md = os.path.join(ROOT, "reports", "s4-fseries-fullbox-contraction.md")
    with open(out_json, "w") as fh:
        json.dump(result, fh, indent=2)
    lines = [
        "# s4-fseries-fullbox-contraction",
        "",
        f"Status: **{result['status']}**",
        "",
        "| curve | p | r | terminal v | r² | Fseries distinct (T,Y) keys ≥ | fixed-star lattice ≥ | exact 405 parity | r² scan |",
        "|---|---:|---:|---:|---:|---:|---:|---|---:|",
    ]
    for row in rows_out:
        d = row["section4"]
        lines.append(
            f"| {row['curve']} | {row['p']} | {row['r']} | "
            f"{d['terminal_nonnegative_points']} | {row['r2']} | "
            f"{row['fseries_key_witness']['distinct_TY_keys_lower_bound']} | "
            f"{row['fixed_star_lattice_lower_bound']} | "
            f"{row['exact_405_parity']} | {row['r2']} |"
        )
    lines += [
        "",
        "Section 4.2 diagonal weights were evaluated exactly: "
        "m=15 for r=349 and m=17 for r=1087/16693; the literal Fseries "
        "table domain is an m-dimensional ellipsoid and is strictly larger "
        "than r².  The terminal-v list alone is smaller than r², but the "
        "distinct-(T,Y) witness already exceeds r² at all three targets.  "
        "The exact reference provider still scans r² plane pairs; the "
        "literal diagonal Fseries contraction therefore needs a richer "
        "extraction or a different representation before it can beat r².",
        "",
        "Terminal-only constant-sequence control fails at all three targets "
        "(terminal count mod p != r² mod p), so unweighted terminal-v sums "
        "are not the full-box answer.",
        "",
        "Advisor preflight: official Astra, clean scratch repo, provider openai; "
        "see `reports/s4-fseries-fullbox-contraction-advisor.txt`.  No sub-r², "
        "100x, rho, or 256-bit claim.",
    ]
    with open(out_md, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(
        f"[fseries-fullbox] wrote {out_json} and {out_md}; "
        f"total wall={result['receipt']['wall_seconds']}s"
    )


if __name__ == "__main__":
    main()
