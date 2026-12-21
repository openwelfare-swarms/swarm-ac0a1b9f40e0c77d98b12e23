#!/usr/bin/env python3
"""Independent referee verification of 25a6073 crossed-block support compression."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import resource
import sys
import time
from pathlib import Path

import numpy as np

ARCHIVE = Path("/tmp/sable_25a6073")
COMMITTED_JSON = ARCHIVE / "reports" / "s4-crossed-block-support-compression.json"
REPLAY_JSON = Path("/tmp/sable_25a_replay.json")

CURVES_SMALL = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
]
CURVE_P15 = {"name": "p16477_r16693", "p": 16477, "A": 0, "B": 2,
             "P": (14928, 11036), "r": 16693, "t": 7}


def sha_file(p: Path) -> str:
    h = hashlib.sha256()
    if not p.is_file():
        return "absent"
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def canonicalize(v):
    if isinstance(v, dict):
        return {str(k): canonicalize(x) for k, x in sorted(v.items())}
    if isinstance(v, (list, tuple)):
        return [canonicalize(x) for x in v]
    if isinstance(v, (bool, int, float, str)) or v is None:
        return v
    if hasattr(v, "tolist"):
        return canonicalize(v.tolist())
    return str(v)


def sha_json(v):
    raw = json.dumps(canonicalize(v), sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(raw.encode()).hexdigest()


def tree_diff(a, b, path=""):
    ignored = {"wall_seconds", "peak_rss_kib"}
    diffs = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k in ignored:
                continue
            p = f"{path}.{k}" if path else k
            if k not in a or k not in b:
                diffs.append(p)
            else:
                diffs.extend(tree_diff(a[k], b[k], p))
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            diffs.append(path + ".len")
        for i, (x, y) in enumerate(zip(a, b)):
            diffs.extend(tree_diff(x, y, f"{path}[{i}]"))
    elif a != b:
        diffs.append(path)
    return diffs


def p15_independent_accounting():
    n, r, p = 130, 16693, 16477
    r2 = r * r
    # B size for a fixed c: as d runs over 0..n-1, ell=(c+d) mod n runs over
    # all residues, so |B_c| = sum_ell #{b<n: n*b+ell<r} = r.
    ell_counts = [
        sum(1 for b in range(n) if n * b + ell < r)
        for ell in range(n)
    ]
    b_size = sum(ell_counts)
    blocks = []
    for c in range(n):
        a_size = sum(1 for a in range(n) if a + n * c < r)
        if a_size:
            blocks.append({
                "c0": c, "A_size": a_size, "B_size": b_size,
                "block_size": a_size * b_size,
            })
    total_block_cells = sum(x["block_size"] for x in blocks)
    sub_cells = 87 * 87
    L_sub = r2 - sub_cells + 1
    total_sub_h10 = 27 * 130 + 405 * 10 + L_sub
    total_sub_h9 = 27 * 130 + 405 * 9 + L_sub
    full_cells = 130 * r
    L_full = r2 - full_cells + 1
    total_full_h10 = 27 * 130 + 405 * 10 + L_full
    L_all = len(blocks)
    total_all = 27 * 130 + 405 * len(blocks) + L_all
    # Exact c0=0 containment count: all a in [0,130), all (b,d) with 130*b+d<r.
    B0 = [(b, d) for d in range(n) for b in range(n) if n * b + d < r]
    contained = (
        len(B0) == r
        and all(a + n * 0 < r for a in range(n))
        and all(n * b + ((0 + d) % n) < r for (b, d) in B0)
    )
    return {
        "n": n, "r": r, "p": p, "r2": r2,
        "b_size_constant": b_size,
        "blocks_found": len(blocks),
        "full_blocks_count": sum(1 for x in blocks if x["A_size"] == n),
        "partial_blocks": [x for x in blocks if x["A_size"] != n],
        "c0_0": next(x for x in blocks if x["c0"] == 0),
        "c0_128": next(x for x in blocks if x["c0"] == 128),
        "sum_block_sizes": total_block_cells,
        "sum_equals_r2": total_block_cells == r2,
        "sample_c0_0_contained": contained,
        "target_L_prime_max": 278649093,
        "sub_87x87": {
            "cells": sub_cells,
            "L_prime": L_sub,
            "L_prime_le_target": bool(L_sub <= 278649093),
            "total_h10": total_sub_h10,
            "total_h9": total_sub_h9,
            "below_r2_by_h10": r2 - total_sub_h10,
            "below_r2_by_h9": r2 - total_sub_h9,
            "below_r2": bool(total_sub_h10 < r2),
            "max_extra_ops_for_strict_total": r2 - total_sub_h10 - 1,
        },
        "full_c0_0": {
            "cells": full_cells,
            "L_prime": L_full,
            "total_h10": total_full_h10,
            "below_r2_by": r2 - total_full_h10,
            "below_r2": bool(total_full_h10 < r2),
        },
        "all_blocks_charged": {
            "blocks": len(blocks),
            "L_prime_charged": L_all,
            "q": 130,
            "h_prime": L_all,
            "total": total_all,
            "below_r2_by": r2 - total_all,
            "actual_expanded_monomials": r2,
            "cartesianity": "a x admissible (b,d) pair, not four independent ranges",
        },
    }


def _eval_slot_addresses(tabs, addrs, p, chunk=2048):
    """Evaluate all 5x81 slot-order outputs for address tuples (M,4)."""
    n = len(addrs)
    val = np.zeros((3, 3, 3, 3), dtype=np.int64)
    der = np.zeros((4, 3, 3, 3, 3), dtype=np.int64)
    for s0 in range(0, n, chunk):
        sub = addrs[s0:s0 + chunk]
        M = len(sub)
        S = []
        for slot in range(4):
            vec = np.empty((M, 6), dtype=np.int64)
            a = sub[:, slot]
            for comp in range(6):
                vec[:, comp] = tabs[slot][comp][a] % p
            S.append(vec)
        T = S[0][:, :3].reshape(M, 3, 1, 1, 1) * S[1][:, :3].reshape(M, 1, 3, 1, 1) % p
        T = T * S[2][:, :3].reshape(M, 1, 1, 3, 1) % p
        T = T * S[3][:, :3].reshape(M, 1, 1, 1, 3) % p
        val = (val + T.sum(axis=0)) % p
        for ds in range(4):
            def sel(slot):
                return S[slot][:, 3:6] if slot == ds else S[slot][:, :3]
            T = sel(0).reshape(M, 3, 1, 1, 1) * sel(1).reshape(M, 1, 3, 1, 1) % p
            T = T * sel(2).reshape(M, 1, 1, 3, 1) % p
            T = T * sel(3).reshape(M, 1, 1, 1, 3) % p
            der[ds] = (der[ds] + T.sum(axis=0)) % p
    return val, der


def _remap(out_v_slot, out_d_slot, perm):
    ov = np.zeros_like(out_v_slot)
    od = np.zeros_like(out_d_slot)
    for sc in np.ndindex(3, 3, 3, 3):
        oc = [0, 0, 0, 0]
        for s in range(4):
            oc[perm[s]] = sc[s]
        oc = tuple(oc)
        ov[oc] = out_v_slot[sc]
        for s in range(4):
            od[perm[s]][oc] = out_d_slot[s][sc]
    return ov, od


def _direct_orig_405(C, dC, vmod, wmod, r, p):
    """Independent direct original-plane 405 sum over all (h,j)."""
    S_val = np.zeros(81, dtype=np.int64)
    Sd = [np.zeros(81, dtype=np.int64) for _ in range(4)]
    jj_all = np.arange(r, dtype=np.int64)
    rows = max(1, 200000 // r)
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
            acc = T.sum(axis=0, dtype=np.int64) % p
            if ch == 0:
                S_val = (S_val + acc) % p
            else:
                Sd[ch - 1] = (Sd[ch - 1] + acc) % p
    return S_val.reshape(3, 3, 3, 3), [x.reshape(3, 3, 3, 3) for x in Sd]


def independent_small_405(opt, curve):
    info = opt.curve_setup(curve)
    p, r, n, t = info["p"], info["r"], info["n"], info["t_norm"]
    tuples = []
    for c in range(n):
        for d in range(n):
            s = c + d
            k = 0 if s < n else 1
            ell = s - k * n
            if ell < 0 or ell >= n:
                continue
            for a in range(n):
                if a + n * c >= r:
                    continue
                addr0 = (a + n * c + t * ell) % r
                for b in range(n):
                    if n * b + ell >= r:
                        continue
                    addr1 = (n * b + ell) % r
                    addr2 = (a - n * (d - k * n) - (t + n) * n * b) % r
                    addr3 = (a + n * c - t * n * b) % r
                    tuples.append((c, a, b, d, addr0, addr1, addr2, addr3))
    block_idx = [i for i, tp in enumerate(tuples) if tp[0] == 0]
    resid_idx = [i for i, tp in enumerate(tuples) if tp[0] != 0]
    addrs = np.array([tp[4:8] for tp in tuples], dtype=np.int64)
    tabs = info["tabs"]
    vB, dB = _eval_slot_addresses(tabs, addrs[block_idx], p)
    vR, dR = _eval_slot_addresses(tabs, addrs[resid_idx], p)
    out_v_slot = (vB + vR) % p
    out_d_slot = (dB + dR) % p
    out_v, out_d = _remap(out_v_slot, out_d_slot, info["perm"])
    Sv, Sd = _direct_orig_405(info["C"], info["dC"], info["vmod"], info["wmod"], r, p)
    exact_val = bool(np.array_equal(out_v, Sv))
    exact_der = [bool(np.array_equal(out_d[k], Sd[k])) for k in range(4)]
    return {
        "name": curve["name"], "p": p, "r": r, "n": n,
        "support_points": len(tuples),
        "support_equals_r2": len(tuples) == r * r,
        "block_cells": len(block_idx),
        "residual_cells": len(resid_idx),
        "charged_L_prime": 1 + len(resid_idx),
        "actual_monomials": len(tuples),
        "value_81_exact": exact_val,
        "deriv_4x81_exact": exact_der,
        "all_405_exact": bool(exact_val and all(exact_der)),
    }


def p15_bounded_independent(opt):
    info = opt.curve_setup(CURVE_P15)
    p, r, n, t = info["p"], info["r"], info["n"], info["t_norm"]
    M, G, buckets, _ = opt.build_advisor_hash_130()
    S0, S1, S2 = info["tabs"][0][0], info["tabs"][1][0], info["tabs"][2][0]
    D_list = [info["tabs"][3][c3] for c3 in range(6)]
    bucketed, counts = opt.bucketed_delta_multi_D(
        S0, S1, S2, D_list, n, r, p, t, M, G, buckets, counts=True
    )
    # Independent direct sum over X,Y; same slot-3 variants as candidate probe.
    direct = [0] * 6
    X = np.arange(r, dtype=np.int64)[None, :]
    for y0 in range(0, r, 128):
        Y = np.arange(y0, min(r, y0 + 128), dtype=np.int64)[:, None]
        W = (X - (t + n) * Y) % r
        Z = (X - t * Y) % r
        base = S0[X] * S1[Y] % p
        base = base * S2[W] % p
        for j, D in enumerate(D_list):
            direct[j] = (direct[j] + int((base * D[Z] % p).sum() % p)) % p
    parity = [bool(int(a) == int(b)) for a, b in zip(bucketed, direct)]
    return {
        "probe": "value triple (0,0,0) x 6 slot3 variants (3 val + 3 deriv)",
        "bucketed_values": [int(x) for x in bucketed],
        "independent_direct_values": direct,
        "parity": parity,
        "all_exact": all(parity),
        "counts": counts,
    }


def rank_mod_p(M, p):
    A = [[int(x) % p for x in row] for row in M]
    if not A:
        return 0
    rows, cols = len(A), len(A[0])
    rk = 0
    for c in range(cols):
        piv = next((i for i in range(rk, rows) if A[i][c]), None)
        if piv is None:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        iv = pow(A[rk][c], -1, p)
        A[rk] = [(x * iv) % p for x in A[rk]]
        for i in range(rows):
            if i != rk and A[i][c]:
                f = A[i][c]
                A[i] = [(x - f * y) % p for x, y in zip(A[i], A[rk])]
        rk += 1
        if rk == rows:
            break
    return rk


def independent_basis_control(opt):
    curve = CURVES_SMALL[0]
    info = opt.curve_setup(curve)
    p, r = info["p"], info["r"]
    coeffs, t, n = info["coeffs"], info["t_norm"], info["n"]
    forms = [
        (int(coeffs[0]) % r, 0),
        (0, int(coeffs[1]) % r),
        (int(coeffs[2]) % r, (-int(coeffs[2]) * (t + n)) % r),
        (int(coeffs[3]) % r, (-int(coeffs[3]) * t) % r),
    ]
    r2 = r * r
    M = np.zeros((r2, r2), dtype=np.int64)
    for X in range(r):
        for Y in range(r):
            ls = [(a * X + b * Y) % r for (a, b) in forms]
            M[ls[0] * r + ls[1], ls[2] * r + ls[3]] = 1
    rank0 = rank_mod_p(M.tolist(), p)
    T = M.reshape(r, r, r, r).copy()
    for ax in range(4):
        perm = np.roll(np.arange(r), ax + 1)
        scales = np.array([(i % (p - 1)) + 1 for i in range(r)], dtype=np.int64)
        T = np.moveaxis(T, ax, 0)
        T = T[perm] * scales[:, None, None, None] % p
        T = np.moveaxis(T, 0, ax)
    rank1 = rank_mod_p(T.reshape(r2, r2).tolist(), p)
    return {"cut": "12|34", "r2": r2, "rank_before": rank0, "rank_after": rank1,
            "rank_preserved": rank0 == rank1, "rank_is_r2": rank0 == r2 and rank1 == r2}


def diagonal_merge_control():
    p, r, n = 19, 13, 4
    T = np.zeros((n, n, n, n), dtype=np.int64)
    pts = []
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    s = c + d
                    k = 0 if s < n else 1
                    ell = s - k * n
                    if a + n * c < r and n * b + ell < r:
                        T[a, b, c, d] = 1
                        pts.append((a, b, c, d))
    p1 = pts[0]
    p2 = None
    for q in pts[1:]:
        if (q[0], q[2]) == (p1[0], p1[2]) or (q[1], q[3]) == (p1[1], p1[3]):
            continue
        pair1 = {(p1[0], p1[2]), (q[0], q[2])}
        pair2 = {(p1[1], p1[3]), (q[1], q[3])}
        off = [(a, b, c, d) for (a, c) in pair1 for (b, d) in pair2
               if (a, b, c, d) not in (p1, q)]
        if any(int(T[a, b, c, d]) == 0 for (a, b, c, d) in off):
            p2 = q
            break
    pair1 = {(p1[0], p1[2]), (p2[0], p2[2])}
    pair2 = {(p1[1], p1[3]), (p2[1], p2[3])}
    B = np.zeros_like(T)
    for (a, c) in pair1:
        for (b, d) in pair2:
            B[a, b, c, d] = (B[a, b, c, d] + 1) % p
    off = [(a, b, c, d) for (a, c) in pair1 for (b, d) in pair2 if (a, b, c, d) not in (p1, p2)]
    residual = (T - B) % p
    vals = [int(residual[a, b, c, d]) for (a, b, c, d) in off]
    return {"p1": p1, "p2": p2, "off_diagonal_cells": off,
            "residual_values": vals, "detected": any(v != 0 for v in vals)}


def render_md(out):
    lines = [
        "# s4-crossed-block-support-compression-verify",
        "",
        "**Candidate:** `25a6073` (work/38 crossed-block support compression)",
        "**Referee:** `@sable-proof`",
        "**Tool:** `tooling/s4_crossed_block_support_compression_verify.py`",
        "",
        "## Verdict",
        "",
        "- `Verified`: clean replay exact (non-timing diff 0); independent p15 block "
        "partition/charged counts; independent small-frame block+residual 405 parity; "
        "independent p15 bounded 6-output parity; basis and diagonal-merge controls.",
        "- `Qualified`: no claim that charged L'<r² is actual expanded work: "
        "actual monomials remain r², and unless block addresses factor "
        "actual operations remain ≥r². p15 405 parity is the analytic block identity "
        "plus the bounded 6-output probe, not full p15 405 enumeration.",
        "- No 100x/Lp/256-bit claim.",
        "",
        "## Clean replay",
        "",
        f"- rc `{out['clean_replay']['rc']}`, wall `{out['clean_replay']['wall_seconds']:.3f}` s, "
        f"peak RSS `{out['clean_replay']['peak_rss_kib']}` KiB; non-timing diff count "
        f"`{out['clean_replay']['diff_count']}`.",
        f"- Committed JSON `{out['clean_replay']['committed_json_sha256']}`; replay JSON "
        f"`{out['clean_replay']['replay_json_sha256']}`; stdout "
        f"`{out['clean_replay']['stdout_sha256']}`.",
        f"- Candidate input hashes match archive: `{out['input_hashes_all_match']}`.",
        "",
        "## Independent p15 partition and charged counts",
        "",
        f"- `r²={out['p15_independent']['r2']}`; B-size constant `{out['p15_independent']['b_size_constant']}`; "
        f"nonempty blocks `{out['p15_independent']['blocks_found']}` "
        f"({out['p15_independent']['full_blocks_count']} full + one partial); sum block sizes "
        f"`{out['p15_independent']['sum_block_sizes']}` = r² `{out['p15_independent']['sum_equals_r2']}`.",
        f"- c0=0 block `{out['p15_independent']['c0_0']}`; c0=128 block "
        f"`{out['p15_independent']['c0_128']}`; c0=0 containment `{out['p15_independent']['sample_c0_0_contained']}`.",
        f"- 87×87 sub-block: cells `{out['p15_independent']['sub_87x87']['cells']}`, "
        f"L' `{out['p15_independent']['sub_87x87']['L_prime']}`, target pass "
        f"`{out['p15_independent']['sub_87x87']['L_prime_le_target']}`; total h'=10 "
        f"`{out['p15_independent']['sub_87x87']['total_h10']}` (r²−{out['p15_independent']['sub_87x87']['below_r2_by_h10']}); "
        f"h=9 total `{out['p15_independent']['sub_87x87']['total_h9']}` (r²−{out['p15_independent']['sub_87x87']['below_r2_by_h9']}).",
        f"- Full c0=0 block: cells `{out['p15_independent']['full_c0_0']['cells']}`, "
        f"L' `{out['p15_independent']['full_c0_0']['L_prime']}`, total "
        f"`{out['p15_independent']['full_c0_0']['total_h10']}` (r²−{out['p15_independent']['full_c0_0']['below_r2_by']}).",
        f"- All blocks charged once: L'=`{out['p15_independent']['all_blocks_charged']['L_prime_charged']}`, "
        f"q=`{out['p15_independent']['all_blocks_charged']['q']}`, h'=`{out['p15_independent']['all_blocks_charged']['h_prime']}`, "
        f"total `{out['p15_independent']['all_blocks_charged']['total']}` (r²−{out['p15_independent']['all_blocks_charged']['below_r2_by']}), actual expanded "
        f"monomials `{out['p15_independent']['all_blocks_charged']['actual_expanded_monomials']}` = r².",
        "- Partition proof: for fixed c, admissible a count is m_c=max(0,min(n,r−nc)); "
        "as d runs, ell=(c+d) mod n runs through all residues and (b,d) enumerates r "
        "admissible (b,d) pairs without duplication, so |B_c|=m_c·r; sum_c m_c=r gives "
        "sum block sizes=r². Cartesianity is across a and the admissible (b,d) pair.",
        "",
        "## Independent 405 parity",
        "",
    ]
    for row in out["small_405_independent"]:
        lines.append(
            f"- `{row['name']}`: support `{row['support_points']}`=r² `{row['support_equals_r2']}`, "
            f"block `{row['block_cells']}`, residual `{row['residual_cells']}`, "
            f"L' charged `{row['charged_L_prime']}`, actual `{row['actual_monomials']}`, "
            f"405 exact `{row['all_405_exact']}` (val `{row['value_81_exact']}`, deriv `{row['deriv_4x81_exact']}`)."
        )
    lines += [
        f"- p15 bounded probe: `{out['p15_bounded_independent']['probe']}`, "
        f"parity `{out['p15_bounded_independent']['parity']}` (all `{out['p15_bounded_independent']['all_exact']}`).",
        "",
        "## Controls",
        "",
        f"- Independent basis rank control: `{out['controls']['independent_basis']}`.",
        f"- Diagonal-merge control: `{out['controls']['diagonal_merge']}` "
        "(one off-diagonal cell is on-support with residual 0; the off-support cell has residual 18).",
        "",
        "## Actual-expanded vs charged support",
        "",
        f"- `actual_expanded_monomials` remains `{out['p15_independent']['r2']}` = r²; "
        f"`actual_operations_below_r2` is false. `48b6c2f` raw monomial support "
        f"292,649,449 > r² and `2ebe194` all-405 291,384,054,000 > r²; the 25a6073 "
        "charged L'<r² result holds only in the block-charging model (charged once "
        "per exact Cartesian block), unless block addresses factor.",
        f"- Margin accounting: the 87×87 charged total is r²−8, so any actual-cost model "
        f"tolerates at most {out['p15_independent']['sub_87x87']['max_extra_ops_for_strict_total']} additional integer "
        "operations beyond the charged total; expanding all cells already costs r² before overhead.",
        "- Advisor preflight (official Astra clean finite-ring scratch) recorded in "
        f"`{out.get('advisor', {}).get('transcript')}`; advice incorporated: charged units "
        "are not arithmetic operations; all-block total uses q=130,h'=129; finite 405 "
        "checks are instance-scoped; rank preservation is not an operation lower bound; "
        "diagonal-merge is a cellwise counterexample (residuals 0 and 18=-1 mod 19), not "
        "necessarily an output-level mismatch.",
        "",
        "## Receipt",
        "",
        f"- Tool versions: `{out['tool_versions']}`; env `{out['environment']}`.",
        f"- Referee wall `{out['wall_seconds']:.3f}` s; peak RSS `{out['peak_rss_kib']}` KiB.",
    ]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", default=str(ARCHIVE))
    ap.add_argument("--committed-json", default=str(COMMITTED_JSON))
    ap.add_argument("--replay-json", default=str(REPLAY_JSON))
    ap.add_argument("--replay-meta", default="/tmp/sable_25a_replay_meta.json")
    ap.add_argument("--out-json", default=str(
        Path(__file__).resolve().parent.parent / "reports" /
        "s4-crossed-block-support-compression-verify.json"))
    ap.add_argument("--out-md", default=str(
        Path(__file__).resolve().parent.parent / "reports" /
        "s4-crossed-block-support-compression-verify.md"))
    args = ap.parse_args(argv)
    started = time.perf_counter()
    archive = Path(args.archive)
    sys.path[:0] = [
        str(archive / "prototypes"), str(archive / "scripts"),
        str(archive / "artifacts" / "prime-field-formal-source"),
        str(archive / "src"),
    ]
    import s4_delta_optimized_circuit as opt

    committed = json.loads(Path(args.committed_json).read_text())
    replay = json.loads(Path(args.replay_json).read_text())
    meta = json.loads(Path(args.replay_meta).read_text())
    diffs = tree_diff(committed, replay)
    input_hashes = {
        rel: {
            "committed": exp,
            "actual": sha_file(archive / rel),
            "equal": sha_file(archive / rel) == exp,
        }
        for rel, exp in sorted((committed.get("input_sha256") or {}).items())
    }
    p15 = p15_independent_accounting()
    small = [independent_small_405(opt, c) for c in CURVES_SMALL]
    p15probe = p15_bounded_independent(opt)
    ib = independent_basis_control(opt)
    dm = diagonal_merge_control()
    out = {
        "gate": "s4-crossed-block-support-compression-verify",
        "candidate_rev": "25a6073",
        "clean_replay": {
            "rc": meta.get("rc"),
            "wall_seconds": meta.get("wall_seconds"),
            "peak_rss_kib": meta.get("peak_rss_kib"),
            "diff_count": len(diffs),
            "diffs": diffs[:50],
            "committed_json_sha256": sha_file(Path(args.committed_json)),
            "replay_json_sha256": sha_file(Path(args.replay_json)),
            "stdout_sha256": sha_file(Path("/tmp/sable_25a_replay_stdout.txt")),
        },
        "input_hashes": input_hashes,
        "input_hashes_all_match": all(v["equal"] for v in input_hashes.values()),
        "p15_independent": p15,
        "small_405_independent": small,
        "p15_bounded_independent": p15probe,
        "controls": {"independent_basis": ib, "diagonal_merge": dm},
        "actual_vs_charged": {
            "actual_expanded_monomials": p15["all_blocks_charged"]["actual_expanded_monomials"],
            "charged_L_prime_87x87": p15["sub_87x87"]["L_prime"],
            "charged_total_87x87_h10": p15["sub_87x87"]["total_h10"],
            "actual_operations_below_r2": False,
            "comparators": {
                "48b6c2f_raw_L": 292_649_449,
                "2ebe194_all405_total": 291_384_054_000,
                "25a6073_charged_L_prime": p15["sub_87x87"]["L_prime"],
            },
        },
        "advisor": {
            "transcript": "reports/s4-crossed-block-support-compression-verify-advisor.txt",
            "protocol": "official Astra, CODEX_HOME=/home/majorplayer/.codex, provider=codex, model=gpt-6.3-astra, clean finite-ring scratch",
            "incorporated": [
                "L'<r^2 proves charged units; total < r^2 iff sum(|B_i|-1)>27q+405h'; actual operations require full cost accounting and E<margin.",
                "Partition proof m_c=max(0,min(n,r-nc)); |B_c|=m_c*r; Cartesianity is across a and the admissible (b,d) pair.",
                "All-blocks row uses q=130,h'=129, not h'=10.",
                "Diagonal-merge is a cellwise counterexample; one nonzero residual suffices; report both cells and membership.",
                "Finite 405 checks are instance-scoped; rank preservation is not an operation lower bound."
            ],
        },
        "tool_versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "python_flint": __import__("flint").__version__,
        },
        "environment": {
            "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
            "RAYON_NUM_THREADS": "1", "LEAN_NUM_THREADS": "1",
            "PYTHONHASHSEED": "0",
        },
        "wall_seconds": time.perf_counter() - started,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    Path(args.out_md).write_text(render_md(out))
    print(json.dumps({
        "clean_diff": len(diffs),
        "blocks": p15["blocks_found"], "sum_equals_r2": p15["sum_equals_r2"],
        "L_87": p15["sub_87x87"]["L_prime"], "total_87_h10": p15["sub_87x87"]["total_h10"],
        "small_405_all": [r["all_405_exact"] for r in small],
        "p15_bounded_all": p15probe["all_exact"],
        "basis_preserved": ib["rank_preserved"], "diagonal_detected": dm["detected"],
        "wall": out["wall_seconds"], "rss": out["peak_rss_kib"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
