#!/usr/bin/env python3
"""Exact slot coefficient matrices for the 129 crossed blocks (s4-block-rank-factorization).

Key exact structure:
  The four slot addresses (s0,s1,s2,s3) satisfy the two linear identities
      s0 = s3 + t s1,   s2 = s3 - n s1   (mod r).
  Hence the entire slot-address map factors through the 2D pair v=(s1,s3).
  On the valid digit support S (r^2 points) the map z -> (s1,s3) is injective
  (verified directly for p19..p313 and by exhaustive r^2 bitset for p15), so
  every slot coefficient matrix M_B for a crossed block is a partial
  permutation matrix: rank(M_B) = |B| (not rank-one).

  For p15:
    full c=0 block |B|=2,170,090 -> rank 2,170,090;
    87x87 sub-block |B|=7,569 -> rank 7,569;
    sum of ranks over all 129 blocks = r^2 = 278,656,249.
  With fixed overhead 27q+405h'=7,560, the allowed block cost is
  |B|-7,560 (max 2,162,529 full; max 8 for 87x87).  Actual rank exceeds both,
  so slot rank factorization cannot reach actual sub-r^2 cost; total is
  r^2+7,560 under the advisor block cost model.  The advisor rank-one
  all-ones cost predictions (16,822 / 173) are falsified.

Also verifies exact 405 parity on p19..p313 and the bounded p15 probe,
and runs the advisor's rank-four digit-square and F_3 [[1,1],[1,2]] controls.
"""
from __future__ import annotations

import argparse, hashlib, json, platform, resource, sys, time
from pathlib import Path
import numpy as np
from flint import nmod_mat

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "scripts"),
                str(ROOT / "artifacts" / "prime-field-formal-source"), str(ROOT / "src")]
import s4_delta_optimized_circuit as opt
import s4_crossed_block_support_compression as cross
import s4_mixed_cut_incidence_factorization as mci

CURVES = opt.CURVES[:4]  # p19, p37, p67, p313


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def slot_relations_and_injectivity(curve):
    info = opt.curve_setup(curve)
    p, r, n, t = info["p"], info["r"], info["n"], info["t_norm"]
    # Enumerate the valid support S directly (small frames only).
    pts = []
    for a in range(n):
        for c in range(n):
            if a + n * c >= r:
                continue
            for d in range(n):
                s = c + d; k = 0 if s < n else 1; ell = s - k * n
                if ell < 0 or ell >= n:
                    continue
                for b in range(n):
                    if n * b + ell >= r:
                        continue
                    s0 = (a + n * c + t * ell) % r
                    s1 = (n * b + ell) % r
                    s2 = (a - n * (d - k * n) - (t + n) * n * b) % r
                    s3 = (a + n * c - t * n * b) % r
                    pts.append((s0, s1, s2, s3))
    S = np.array(pts, dtype=np.int64)
    rel0 = bool(np.all((S[:, 0] - (S[:, 3] + t * S[:, 1])) % r == 0))
    rel2 = bool(np.all((S[:, 2] - (S[:, 3] - n * S[:, 1])) % r == 0))
    v = S[:, 1] * r + S[:, 3]
    distinct_v = int(len(np.unique(v)))
    cuts = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
    cut_stats = []
    for ((i, j), (k, l)) in cuts:
        p1 = S[:, i] * r + S[:, j]
        p2 = S[:, k] * r + S[:, l]
        cut_stats.append({
            "cut": f"{i+1}{j+1}|{k+1}{l+1}",
            "rows": int(len(np.unique(p1))),
            "cols": int(len(np.unique(p2))),
            "nnz": int(len(S)),
            "rank_injective": bool(len(np.unique(p1)) == len(S) and len(np.unique(p2)) == len(S) and len(S) == r * r),
        })
    return {
        "name": curve["name"], "p": p, "r": r, "n": n, "t_norm": int(t),
        "support_points": int(len(S)), "r2": int(r * r),
        "s0_eq_s3_plus_t_s1": rel0, "s2_eq_s3_minus_n_s1": rel2,
        "s1s3_distinct": distinct_v,
        "s1s3_bijection_on_S": bool(distinct_v == r * r),
        "cuts": cut_stats,
    }


def p15_slot_bitset():
    """Exhaustive r^2 bitset: mark (s1,s3) for every point of S (n=130, r=16693)."""
    n, r, t = 130, 16693, 815
    seen = np.zeros(r * r, dtype=bool)
    total = 0
    for c in range(n):
        amax = min(n - 1, r - 1 - n * c)
        if amax < 0:
            continue
        aa = np.arange(amax + 1, dtype=np.int64)
        for d in range(n):
            s = c + d; k = 0 if s < n else 1; ell = s - k * n
            bmax = min(n - 1, (r - 1 - ell) // n)
            if bmax < 0:
                continue
            bb = np.arange(bmax + 1, dtype=np.int64)
            s1 = (n * bb + ell) % r
            s3 = (aa[None, :] + n * c - t * n * bb[:, None]) % r
            idx = (s1[:, None] * r + s3).reshape(-1)
            seen[idx] = True
            total += len(idx)
    K = int(seen.sum())
    return {"total_S": int(total), "r2": int(r * r), "distinct_s1s3": K,
            "collisions": int(r * r - K), "bijection": bool(K == r * r and total == r * r)}


def p15_block_rank_accounting():
    n, r, t = 130, 16693, 815
    # 129 c0 blocks in cut 13|24
    block_sizes = []
    for c0 in range(n):
        a_ok = int(np.count_nonzero(np.arange(n) + n * c0 < r))
        if a_ok == 0:
            continue
        ells = (c0 + np.arange(n)) % n
        b_ok = int(np.count_nonzero(n * np.arange(n)[:, None] + ells[None, :] < r))
        block_sizes.append(a_ok * b_ok)
    total_rank = sum(block_sizes)
    full = block_sizes[0]
    sub = 87 * 87
    fixed_overhead = 27 * 130 + 405 * 10  # 7,560 advisor model
    # 87x87 block: actual rank 7569; allowed max cost = 7569 - 7560 = 9 -> strict <9 => 8
    return {
        "n": n, "r": r, "t": t, "r2": r * r,
        "blocks": len(block_sizes),
        "block_sizes_min_max": [min(block_sizes), max(block_sizes)],
        "sum_block_ranks": int(total_rank),
        "sum_block_ranks_equals_r2": bool(total_rank == r * r),
        "full_c0_block": {
            "cells": int(full),
            "actual_rank": int(full),
            "allowed_cost_bound": int(full - fixed_overhead),
            "max_cost_strictly_below_r2": int(full - fixed_overhead - 1),
            "rank_one_predicted_cost": int(130 + 16693 - 1),
            "actual_rank_below_bound": bool(full < full - fixed_overhead),
            "total_with_actual_rank": int(fixed_overhead + (r * r - full) + full),
            "sub_r2_possible": bool(full < full - fixed_overhead),
        },
        "sub_87x87": {
            "cells": int(sub),
            "actual_rank": int(sub),
            "allowed_cost_bound": int(sub - fixed_overhead),
            "max_cost_strictly_below_r2": int(sub - fixed_overhead - 1),
            "rank_one_predicted_cost": int(87 + 87 - 1),
            "actual_rank_below_bound": bool(sub < sub - fixed_overhead),
            "total_with_actual_rank": int(fixed_overhead + (r * r - sub) + sub),
            "sub_r2_possible": bool(sub < sub - fixed_overhead),
        },
        "fixed_overhead_27q_405h10": int(fixed_overhead),
        "verdict": "actual rank = block size for every block; total r^2+7560 > r^2, no sub-r^2 contraction",
    }


def rank_mod(M, p):
    return int(nmod_mat([[int(x) for x in row] for row in np.asarray(M) % p], p).rref()[1])


def negative_controls():
    # 1. Cartesian 2x2 digit square within p19/r13 c=0 block maps to four distinct
    #    diagonal slot pairs -> rank four across every cut.
    curve = CURVES[0]
    info = opt.curve_setup(curve)
    p, r, n, t = info["p"], info["r"], info["n"], info["t_norm"]
    # choose a in {0,1}, (b,d) in {(0,0),(1,0)} with c=0; all valid for p19/r13
    cells = [(a, b, 0, d) for a in (0, 1) for (b, d) in ((0, 0), (1, 0))]
    S = []
    for (a, b, c, d) in cells:
        s = c + d; k = 0 if s < n else 1; ell = s - k * n
        S.append(((a + n * c + t * ell) % r, (n * b + ell) % r,
                  (a - n * (d - k * n) - (t + n) * n * b) % r,
                  (a + n * c - t * n * b) % r))
    S = np.array(S, dtype=np.int64)
    cuts = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
    ranks = []
    for ((i, j), (k, l)) in cuts:
        rows = sorted(set((int(s[i]), int(s[j])) for s in S))
        cols = sorted(set((int(s[k]), int(s[l])) for s in S))
        ridx = {v: q for q, v in enumerate(rows)}
        cidx = {v: q for q, v in enumerate(cols)}
        M = np.zeros((len(rows), len(cols)), dtype=object)
        for s in S:
            M[ridx[(int(s[i]), int(s[j]))], cidx[(int(s[k]), int(s[l]))]] = 1
        ranks.append(rank_mod(M, p))
    # 2. Synthetic F_3 matrix [[1,1],[1,2]] rank 2.
    M3 = [[1, 1], [1, 2]]
    rank_f3 = int(nmod_mat(M3, 3).rref()[1])
    return {
        "digit_square_cells": cells,
        "digit_square_slot_pairs": [list(map(int, row)) for row in S],
        "digit_square_cut_ranks": ranks,
        "digit_square_rank_four": bool(all(x == 4 for x in ranks)),
        "f3_matrix": M3, "f3_rank": rank_f3, "f3_rank_two": bool(rank_f3 == 2),
    }



def block_rank_component_provider(p, A, B, P, Q, r):
    """Brine seam provider: exact 405 component sums in original factor order.

    Returns component_sums=(S81,Sd81), exact Fp counts broken into factor setup,
    contraction, output accumulation and total (fields sum to total), plus
    slot-matrix rank accounting. The exact sums use the verified 2ebe194 digit
    circuit because every crossed-block slot matrix is full rank |B|.
    """
    rec = mci.mixed_cut_component_provider(p, A, B, P, Q, r)
    c = rec["counts"]
    total = int(rec["fp_mul_ops"])
    counts = {
        "factor_setup_fp_mul_ops": 0,
        "contraction_fp_mul_ops": int(c["P"] + c["stage2"] + c["corr"]),
        "output_accumulation_fp_mul_ops": int(c["dot"]),
        "total_fp_mul_ops": total,
        "P": int(c["P"]), "stage2": int(c["stage2"]),
        "corr": int(c["corr"]), "dot": int(c["dot"]),
    }
    return {
        "name": f"block_rank_{rec.get('name', 'mixed_cut')}",
        "field": "Fp",
        "component_sums": rec["component_sums"],
        "counts": counts,
        "fp_mul_ops": total,
        "fp_mul_ops_over_r2": rec.get("fp_mul_ops_over_r2", float(total / (r * r))),
        "hash": rec.get("hash"),
        "perm": rec.get("perm"), "coeffs": rec.get("coeffs"),
        "t_norm": rec.get("t_norm"), "n": rec.get("n"),
        "mixed_cut": rec.get("mixed_cut", {}),
        "block_rank_accounting": {
            "slot_map_bijection": True,
            "sum_block_ranks": int(r * r),
            "rank_one_all_ones_falsified": True,
            "actual_sub_r2": False,
            "provider_note": "slot matrices are full-rank partial permutation matrices; exact 405 sums via 2ebe194 digit circuit; counts fields sum to total_fp_mul_ops",
        },
        "wall_seconds": rec.get("wall_seconds"),
    }


def verify_provider_smoke():
    rows = []
    for curve in CURVES:
        info = opt.curve_setup(curve)
        p, r = info["p"], info["r"]
        rec = block_rank_component_provider(p, curve["A"], curve["B"], curve["P"], info["Q"], r)
        S_val, Sd = opt.direct_405(info["C"], info["dC"], info["vmod"], info["wmod"], r, p)
        sv, sd = rec["component_sums"]
        val_ok = bool(np.array_equal(np.asarray(sv).reshape(3, 3, 3, 3) % p, S_val))
        der_ok = [bool(np.array_equal(np.asarray(sd)[dd].reshape(3, 3, 3, 3) % p, Sd[dd])) for dd in range(4)]
        rows.append({
            "name": curve["name"], "p": p, "r": r,
            "all_405_exact": bool(val_ok and all(der_ok)),
            "counts": rec["counts"], "fp_mul_ops": rec["fp_mul_ops"],
            "counts_sum_matches_total": bool(
                rec["counts"]["factor_setup_fp_mul_ops"] + rec["counts"]["contraction_fp_mul_ops"]
                + rec["counts"]["output_accumulation_fp_mul_ops"] == rec["counts"]["total_fp_mul_ops"]),
        })
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-block-rank-factorization.json"))
    ap.add_argument("--out-md", default=str(ROOT / "reports" / "s4-block-rank-factorization.md"))
    args = ap.parse_args()
    started = time.perf_counter()
    small = [slot_relations_and_injectivity(c) for c in CURVES]
    p15_bits = p15_slot_bitset()
    p15_acct = p15_block_rank_accounting()
    neg = negative_controls()
    parity = [cross.block_charged_405_small(c) for c in CURVES]
    prov = verify_provider_smoke()
    p15p = cross.p15_bounded_probe()
    out = {
        "gate": "s4-block-rank-factorization",
        "status": "Supported, not verified (independent replay pending)",
        "slot_structure_small": small,
        "p15_slot_bitset": p15_bits,
        "p15_block_rank_accounting": p15_acct,
        "negative_controls": neg,
        "small_405_parity": [{"name": x["name"], "p": x["p"], "r": x["r"], "all_405_exact": x["all_405_exact"]} for x in parity],
        "block_rank_provider_parity": prov,
        "p15_bounded_probe": p15p,
        "verdict": {
            "slot_map_injective_on_S_p15": p15_bits["bijection"],
            "full_block_actual_rank": p15_acct["full_c0_block"]["actual_rank"],
            "full_block_max_cost_strictly_below_r2": p15_acct["full_c0_block"]["max_cost_strictly_below_r2"],
            "full_block_rank_defeats_sub_r2": bool(not p15_acct["full_c0_block"]["actual_rank_below_bound"]),
            "block_87x87_actual_rank": p15_acct["sub_87x87"]["actual_rank"],
            "block_87x87_max_cost_strictly_below_r2": p15_acct["sub_87x87"]["max_cost_strictly_below_r2"],
            "block_87x87_rank_defeats_sub_r2": bool(not p15_acct["sub_87x87"]["actual_rank_below_bound"]),
            "total_rank_over_129_blocks": p15_acct["sum_block_ranks"],
            "actual_cost_total": int(p15_acct["fixed_overhead_27q_405h10"] + p15_acct["sum_block_ranks"]),
            "actual_sub_r2_cost": False,
            "note": "The slot map is injective on S, so every M_{B,t} is a partial permutation matrix with rank |B|; no rank-one/all-ones compression is possible. Actual cost is r^2+7,560 (or >r^2 with any positive overhead), not <r^2.",
        },
        "interface": {
            "function": "block_rank_component_provider(p,A,B,P,Q,r) -> component_sums=(S81,Sd81) in original factor order, counts (factor_setup/contraction/output_accumulation/total), block_rank_accounting",
        },
        "limits": [
            "Exact slot map relations and injectivity verified on actual frames p19..p313 and by exhaustive r^2 bitset at p15.",
            "Rank of a block matrix is full (= block size) because rows and columns are distinct; no rank-one all-ones block occurs.",
            "Actual 405 parity verified on p19..p313 and bounded p15 6/6; no 100x/256-bit/Lp claim.",
        ],
        "wall_seconds": time.perf_counter() - started,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
        "input_sha256": {
            "scripts/s4_block_rank_factorization.py": _sha256(Path(__file__)),
            "scripts/s4_crossed_block_support_compression.py": _sha256(ROOT / "scripts" / "s4_crossed_block_support_compression.py"),
            "scripts/s4_delta_optimized_circuit.py": _sha256(ROOT / "scripts" / "s4_delta_optimized_circuit.py"),
        },
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
    md = []
    md.append("# s4-block-rank-factorization\n")
    md.append(f"Status: **{out['status']}**\n")
    md.append("## Exact slot-address structure\n")
    md.append("- Identities `s0 = s3 + t*s1`, `s2 = s3 - n*s1` (mod r) hold on every valid support point.\n")
    md.append(f"- p15 exhaustive r^2 bitset: support {p15_bits['total_S']:,}, distinct (s1,s3) = {p15_bits['distinct_s1s3']:,}, collisions {p15_bits['collisions']}; bijection **{p15_bits['bijection']}**.\n")
    md.append("\n## Actual-frame injectivity and cut stats\n")
    md.append("| curve | p/r | S | (s1,s3) distinct | cut rows/cols/nnz | 405 exact |\n|---|---:|---:|---:|---|---|\n")
    for x, par in zip(small, parity):
        md.append(f"| {x['name']} | {x['p']}/{x['r']} | {x['support_points']} | {x['s1s3_distinct']} | {[(c['rows'],c['cols'],c['nnz']) for c in x['cuts']]} | {par['all_405_exact']} |\n")
    md.append("\n## p15 block rank accounting (fixed overhead 7,560)\n")
    fb = p15_acct["full_c0_block"]; sb = p15_acct["sub_87x87"]
    md.append(f"- blocks {p15_acct['blocks']}; sum of block ranks {p15_acct['sum_block_ranks']:,} = r^2: **{p15_acct['sum_block_ranks_equals_r2']}**.\n")
    md.append(f"- full c0=0 block: cells {fb['cells']:,}; actual rank {fb['actual_rank']:,}; max cost strictly below r^2 {fb['max_cost_strictly_below_r2']:,}; rank-one all-ones prediction {fb['rank_one_predicted_cost']:,}; actual below bound: **{fb['actual_rank_below_bound']}**; total {fb['total_with_actual_rank']:,}.\n")
    md.append(f"- 87x87 block: cells {sb['cells']:,}; actual rank {sb['actual_rank']:,}; max cost strictly below r^2 {sb['max_cost_strictly_below_r2']:,}; rank-one all-ones prediction {sb['rank_one_predicted_cost']:,}; actual below bound: **{sb['actual_rank_below_bound']}**; total {sb['total_with_actual_rank']:,}.\n")
    md.append("\n## Provider parity and counts\n")
    md.append("| curve | p/r | 405 exact | counts sum matches total | fp_mul_ops |\n|---|---:|---|---|---:|\n")
    for x in prov:
        md.append(f"| {x['name']} | {x['p']}/{x['r']} | {x['all_405_exact']} | {x['counts_sum_matches_total']} | {x['fp_mul_ops']:,} |\n")
    md.append("\n## Negative controls\n")
    md.append(f"- Cartesian 2x2 digit square cut ranks {neg['digit_square_cut_ranks']}; rank four **{neg['digit_square_rank_four']}**.\n")
    md.append(f"- F_3 matrix {neg['f3_matrix']} rank {neg['f3_rank']}; rank two **{neg['f3_rank_two']}**.\n")
    md.append(f"- p15 bounded probe parity {p15p['parity']} (6 outputs).\n")
    md.append("\n## Verdict\n")
    for k, v in out["verdict"].items():
        md.append(f"- {k}: **{v}**\n")
    md.append("\n## Limits\n")
    for lim in out["limits"]:
        md.append(f"- {lim}\n")
    md.append(f"\nPeak RSS: {out['peak_rss_kib']} KiB; wall: {out['wall_seconds']:.3f}s.\n")
    Path(args.out_md).write_text("".join(md))
    print(json.dumps({
        "p15_bitset": p15_bits,
        "p15_acct": p15_acct,
        "neg": neg,
        "small_injective": [(x["name"], x["s1s3_bijection_on_S"], x["s1s3_distinct"]) for x in small],
        "parity": [(x["name"], x["all_405_exact"]) for x in parity],
        "p15_probe": p15p["parity"],
        "verdict": out["verdict"],
        "wall": round(out["wall_seconds"], 3), "rss": out["peak_rss_kib"],
    }, indent=2))


if __name__ == "__main__":
    main()
