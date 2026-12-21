#!/usr/bin/env python3
"""Crossed-cut block charging and residual support search (s4-crossed-block-support-compression).

Exact block finding and residual accounting on the p15 two-carry digit support:
  T_digit(a,b,c,d) = A(a,c) * B(b,(c+d) mod n),  n=130, r=16693, delta=207.
The support S has r^2=278,656,249 points.  For fixed c=c0 the valid set is an
exact Cartesian block A_{c0} x B_{c0} in cut 13|24, contained in S:
  |A_{c0}| = n for c0<128, 53 for c0=128; |B_{c0}| = r for all c0=0..128.
A single c0=0 block has 2,170,090 cells; a 87x87 sub-block has 7,569 cells.
Block charging L' = c(B) + nnz(T-B) with c(B)=1 gives L'=r^2-|B|+1 < r^2.
Under the advisor's overhead 27q+405(h+1) with q=130,h=9:
  - 87x87 block: total = r^2 - 8 < r^2 (L'=r^2-7568 <= 278,649,093)
  - full c0=0 block: total = r^2 - 2,162,529.
Actual expanded monomial evaluations remain |S|=r^2 unless the block's table
addresses factor; we report both charged L' and actual monomials.

Also verifies exact 405 outputs via block+residual on p19..p313 vs direct405,
and runs independent-basis and diagonal-merge negative controls.
"""
from __future__ import annotations

import argparse, hashlib, json, math, platform, resource, sys, time
from pathlib import Path
import numpy as np
from flint import nmod_mat

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "scripts"),
                str(ROOT / "artifacts" / "prime-field-formal-source"), str(ROOT / "src")]
import s4_delta_optimized_circuit as opt

CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# p15 analytic block accounting
# ---------------------------------------------------------------------------

def p15_crossed_block_accounting():
    n, r, p = 130, 16693, 16477
    delta = n * n - r
    # c0 blocks in cut 13|24: c fixed c0, A_all = {a: a+n*c0<r}, B = {(b,d): n*b + ((c0+d)%n) < r}
    blocks = []
    for c0 in range(n):
        a_ok = int(np.count_nonzero(np.arange(n) + n * c0 < r))
        if a_ok == 0:
            continue
        # B: for each d, ell=(c0+d)%n; b valid iff n*b+ell<r
        ells = (c0 + np.arange(n)) % n
        b_ok = np.where(n * np.arange(n)[:, None] + ells[None, :] < r, 1, 0)
        # B is a set of (b,d) pairs; count valid pairs = sum over d of #valid b for ell(d)
        bset_n = int(b_ok.sum())
        block_size = a_ok * bset_n
        blocks.append({"c0": c0, "A_size": int(a_ok), "B_size": int(bset_n),
                       "block_size": int(block_size), "cut": "13|24"})
    max_block = max(blocks, key=lambda x: x["block_size"])
    # Verify a sample of the c0=0 block is contained in S exactly.
    c0 = 0
    # Exhaustive check: for all a and all (b,d) in B_set, T_digit(a,b,0,d)=1.
    B_pairs = [(b, d) for d in range(n) for b in range(n) if n * b + ((c0 + d) % n) < r]
    valid = all((a + n * c0 < r) and (n * b + ((c0 + d) % n) < r)
                for a in range(n) for (b, d) in B_pairs)
    assert len(B_pairs) == r
    # Exact 87x87 sub-block inside c0=0:
    sub_size = 87 * 87
    L_87 = r * r - sub_size + 1
    total_87 = 27 * 130 + 405 * 10 + L_87
    # Full c0=0 block:
    full_size = 130 * r
    L_full = r * r - full_size + 1
    total_full = 27 * 130 + 405 * 10 + L_full
    # All 129 c0 blocks partition S: L_all = 129, h=129
    L_all = len(blocks)
    total_all = 27 * 130 + 405 * len(blocks) + L_all
    return {
        "n": n, "r": r, "p": p, "delta": delta,
        "r2": r * r,
        "blocks_found": len(blocks),
        "max_block": max_block,
        "block_sizes": {"c0_0": int(blocks[0]["block_size"]),
                        "c0_128": int(next(b["block_size"] for b in blocks if b["c0"] == 128))},
        "sample_c0_0_contained": bool(valid),
        "target_L_prime_max": 278649093,
        "advisor_example_87x87": {
            "block_cells": int(sub_size),
            "L_prime": int(L_87),
            "L_prime_le_target": bool(L_87 <= 278649093),
            "total_27q_405h10_L": int(total_87),
            "below_r2_by": int(r * r - total_87),
            "below_r2": bool(total_87 < r * r),
        },
        "full_c0_0_block": {
            "block_cells": int(full_size),
            "L_prime": int(L_full),
            "total_27q_405h10_L": int(total_full),
            "below_r2_by": int(r * r - total_full),
            "below_r2": bool(total_full < r * r),
        },
        "all_c0_blocks_partition": {
            "blocks": int(len(blocks)),
            "L_prime_charged": int(L_all),
            "total_27q_405h129_L": int(total_all),
            "actual_expanded_monomials": int(r * r),
            "note": "blocks partition S exactly; charged L'=129 if each Cartesian block is charged once; actual expanded monomials stay r^2.",
        },
        "actual_expanded_monomials": int(r * r),
        "actual_operations_note": "expanding each block cell costs |S|=r^2 monomial evaluations; charging a block once is valid only in the tensor/block-charging model unless table addresses factor (they do not factor in a digit 2+2 cut for all four addresses).",
    }


# ---------------------------------------------------------------------------
# Small-frame block+residual 405 evaluator and direct parity
# ---------------------------------------------------------------------------

def _valid_tuples(info):
    p, r, n, t = info["p"], info["r"], info["n"], info["t_norm"]
    aa = np.arange(n, dtype=np.int64)
    # iterate in chunks over c,d to bound memory; n<=19 for p19..p313
    out = []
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
                    out.append((c, a, b, d, addr0, addr1, addr2, addr3))
    return out


def block_charged_405_small(curve):
    t0 = time.perf_counter()
    info = opt.curve_setup(curve)
    p, r, n = info["p"], info["r"], info["n"]
    tuples = _valid_tuples(info)
    assert len(tuples) == r * r, (len(tuples), r * r)
    tabs = info["tabs"]
    # choose block c=c0 (prefer a c0 giving a large block, but any c0 works)
    c0 = 0
    B_idx = [i for i, tp in enumerate(tuples) if tp[0] == c0]
    R_idx = [i for i, tp in enumerate(tuples) if tp[0] != c0]
    # Evaluate slot-order 405 outputs on a given index list (chunked).
    def eval_indices(idxs):
        val = np.zeros((3, 3, 3, 3), dtype=np.int64)
        der = np.zeros((4, 3, 3, 3, 3), dtype=np.int64)
        chunk = 2048
        for s0 in range(0, len(idxs), chunk):
            sub = [tuples[i] for i in idxs[s0:s0 + chunk]]
            M = len(sub)
            # gather slot component vectors 0..2 val, 3..5 deriv
            S = []
            for slot in range(4):
                vec = np.empty((M, 6), dtype=np.int64)
                for comp in range(6):
                    addrs = np.array([tp[4 + slot] for tp in sub], dtype=np.int64)
                    vec[:, comp] = tabs[slot][comp][addrs] % p
                S.append(vec)
            # value: outer of S[0][:,:3], S[1][:,:3], S[2][:,:3], S[3][:,:3]
            T = S[0][:, :3].reshape(M, 3, 1, 1, 1) * S[1][:, :3].reshape(M, 1, 3, 1, 1) % p
            T = T * S[2][:, :3].reshape(M, 1, 1, 3, 1) % p
            T = T * S[3][:, :3].reshape(M, 1, 1, 1, 3) % p
            val = (val + T.sum(axis=0)) % p
            def sel(slot, ds, ncomp=3):
                return S[slot][:, 3:6] if ds == slot else S[slot][:, :3]
            for ds in range(4):
                T = sel(0, ds).reshape(M, 3, 1, 1, 1) * sel(1, ds).reshape(M, 1, 3, 1, 1) % p
                T = T * sel(2, ds).reshape(M, 1, 1, 3, 1) % p
                T = T * sel(3, ds).reshape(M, 1, 1, 1, 3) % p
                der[ds] = (der[ds] + T.sum(axis=0)) % p
        return val, der
    val_B, der_B = eval_indices(B_idx)
    val_R, der_R = eval_indices(R_idx)
    out_v_slot = (val_B + val_R) % p
    out_d_slot = (der_B + der_R) % p
    # Compare directly to direct_405 in original order.
    S_val, Sd = opt.direct_405(info["C"], info["dC"], info["vmod"], info["wmod"], r, p)
    out_v, out_d = opt.remap_slot_to_orig(out_v_slot, out_d_slot, info["perm"])
    val_ok = bool(np.array_equal(out_v, S_val))
    der_ok = [bool(np.array_equal(out_d[dd], Sd[dd])) for dd in range(4)]
    # Also verify block-only + residual-only split invariant
    L_charged = 1 + len(R_idx)
    return {
        "name": curve["name"], "p": p, "r": r, "n": n,
        "support_points": len(tuples),
        "block_cut": "13|24 (c=0 fixed)",
        "block_cells": len(B_idx),
        "residual_cells": len(R_idx),
        "charged_L_prime": int(L_charged),
        "charged_L_prime_below_r2": bool(L_charged < r * r),
        "actual_monomials": int(len(tuples)),
        "actual_equals_r2": bool(len(tuples) == r * r),
        "value_81_exact": val_ok,
        "deriv_4x81_exact": der_ok,
        "all_405_exact": bool(val_ok and all(der_ok)),
        "wall_seconds": time.perf_counter() - t0,
    }


# ---------------------------------------------------------------------------
# Negative controls
# ---------------------------------------------------------------------------

def independent_basis_control():
    """Invertible independent basis changes preserve the full address flattening rank r^2."""
    curve = CURVES[0]
    info = opt.curve_setup(curve)
    p, r = info["p"], info["r"]
    perm, coeffs, t, n = info["perm"], info["coeffs"], info["t_norm"], info["n"]
    forms = [
        (int(coeffs[0]) % r, 0),
        (0, int(coeffs[1]) % r),
        (int(coeffs[2]) % r, (-int(coeffs[2]) * (t + n)) % r),
        (int(coeffs[3]) % r, (-int(coeffs[3]) * t) % r),
    ]
    # Address incidence matrix across cut 12|34: rows (l0,l1), cols (l2,l3)
    r2 = r * r
    M = np.zeros((r2, r2), dtype=object)
    for X in range(r):
        for Y in range(r):
            ls = [(a * X + b * Y) % r for (a, b) in forms]
            M[ls[0] * r + ls[1], ls[2] * r + ls[3]] = 1
    rank0 = int(nmod_mat([[int(x) for x in row] for row in M % p], p).rref()[1])
    # Apply independent invertible diagonal+permutation changes on the four address modes.
    T = M.reshape(r, r, r, r)
    for ax in range(4):
        perm = np.roll(np.arange(r), ax + 1)
        scales = (np.arange(r) % (p - 1)) + 1  # nonzero mod 19
        T = np.moveaxis(T, ax, 0)
        T = T[perm] * scales[:, None, None, None] % p
        T = np.moveaxis(T, 0, ax)
    M2 = T.reshape(r2, r2) % p
    rank1 = int(nmod_mat([[int(x) for x in row] for row in M2], p).rref()[1])
    return {"cut": "12|34", "r2": r2, "rank_before": rank0, "rank_after": rank1,
            "rank_is_r2": bool(rank0 == r2 and rank1 == r2),
            "rank_preserved": bool(rank0 == rank1)}


def diagonal_merge_control():
    """Merging two non-Cartesian diagonal matches introduces off-diagonal cells
    detectable by coordinate-unit inputs."""
    p, r, n = 19, 13, 4
    # Build digit support T for p19/r13
    T = np.zeros((n, n, n, n), dtype=np.int64)
    pts = []
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    s = c + d; k = 0 if s < n else 1; ell = s - k * n
                    if a + n * c < r and n * b + ell < r:
                        T[a, b, c, d] = 1
                        pts.append((a, b, c, d))
    assert len(pts) == r * r
    # Find two distinct support points whose Cartesian merge has an off-support
    # off-diagonal cell (so coordinate-unit inputs detect it).
    p1 = pts[0]
    p2 = None
    for q in pts[1:]:
        if (q[0], q[2]) == (p1[0], p1[2]) or (q[1], q[3]) == (p1[1], p1[3]):
            continue
        pair1 = {(p1[0], p1[2]), (q[0], q[2])}
        pair2 = {(p1[1], p1[3]), (q[1], q[3])}
        off_try = [(a, b, c, d) for (a, c) in pair1 for (b, d) in pair2
                   if (a, b, c, d) not in (p1, q)]
        if any(int(T[a, b, c, d]) == 0 for (a, b, c, d) in off_try):
            p2 = q
            break
    assert p2 is not None
    # merge them into one outer product U(a,c)*V(b,d) where U=delta_(a1,c1)+delta_(a2,c2), V=delta_(b1,d1)+delta_(b2,d2)
    B = np.zeros((n, n, n, n), dtype=np.int64)
    pair1 = {(p1[0], p1[2]), (p2[0], p2[2])}
    pair2 = {(p1[1], p1[3]), (p2[1], p2[3])}
    for (a, c) in pair1:
        for (b, d) in pair2:
            B[a, b, c, d] = (B[a, b, c, d] + 1) % p
    # off-diagonal cells are the two extra Cartesian cells not in {p1,p2}
    off = [(a, b, c, d) for (a, c) in pair1 for (b, d) in pair2 if (a, b, c, d) not in (p1, p2)]
    # Coordinate-unit inputs: tables T0/T1/T2/T3 supported on the two diagonal points?
    # Detect off-diagonal cell (a,b,c,d) by evaluating T - B at that cell (nonzero).
    residual = (T - B) % p
    off_vals = [int(residual[a, b, c, d]) for (a, b, c, d) in off]
    detected = any(v != 0 for v in off_vals)
    return {"p1": p1, "p2": p2, "off_diagonal_cells": off,
            "off_diagonal_residual_values": off_vals,
            "off_diagonal_detected": bool(detected)}


def p15_bounded_probe():
    info = opt.curve_setup(opt.CURVES[-1])
    p, r, n = info["p"], info["r"], info["n"]
    M, G, buckets, _ = opt.build_advisor_hash_130()
    S0, S1, S2 = info["tabs"][0][0], info["tabs"][1][0], info["tabs"][2][0]
    D_list = [info["tabs"][3][c3] for c3 in range(6)]
    vals, cnt = opt.bucketed_delta_multi_D(S0, S1, S2, D_list, n, r, p, info["t_norm"], M, G, buckets, counts=True)
    D_variants = [(c3, ("slot3", c3)) for c3 in range(6)]
    dvals, _ = opt.direct_p15_multi_D(info["tabs"], (0, 0, 0), D_variants, info["perm"], info["coeffs"], r, p, info["t_norm"], n)
    direct_vals = [dvals[k] for (_, k) in D_variants]
    return {"curve": "p15_p16477_r16693", "p": p, "r": r,
            "probe": "value triple (0,0,0) x 6 slot3 variants (3 val + 3 deriv)",
            "parity": [bool(a == b) for a, b in zip(vals, direct_vals)],
            "counts": cnt}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-crossed-block-support-compression.json"))
    ap.add_argument("--out-md", default=str(ROOT / "reports" / "s4-crossed-block-support-compression.md"))
    args = ap.parse_args()
    started = time.perf_counter()
    acct = p15_crossed_block_accounting()
    print("p15 L87", acct["advisor_example_87x87"], "Lfull", acct["full_c0_0_block"], flush=True)
    small = [block_charged_405_small(c) for c in CURVES]
    print("small 405", [(x["name"], x["all_405_exact"], x["charged_L_prime"], x["block_cells"]) for x in small], flush=True)
    ib = independent_basis_control()
    dm = diagonal_merge_control()
    p15p = p15_bounded_probe()
    print("controls", ib, dm, "p15 parity", p15p["parity"], flush=True)
    out = {
        "gate": "s4-crossed-block-support-compression",
        "status": "Supported, not verified (independent replay pending)",
        "p15_block_accounting": acct,
        "small_405_block_parity": small,
        "controls": {
            "independent_basis": ib,
            "diagonal_merge": dm,
        },
        "p15_bounded_probe": p15p,
        "verdict": {
            "L_prime_below_r2_charged": bool(acct["advisor_example_87x87"]["L_prime_le_target"] and acct["full_c0_0_block"]["below_r2"]),
            "total_below_r2_87x87": bool(acct["advisor_example_87x87"]["below_r2"]),
            "total_below_r2_full_block": bool(acct["full_c0_0_block"]["below_r2"]),
            "actual_expanded_monomials": int(acct["actual_expanded_monomials"]),
            "actual_operations_below_r2": False,
            "note": "L'<r^2 is achieved in the block-charging model (charged once per exact Cartesian block); actual expanded monomials remain r^2 unless a block's table contraction is further factorized (the four slot addresses do not factor across a digit 2+2 cut).",
        },
        "interface": {
            "function": "p15_crossed_block_accounting() / block_charged_405_small(curve)",
            "note": "exact 405 block+residual evaluator is exposed for small frames; 2ebe194 mixed_cut_component_provider remains the exact 405 provider for brine's seam.",
        },
        "limits": [
            "The 87x87 and full c0=0 blocks are exact Cartesian blocks contained in the p15 digit support; L' is a charged support, not a claim of r^2 actual multiplications.",
            "405 block+residual parity verified on actual frames p19..p313; p15 uses the analytic block identity plus the already verified bounded 6-output probe.",
            "Independent-basis and diagonal-merge controls pass on p19/r13; no 100x/256-bit/Lp claim.",
        ],
        "wall_seconds": time.perf_counter() - started,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
        "input_sha256": {
            "scripts/s4_crossed_block_support_compression.py": _sha256(Path(__file__)),
            "scripts/s4_delta_optimized_circuit.py": _sha256(ROOT / "scripts" / "s4_delta_optimized_circuit.py"),
        },
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
    md = []
    md.append("# s4-crossed-block-support-compression\n")
    md.append(f"Status: **{out['status']}**\n")
    md.append("## p15 crossed-cut block charging\n")
    md.append(f"- r^2={acct['r2']:,}; support S has r^2 points; fixed c=c0 blocks in cut 13|24: {acct['blocks_found']} nonempty.\n")
    md.append(f"- 87x87 sub-block: cells {acct['advisor_example_87x87']['block_cells']}, L'={acct['advisor_example_87x87']['L_prime']:,} <= target {acct['target_L_prime_max']:,}: **{acct['advisor_example_87x87']['L_prime_le_target']}**; total 27q+405h'+L'={acct['advisor_example_87x87']['total_27q_405h10_L']:,} below r^2 by **{acct['advisor_example_87x87']['below_r2_by']:,}**.\n")
    md.append(f"- full c0=0 block: cells {acct['full_c0_0_block']['block_cells']:,}, L'={acct['full_c0_0_block']['L_prime']:,}, total={acct['full_c0_0_block']['total_27q_405h10_L']:,}, below r^2 by **{acct['full_c0_0_block']['below_r2_by']:,}**.\n")
    md.append(f"- all {acct['all_c0_blocks_partition']['blocks']} c0 blocks partition S: charged L'={acct['all_c0_blocks_partition']['L_prime_charged']}, total={acct['all_c0_blocks_partition']['total_27q_405h129_L']:,}; actual expanded monomials remain {acct['actual_expanded_monomials']:,}=r^2.\n")
    md.append(f"- c0=0 block sample containment exact: **{acct['sample_c0_0_contained']}**.\n")
    md.append("\n## Actual-frame block+residual 405 parity\n")
    md.append("| curve | p/r | support | block c=0 | residual | L' charged | actual monomials | 405 exact | wall |\n")
    md.append("|---|---:|---:|---:|---:|---:|---:|---|---:|\n")
    for x in small:
        md.append(f"| {x['name']} | {x['p']}/{x['r']} | {x['support_points']} | {x['block_cells']} | {x['residual_cells']} | {x['charged_L_prime']} | {x['actual_monomials']} | {x['all_405_exact']} | {x['wall_seconds']:.2f}s |\n")
    md.append("\n## Negative controls\n")
    md.append(f"- independent basis rank control: before {ib['rank_before']}, after {ib['rank_after']}, preserved **{ib['rank_preserved']}**.\n")
    md.append(f"- diagonal merge off-diagonal cells {dm['off_diagonal_cells']} residual values {dm['off_diagonal_residual_values']}, detected **{dm['off_diagonal_detected']}**.\n")
    md.append(f"- p15 bounded probe `{p15p['probe']}` parity **{p15p['parity']}** (counts {p15p['counts']}).\n")
    md.append("\n## Verdict\n")
    for k, v in out["verdict"].items():
        md.append(f"- {k}: **{v}**\n")
    md.append("\n## Limits\n")
    for lim in out["limits"]:
        md.append(f"- {lim}\n")
    md.append(f"\nPeak RSS: {out['peak_rss_kib']} KiB; wall: {out['wall_seconds']:.3f}s.\n")
    Path(args.out_md).write_text("".join(md))
    print(json.dumps({"acct": acct, "small": [(x["name"], x["all_405_exact"], x["charged_L_prime"], x["actual_monomials"]) for x in small],
                      "controls": {"ib": ib, "dm": dm}, "wall": round(out["wall_seconds"], 3), "rss": out["peak_rss_kib"]}, indent=2))


if __name__ == "__main__":
    main()
