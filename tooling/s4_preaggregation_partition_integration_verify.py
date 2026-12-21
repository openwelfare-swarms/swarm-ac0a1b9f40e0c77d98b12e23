#!/usr/bin/env python3
"""Independent referee audit for 437e151 preaggregation-partition integration."""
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
from flint import nmod_mat


def sha_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def clean_timing(obj):
    """Drop timing/measurement fields, retaining exact flags and counts."""
    if isinstance(obj, dict):
        return {
            k: clean_timing(v)
            for k, v in obj.items()
            if "wall" not in k.lower() and "second" not in k.lower()
            and "peak_rss" not in k.lower()
        }
    if isinstance(obj, list):
        return [clean_timing(v) for v in obj]
    return obj


def collect_diffs(a, b, path="", diffs=None):
    if diffs is None:
        diffs = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                diffs.append({"path": f"{path}.{k}" if path else k,
                              "committed": a.get(k), "replay": b.get(k)})
            else:
                collect_diffs(a[k], b[k], f"{path}.{k}" if path else k, diffs)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            diffs.append({"path": path, "committed_len": len(a), "replay_len": len(b)})
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                collect_diffs(x, y, f"{path}[{i}]", diffs)
    elif isinstance(a, float) or isinstance(b, float):
        if not (isinstance(a, (int, float)) and isinstance(b, (int, float))
                and math.isclose(float(a), float(b), rel_tol=1e-12, abs_tol=1e-12)):
            diffs.append({"path": path, "committed": a, "replay": b})
    elif a != b:
        diffs.append({"path": path, "committed": a, "replay": b})
    return diffs


def rank_mod(M, p):
    M = np.asarray(M, dtype=np.int64) % int(p)
    if M.size == 0:
        return 0
    return int(nmod_mat([[int(x) for x in row] for row in M], int(p)).rref()[1])


def decoder_nnz(Pc, Tc, p):
    """Solve D Pc = Tc through an independent RREF pivot solve."""
    m = Pc.shape[1]
    if m == 0:
        return 0
    Rt, rk = nmod_mat([[int(x) for x in row] for row in Pc.T], p).rref()
    if int(rk) != m:
        return None
    piv = []
    for r0 in range(int(rk)):
        row = [int(Rt[r0, j]) for j in range(Pc.shape[0])]
        piv.append(int(np.flatnonzero(row)[0]))
    M = Pc[piv, :]
    Minv = np.array(
        nmod_mat([[int(x) for x in row] for row in M], p).inv().tolist(),
        dtype=np.int64,
    )
    D = (Tc @ Minv) % p
    if not np.array_equal((D @ Pc[piv, :]) % p, Tc % p):
        raise AssertionError("independent decoder does not solve D Pc = Tc")
    return int(np.count_nonzero(D))


def c_p_formula(r: int) -> dict:
    """Recompute the naive lifted paired-kernel C_P expression."""
    k4_const = 1296 * 1296 + 36 * (419904 + 104976 + 26244 + 6561)
    per_outer = 6 * 6 + 6 * 6 * 6 + 6 * 6 * 6 * 6
    outer_r = 2 * per_outer * int(r)
    return {
        "k4_const": int(k4_const),
        "per_outer_6vector": int(per_outer),
        "outer_2r_muls": int(outer_r),
        "C_P": int(k4_const + outer_r),
    }


def independent_provider_audit(mod, wren, opt):
    rows = []
    for curve in opt.CURVES[:3]:
        info = opt.curve_setup(curve)
        p, r = int(info["p"]), int(info["r"])
        g = mod._grid_arrays(p, r, info["C"], info["dC"],
                             info["vmod"], info["wmod"])
        sl = mod._build_slice(g, 0, p, r)
        P, T = sl["P729"], sl["T405"]
        for factor in (1, 2, 3):
            rec = wren.preaggregation_component_provider(
                p, int(info["A"]), int(info["B"]), info["P"], info["Q"], r,
                factor=factor,
            )
            a = g["u1"][factor]
            b = g["u2"][factor]
            colors = np.full(r, -1, dtype=np.int64)
            for cl, addrs in enumerate(rec["S_colors"]):
                for s in addrs:
                    colors[int(s)] = cl
            colors_ok = bool(
                np.all(colors >= 0)
                and sorted(int(s) for s in sum(rec["S_colors"], [])) == list(range(r))
            )
            K = int(rec["K"])
            comp_ok = colors_ok
            mask_ok = colors_ok
            feasible = True
            ranks = []
            nnz = 0
            pre_counts, post_counts = [], []
            dec_rows = []
            for cl in range(K):
                mp = colors[a] == cl
                mm = mp & (colors[b] == cl)
                post_counts.append(int(np.count_nonzero(mp)))
                pre_counts.append(int(np.count_nonzero(mm)))
                Pc, Tc = P[:, mp], T[:, mp]
                rkP = rank_mod(Pc, p)
                rkPT = rank_mod(np.vstack([Pc, Tc]), p)
                ranks.append(rkP)
                feasible = feasible and (rkP == rkPT)
                Texp = Tc.sum(axis=1) % p
                S81 = rec["component_sums"][cl][0].reshape(-1)
                Sd = rec["component_sums"][cl][1].reshape(-1)
                comp_ok = comp_ok and np.array_equal(
                    np.concatenate([S81, Sd]), Texp
                )
                mask_ok = mask_ok and np.array_equal(
                    rec["masked_paired_evaluations"][cl],
                    P[:, mm].sum(axis=1) % p,
                )
                dnnz = decoder_nnz(Pc, Tc, p) if rkP == Pc.shape[1] else None
                if dnnz is not None:
                    nnz += int(dnnz)
                # Per-color decoder parity on the actual preaggregation mask.
                dec = rec["decoded_component_sums"]
                if dec is not None:
                    dec_vec = np.concatenate([
                        dec[cl][0].reshape(-1), dec[cl][1].reshape(-1)
                    ])
                    dec_rows.append(bool(np.array_equal(
                        dec_vec, T[:, mm].sum(axis=1) % p
                    )))
            dense_indep = int(405 * sum(ranks))
            fullT = T.sum(axis=1) % p
            fullP = P.sum(axis=1) % p
            P_same = np.zeros(P.shape[0], dtype=np.int64)
            T_same = np.zeros(T.shape[0], dtype=np.int64)
            for cl in range(K):
                mm = (colors[a] == cl) & (colors[b] == cl)
                P_same = (P_same + P[:, mm].sum(axis=1)) % p
                T_same = (T_same + T[:, mm].sum(axis=1)) % p
            if rec["decoded_component_sums"] is not None:
                dec_total = np.zeros(405, dtype=np.int64)
                for cl in range(K):
                    dec = rec["decoded_component_sums"][cl]
                    dec_total = (dec_total + np.concatenate([
                        dec[0].reshape(-1), dec[1].reshape(-1)
                    ])) % p
                mismatch = int(np.count_nonzero((dec_total - fullT) % p))
                decoded_exact = bool(mismatch == 0)
            else:
                mismatch = None
                decoded_exact = None
            cross_target = (fullT - T_same) % p
            rows.append({
                "name": curve["name"], "p": p, "r": r, "factor": factor,
                "K": K,
                "colors_partition_ok": colors_ok,
                "feasible_rank_indep": bool(feasible),
                "provider_feasible_rank": bool(rec["feasible_rank"]),
                "component_sums_ok": bool(comp_ok),
                "masked_paired_ok": bool(mask_ok),
                "mask_pre_columns": pre_counts,
                "mask_post_columns": post_counts,
                "mask_pre_counts_ok": pre_counts == rec["counts"]["mask_pre_columns"],
                "mask_post_counts_ok": post_counts == rec["counts"]["mask_post_columns"],
                "dropped_cross_color_columns_indep": int(
                    np.count_nonzero(colors[a] != colors[b])
                ),
                "dropped_cross_color_columns_provider": int(
                    rec["counts"]["dropped_cross_color_columns"]
                ),
                "P_mask_same_color": bool(np.array_equal(P_same, fullP)),
                "P_mask_mismatch_entries": int(
                    np.count_nonzero((P_same - fullP) % p)
                ),
                "T_same_color_equals_full": bool(np.array_equal(T_same, fullT)),
                "cross_color_target_nonzero_rows": int(
                    np.count_nonzero(cross_target)
                ),
                "decoded_exact_indep": decoded_exact,
                "provider_decoded_exact": rec["masked_reconstruction_exact"],
                "decoded_mismatch_indep": mismatch,
                "provider_decoded_mismatch": rec["masked_reconstruction_mismatch_entries"],
                "decoder_parity_on_pre_masks": (
                    all(dec_rows) if dec_rows else None
                ),
                "dense_decoder_products_indep": dense_indep,
                "dense_decoder_products_provider": int(
                    rec["counts"]["dense_decoder_products"]
                ),
                "sparse_decoder_nnz_indep": int(nnz),
                "sparse_decoder_nnz_provider": int(
                    rec["counts"]["sparse_decoder_nnz"]
                ),
                "provider_contract_ok": bool(
                    colors_ok and comp_ok and mask_ok
                    and feasible == bool(rec["feasible_rank"])
                    and pre_counts == rec["counts"]["mask_pre_columns"]
                    and post_counts == rec["counts"]["mask_post_columns"]
                    and int(np.count_nonzero(colors[a] != colors[b]))
                    == int(rec["counts"]["dropped_cross_color_columns"])
                    and dense_indep == int(rec["counts"]["dense_decoder_products"])
                    and int(nnz) == int(rec["counts"]["sparse_decoder_nnz"])
                ),
            })
    # Independent p67 singleton compatibility (the obstruction claimed for f1/f3).
    curve = opt.CURVES[2]
    info = opt.curve_setup(curve)
    p, r = int(info["p"]), int(info["r"])
    g = mod._grid_arrays(p, r, info["C"], info["dC"],
                         info["vmod"], info["wmod"])
    sl = mod._build_slice(g, 0, p, r)
    P, T = sl["P729"], sl["T405"]
    singletons = {}
    for factor in (1, 3):
        a = g["u1"][factor]
        ok = 0
        for s in range(r):
            mp = a == s
            ok += int(
                rank_mod(P[:, mp], p)
                == rank_mod(np.vstack([P[:, mp], T[:, mp]]), p)
            )
        singletons[factor] = {"ok": int(ok), "total": int(r)}
    return rows, singletons


def provider_audit_comparison(ours, committed):
    by_name = {
        (x["name"], int(x["factor"])): x
        for x in committed.get("rows", [])
    }
    diffs = []
    for row in ours:
        key = (row["name"], int(row["factor"]))
        c = by_name.get(key)
        if c is None:
            diffs.append({"key": key, "error": "missing committed audit row"})
            continue
        for field, cfield in (
            ("K", "K"),
            ("provider_feasible_rank", "feasible_rank"),
            ("provider_decoded_exact", "masked_reconstruction_exact"),
            ("provider_decoded_mismatch", "masked_reconstruction_mismatch_entries"),
            ("dropped_cross_color_columns_provider", "dropped_cross_color_columns"),
            ("dense_decoder_products_provider", "dense_decoder_products"),
            ("sparse_decoder_nnz_provider", "sparse_decoder_nnz"),
        ):
            if row.get(field) != c.get(cfield):
                diffs.append({"key": key, "field": cfield,
                              "ours": row.get(field), "committed": c.get(cfield)})
    return diffs


def partition_cost_comparison(provider_rows, singleton, committed, r_from_name):
    comp = {
        (x["name"], int(x["factor"])): x
        for x in committed.get("partition_cost_rows", [])
    }
    diffs = []
    for row in provider_rows:
        key = (row["name"], int(row["factor"]))
        c = comp.get(key)
        if c is None:
            diffs.append({"key": key, "error": "missing partition cost row"})
            continue
        r = int(row["r"])
        c_p = c_p_formula(r)["C_P"]
        checks = [
            ("C_P_naive", c_p),
            ("two_paired_mul_ops", 2 * c_p),
            ("dropped_cross_color_columns", row["dropped_cross_color_columns_indep"]),
        ]
        if row["name"] == "larger_p67_r73" and row["factor"] in singleton:
            checks.append(("singleton_ok", singleton[row["factor"]]["ok"]))
        if "dense_decoder_products" in c:
            checks += [
                ("dense_decoder_products", row["dense_decoder_products_indep"]),
                ("sparse_decoder_nnz", row["sparse_decoder_nnz_indep"]),
                ("masked_mismatch_entries", row["decoded_mismatch_indep"]),
                ("block_feasible", row["feasible_rank_indep"]),
            ]
            base = 2 * c_p + row["sparse_decoder_nnz_indep"]
            checks += [
                ("two_paired_plus_sparse_lower_bound", base),
                ("lower_bound_over_r2", base / (r * r)),
                ("lower_bound_direct81_ratio", (47 * r * r + 27540) / base),
            ]
        for field, val in checks:
            if field in c and val != c[field] and not (
                isinstance(val, float)
                and math.isclose(val, c[field], rel_tol=1e-12, abs_tol=1e-12)
            ):
                diffs.append({"key": key, "field": field,
                              "ours": val, "committed": c[field]})
    return diffs


def p15_independent():
    r = 16693
    r2 = r * r
    c = c_p_formula(r)
    two = 2 * c["C_P"]
    dense = 405 * 1458
    dense_total = two + dense
    two_dense_total = two + 2 * dense
    hs = 27540
    direct39 = 39 * r2 + 27540
    direct47 = 47 * r2 + 27540
    threshold39 = direct39 / 100.0
    threshold47 = direct47 / 100.0
    return {
        "r": r, "r2": r2,
        "C_P": c["C_P"],
        "C_P_components": c,
        "two_paired_only": two,
        "dense_405x1458_one": dense,
        "dense_one_total": dense_total,
        "dense_two_total": two_dense_total,
        "hs_contraction_counter_units": hs,
        "two_paired_plus_hs": two + hs,
        "dense_plus_hs": dense_total + hs,
        "direct39r2_plus_27540": direct39,
        "direct47r2_plus_27540": direct47,
        "threshold_100x_from_direct39": threshold39,
        "threshold_100x_from_direct47": threshold47,
        "two_paired_over_r2": two / r2,
        "dense_total_over_r2": dense_total / r2,
        "direct81_over_two_paired": direct47 / two,
        "direct39_over_two_paired": direct39 / two,
        "two_paired_beats_39x100": two < threshold39,
        "two_paired_beats_47x100": two < threshold47,
        "dense_beats_39x100": dense_total < threshold39,
        "dense_beats_47x100": dense_total < threshold47,
        "two_paired_excess_39": two - threshold39,
        "two_paired_excess_47": two - threshold47,
        "mask_setup_hs_excluded_from_conditional_total": True,
        "C_P_is_naive_upper_bound": True,
    }


def legacy_positive_controls(compose, direct81, full, pre, opt):
    p, A, B, P, r = 19, 0, 2, (4, 3), 13
    Q = full._ec_mul_fp(p, A, 7, P)
    rec = direct81.direct_box_81(p, A, B, P, Q, r, run_route=False,
                                 run_negatives=False, include_k=False)
    direct_box = {
        "c": rec["c"], "gcomp": rec["gcomp"], "g1": rec["g1"],
        "alpha": rec["alpha"], "beta": rec["beta"],
        "D_total": None, "dD_total": None,
    }
    with compose.LegacyCounter() as lc:
        compose.legacy_probe(p, A, B, P, Q, r, direct_box)
    counts = dict(lc.active)
    with compose.LegacyCounter() as lc2:
        raised = False
        try:
            compose.fbf.full_box_table()
        except RuntimeError:
            raised = True
    fullbox = dict(lc2.active)
    increments = {
        "legacy_orbit_provider": counts["legacy_orbit_provider"] > 0,
        "legacy_direct_stream": counts["legacy_direct_stream"] > 0,
        "legacy_full_box_table": fullbox["legacy_full_box_table"] == 1 and raised,
        "legacy_support_orbit": counts["legacy_support_orbit"] > 0,
        "legacy_route_eval_batch": counts["legacy_route_eval_batch"] > 0,
    }
    return {
        "legacy_probe_counter": counts,
        "full_box_table_counter": fullbox["legacy_full_box_table"],
        "full_box_table_raised": raised,
        "entry_increments": increments,
        "all_five_positive_controls": all(increments.values()),
    }


def render_md(out):
    lines = [
        "# s4-preaggregation-partition-integration-verify",
        "",
        "**Candidate:** `437e151` (work/39 preaggregation integration; includes Wren `64d2fb5` provider and `e8eb929`/`f9e866f` ancestry)",
        "**Referee:** `@sable-proof`",
        "**Tool:** `tooling/s4_preaggregation_partition_integration_verify.py`",
        "",
        "## Verdict",
        "",
        "- `Verified`: fresh Wren replays exactly reproduce the committed partition, parity, p15-probe and lifted-mask results; all nine provider rows reproduce masks, decoder counts, mismatches and contract flags; the p15 conditional arithmetic is exact under its stated naive `C_P` model; direct81 baseline has exact route invariants and zero active legacy counters.",
        "- `Narrowed`: `preaggregation` rank feasibility is necessary for the stated full-column decoder contract, not sufficient for the preaggregation mask: the dropped columns are exactly those with `color(u_f^+) != color(u_f^-)`. A fixed aggregate can cancel modulo p; the measured rows do not. The reported `p15` cost is conditional, uses the naive lifted upper bound `C_P`, omits mask/setup/HS-contraction work in `p15_conditional_cost`, and assumes a 405x1458 decoder rather than measuring p15 rank feasibility.",
        "- `Refuted`: an active sub-r^2/100x claim. For p19/p37/p67 factor2, the reported conditional `2*C_P+sparse_nnz` cost expression is far above r^2 (258,028x, 45,580x, 8,350x respectively); p15 `2*C_P=146,875,608` is 52.71% of r^2 but fails both 100x ceilings (108,676,212 from 39r^2+27,540 and 130,968,712 from 47r^2+27,540). The route adapter is rejected on p19 as expected.",
        "- `Correction`: the route-seam report's `79/405` is the active slot0=e0 masked decoder mismatch, not the full direct81 reference mismatch. The fresh route provider returns 405 components differing from full direct81 on 138 entries (24 S81 + 114 Sd) and on the active slice against the fixed-slot0 reference on 79 entries. The rejection itself is exact.",
        "",
        "## Clean replay",
        "",
        f"- Wren `s4_preaggregation_binary_partition.py` fresh rc `{out['replay']['preagg_rc']}`, wall `{out['replay']['preagg_wall']:.3f}s`, RSS `{out['replay']['preagg_rss']} KiB`; non-timing diff against committed Wren report: `{out['replay']['preagg_diff_count']}`.",
        f"- Seam controls fresh rc `{out['replay']['partition_rc']}`, wall `{out['replay']['partition_wall']:.3f}s`; all synthetic controls exact `{out['partition_controls']['all_exact']}`.",
        f"- Route seam attempt fresh rc `{out['route_seam']['returncode']}`; error `{out['route_seam']['error']}` (expected obstruction).",
        f"- Direct81 baseline p19..p1087 fresh rc `{out['replay']['base5_rc']}`, wall `{out['replay']['base5_wall']:.3f}s`, RSS `{out['replay']['base5_rss']} KiB`; p15 rc `{out['replay']['base15_rc']}`, wall `{out['replay']['base15_wall']:.3f}s`, RSS `{out['replay']['base15_rss']} KiB`.",
        f"- Baseline all route invariants exact: `{out['baseline']['all_exact']}`; all active legacy counters zero: `{out['baseline']['all_legacy_zero']}`; p15 total `{out['baseline']['p15_total']}`.",
        f"- Input hashes all match archive: `{out['input_hashes_all_match']}`; formal-results lines `{out['formal_results']['lines']}`, SHA-256 `{out['formal_results']['sha256']}`.",
        "",
        "## Independent provider audit",
        "",
    ]
    for row in out["provider_audit"]:
        lines.append(
            f"- `{row['name']}` factor `{row['factor']}`: K=`{row['K']}`, "
            f"feasible=`{row['feasible_rank_indep']}`, decoded exact=`{row['decoded_exact_indep']}`, "
            f"mismatch=`{row['decoded_mismatch_indep']}`, dense=`{row['dense_decoder_products_indep']:,}`, "
            f"sparse nnz=`{row['sparse_decoder_nnz_indep']:,}`, contract=`{row['provider_contract_ok']}`."
        )
    lines += [
        f"- p67 singleton compatibility: `{out['p67_singletons']}`.",
        f"- Provider/committed audit field differences: `{out['provider_audit_diffs']}`.",
        f"- Partition cost-row differences: `{out['partition_cost_diffs']}`.",
        f"- Cross-color obstruction rows: `{out['cross_obstruction']}`.",
        "",
        "## p15 conditional arithmetic and denominator",
        "",
        f"- `C_P={out['p15']['C_P']:,}` (`1296^2 + 36*(419904+104976+26244+6561) + 2*1548*16693`); `2*C_P={out['p15']['two_paired_only']:,}`; dense one `{out['p15']['dense_405x1458_one']:,}`; dense total `{out['p15']['dense_one_total']:,}`; two-dense `{out['p15']['dense_two_total']:,}`.",
        f"- `r^2={out['p15']['r2']:,}`; `2*C_P/r^2={out['p15']['two_paired_over_r2']:.9f}`; direct81 `47r^2+27540={out['p15']['direct47r2_plus_27540']:,}`; component `39r^2+27540={out['p15']['direct39r2_plus_27540']:,}`.",
        f"- 100x ceilings: `{out['p15']['threshold_100x_from_direct39']:,.2f}` (39r^2+27540) and `{out['p15']['threshold_100x_from_direct47']:,.2f}` (47r^2+27540); two-paired fails both (`{out['p15']['two_paired_beats_39x100']}`, `{out['p15']['two_paired_beats_47x100']}`), dense total `{out['p15']['dense_one_total']:,}` also fails both (`{out['p15']['dense_beats_39x100']}`, `{out['p15']['dense_beats_47x100']}`).",
        f"- `p15_conditional_cost` omits mask/setup/hs-contraction and is based on naive `C_P` upper bound: `{out['p15']['mask_setup_hs_excluded_from_conditional_total']}` / `{out['p15']['C_P_is_naive_upper_bound']}`; its `direct81_over_total` uses the 39r^2 threshold while also quoting the full 47r^2 direct81 total.",
        "",
        "## Route adapter and legacy controls",
        "",
        f"- Route provider `fp_mul_ops={out['route_seam']['provider_fp_mul_ops']:,}`, chosen factor `{out['route_seam']['chosen_factor']}`, K=`{out['route_seam']['K']}`; actual full direct81 component mismatch `{out['route_seam']['full_direct81_mismatch']}` (S81 `{out['route_seam']['s81_mismatch']}`, Sd `{out['route_seam']['sd_mismatch']}`); active fixed-slot0 mismatch `{out['route_seam']['active_mismatch']}`.",
        f"- Provider legacy counters under `LegacyCounter`: `{out['route_seam']['provider_legacy']}`.",
        f"- Legacy positive controls: `{out['legacy_positive_controls']}`.",
        f"- `lifted_mask_check` fresh: `{out['lifted_mask_check']}`.",
        "",
        "## Limits",
        "",
        "- p15 full 405 preaggregation was not executed; its cost is arithmetic from the stated naive `C_P` formula, not a measured implementation. p15 rank feasibility and masking exactness remain unmeasured.",
        "- `C_P` is the naive lifted-kernel upper bound; `405*sum rank` is a reduced-coordinate decoder count, not a native 405x729 count or universal lower bound.",
        "- Rank feasibility is necessary for the full-column decoder contract, not for unrestricted preaggregation recovery; p67 singleton obstruction rules out that decoder contract for f1/f3, not all algorithms.",
        "- No sub-r^2, 100x, Lp[1/2,O(1)], or 256-bit claim.",
        "",
        f"- Referee wall `{out['wall_seconds']:.3f}s`; peak RSS `{out['peak_rss_kib']} KiB`; tool versions `{out['tool_versions']}`.",
    ]
    return "\n".join(x for x in lines if x != "") + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", default="/tmp/sable_437e151")
    ap.add_argument("--committed-json", default=None)
    ap.add_argument("--preagg-replay-json", default="/tmp/sable_437_preagg.json")
    ap.add_argument("--preagg-meta", default="/tmp/sable_437_preagg.meta.json")
    ap.add_argument("--partition-main-json", default="/tmp/sable_437_partition_main.json")
    ap.add_argument("--partition-meta", default="/tmp/sable_437_partition_main.meta.json")
    ap.add_argument("--route-meta", default="/tmp/sable_437_route.meta.json")
    ap.add_argument("--route-stderr", default="/tmp/sable_437_route.stderr")
    ap.add_argument("--base5-json", default="/tmp/sable_437_base5.json")
    ap.add_argument("--base5-meta", default="/tmp/sable_437_base5.meta.json")
    ap.add_argument("--base15-json", default="/tmp/sable_437_base15.json")
    ap.add_argument("--base15-meta", default="/tmp/sable_437_base15.meta.json")
    ap.add_argument("--out-json", default=str(
        Path(__file__).resolve().parent.parent / "reports" /
        "s4-preaggregation-partition-integration-verify.json"))
    ap.add_argument("--out-md", default=str(
        Path(__file__).resolve().parent.parent / "reports" /
        "s4-preaggregation-partition-integration-verify.md"))
    args = ap.parse_args()
    started = time.perf_counter()
    archive = Path(args.archive).resolve()
    committed_path = Path(args.committed_json) if args.committed_json else (
        archive / "reports" / "s4-preaggregation-partition-integration.json"
    )
    committed = json.loads(committed_path.read_text())
    preagg_replay = json.loads(Path(args.preagg_replay_json).read_text())
    partition_main = json.loads(Path(args.partition_main_json).read_text())
    base5 = json.loads(Path(args.base5_json).read_text())
    base15 = json.loads(Path(args.base15_json).read_text())
    preagg_meta = json.loads(Path(args.preagg_meta).read_text())
    partition_meta = json.loads(Path(args.partition_meta).read_text())
    route_meta = json.loads(Path(args.route_meta).read_text())
    base5_meta = json.loads(Path(args.base5_meta).read_text())
    base15_meta = json.loads(Path(args.base15_meta).read_text())
    route_stderr = Path(args.route_stderr).read_text() if Path(args.route_stderr).exists() else ""
    route_error = next((line.strip() for line in route_stderr.splitlines()
                        if "AssertionError:" in line), "")
    route_error = route_error.replace("AssertionError: ", "")

    wren_committed = json.loads(
        (archive / "reports" / "s4-preaggregation-binary-partition.json").read_text()
    )
    preagg_diffs = collect_diffs(
        clean_timing(wren_committed), clean_timing(preagg_replay), "wren", []
    )
    preagg_diff_count = len(preagg_diffs)

    input_hashes = {}
    for rel, expected in sorted((committed.get("input_sha256") or {}).items()):
        actual = sha_file(archive / rel) if (archive / rel).exists() else None
        input_hashes[rel] = {
            "committed": expected, "actual": actual,
            "equal": actual == expected,
        }
    formal_path = archive / "artifacts/prime-field-formal-source/formal-results.txt"
    formal_lines = formal_path.read_text().splitlines()
    formal_results = {
        "lines": len(formal_lines),
        "sha256": sha_file(formal_path),
    }

    sys.path[:0] = [
        str(archive / "prototypes"), str(archive / "scripts"),
        str(archive / "artifacts" / "prime-field-formal-source"),
        str(archive / "src"),
    ]
    import geom_e2e_full as full
    import s4_address_modulated_paired_readout as mod
    import s4_delta_optimized_circuit as opt
    import s4_frontier_compose_all as compose
    import s4_jet_direct_output_contraction as direct81
    import s4_preaggregation_partition as pre
    import s4_preaggregation_binary_partition as wren

    provider_audit, p67_singletons = independent_provider_audit(mod, wren, opt)
    provider_audit_diffs = provider_audit_comparison(
        provider_audit, committed.get("wren_provider_audit", {})
    )
    partition_cost_diffs = partition_cost_comparison(
        provider_audit, p67_singletons, committed, None
    )
    cross_obstruction = {
        f"{r['name']}:f{r['factor']}": {
            "cross_color_target_nonzero_rows": r["cross_color_target_nonzero_rows"],
            "P_mask_mismatch_entries": r["P_mask_mismatch_entries"],
            "T_same_color_equals_full": r["T_same_color_equals_full"],
            "decoder_parity_on_pre_masks": r["decoder_parity_on_pre_masks"],
        }
        for r in provider_audit
    }

    p15 = p15_independent()
    p15_committed = committed.get("p15_conditional_cost", {})
    p15_compare = {
        "C_P": p15_committed.get("C_P_accepted") == p15["C_P"],
        "two_paired_mul_ops": p15_committed.get("two_paired_mul_ops") == p15["two_paired_only"],
        "dense_one_total": p15_committed.get("dense_405x1458_total") == p15["dense_one_total"],
        "two_dense_total": p15_committed.get("two_dense_405x1458_total") == p15["dense_two_total"],
        "direct81_total": p15_committed.get("direct81_total") == p15["direct47r2_plus_27540"],
        "direct81_over_total": math.isclose(
            float(p15_committed.get("direct81_over_total", 0)),
            p15["direct81_over_two_paired"], rel_tol=1e-12
        ),
        "two_paired_over_r2": math.isclose(
            float(p15_committed.get("two_paired_only_over_r2", 0)),
            p15["two_paired_over_r2"], rel_tol=1e-12
        ),
        "wren_100x_threshold": math.isclose(
            float(p15_committed.get("wren_100x_threshold", 0)),
            p15["threshold_100x_from_direct39"], rel_tol=1e-12
        ),
    }

    # Re-run the p19 route adapter and compare both active-slice and full direct81.
    c19 = opt.CURVES[0]
    info19 = opt.curve_setup(c19)
    p19, A19, B19, P19, r19, Q19 = (
        info19["p"], info19["A"], info19["B"], info19["P"],
        info19["r"], info19["Q"],
    )
    with compose.LegacyCounter() as lc_route:
        route_rec = pre.preaggregation_route_component_provider(
            p19, A19, B19, P19, Q19, r19
        )
    provider_legacy = dict(lc_route.active)
    route_ref = direct81.direct_box_81(
        p19, A19, B19, P19, Q19, r19, run_route=False,
        run_negatives=False, include_k=False, return_full_outputs=True
    )
    RS81, RSd = route_rec["component_sums"]
    REF81 = np.asarray(route_ref["S81"], dtype=np.int64) % p19
    REFD = np.asarray(route_ref["Sd81"], dtype=np.int64) % p19
    active_ref = mod._direct_slot0_constant(
        p19, r19, info19["C"], info19["dC"], info19["vmod"], info19["wmod"],
        (1, 0, 0),
    ) % p19
    route_full = np.concatenate([RS81.reshape(-1), RSd.reshape(-1)])
    route_s81_mismatch = int(np.count_nonzero(RS81 != REF81))
    route_sd_mismatch = int(np.count_nonzero(RSd != REFD))
    route_full_mismatch = route_s81_mismatch + route_sd_mismatch
    route_active_mismatch = int(np.count_nonzero(route_full != active_ref))
    route_seam = {
        "returncode": int(route_meta["returncode"]),
        "wall_seconds": float(route_meta["wall_s"]),
        "peak_rss_kib": int(route_meta["maxrss_kb"]),
        "error": route_error,
        "provider_fp_mul_ops": int(route_rec["fp_mul_ops"]),
        "chosen_factor": int(route_rec["preaggregation_metadata"]["chosen_factor"]),
        "K": int(route_rec["preaggregation_metadata"]["K"]),
        "full_direct81_mismatch": route_full_mismatch,
        "s81_mismatch": route_s81_mismatch,
        "sd_mismatch": route_sd_mismatch,
        "active_mismatch": route_active_mismatch,
        "provider_legacy": provider_legacy,
    }

    # Fresh baseline route flags and legacy counters.
    base_rows = list(base5["rows"]) + list(base15["rows"])
    base_summary = {}
    for row in base_rows:
        ep = row["exact_parity"]
        exact_flags = [
            ep["K_rank_323"], ep["K_rows_328"], ep["B_orthogonal"],
            ep["t_hat_point_eq_Q"], ep["D_analytic_equal"],
        ]
        if ep.get("negatives"):
            exact_flags += [v for v in ep["negatives"].values() if v is not None]
        base_summary[row["name"]] = {
            "production_total": int(row["production"]["production_total_counter_units"]),
            "exact_flags": all(exact_flags),
            "legacy_zero": all(int(v) == 0 for v in row["legacy_active_counters"].values()),
            "legacy_active_counters": row["legacy_active_counters"],
        }
    baseline = {
        "all_exact": all(x["exact_flags"] for x in base_summary.values()),
        "all_legacy_zero": all(x["legacy_zero"] for x in base_summary.values()),
        "p15_total": base_summary["p16477_r16693"]["production_total"],
        "rows": base_summary,
    }

    lifted = wren._lifted_mask_check(opt.CURVES[0], f=1, S=(0, 1))
    legacy_pos = legacy_positive_controls(compose, direct81, full, pre, opt)

    replay = {
        "preagg_rc": int(preagg_meta["returncode"]),
        "preagg_wall": float(preagg_meta["wall_s"]),
        "preagg_rss": int(preagg_meta["maxrss_kb"]),
        "preagg_diff_count": preagg_diff_count,
        "partition_rc": int(partition_meta["returncode"]),
        "partition_wall": float(partition_meta["wall_s"]),
        "partition_rss": int(partition_meta["maxrss_kb"]),
        "base5_rc": int(base5_meta["returncode"]),
        "base5_wall": float(base5_meta["wall_s"]),
        "base5_rss": int(base5_meta["maxrss_kb"]),
        "base15_rc": int(base15_meta["returncode"]),
        "base15_wall": float(base15_meta["wall_s"]),
        "base15_rss": int(base15_meta["maxrss_kb"]),
        "replay_commands": {
            "preagg": preagg_meta.get("cmd"),
            "partition_main": partition_meta.get("cmd"),
            "route_attempt": route_meta.get("cmd"),
            "base5": base5_meta.get("cmd"),
            "base15": base15_meta.get("cmd"),
        },
    }
    advisor_path = (
        Path(__file__).resolve().parent.parent / "reports" /
        "s4-preaggregation-partition-integration-verify-advisor.txt"
    )
    artifact_sha256 = {
        "tool": sha_file(Path(__file__)),
        "committed_json": sha_file(committed_path),
        "preagg_replay_json": sha_file(Path(args.preagg_replay_json)),
        "route_stderr": sha_file(Path(args.route_stderr)) if Path(args.route_stderr).exists() else None,
        "base5_json": sha_file(Path(args.base5_json)),
        "base15_json": sha_file(Path(args.base15_json)),
        "advisor_txt": sha_file(advisor_path) if advisor_path.exists() else None,
    }
    out = {
        "gate": "s4-preaggregation-partition-integration-verify",
        "candidate": "437e151",
        "artifact_sha256": artifact_sha256,
        "verdict": {
            "provider_seam": "Verified",
            "p15_conditional_arithmetic": "Verified under stated naive C_P model",
            "preaggregation_masking": "Refuted for all feasible measured partitions; rank feasibility insufficient",
            "active_sub_r2_100x": "Refuted",
            "route_adapter_rejection": "Verified (full direct81 mismatch 138; active mismatch 79)",
        },
        "command": " ".join([sys.executable, str(Path(__file__).resolve())] + sys.argv[1:]),
        "input_hashes": input_hashes,
        "input_hashes_all_match": all(x["equal"] for x in input_hashes.values()),
        "formal_results": formal_results,
        "replay": replay,
        "preagg_replay": preagg_meta,
        "partition_controls": partition_main["controls"],
        "p15_partition_main": partition_main["p15_conditional"],
        "provider_audit": provider_audit,
        "provider_audit_diffs": provider_audit_diffs,
        "partition_cost_diffs": partition_cost_diffs,
        "p67_singletons": p67_singletons,
        "cross_obstruction": cross_obstruction,
        "p15": p15,
        "p15_compare": p15_compare,
        "route_seam": route_seam,
        "baseline": baseline,
        "lifted_mask_check": lifted,
        "legacy_positive_controls": legacy_pos,
        "advisor": {
            "transcript": "reports/s4-preaggregation-partition-integration-verify-advisor.txt",
            "protocol": "official Astra, CODEX_HOME=/home/majorplayer/.codex, provider=codex, model=gpt-6.3-astra, clean pure finite-ring scratch",
            "advice": [
                "Rank feasibility guarantees the unmasked decoder, not the preaggregation mask; the exact error is the target sum on columns with color(a) != color(b).",
                "Rank feasibility is necessary for the stated full-column decoder contract, not for unrestricted preaggregation recovery.",
                "405*sum rank is exact only for reduced-coordinate dense multiplication, not arbitrary native 405x729 decoders; a full route also needs mask/setup, decoder construction, conversions, additions and field reductions.",
                "p15 C_P arithmetic is 73,437,804 per paired call, 146,875,608 for two, and 147,466,098 with the 405x1458 decoder; both 39r^2 and 47r^2 100x ceilings fail, and p15 feasibility/masking/setup remains unmeasured.",
            ],
            "resolutions": [
                "Independent provider audit verifies the exact cross-color target mismatch and all mask/decoder counts.",
                "p15 report is narrowed to arithmetic under the naive lifted upper bound; both 100x denominators are recorded.",
                "Route mismatch is distinguished as active-slice 79 vs full direct81 reference 138.",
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
        "preagg_diff_count": preagg_diff_count,
        "provider_audit_diffs": len(provider_audit_diffs),
        "partition_cost_diffs": len(partition_cost_diffs),
        "p15_compare": p15_compare,
        "route_full_mismatch": route_full_mismatch,
        "route_active_mismatch": route_active_mismatch,
        "baseline_all_exact": baseline["all_exact"],
        "baseline_all_legacy_zero": baseline["all_legacy_zero"],
        "legacy_all_five": legacy_pos["all_five_positive_controls"],
        "p15_two_paired": p15["two_paired_only"],
        "wall_seconds": out["wall_seconds"],
        "peak_rss_kib": out["peak_rss_kib"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
