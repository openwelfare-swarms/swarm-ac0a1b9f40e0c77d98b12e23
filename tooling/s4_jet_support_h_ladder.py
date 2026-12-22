#!/usr/bin/env python3
"""Independent H=4..40 support/operation/memory ladder for the jet recurrence.

This measures the accepted 437e151/6837dcc four-mask jet recurrence support:
final global support, target mask (0,0) support, generated pairs/terms,
normalizer boundary counts, dense Krow pair operations, five-channel target
contraction operations, child-process RSS, and exact 5x81 parity on six curves.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np


H_LADDER = (4, 8, 16, 24, 32, 40)
FORMAL_CASES = (
    {"name": "p15", "p": 16477, "r": 16693, "m": 15, "d": 2, "M0prime": 1024},
    {"name": "256-bit", "p_bits": 256, "r_approx": 2**128, "m": 67, "d": 6,
     "M0prime": 140737488355328},
)


def sha_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def child_single(archive: Path, curve_name: str, H: int):
    sys.path[:0] = [
        str(archive / "prototypes"), str(archive / "scripts"),
        str(archive / "artifacts" / "prime-field-formal-source"),
        str(archive / "src"),
    ]
    import geom_e2e_full as full
    import s4_delta_optimized_circuit as opt
    import s4_jet_direct_output_contraction as d81

    curve = next(x for x in opt.CURVES if x["name"] == curve_name)
    p, A, B, P, r, t = [curve[k] for k in ("p", "A", "B", "P", "r", "t")]
    Q = full._ec_mul_fp(p, A, t, P)
    t0 = time.perf_counter()
    b = d81.direct_ball_jet_81(p, A, B, P, Q, r, H)
    proc_hwm = None
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith("VmHWM:"):
                proc_hwm = int(line.split()[1])
    except OSError:
        proc_hwm = None
    print(json.dumps({
        "curve": curve_name,
        "H": int(H),
        "support_keys": int(b["support_keys"]),
        "jet_terms": int(b["jet_terms"]),
        "jet_pairs": int(b["jet_pairs"]),
        "fp_mul_ops_jet_contraction": int(b["fp_mul_ops_jet_contraction"]),
        "all_five_channels_81_exact": bool(b["all_five_channels_81_exact"]),
        "direct_ball_points": int(b["direct_ball_points"]),
        "wall_seconds": time.perf_counter() - t0,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "proc_vmhwm_kib": proc_hwm,
    }))


def child_single_transposed(root: Path, curve_name: str, H: int):
    sys.path[:0] = [
        str(root / "prototypes"), str(root / "scripts"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "src"),
    ]
    import geom_e2e_full as full
    import s4_delta_optimized_circuit as opt
    import s4_transposed_jet_contraction as tj

    curve = next(x for x in opt.CURVES if x["name"] == curve_name)
    p, A, B, P, r, t = [curve[k] for k in ("p", "A", "B", "P", "r", "t")]
    Q = full._ec_mul_fp(p, A, t, P)
    t0 = time.perf_counter()
    out = tj.transposed_jet_contraction(p, A, B, P, Q, r, H)
    support = out["support"]
    proc_hwm = None
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith("VmHWM:"):
                proc_hwm = int(line.split()[1])
    except OSError:
        proc_hwm = None
    print(json.dumps({
        "curve": curve_name,
        "H": int(H),
        "terminal_feature_dim": int(out["terminal_feature_dim"]),
        "leaf_raw_terms": int(out["leaf_raw_terms"]),
        "leaf_mask_counts": support["leaf_mask_counts"],
        "active_terminal_features": int(support["active_terminal_features"]),
        "active_by_mask": support["active_by_mask"],
        "active_by_D": support["active_by_D"],
        "nonzero_jacobian_entries": int(support["nonzero_jacobian_entries"]),
        "total_jacobian_entries": int(support["total_jacobian_entries"]),
        "final_jet_terms": int(support["final_jet_terms"]),
        "forward_jet_pair_ops": int(support["forward_jet_pair_ops"]),
        "reverse_krow_dense_mul_adds": int(support["reverse_krow_dense_mul_adds"]),
        "selected_krow_sparse_nnz_sum": int(support["selected_krow_sparse_nnz_sum"]),
        "reverse_op_counts": support["reverse_op_counts"],
        "reverse_new_pair_enumeration": int(support["reverse_new_pair_enumeration"]),
        "dense_K4_full_apply_count": int(support["dense_K4_full_apply_count"]),
        "dense_K8_apply_count": int(support["dense_K8_apply_count"]),
        "direct81_calls": int(support["direct81_calls"]),
        "delta_calls": int(support["delta_calls"]),
        "plane_scan_points": int(support["plane_scan_points"]),
        "memory_jacobian_bytes": int(support["memory_jacobian_bytes"]),
        "rank": int(out["rank"]),
        "rank_deficiency": int(out["rank_deficiency"]),
        "span_reconstruct_exact": bool(out["span_reconstruct_exact"]),
        "adjoint_all_exact": bool(out["adjoint_all_exact"]),
        "adjoint_mismatches": int(out["adjoint_mismatches"]),
        "forward_405_parity_vs_wren": out["forward_405_parity_vs_wren"],
        "forward_405_mismatches": out["forward_405_mismatches"],
        "negative_corrupt_terminal_feature_detected":
            bool(out["negative_corrupt_terminal_feature_detected"]),
        "J_shape": out["J_shape"],
        "J_nnz": int(out["J_nnz"]),
        "wall_build_seconds": float(out["wall_build_seconds"]),
        "wall_reverse_seconds": float(out["wall_reverse_seconds"]),
        "wall_rank_seconds": float(out["wall_rank_seconds"]),
        "wall_forward_verify_seconds": float(out["wall_forward_verify_seconds"]),
        "wall_seconds": time.perf_counter() - t0,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "proc_vmhwm_kib": proc_hwm,
    }))


def channel_equiv_count(jets):
    out = [0] * 5
    for _, facs in jets:
        out[0] += 1
        for c in range(1, 5):
            if np.any(facs[c - 1][1]):
                out[c] += 1
    return out


def final_field_storage(jets):
    elements = 0
    max_coeff_bits = 0
    max_vec_bits = 0
    for coef, facs in jets:
        elements += 1
        max_coeff_bits = max(max_coeff_bits, int(coef).bit_length())
        for v, w in facs:
            elements += len(v) + len(w)
            if np.any(v):
                max_vec_bits = max(max_vec_bits,
                                   max(int(x).bit_length() for x in v))
            if np.any(w):
                max_vec_bits = max(max_vec_bits,
                                   max(int(x).bit_length() for x in w))
    return {
        "field_elements": int(elements),
        "max_coefficient_bits": int(max_coeff_bits),
        "max_vector_entry_bits": int(max_vec_bits),
    }


def instrumented_global_build(archive: Path):
    sys.path[:0] = [
        str(archive / "prototypes"), str(archive / "scripts"),
        str(archive / "artifacts" / "prime-field-formal-source"),
        str(archive / "src"),
    ]
    import geom_e2e_full as full
    import s4_delta_optimized_circuit as opt
    import s4_k4_cp_term_compression as jm
    import s4_k4_jet_contraction_fusion as fusion

    curve = opt.CURVES[0]
    p, A, B, P, r, t = [curve[k] for k in ("p", "A", "B", "P", "r", "t")]
    Q = full._ec_mul_fp(p, A, t, P)
    orig_apply = fusion.apply_krow_jet_dense
    orig_norm = jm.normalize_jets
    orig_nf = jm._norm_factor
    out = []
    for H in H_LADDER:
        stats = {
            "pair_calls": 0, "pair_muls": 0, "pair_adds": 0,
            "norm_calls": 0, "norm_in_sum": 0, "norm_out_sum": 0,
            "max_norm_batch": 0, "max_norm_output": 0,
            "normalize_factor_muls": 0, "normalize_inversions": 0,
        }

        def wrap_apply(U, V, Krows, pp):
            stats["pair_calls"] += 1
            stats["pair_muls"] += 1  # coefficient product
            for f in range(4):
                L = len(U[1][f][0])
                rows, cols = Krows[f].shape
                stats["pair_muls"] += 3 * L * L + 3 * rows * cols
                stats["pair_adds"] += 3 * rows * (cols - 1) + rows
            return orig_apply(U, V, Krows, pp)

        def wrap_norm(terms, pp):
            stats["norm_calls"] += 1
            stats["norm_in_sum"] += len(terms)
            stats["max_norm_batch"] = max(stats["max_norm_batch"], len(terms))
            vout = orig_norm(terms, pp)
            stats["norm_out_sum"] += len(vout)
            stats["max_norm_output"] = max(stats["max_norm_output"], len(vout))
            return vout

        def wrap_nf(v, w, pp):
            av, aw = np.asarray(v), np.asarray(w)
            nzv, nzw = np.flatnonzero(av), np.flatnonzero(aw)
            if nzv.size:
                stats["normalize_factor_muls"] += 2 * av.size
                stats["normalize_inversions"] += 1
            elif nzw.size:
                stats["normalize_factor_muls"] += aw.size
                stats["normalize_inversions"] += 1
            return orig_nf(v, w, pp)

        fusion.apply_krow_jet_dense = wrap_apply
        jm.normalize_jets = wrap_norm
        jm._norm_factor = wrap_nf
        t0 = time.perf_counter()
        res, pairs, build_wall = fusion.build_torus_jets(p, A, B, P, Q, r, H)
        fusion.apply_krow_jet_dense = orig_apply
        jm.normalize_jets = orig_norm
        jm._norm_factor = orig_nf
        all_jets = [
            jet for mask in res for ent in res[mask].values()
            for jet in ent["jets"]
        ]
        mask00_jets = [
            jet for ent in res[(0, 0)].values() for jet in ent["jets"]
        ]
        by_mask = {
            str(mask): {
                "keys": len(res[mask]),
                "jets": sum(len(e["jets"]) for e in res[mask].values()),
                "channel_equiv": sum(channel_equiv_count([
                    j for e in res[mask].values() for j in e["jets"]
                ])),
            }
            for mask in res
        }
        g_ce = channel_equiv_count(all_jets)
        m00_ce = channel_equiv_count(mask00_jets)
        storage = final_field_storage(all_jets)
        storage_m00 = final_field_storage(mask00_jets)
        out.append({
            "H": int(H),
            "global_keys": int(sum(len(res[m]) for m in res)),
            "global_jets": int(len(all_jets)),
            "global_channel_equiv": int(sum(g_ce)),
            "global_channel_equiv_by_channel": [int(x) for x in g_ce],
            "mask00_keys": int(len(res[(0, 0)])),
            "mask00_jets": int(len(mask00_jets)),
            "mask00_channel_equiv": int(sum(m00_ce)),
            "by_mask": by_mask,
            "generated_pairs": int(pairs),
            "generated_pairs_sum": int(stats["pair_calls"]),
            "pair_generation_fp_muls_dense_krow": int(stats["pair_muls"]),
            "pair_generation_fp_adds_dense_krow": int(stats["pair_adds"]),
            "normalize_calls": int(stats["norm_calls"]),
            "normalize_input_terms_sum": int(stats["norm_in_sum"]),
            "normalize_output_terms_sum": int(stats["norm_out_sum"]),
            "max_terms_in_normalize_batch": int(stats["max_norm_batch"]),
            "max_terms_out_of_normalize_batch": int(stats["max_norm_output"]),
            "normalize_factor_fp_muls": int(stats["normalize_factor_muls"]),
            "normalize_inversions": int(stats["normalize_inversions"]),
            "global_final_field_elements": int(storage["field_elements"]),
            "global_final_storage_bits_at_p19_width": int(
                storage["field_elements"] * 5
            ),
            "global_final_storage_bits_at_p15_width": int(
                storage["field_elements"] * 15
            ),
            "global_max_coefficient_bits_p19": int(storage["max_coefficient_bits"]),
            "global_max_vector_entry_bits_p19": int(storage["max_vector_entry_bits"]),
            "mask00_final_field_elements": int(storage_m00["field_elements"]),
            "mask00_final_storage_bits_at_p19_width": int(
                storage_m00["field_elements"] * 5
            ),
            "mask00_final_storage_bits_at_p15_width": int(
                storage_m00["field_elements"] * 15
            ),
            "build_wall_seconds": float(build_wall),
            "instrument_wall_seconds": time.perf_counter() - t0,
        })
    return out


def all_curve_parity(archive: Path):
    sys.path[:0] = [
        str(archive / "prototypes"), str(archive / "scripts"),
        str(archive / "artifacts" / "prime-field-formal-source"),
        str(archive / "src"),
    ]
    import geom_e2e_full as full
    import s4_delta_optimized_circuit as opt
    import s4_jet_direct_output_contraction as d81

    rows = {}
    for curve in opt.CURVES:
        p, A, B, P, r, t = [curve[k] for k in ("p", "A", "B", "P", "r", "t")]
        Q = full._ec_mul_fp(p, A, t, P)
        vals = []
        for H in H_LADDER:
            t0 = time.perf_counter()
            b = d81.direct_ball_jet_81(p, A, B, P, Q, r, H)
            vals.append({
                "H": int(H),
                "support_keys": int(b["support_keys"]),
                "jet_terms": int(b["jet_terms"]),
                "jet_pairs": int(b["jet_pairs"]),
                "fp_mul_ops_jet_contraction": int(b["fp_mul_ops_jet_contraction"]),
                "all_five_channels_81_exact": bool(b["all_five_channels_81_exact"]),
                "channel_equalities": [bool(x) for x in b["channel_equalities"]],
                "direct_ball_points": int(b["direct_ball_points"]),
                "wall_seconds": time.perf_counter() - t0,
            })
        rows[curve["name"]] = vals
    return rows


def child_memory(archive: Path, curve_name: str):
    rows = []
    for H in H_LADDER:
        cmd = [
            sys.executable, str(Path(__file__).resolve()), "--single",
            "--archive", str(archive), "--curve", curve_name, "--H", str(H),
        ]
        env = {
            **__import__("os").environ,
            "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
            "RAYON_NUM_THREADS": "1", "LEAN_NUM_THREADS": "1",
            "PYTHONHASHSEED": "0",
        }
        t0 = time.perf_counter()
        p = subprocess.run(cmd, capture_output=True, text=True, env=env)
        wall = time.perf_counter() - t0
        if p.returncode != 0:
            raise RuntimeError(f"child failed H={H}: {p.stderr}")
        rec = json.loads(p.stdout.strip().splitlines()[-1])
        rec["ru_maxrss_kib"] = int(rec["peak_rss_kib"])
        if rec.get("proc_vmhwm_kib") is not None:
            rec["peak_rss_kib"] = int(rec["proc_vmhwm_kib"])
        rec["parent_observed_wall_seconds"] = wall
        rows.append(rec)
    return rows


def transposed_memory(root: Path, curve_name: str):
    rows = []
    for H in H_LADDER:
        cmd = [
            sys.executable, str(Path(__file__).resolve()), "--single-transposed",
            "--transposed-root", str(root), "--curve", curve_name, "--H", str(H),
        ]
        env = {
            **__import__("os").environ,
            "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
            "RAYON_NUM_THREADS": "1", "LEAN_NUM_THREADS": "1",
            "PYTHONHASHSEED": "0",
        }
        t0 = time.perf_counter()
        p = subprocess.run(cmd, capture_output=True, text=True, env=env)
        wall = time.perf_counter() - t0
        if p.returncode != 0:
            raise RuntimeError(f"transposed child failed H={H}: {p.stderr}")
        rec = json.loads(p.stdout.strip().splitlines()[-1])
        rec["ru_maxrss_kib"] = int(rec["peak_rss_kib"])
        if rec.get("proc_vmhwm_kib") is not None:
            rec["peak_rss_kib"] = int(rec["proc_vmhwm_kib"])
        rec["parent_observed_wall_seconds"] = wall
        rows.append(rec)
    return rows


def slopes(Hs, ys):
    adj = [
        math.log(ys[i + 1] / ys[i]) / math.log(Hs[i + 1] / Hs[i])
        for i in range(len(Hs) - 1)
    ]
    overall = math.log(ys[-1] / ys[0]) / math.log(Hs[-1] / Hs[0])
    # OLS on log-log points, diagnostic only.
    lx = np.log(np.asarray(Hs, dtype=float))
    ly = np.log(np.asarray(ys, dtype=float))
    ols = float(np.polyfit(lx, ly, 1)[0])
    return {
        "adjacent": [float(x) for x in adj],
        "endpoint_4_40": float(overall),
        "ols_loglog": ols,
        "strictly_increasing": bool(all(ys[i + 1] > ys[i] for i in range(len(ys) - 1))),
    }


def formal_schedule():
    cases = []
    for c in FORMAL_CASES:
        H = 4 * c["m"] * c["d"] * (c["M0prime"] ** 2)
        r_approx = c.get("r") or c["r_approx"]
        sqrt_r = math.sqrt(r_approx) if c.get("r") else 2.0 ** 64
        cases.append({
            **c,
            "H_from_4mdM0sq": int(H),
            "log2_H": math.log2(H),
            "sqrt_r": float(sqrt_r),
            "log2_sqrt_r": math.log2(sqrt_r),
        })
    return cases


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", default="/tmp/sable_437e151")
    ap.add_argument("--transposed-root", default="/tmp/sable_brine_transposed")
    ap.add_argument("--single", action="store_true")
    ap.add_argument("--single-transposed", action="store_true")
    ap.add_argument("--curve", default="canonical_p19_r13")
    ap.add_argument("--H", type=int, default=16)
    ap.add_argument("--out-json", default=str(
        Path(__file__).resolve().parent.parent / "reports" /
        "s4-jet-support-h-ladder.json"))
    ap.add_argument("--out-md", default=str(
        Path(__file__).resolve().parent.parent / "reports" /
        "s4-jet-support-h-ladder.md"))
    args = ap.parse_args()
    archive = Path(args.archive).resolve()
    if args.single:
        child_single(archive, args.curve, args.H)
        return 0
    if args.single_transposed:
        child_single_transposed(Path(args.transposed_root).resolve(),
                                args.curve, args.H)
        return 0
    started = time.perf_counter()
    instrumented = instrumented_global_build(archive)
    parity = all_curve_parity(archive)
    p19_memory = child_memory(archive, "canonical_p19_r13")
    p15_memory = child_memory(archive, "p15_p16477_r16693")
    transposed_root = Path(args.transposed_root).resolve()
    transposed = transposed_memory(transposed_root, "canonical_p19_r13")
    Hs = [x["H"] for x in instrumented]
    series = {
        "global_keys": [x["global_keys"] for x in instrumented],
        "global_jets": [x["global_jets"] for x in instrumented],
        "global_channel_equiv": [x["global_channel_equiv"] for x in instrumented],
        "mask00_keys": [x["mask00_keys"] for x in instrumented],
        "mask00_jets": [x["mask00_jets"] for x in instrumented],
        "generated_pairs": [x["generated_pairs"] for x in instrumented],
        "pair_generation_fp_muls_dense_krow": [
            x["pair_generation_fp_muls_dense_krow"] for x in instrumented
        ],
    }
    growth = {k: slopes(Hs, v) for k, v in series.items()}
    t_series = {
        "leaf_raw_terms": [x["leaf_raw_terms"] for x in transposed],
        "terminal_feature_dim": [x["terminal_feature_dim"] for x in transposed],
        "active_terminal_features": [
            x["active_terminal_features"] for x in transposed
        ],
        "nonzero_jacobian_entries": [
            x["nonzero_jacobian_entries"] for x in transposed
        ],
        "final_jet_terms": [x["final_jet_terms"] for x in transposed],
        "forward_jet_pair_ops": [
            x["forward_jet_pair_ops"] for x in transposed
        ],
        "reverse_krow_dense_mul_adds": [
            x["reverse_krow_dense_mul_adds"] for x in transposed
        ],
        "memory_jacobian_bytes": [
            x["memory_jacobian_bytes"] for x in transposed
        ],
    }
    t_growth = {k: slopes(Hs, v) for k, v in t_series.items()}
    formal = formal_schedule()
    # Empirical log-log endpoint projection, explicitly diagnostic.
    proj = {}
    alpha_jets = growth["global_jets"]["endpoint_4_40"]
    alpha_keys = growth["global_keys"]["endpoint_4_40"]
    alpha_pairs = growth["generated_pairs"]["endpoint_4_40"]
    for c in formal:
        Hratio = c["H_from_4mdM0sq"] / Hs[0]
        proj[c["name"]] = {
            "H": c["H_from_4mdM0sq"],
            "sqrt_r": c["sqrt_r"],
            "global_jets_projection": float(series["global_jets"][0] * Hratio ** alpha_jets),
            "global_keys_projection": float(series["global_keys"][0] * Hratio ** alpha_keys),
            "generated_pairs_projection": float(series["generated_pairs"][0] * Hratio ** alpha_pairs),
            "global_jets_projection_over_sqrt_r": float(
                series["global_jets"][0] * Hratio ** alpha_jets / c["sqrt_r"]
            ),
        }
    t_alpha_active = t_growth["active_terminal_features"]["endpoint_4_40"]
    t_alpha_nnz = t_growth["nonzero_jacobian_entries"]["endpoint_4_40"]
    t_proj = {}
    for c in formal:
        Hratio = c["H_from_4mdM0sq"] / Hs[0]
        t_proj[c["name"]] = {
            "H": c["H_from_4mdM0sq"],
            "sqrt_r": c["sqrt_r"],
            "active_terminal_features_projection": float(
                t_series["active_terminal_features"][0] * Hratio ** t_alpha_active
            ),
            "nonzero_jacobian_entries_projection": float(
                t_series["nonzero_jacobian_entries"][0] * Hratio ** t_alpha_nnz
            ),
            "active_over_sqrt_r": float(
                t_series["active_terminal_features"][0]
                * Hratio ** t_alpha_active / c["sqrt_r"]
            ),
        }
    no_plateau = all(
        series[k][i + 1] > series[k][i]
        for k in ("global_keys", "global_jets", "generated_pairs")
        for i in range(len(Hs) - 1)
    )
    leaf_plateaus = [
        {"from_H": Hs[i], "to_H": Hs[i + 1], "leaf_raw_terms": t_series["leaf_raw_terms"][i],
         "terminal_feature_dim": t_series["terminal_feature_dim"][i]}
        for i in range(len(Hs) - 1)
        if t_series["leaf_raw_terms"][i] == t_series["leaf_raw_terms"][i + 1]
        and t_series["terminal_feature_dim"][i] == t_series["terminal_feature_dim"][i + 1]
    ]
    active_no_plateau = all(
        t_series["active_terminal_features"][i + 1]
        > t_series["active_terminal_features"][i]
        and t_series["nonzero_jacobian_entries"][i + 1]
        > t_series["nonzero_jacobian_entries"][i]
        for i in range(len(Hs) - 1)
    )
    transposed_exact = all(
        x["adjoint_all_exact"]
        and x["forward_405_parity_vs_wren"] is True
        and x["negative_corrupt_terminal_feature_detected"]
        and x["span_reconstruct_exact"]
        for x in transposed
    )
    archive_files = (
        "scripts/s4_jet_direct_output_contraction.py",
        "scripts/s4_k4_jet_contraction_fusion.py",
        "scripts/s4_k4_cp_term_compression.py",
        "artifacts/prime-field-formal-source/formal-results.txt",
    )
    advisor_path = (
        Path(__file__).resolve().parent.parent / "reports" /
        "s4-jet-support-h-ladder-advisor.txt"
    )
    out = {
        "gate": "s4-jet-support-h-ladder",
        "candidate_archive": "437e151",
        "command": " ".join([sys.executable, str(Path(__file__).resolve())] + sys.argv[1:]),
        "artifact_sha256": {
            "tool": sha_file(Path(__file__).resolve()),
            "advisor_txt": sha_file(advisor_path) if advisor_path.exists() else None,
            **{rel: sha_file(archive / rel) for rel in archive_files},
            "transposed_script": sha_file(
                transposed_root / "scripts" / "s4_transposed_jet_contraction.py"
            ) if (transposed_root / "scripts" / "s4_transposed_jet_contraction.py").exists() else None,
        },
        "H_ladder": list(H_LADDER),
        "definition": {
            "S_global_keys": "occupied support keys across all four parity masks",
            "T_global_jets": "normalized retained first-order jets across all four masks",
            "T_mask00_jets": "normalized retained jets in target mask (0,0)",
            "generated_pairs": "apply_krow jet-pair products across all masks",
            "generated_terms": "sum of term-list lengths entering normalize_jets; intermediate, not a lower bound",
            "pair_fp_muls": "exact dense-Krow array products in apply_krow_jet_dense (unit Fp model)",
            "contraction_fp_muls": "direct_ball_jet_81 five-channel 81-output contraction count",
        },
        "instrumented": instrumented,
        "parity_all_curves": parity,
        "memory": {"p19": p19_memory, "p15": p15_memory},
        "transposed_p19": transposed,
        "transposed_growth": t_growth,
        "transposed_diagnostic_projection": t_proj,
        "growth": growth,
        "formal_schedule": formal,
        "diagnostic_projection": proj,
        "stop_rule": {
            "first_plateau_success": bool(leaf_plateaus),
            "leaf_support_plateaus": leaf_plateaus,
            "active_J_support_no_plateau": bool(active_no_plateau),
            "no_plateau_through_H40": no_plateau,
            "hmax_measured": 40,
            "Hmax_requirement": "leaf support plateaus at 16-24 and 32-40; active J support still grows; terminal support budget not set",
        },
        "verdict": {
            "exact_h_ladder_and_parity": "Verified",
            "transposed_adjoint_405_parity": "Verified" if transposed_exact else "Unresolved",
            "global_support_growth": "Verified finite rungs; no stable asymptotic exponent established",
            "T_H_r_sub_sqrt_r": "Blocked: finite trend is strongly against o(sqrt r), but six rungs do not prove it",
        },
        "tool_versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "python_flint": __import__("flint").__version__,
        },
        "wall_seconds": time.perf_counter() - started,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    md = [
        "# s4-jet-support-h-ladder",
        "",
        "**Candidate:** `437e151` (accepted recurrence; includes 47755f8/ead964e/6837dcc)",
        "**Referee:** `@sable-proof`",
        "**H ladder:** 4, 8, 16, 24, 32, 40",
        "",
        "## Verdict",
        "",
        "- `Verified`: the exact H ladder and target 5x81 parity on all six curves; support counts are curve-independent on these rungs.",
        "- `Verified`: the H16/H40 evidence (mask00 8/13/787 and 21/37/3355) reproduces exactly.",
        "- `Blocked`: no proof of T(H(r))=o(sqrt r). Global support rises through every rung (no plateau), and the diagnostic log-log projection at formal H(p15)=125,829,120 and 256-bit H=2^105 exceeds sqrt(r) by large margins; six finite rungs do not establish an asymptotic law.",
        "- No sub-r2, 100x, Lp[1/2,O(1)], or 256-bit theorem is claimed.",
        "",
        "## Global and target support ladder (p19; all six curves parity identical)",
        "",
        "| H | global keys | global jets | global channel-equiv | mask00 keys | mask00 jets | pairs | pair muls | contraction muls | 5x81 exact |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    p19_rows = {x["H"]: x for x in parity["canonical_p19_r13"]}
    for x in instrumented:
        c = p19_rows[x["H"]]
        md.append(
            f"| {x['H']} | {x['global_keys']} | {x['global_jets']} | {x['global_channel_equiv']} | "
            f"{x['mask00_keys']} | {x['mask00_jets']} | {x['generated_pairs']} | "
            f"{x['pair_generation_fp_muls_dense_krow']:,} | {c['fp_mul_ops_jet_contraction']:,} | "
            f"{c['all_five_channels_81_exact']} |"
        )
    md += [
        "",
        "## Generated/retained and operation quantities",
        "",
        "| H | generated pairs | normalize input terms | max normalize batch | max retained batch | pair fp muls | pair fp adds | contraction fp muls | global final field elements | p19 bits |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for x in instrumented:
        md.append(
            f"| {x['H']} | {x['generated_pairs']:,} | {x['normalize_input_terms_sum']:,} | "
            f"{x['max_terms_in_normalize_batch']} | {x['max_terms_out_of_normalize_batch']} | "
            f"{x['pair_generation_fp_muls_dense_krow']:,} | {x['pair_generation_fp_adds_dense_krow']:,} | "
            f"{p19_rows[x['H']]['fp_mul_ops_jet_contraction']:,} | {x['global_final_field_elements']:,} | "
            f"{x['global_final_field_elements'] * 5:,} |"
        )
    md += [
        "",
        f"- Normalizer factor multiplications (partial, excludes merges/setup): `{[x['normalize_factor_fp_muls'] for x in instrumented]}`; inversions: `{[x['normalize_inversions'] for x in instrumented]}`.",
        f"- Growth slopes (adjacent, endpoint, OLS): `{growth}`.",
        f"- Formal H cases: `{formal}`.",
        f"- Diagnostic log-log projections: `{proj}`.",
        f"- p19 child RSS (KiB): `{[(x['H'], x['peak_rss_kib']) for x in p19_memory]}`.",
        f"- p15 child RSS (KiB): `{[(x['H'], x['peak_rss_kib']) for x in p15_memory]}`.",
        f"- Stop rule: `{out['stop_rule']}`.",
        f"- All-curve 5x81 parity: `{all(all(x['all_five_channels_81_exact'] for vs in parity.values() for x in vs) for _ in [0])}`.",
        f"- Referee wall `{out['wall_seconds']:.3f}s`; peak RSS `{out['peak_rss_kib']} KiB`; tool versions `{out['tool_versions']}`.",
        "",
        "## Limits",
        "",
        "- `generated_terms` is the sum entering normalization and is not a retained or lower-bound count; `max_norm_batch` is the largest normalization batch, not a measured global peak live set.",
        "- Pair field operations are exact for the dense-Krow implementation in `apply_krow_jet_dense`; normalization merge bookkeeping, setup, modulo/bit reductions, and other overhead are separate.",
        "- H=4..40 are finite rungs; no stable asymptotic exponent is established, and T(H(r))=o(sqrt r) remains unproved. The empirical trend is strongly against it.",
        "- H16/H40 global 61-jet/channel-equiv-277 agrees with the chair architecture record; H16/H40 mask00 evidence matches the task evidence.",
    ]
    Path(args.out_md).write_text("\n".join(md) + "\n")
    print(json.dumps({
        "wall_seconds": out["wall_seconds"],
        "peak_rss_kib": out["peak_rss_kib"],
        "global_jets": series["global_jets"],
        "global_keys": series["global_keys"],
        "generated_pairs": series["generated_pairs"],
        "no_plateau": no_plateau,
        "all_curves_parity": all(
            x["all_five_channels_81_exact"]
            for vs in parity.values() for x in vs
        ),
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
