#!/usr/bin/env python3
"""Producer seam for Wren's exact cyclic-translation convolution identity.

Wraps the translation-rank/cyclic-convolution construction in
`s4_cyclic_translation_rank.py` behind the component-sum provider interface
used by 684e1dd/principal production seam.  It returns original-factor-order
S81[81] and Sd[4][81] over Fp plus exact mode/convolution/output counters.
No reference computation is used.
"""
from __future__ import annotations

import time
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"), str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"), str(ROOT / "src"),
]

import check_formal as cf
import s3_scalable_b as sb
import s4_cyclic_translation_rank as cyc
import s4_delta_optimized_circuit as opt


def _public_info(p, A, B, P, Q, r):
    ex = sb.extract_B(p, A, P, Q, r)
    perm, coeffs, t_norm, n = opt.normalize_directions(ex["vmod"], ex["wmod"], r)
    C, dC = cf.frames(p, A, B, P, r)
    tabs = opt.scaled_tables(C, dC, perm, coeffs, r, p)
    return {
        "p": p, "r": r, "n": n, "t_norm": int(t_norm),
        "perm": tuple(perm), "coeffs": tuple(coeffs), "tabs": tabs,
    }


def cyclic_translation_component_provider(p, A, B, P, Q, r):
    """Exact 405 component sums via the d-mode cyclic-convolution identity."""
    t0 = time.perf_counter()
    info = _public_info(p, A, B, P, Q, r)
    p = int(info["p"]); r = int(info["r"]); n = int(info["n"]); t = int(info["t_norm"])
    tabs = info["tabs"]
    ranks = cyc.translation_rank_all_slots(tabs, p, r)
    ranks["r"] = r
    specs = cyc.build_405_specs(info["perm"])
    groups = cyc.group_405_specs(specs)
    out_v = np.zeros((3, 3, 3, 3), dtype=np.int64)
    out_d = np.zeros((4, 3, 3, 3, 3), dtype=np.int64)
    for triple, items in sorted(groups.items()):
        c3_list = [c3 for c3, _ in items]
        meta = ranks["slots"][0]["components"][triple[0]]
        vals = cyc.cyclic_convolution_group(tabs, triple, c3_list, meta, p, r, t, n)
        for (c3, spec), val in zip(items, vals):
            if spec["kind"] == "val":
                out_v[spec["orig_coords"]] = int(val) % p
            else:
                out_d[spec["deriv_factor"]][spec["orig_coords"]] = int(val) % p
    counts = cyc._mode_and_mul_counts(specs, groups, ranks)
    # Output accumulation is one r-term sum plus one accumulator add per
    # (mode, c3) pair.  Keep this separate from the multiplication count.
    conv_muls = 0
    out_contract_muls = 0
    accum_adds = 0
    for triple, items in groups.items():
        meta = ranks["slots"][0]["components"][triple[0]]
        d = int(meta["d"])
        g = int(meta["gcd_degree"])
        k = len(items)
        conv_muls += d * r * (1 if g == 0 else 2)
        out_contract_muls += d * r * 2 * k
        accum_adds += d * k * r
    if conv_muls + out_contract_muls != int(counts["literal_fp_muls"]):
        raise AssertionError("cyclic-translation stage split does not match literal count")
    counts = {
        **counts,
        "factor_setup_fp_mul_ops": 0,
        "convolution_fp_mul_ops": int(conv_muls),
        "output_contraction_fp_mul_ops": int(out_contract_muls),
        "output_accumulation_fp_mul_ops": 0,
        "total_fp_mul_ops": int(conv_muls + out_contract_muls),
        "output_accumulation_fp_adds": int(accum_adds),
        "setup_gcd_tables": 24,
        "setup_table_entries": int(24 * r),
        "setup_fp_mul_ops": 0,
        "setup_note": "rank_of_table uses exact FLINT polynomial gcd over Fp; table construction uses indexing/scaling, no hidden Fp matrix contraction",
    }
    return {
        "name": "cyclic_translation_convolution",
        "field": "Fp",
        "component_sums": (
            np.array(out_v, dtype=np.int64).reshape(81) % p,
            np.array(out_d, dtype=np.int64).reshape(4, 81) % p,
        ),
        "counts": counts,
        "fp_mul_ops": int(counts["literal_fp_muls"]),
        "fp_add_ops": int(accum_adds),
        "fp_mul_ops_over_r2": float(counts["literal_fp_muls"] / (r * r)),
        "cyclic_translation": {
            "rank": {
                "source": "s4_cyclic_translation_rank.py",
                "dense_rank": bool(ranks["dense_rank"]),
                "min_d": int(ranks["min_d"]),
                "max_d": int(ranks["max_d"]),
                "gcd_degrees_all_24": ranks["gcd_degrees_all_24"],
                "all_remainder_checks": bool(ranks["all_remainder_checks"]),
            },
            "groups": len(groups),
            "mode_visits": int(counts["mode_visits"]),
            "literal_fp_muls": int(counts["literal_fp_muls"]),
            "nominal_length_r_work": int(counts["mode_visits"] * r),
        },
        "hash": {"mode": "cyclic_translation_d_modes"},
        "perm": [int(x) for x in info["perm"]],
        "coeffs": [int(x) for x in info["coeffs"]],
        "t_norm": t,
        "n": n,
        "wall_seconds": time.perf_counter() - t0,
    }
