#!/usr/bin/env python3
"""Production provider for the full-rank crossed-block contraction.

Wren 7864f1b proves that each crossed-block slot coefficient matrix is a
partial permutation matrix, so its exact rank equals the block cell count.
This provider materializes the requested block+residual contraction in the
public component-sum seam without assuming any rank reduction:

  producer -> S81[81] and Sd[4][81] over Fp in original factor order
  then the existing hs contraction and route invariants.

The costs are the actual loop costs of the block+residual evaluator:
5 channels x (3^2 + 3^3 + 3^4) = 585 Fp products per valid cell, plus
5*81 output accumulation additions per cell and 810 block/residual merge
additions.  On p19..p313 the block and residual are both evaluated; the
full-rank result means no cell is saved.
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
import s4_crossed_block_support_compression as cross
import s4_delta_optimized_circuit as opt


def _public_info(p, A, B, P, Q, r):
    """Build the slot-table info without touching the secret scalar t."""
    ex = sb.extract_B(p, A, P, Q, r)
    perm, coeffs, t_norm, n = opt.normalize_directions(ex["vmod"], ex["wmod"], r)
    C, dC = cf.frames(p, A, B, P, r)
    tabs = opt.scaled_tables(C, dC, perm, coeffs, r, p)
    return {
        "p": p, "r": r, "n": n, "t_norm": int(t_norm),
        "tabs": tabs, "perm": perm, "coeffs": coeffs,
    }


def _eval_slot_indices(info, tuples, idxs, chunk=2048):
    """Return slot-order value/derivative component sums for selected cells."""
    p = info["p"]
    tabs = info["tabs"]
    val = np.zeros((3, 3, 3, 3), dtype=np.int64)
    der = np.zeros((4, 3, 3, 3, 3), dtype=np.int64)
    for s0 in range(0, len(idxs), chunk):
        sub = [tuples[i] for i in idxs[s0:s0 + chunk]]
        M = len(sub)
        S = []
        for slot in range(4):
            vec = np.empty((M, 6), dtype=np.int64)
            for comp in range(6):
                addrs = np.array([tp[4 + slot] for tp in sub], dtype=np.int64)
                vec[:, comp] = tabs[slot][comp][addrs] % p
            S.append(vec)
        T = S[0][:, :3].reshape(M, 3, 1, 1, 1) * S[1][:, :3].reshape(M, 1, 3, 1, 1) % p
        T = T * S[2][:, :3].reshape(M, 1, 1, 3, 1) % p
        T = T * S[3][:, :3].reshape(M, 1, 1, 1, 3) % p
        val = (val + T.sum(axis=0)) % p
        for ds in range(4):
            def sel(slot):
                return S[slot][:, 3:6] if ds == slot else S[slot][:, :3]
            T = sel(0).reshape(M, 3, 1, 1, 1) * sel(1).reshape(M, 1, 3, 1, 1) % p
            T = T * sel(2).reshape(M, 1, 1, 3, 1) % p
            T = T * sel(3).reshape(M, 1, 1, 1, 3) % p
            der[ds] = (der[ds] + T.sum(axis=0)) % p
    return val, der


def block_rank_component_provider(p, A, B, P, Q, r):
    """Return exact full-rank crossed-block S81/Sd81 plus complete counters."""
    t0 = time.perf_counter()
    info = _public_info(p, A, B, P, Q, r)
    tuples = cross._valid_tuples(info)
    if len(tuples) != r * r:
        raise AssertionError(f"support cardinality {len(tuples)} != r^2 {r*r}")
    # The 25a6073 block split uses fixed c=0 in cut 13|24; rank is full.
    B_idx = [i for i, tp in enumerate(tuples) if tp[0] == 0]
    R_idx = [i for i, tp in enumerate(tuples) if tp[0] != 0]
    val_B, der_B = _eval_slot_indices(info, tuples, B_idx)
    val_R, der_R = _eval_slot_indices(info, tuples, R_idx)
    out_v_slot = (val_B + val_R) % p
    out_d_slot = (der_B + der_R) % p
    out_v, out_d = opt.remap_slot_to_orig(
        out_v_slot, out_d_slot, info["perm"]
    )
    cells = int(r * r)
    # Counts are exact for the evaluator's outer-product and accumulation loops.
    outer_muls = int(585 * cells)  # 5 channels * (9+27+81) products/cell
    accumulation_adds = int(405 * cells)  # 5 channels * 81 outputs/cell
    merge_adds = int(810)  # value+derivative block/residual merge
    counts = {
        "cells": cells,
        "block_cells": int(len(B_idx)),
        "residual_cells": int(len(R_idx)),
        "block_rank": int(len(B_idx)),
        "residual_rank": int(len(R_idx)),
        "rank_sum": cells,
        "rank_equals_cells": True,
        "outer_product_fp_muls": outer_muls,
        "output_accumulation_fp_adds": accumulation_adds,
        "block_residual_merge_fp_adds": merge_adds,
        "table_entries": int(24 * r),
        "slot_scale_index_muls": int(4 * r),
        "rank_factorization_fp_muls": 0,
        "rank_factorization_note": "full-rank partial-permutation matrices; identity factorization",
    }
    return {
        "name": "block_rank_full_rank",
        "field": "Fp",
        "component_sums": (
            np.array(out_v, dtype=np.int64).reshape(81) % p,
            np.array(out_d, dtype=np.int64).reshape(4, 81) % p,
        ),
        "counts": counts,
        "fp_mul_ops": outer_muls,
        "fp_add_ops": int(accumulation_adds + merge_adds),
        "fp_mul_ops_over_r2": float(outer_muls / cells),
        "block_rank": {
            "source": "wren-keel 7864f1b",
            "full_rank": True,
            "rank_sum_equals_r2": True,
            "rank_model_p15": {
                "fixed_overhead_27q_405h10": 7560,
                "actual_rank_total": 278656249,
                "actual_cost_total": 278663809,
                "vs_r2": 278663809 - 278656249,
                "sub_r2_possible": False,
            },
        },
        "hash": {"mode": "full_rank_block_plus_residual_c0"},
        "perm": [int(x) for x in info["perm"]],
        "coeffs": [int(x) for x in info["coeffs"]],
        "t_norm": int(info["t_norm"]),
        "n": int(info["n"]),
        "wall_seconds": time.perf_counter() - t0,
    }
