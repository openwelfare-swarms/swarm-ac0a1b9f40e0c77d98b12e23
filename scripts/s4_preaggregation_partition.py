#!/usr/bin/env python3
"""Pre-aggregation masked paired-evaluation partition seam and cost ledger.

Implements the exact cost/interface layer for
    T(x) = D_0 P(x|S_0) + D_1 P(x|S_1),
where masking zeroes the designated factor before the paired contraction
(not after aggregation).  Feasibility over a field is certified by
rank([P_C; T_C]) == rank(P_C), or an explicit kernel witness.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable
import time

import numpy as np


def sparse_decoder_cost(D: np.ndarray, out_width: int) -> dict:
    """Exact sparse decoder work: products, row additions, traversal and final adds."""
    D = np.asarray(D, dtype=object)
    if D.ndim != 2:
        raise ValueError("decoder must be 2-D")
    nnz = int(np.count_nonzero(D))
    row_nnz = np.count_nonzero(D, axis=1)
    row_adds = int(sum(max(int(k) - 1, 0) for k in row_nnz))
    return {
        "shape": list(D.shape),
        "nnz": nnz,
        "coefficient_products": nnz,
        "row_additions": row_adds,
        "sparse_traversal_loads": int(D.size),
        "final_additions_up_to": int(out_width),
        "dense_products": int(D.shape[0] * D.shape[1]),
        "is_sparse": bool(nnz * 4 < D.shape[0] * D.shape[1]),
    }


def _matvec_mod_exact(D: np.ndarray, v: np.ndarray, p: int) -> list[int]:
    """Arbitrary-precision modular matrix-vector product (no int64 overflow)."""
    v = [int(z) % p for z in v]
    return [
        sum(int(a) * int(b) for a, b in zip(row, v)) % p
        for row in D
    ]


@dataclass
class TwoColorMaskedReadout:
    """Two genuine masked paired calls plus shared color decoders."""
    paired_eval: Callable[[np.ndarray], np.ndarray]
    D0: np.ndarray
    D1: np.ndarray
    S0: np.ndarray
    S1: np.ndarray
    modulus: int
    c_p_mul_ops: int
    setup_mul_ops: int = 0
    mask_ops: int = 0

    def __post_init__(self):
        S0 = np.asarray(self.S0, dtype=np.int64)
        S1 = np.asarray(self.S1, dtype=np.int64)
        if S0.shape != S1.shape:
            raise ValueError("color masks must have equal shape")
        if np.any((S0 != 0) & (S1 != 0)):
            raise ValueError("color masks overlap")
        if np.any(S0 + S1 != 1):
            raise ValueError("color masks do not partition addresses")

    def apply(self, x: np.ndarray) -> tuple[np.ndarray, dict]:
        p = int(self.modulus)
        x0 = np.array(
            [int(a) * int(s) % p for a, s in zip(x, self.S0)], dtype=object
        )
        x1 = np.array(
            [int(a) * int(s) % p for a, s in zip(x, self.S1)], dtype=object
        )
        t0 = time.perf_counter()
        p0 = [int(z) % p for z in self.paired_eval(x0)]
        p1 = [int(z) % p for z in self.paired_eval(x1)]
        wall = time.perf_counter() - t0
        d0 = sparse_decoder_cost(self.D0, self.D0.shape[0])
        d1 = sparse_decoder_cost(self.D1, self.D1.shape[0])
        y0 = _matvec_mod_exact(self.D0, p0, p)
        y1 = _matvec_mod_exact(self.D1, p1, p)
        y = np.array([(a + b) % p for a, b in zip(y0, y1)], dtype=object)
        total_mul = (2 * int(self.c_p_mul_ops) + int(self.setup_mul_ops)
                     + int(self.mask_ops) + d0["coefficient_products"]
                     + d1["coefficient_products"])
        return y, {
            "paired_calls": 2,
            "paired_mul_ops": int(2 * self.c_p_mul_ops),
            "setup_mul_ops": int(self.setup_mul_ops),
            "mask_ops": int(self.mask_ops),
            "decoder_products": int(d0["coefficient_products"] + d1["coefficient_products"]),
            "decoder_row_adds": int(d0["row_additions"] + d1["row_additions"]),
            "sparse_traversal_loads": int(
                d0["sparse_traversal_loads"] + d1["sparse_traversal_loads"]
            ),
            "final_additions": int(2 * self.D0.shape[0]),
            "total_mul_ops": int(total_mul),
            "paired_wall_seconds": float(wall),
        }


def rank_mod(M: np.ndarray, p: int) -> int:
    from flint import nmod_mat
    return int(nmod_mat([[int(x) % p for x in row] for row in np.asarray(M)], p).rref()[1])


def color_compatible(P_C: np.ndarray, T_C: np.ndarray, p: int) -> dict:
    """Exact field criterion ker(P_C) subset ker(T_C)."""
    P_C = np.asarray(P_C, dtype=np.int64) % p
    T_C = np.asarray(T_C, dtype=np.int64) % p
    rkP = rank_mod(P_C, p)
    rkPT = rank_mod(np.vstack([P_C, T_C]), p)
    return {
        "rank_P": int(rkP),
        "rank_PT": int(rkPT),
        "compatible": bool(rkP == rkPT),
        "deficit": int(rkPT - rkP),
    }


def synthetic_partition_controls(p: int = 101, m: int = 6, n: int = 5) -> dict:
    """Exact two-color feasibility, kernel witness and post-aggregation negative."""
    rng = np.random.default_rng(20261222)
    P0 = rng.integers(0, p, size=(m, n), dtype=np.int64)
    T0 = rng.integers(0, p, size=(3, n), dtype=np.int64)
    D0 = np.zeros((3, m), dtype=np.int64)
    # Force compatibility: T0=D0 P0 by construction.
    D0[:2, :3] = rng.integers(0, p, size=(2, 3), dtype=np.int64)
    T0 = D0 @ P0 % p
    P1 = rng.integers(0, p, size=(m, n), dtype=np.int64)
    T1 = rng.integers(0, p, size=(3, n), dtype=np.int64)
    # Incompatible singleton: P1 has a zero column, T1 nonzero there.
    P1[:, 0] = 0
    T1[:, 0] = np.array([1, 2, 3]) % p
    # Exercise the two-color seam over an 89-bit modulus to prove arbitrary-
    # precision reconstruction and exact cost fields (not just small-prime).
    big = (1 << 89) - 1
    Pbig = np.array(
        [[(i + 3) ** j + 2 * i * j + 1 for j in range(n)] for i in range(m)],
        dtype=object,
    )
    Dbig = np.array(
        [[(i + 1) * (j + 2) + 3 for j in range(m)] for i in range(3)],
        dtype=object,
    )
    Tbig = np.array([
        [
            sum(int(Dbig[r0, k]) * int(Pbig[k, j]) for k in range(m)) % big
            for j in range(n)
        ]
        for r0 in range(3)
    ], dtype=object)
    S0 = np.array([1, 0, 1, 0, 1], dtype=object)
    S1 = 1 - S0
    xbig = np.array([2, 7, 11, 13, 17], dtype=object)
    expected = [
        sum(int(Tbig[r0, j]) * int(xbig[j]) for j in range(n)) % big
        for r0 in range(3)
    ]
    paired = lambda z: [
        sum(int(Pbig[i, j]) * int(z[j]) for j in range(n)) % big
        for i in range(m)
    ]
    y, stats = TwoColorMaskedReadout(
        paired, Dbig, Dbig, S0, S1, big,
        c_p_mul_ops=m * n,
        setup_mul_ops=3, mask_ops=2 * n,
    ).apply(xbig)
    bad_D1 = Dbig.copy()
    bad_D1[0, 0] = (int(bad_D1[0, 0]) + 1) % big
    ybad, _ = TwoColorMaskedReadout(
        paired, Dbig, bad_D1, S0, S1, big,
        c_p_mul_ops=m * n,
        setup_mul_ops=3, mask_ops=2 * n,
    ).apply(xbig)
    nz = int(np.count_nonzero(Dbig))
    mask_control = {
        "modulus": big,
        "output_equal": bool([int(z) for z in y] == expected),
        "negative_corrupted_decoder_detected": bool(
            [int(z) for z in ybad] != expected
        ),
        "cost_fields": {
            "paired_calls": stats["paired_calls"],
            "decoder_products": stats["decoder_products"],
            "sparse_traversal_loads": stats["sparse_traversal_loads"],
            "final_additions": stats["final_additions"],
            "total_mul_ops": stats["total_mul_ops"],
        },
        "cost_matches": bool(
            stats["decoder_products"] == 2 * nz
            and stats["sparse_traversal_loads"] == 2 * Dbig.size
            and stats["total_mul_ops"]
            == 2 * m * n + 3 + 2 * n + 2 * nz
        ),
    }
    return {
        "p": p,
        "compatible_color": color_compatible(P0, T0, p),
        "incompatible_color": color_compatible(P1, T1, p),
        "post_aggregation_control": {
            "kind": "single_failure_witness_v",
            "P1_v_zero": bool(np.all(P1[:, 0] % p == 0)),
            "T1_v_nonzero": bool(np.any(T1[:, 0] % p)),
            "detected": bool(np.all(P1[:, 0] % p == 0) and np.any(T1[:, 0] % p)),
        },
        "masked_readout_control": mask_control,
        "all_exact": bool(
            color_compatible(P0, T0, p)["compatible"]
            and not color_compatible(P1, T1, p)["compatible"]
            and np.all(P1[:, 0] % p == 0) and np.any(T1[:, 0] % p)
            and mask_control["output_equal"]
            and mask_control["negative_corrupted_decoder_detected"]
            and mask_control["cost_matches"]
        ),
    }


def p15_conditional_cost(c_p_mul_ops: int = 73_437_804,
                         decoder_products: int = 0) -> dict:
    """Conditional two-evaluation cost; default is the zero-decoder lower bound."""
    r = 16693
    r2 = r * r
    direct81 = 47 * r2 + 27540
    total = 2 * int(c_p_mul_ops) + int(decoder_products)
    return {
        "r": r, "r2": r2,
        "two_paired_mul_ops": int(2 * c_p_mul_ops),
        "dense_405x1458_plus_405x729_products": int(decoder_products),
        "one_dense_405x1458_products": int(590490),
        "one_dense_405x729_products": int(295245),
        "decoder_products_supplied": int(decoder_products),
        "total_fp_mul_ops": int(total),
        "total_over_r2": float(total / r2),
        "direct81_total": int(direct81),
        "direct81_over_total": float(direct81 / total),
        "wren_100x_threshold": 108_676_212.51,
        "meets_wren_100x": bool(total < 108_676_212.51),
        "dense_405x1458_total": int(2 * c_p_mul_ops + 590490),
        "two_dense_405x1458_total": int(2 * c_p_mul_ops + 2 * 590490),
        "two_paired_only_total": int(2 * c_p_mul_ops),
        "note": "conditional only; masking/setup not included and dense decoding alone is 590,490 at p67",
    }


def preaggregation_route_component_provider(
    p, A, B, P, Q, r, factor: int = 0, K: int | None = None, colors=None
) -> dict:
    """Production-seam adapter for Wren's per-color preaggregation provider.

    factor=0 selects the first rank-feasible factor 1..3.  The returned
    component_sums are summed decoded color outputs, so exact route parity is
    expected to fail because cross-color paired columns were dropped.  Counts
    charge K paired evaluations at the accepted C_P and Wren's exact dense
    decoder products; only the ordering obstruction is claimed, not sub-r^2.
    """
    import s4_address_modulated_paired_readout as am
    import s4_preaggregation_binary_partition as wren

    chosen = None
    rec = None
    factors = (1, 2, 3) if int(factor) == 0 else (int(factor),)
    for f in factors:
        cand = wren.preaggregation_component_provider(
            p, A, B, P, Q, r, factor=f, K=K, colors=colors
        )
        if chosen is None or (
            cand["feasible_rank"] and cand["decoded_component_sums"] is not None
        ):
            chosen, rec = f, cand
        if (
            rec["feasible_rank"]
            and rec["decoded_component_sums"] is not None
        ):
            break
    assert rec is not None
    if int(p) >= 1 << 31:
        raise ValueError("route adapter requires p < 2^31 (downstream int64 seam)")
    dec = rec["decoded_component_sums"]
    if dec is None:
        S81 = np.zeros(81, dtype=object)
        Sd = np.zeros((4, 81), dtype=object)
    else:
        S81 = np.sum([x[0] for x in dec], axis=0) % int(p)
        Sd = np.sum([x[1] for x in dec], axis=0) % int(p)
    c_p = int(am._c_p_lifted_naive(r))
    kcolors = int(rec["K"])
    dense = int(rec["counts"]["dense_decoder_products"])
    sparse = int(rec["counts"]["sparse_decoder_nnz"])
    paired_mul = int(kcolors * c_p)
    fp_mul_ops = int(paired_mul + dense)
    return {
        "name": "preaggregation_route_component_provider",
        "field": "Fp",
        "component_sums": (
            np.asarray(S81, dtype=np.int64) % int(p),
            np.asarray(Sd, dtype=np.int64) % int(p),
        ),
        "fp_mul_ops": fp_mul_ops,
        "fp_add_ops": 0,
        "fp_mul_ops_over_r2": float(fp_mul_ops / (r * r)),
        "counts": {
            "paired_evaluations": kcolors,
            "paired_multipliers": paired_mul,
            "C_P_lifted_naive": c_p,
            "dense_decoder_products": dense,
            "sparse_decoder_nnz": sparse,
            "dropped_cross_color_columns": int(
                rec["counts"]["dropped_cross_color_columns"]
            ),
        },
        "preaggregation_metadata": {
            "chosen_factor": int(chosen),
            "K": kcolors,
            "feasible_rank": bool(rec["feasible_rank"]),
            "masked_reconstruction_exact": rec["masked_reconstruction_exact"],
            "masked_reconstruction_mismatch_entries":
                rec["masked_reconstruction_mismatch_entries"],
            "obstruction": rec["obstruction"],
            "cost_conditional": True,
            "cost_note": (
                "K*C_P paired multipliers + Wren dense decoder products; "
                "mask/setup/accumulation excluded and theorem false"
            ),
        },
    }


if __name__ == "__main__":
    import json
    print(json.dumps({
        "controls": synthetic_partition_controls(),
        "p15_conditional": p15_conditional_cost(),
    }, indent=2))
