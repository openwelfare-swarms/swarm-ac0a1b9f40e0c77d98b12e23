#!/usr/bin/env python3
"""Address-modulated two-pair readout seam and exact cost controls.

The advisor's target is
    T(x,y,z,w) = A P(x,y,z,w) + B P(d⊙x,y,z,w)
with shared A,B and address weights d_i.  This module provides the reusable
decoder seam, explicit cost accounting, and synthetic constant-d/weight-swap
and first-failure controls.  Actual-frame P_i/T_i slices are supplied by the
paired-readout owner; nothing here claims that theorem without those slices.
"""
from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Any, Callable

import numpy as np


@dataclass
class AddressModulatedReadout:
    """Two-pair readout seam: A*P(x)+B*P(d*x)."""
    paired_call: Callable[[Any], np.ndarray]
    A: np.ndarray
    B: np.ndarray
    d: np.ndarray
    c_p_mul_ops: int
    p_width: int
    out_width: int
    modulus: int

    def apply(self, x) -> tuple[np.ndarray, dict]:
        x = np.asarray(x)
        dx = (np.asarray(self.d) * x) % self.modulus
        t0 = time.perf_counter()
        p1 = np.asarray(self.paired_call(x))
        p2 = np.asarray(self.paired_call(dx))
        t_pair = time.perf_counter() - t0
        y = (np.asarray(self.A) @ p1 + np.asarray(self.B) @ p2) % self.modulus
        return y, {
            "paired_calls": 2,
            "paired_mul_ops": int(2 * self.c_p_mul_ops),
            "address_ops": int(len(np.asarray(x))),
            "decoder_mul_ops": int(2 * self.out_width * self.p_width),
            "total_mul_ops": int(2 * self.c_p_mul_ops + len(np.asarray(x))
                                 + 2 * self.out_width * self.p_width),
            "paired_wall_seconds": float(t_pair),
        }


def two_pair_counts(c_p_mul_ops: int, r: int, m: int, setup_mul_ops: int = 0) -> dict:
    """Exact advisor seam count for one two-pair readout (dense A,B maps)."""
    cp = int(c_p_mul_ops); r = int(r); m = int(m)
    return {
        "C_P_fp_mul_ops": cp,
        "paired_two_call_fp_mul_ops": int(2 * cp),
        "address_r_ops": r,
        "decoder_810m_fp_mul_ops": int(810 * m),
        "decoder_dot_adds_808m": int(808 * m),
        "decoder_final_adds_m": int(m),
        "setup_fp_mul_ops": int(setup_mul_ops),
        "total_fp_mul_ops": int(2 * cp + r + 810 * m + setup_mul_ops),
        "total_fp_adds": int(808 * m + m),
    }


def synthetic_controls(p: int = 101, m: int = 7, out_width: int = 5, n_cols: int = 4) -> dict:
    """Exact shared A,B,d theorem and first-failure controls."""
    rng = np.random.default_rng(20261222)
    A = rng.integers(0, p, size=(out_width, m), dtype=np.int64)
    B = rng.integers(0, p, size=(out_width, m), dtype=np.int64)
    d = rng.integers(2, p, size=n_cols, dtype=np.int64)
    Ps = [rng.integers(0, p, size=(m, nums), dtype=np.int64) for nums in (5, 6, 7, 8)]
    # Shared-factor identity by construction: T_i=(A+d_i B)P_i.
    Ts = [(A + int(d[i]) * B) % p @ Ps[i] % p for i in range(n_cols)]
    exact = all(
        np.array_equal(Ts[i], ((A + int(d[i]) * B) @ Ps[i]) % p)
        for i in range(n_cols)
    )
    # Constant-d control: all slices collapse to A+cB.
    c = 3
    constant_exact = all(
        np.array_equal(
            (A + c * B) % p @ Ps[i] % p,
            ((A @ Ps[i]) + c * (B @ Ps[i])) % p,
        )
        for i in range(n_cols)
    )
    # Weight-swap residual: use two columns with unequal d and a nonzero B P_i v.
    swap = None
    for i in range(n_cols):
        for j in range(n_cols):
            if int(d[i]) != int(d[j]):
                v = rng.integers(0, p, size=Ps[i].shape[1], dtype=np.int64)
                bpv = B @ (Ps[i] @ v % p) % p
                if np.any(bpv % p):
                    swap = {
                        "i": i, "j": j,
                        "predicted_residual": [int(x) for x in
                                               ((int(d[j]) - int(d[i])) * bpv) % p],
                        "nonzero": bool(np.any(bpv % p)),
                        "exact": bool(np.array_equal(
                            ((A + int(d[i]) * B) @ Ps[i] @ v
                             - (A + int(d[j]) * B) @ Ps[i] @ v) % p,
                            ((int(d[i]) - int(d[j])) * bpv) % p,
                        )),
                    }
                    break
        if swap:
            break
    # First-failure witness: P_i v=0 while T_i v != 0.
    P0 = np.array([[1, -1], [0, 0]], dtype=np.int64)
    T0 = np.array([[1, 1]], dtype=np.int64)
    v = np.array([1, 1], dtype=np.int64)
    first_failure = {
        "P_i_v_zero": bool(np.all((P0 @ v) % p == 0)),
        "T_i_v_nonzero": bool(np.any((T0 @ v) % p)),
        "detected": bool(np.all((P0 @ v) % p == 0) and np.any((T0 @ v) % p)),
    }
    return {
        "p": p, "m": m, "out_width": out_width,
        "shared_identity_exact": bool(exact),
        "constant_d_control_exact": bool(constant_exact),
        "weight_swap_control": swap,
        "first_failure_witness": first_failure,
        "all_exact": bool(exact and constant_exact and swap and swap["exact"] and first_failure["detected"]),
    }


def p15_conditional_cost(c_p_mul_ops: int = 73_437_804, m: int = 6561) -> dict:
    """Conditional cost using accepted paired-kernel C_P and m=81*81 pair entries."""
    r = 16693
    r2 = r * r
    c = two_pair_counts(c_p_mul_ops, r, m)
    direct81 = 47 * r2 + 27540
    threshold100 = direct81 / 100.0
    wren_threshold = 108_676_212.51
    return {
        "r": r, "r2": r2, "m": m,
        "C_P_mul_ops": int(c_p_mul_ops),
        "counts": c,
        "ratio_total_to_r2": float(c["total_fp_mul_ops"] / r2),
        "direct81_total_counter_units": int(direct81),
        "direct81_over_two_pair": float(direct81 / c["total_fp_mul_ops"]),
        "threshold_direct81_100x": float(threshold100),
        "two_pair_over_100x_threshold": float(c["total_fp_mul_ops"] / threshold100),
        "meets_direct81_100x": bool(c["total_fp_mul_ops"] < threshold100),
        "wren_direct405_threshold_100x": float(wren_threshold),
        "meets_wren_direct405_100x": bool(c["total_fp_mul_ops"] < wren_threshold),
        "advisor_formula_threshold_H0": float(1.07679 * r2 + 760.3794),
        "note": "conditional: no affine-decoder theorem assumed; setup/H not included; C_P is accepted lifted-kernel count",
    }


def address_modulated_component_provider(p, A, B, P, Q, r, x=(1, 2, 3), d=(1, 2, 3)):
    """Wrap Wren's slice-test provider into the production component seam.

    The returned component sums are Wren's slice-level x-linear sums.  The
    accompanying metadata records whether the slice identity actually holds;
    on p37/p67 it reports factorization_exists=False (kernel obstruction), so
    callers must not treat the slice sums as a dictated production replacement.
    """
    import s4_address_modulated_paired_readout as wren
    rec = wren.address_modulated_component_provider(p, A, B, P, Q, r, x=x, d=d)
    counts = dict(rec.get("counts", {}))
    c_p = int(counts.get("C_P_naive", counts.get("C_P", 0)))
    fp_mul_ops = int(counts.get("two_pair_naive_muls", 2 * c_p + r + 810 * 6561))
    rec = dict(rec)
    rec["field"] = "Fp"
    rec["fp_mul_ops"] = fp_mul_ops
    rec["fp_add_ops"] = 0
    rec["fp_mul_ops_over_r2"] = float(fp_mul_ops / (r * r))
    rec["address_modulated_metadata"] = {
        "slice_ranks": rec.get("slice_ranks"),
        "factorization_exists": rec.get("factorization_exists"),
        "obstruction": rec.get("obstruction"),
        "counts": counts,
    }
    return rec


if __name__ == "__main__":
    import json
    print(json.dumps({"controls": synthetic_controls(), "p15_conditional": p15_conditional_cost()}, indent=2))
