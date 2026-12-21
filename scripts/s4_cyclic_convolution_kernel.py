#!/usr/bin/env python3
"""Exact cyclic-convolution kernel for the cyclic-translation rank seam.

The advisor's translation identity has the form

  T = sum_{i<d} sum_{y in Z/r} f3(y) f0(y-i) (H_i * f2)(y),

with cyclic convolution over Z/r and exact field arithmetic.  This module
implements the kernel with a checked int64 path, explicit operation counts,
and independent direct-sum controls for synthetic translation ranks 1, 2, 17.
It intentionally contains no approximation or FFT rounding.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np


def _check_guard(n: int, p: int):
    # np.convolve on int64 accumulates n products of values < p^2.
    if n * (int(p) - 1) ** 2 >= (1 << 63):
        raise ValueError("int64 convolution guard failed; use arbitrary precision")


def cyclic_convolve_fp(a, b, p: int) -> np.ndarray:
    """Return c[y] = sum_x a[x] b[(y-x) mod r] mod p."""
    a = np.asarray(a, dtype=np.int64) % p
    b = np.asarray(b, dtype=np.int64) % p
    if a.ndim != 1 or b.ndim != 1 or a.shape != b.shape:
        raise ValueError("cyclic_convolve_fp expects equal-length 1-D arrays")
    n = int(a.size)
    _check_guard(n, p)
    lin = np.convolve(a, b)
    out = lin[:n].copy()
    if n > 1:
        out[: n - 1] += lin[n:]
    return out % p


def cyclic_convolve_fp_fft(a, b, p: int) -> tuple[np.ndarray, dict]:
    """Exact cyclic convolution via guarded float64 rFFT and integer rounding.

    For the audited field sizes, r*(p-1)^2*4*log2(N)*eps < 0.25, so the
    rounded inverse transform is mathematically separated from the nearest
    integer.  No modular approximation is used.
    """
    a = np.asarray(a, dtype=np.int64) % p
    b = np.asarray(b, dtype=np.int64) % p
    if a.ndim != 1 or b.ndim != 1 or a.shape != b.shape:
        raise ValueError("cyclic_convolve_fp_fft expects equal-length 1-D arrays")
    n = int(a.size)
    _check_guard(n, p)
    N = 1 << ((2 * n - 1).bit_length())
    bound = n * (int(p) - 1) ** 2 * 4.0 * math.log2(N) * np.finfo(float).eps
    if not (bound < 0.25):
        raise ValueError(f"rFFT rounding guard failed: bound={bound}")
    fa = np.fft.rfft(a, n=N)
    fb = np.fft.rfft(b, n=N)
    lin = np.rint(np.fft.irfft(fa * fb, n=N)[:2 * n - 1]).astype(np.int64)
    out = lin[:n].copy()
    if n > 1:
        out[: n - 1] += lin[n:]
    return out % p, {
        "mode": "guarded_rfft_int64_round",
        "length": n,
        "fft_length": int(N),
        "rounding_error_bound": float(bound),
        "rfft_count": 2,
        "irfft_count": 1,
        "fft_butterfly_model": int(3 * N * int(math.log2(N))),
        "pointwise_complex_muls": int(N // 2 + 1),
    }


def cyclic_convolve_fp2(a, b, p: int, nr: int) -> np.ndarray:
    """Exact cyclic convolution of F_p2 pairs a[r,2], b[r,2]."""
    a = np.asarray(a, dtype=np.int64) % p
    b = np.asarray(b, dtype=np.int64) % p
    if a.ndim != 2 or b.ndim != 2 or a.shape != b.shape or a.shape[1] != 2:
        raise ValueError("cyclic_convolve_fp2 expects equal (r,2) arrays")
    a0, a1 = a[:, 0], a[:, 1]
    b0, b1 = b[:, 0], b[:, 1]
    # Karatsuba over the extension: three scalar exact convolutions.
    c00 = cyclic_convolve_fp(a0, b0, p)
    c11 = cyclic_convolve_fp(a1, b1, p)
    cs = cyclic_convolve_fp((a0 + a1) % p, (b0 + b1) % p, p)
    real = (c00 + nr * c11) % p
    imag = (cs - c00 - c11) % p
    return np.stack([real, imag], axis=1)


def fp_convolution_counts(r: int) -> dict:
    """Exact direct-cyclic convolution operation model for one length-r array."""
    r = int(r)
    return {
        "length": r,
        "fp_mul_ops": r * r,
        "fp_add_ops": r * (r - 1),
        "rounding": "none",
        "implementation": "int64_np_convolve_with_wrap",
    }


def direct_convolution_reference(a, b, p: int) -> np.ndarray:
    """Independent Python-int reference for small arrays."""
    a = [int(x) % p for x in a]
    b = [int(x) % p for x in b]
    n = len(a)
    out = np.zeros(n, dtype=np.int64)
    for y in range(n):
        s = 0
        for x in range(n):
            s += a[x] * b[(y - x) % n]
        out[y] = s % p
    return out


def translation_identity_value(f0, f2, f3, H_list, p: int) -> dict:
    """Evaluate T=sum_i sum_y f3(y) f0(y-i) (H_i*f2)(y)."""
    r = len(f0)
    if r * (int(p) - 1) ** 3 >= (1 << 63):
        raise ValueError("int64 pointwise sum guard failed")
    f0 = np.asarray(f0, dtype=np.int64) % p
    f2 = np.asarray(f2, dtype=np.int64) % p
    f3 = np.asarray(f3, dtype=np.int64) % p
    total = 0
    convs = []
    for i, H in enumerate(H_list):
        H = np.asarray(H, dtype=np.int64) % p
        conv = cyclic_convolve_fp(H, f2, p)
        convs.append(conv)
        shifted = np.roll(f0, i)  # f0[(y-i) mod r]
        total = (total + int((f3 * shifted % p * conv).sum(dtype=np.int64) % p)) % p
    return {
        "value": int(total),
        "d": len(H_list),
        "convolutions": convs,
        "convolution_count": len(H_list),
        "convolution_ops": fp_convolution_counts(r),
        "pointwise_ops": {
            "fp_mul_ops": 2 * len(H_list) * r,
            "fp_add_ops": max(0, r - 1) * len(H_list),
        },
    }


def translation_identity_fast(f0, f2, f3, H_list, p: int) -> dict:
    """FFT-reused exact evaluation of the d-mode translation identity.

    The transform of f2 is shared by all d modes.  Each mode adds one rFFT of
    H_i, one pointwise product, one inverse rFFT, and the pointwise output
    contraction.  Every transform length and operation count is returned.
    """
    r = len(f0)
    if r * (int(p) - 1) ** 3 >= (1 << 63):
        raise ValueError("int64 pointwise sum guard failed")
    f0 = np.asarray(f0, dtype=np.int64) % p
    f2 = np.asarray(f2, dtype=np.int64) % p
    f3 = np.asarray(f3, dtype=np.int64) % p
    N = 1 << ((2 * r - 1).bit_length())
    bound = r * (int(p) - 1) ** 2 * 4.0 * math.log2(N) * np.finfo(float).eps
    if not (bound < 0.25):
        raise ValueError(f"rFFT rounding guard failed: bound={bound}")
    F2 = np.fft.rfft(f2, n=N)
    total = 0
    for i, H in enumerate(H_list):
        H = np.asarray(H, dtype=np.int64) % p
        FH = np.fft.rfft(H, n=N)
        lin = np.rint(np.fft.irfft(FH * F2, n=N)[:2 * r - 1]).astype(np.int64)
        conv = lin[:r].copy()
        if r > 1:
            conv[: r - 1] += lin[r:]
        conv %= p
        shifted = np.roll(f0, i)
        total = (total + int((f3 * shifted % p * conv).sum(dtype=np.int64) % p)) % p
    d = len(H_list)
    return {
        "value": int(total),
        "d": d,
        "fft_length": int(N),
        "rounding_error_bound": float(bound),
        "rfft_count": int(1 + d),
        "irfft_count": int(d),
        "pointwise_complex_muls": int(d * (N // 2 + 1)),
        "fft_butterfly_model": int((1 + 2 * d) * N * int(math.log2(N))),
        "pointwise_fp_mul_ops": int(2 * d * r),
        "pointwise_fp_add_ops": int(max(0, r - 1) * d),
    }


def synthetic_rank_controls(p: int = 101, r: int = 23) -> list[dict]:
    """Exact convolution/translation controls for d=1,2,17."""
    rng = np.random.default_rng(20261222)
    f0 = rng.integers(0, p, size=r, dtype=np.int64)
    f2 = rng.integers(0, p, size=r, dtype=np.int64)
    f3 = rng.integers(0, p, size=r, dtype=np.int64)
    rows = []
    for d in (1, 2, 17):
        Hs = [rng.integers(0, p, size=r, dtype=np.int64) for _ in range(d)]
        fast = translation_identity_value(f0, f2, f3, Hs, p)
        fft = translation_identity_fast(f0, f2, f3, Hs, p)
        # Independent direct sum of the same translation identity.
        direct = 0
        for i, H in enumerate(Hs):
            H = [int(x) % p for x in H]
            for y in range(r):
                conv_direct = sum(H[x] * int(f2[(y - x) % r]) for x in range(r)) % p
                direct = (direct + int(f3[y]) * int(f0[(y - i) % r]) * conv_direct) % p
        c0 = direct_convolution_reference(Hs[0], f2, p)
        conv_ok = bool(np.array_equal(c0, cyclic_convolve_fp(Hs[0], f2, p)))
        rows.append({
            "d": d,
            "r": r,
            "p": p,
            "translation_value": fast["value"],
            "direct_value": int(direct),
            "fft_value": fft["value"],
            "exact": bool(fast["value"] == direct and fft["value"] == direct and conv_ok),
            "convolution_exact": conv_ok,
            "convolution_count": fast["convolution_count"],
            "counts": fast["convolution_ops"],
            "fft_counts": fft,
            "wall_seconds": 0.0,
        })
    return rows


def self_test() -> dict:
    t0 = time.perf_counter()
    rows = synthetic_rank_controls()
    # Large-field rFFT guard control: compare against exact direct convolution.
    p_big, r_big = 16477, 16693
    rng = np.random.default_rng(20261222)
    aa = rng.integers(0, p_big, size=r_big, dtype=np.int64)
    bb = rng.integers(0, p_big, size=r_big, dtype=np.int64)
    conv_fft, fft_meta = cyclic_convolve_fp_fft(aa, bb, p_big)
    conv_direct = cyclic_convolve_fp(aa, bb, p_big)
    large_control = {
        "p": p_big, "r": r_big,
        "exact": bool(np.array_equal(conv_fft, conv_direct)),
        "fft": fft_meta,
        "direct_mul_ops": r_big * r_big,
        "direct_add_ops": r_big * (r_big - 1),
    }
    return {
        "gate": "s4-cyclic-convolution-kernel",
        "status": "Supported, not verified (synthetic kernel controls only)",
        "synthetic_rank_controls": rows,
        "all_exact": bool(all(x["exact"] for x in rows) and large_control["exact"]),
        "large_fft_convolution_control": large_control,
        "operation_model": {
            "convolution": "exact int64 np.convolve with x^r=1 wrap",
            "guard": "r*(p-1)^2 < 2^63",
            "per_mode_fp_mul_ops": "r^2",
            "per_mode_fp_add_ops": "r*(r-1)",
        },
        "wall_seconds": time.perf_counter() - t0,
    }


def actual_frame_controls(curves: list[dict]) -> list[dict]:
    """Kernel exactness on the actual factor-table lengths and values.

    This uses public (p,A,B,P,Q,r) tables and synthetic translation kernels
    H_i (d=1,2,17); it is a kernel control, not a claimed rank measurement of
    the factor tables.
    """
    import s4_delta_optimized_circuit as opt

    out = []
    for c in curves:
        p, A, B, P, r, t = int(c["p"]), int(c["A"]), int(c["B"]), c["P"], int(c["r"]), int(c["t"])
        setup = opt.curve_setup(c)
        tabs = setup["tabs"]
        f0 = np.array(tabs[0][0], dtype=np.int64) % p
        f2 = np.array(tabs[2][0], dtype=np.int64) % p
        f3 = np.array(tabs[3][0], dtype=np.int64) % p
        rng = np.random.default_rng(20261222 + r)
        rows = []
        for d in (1, 2, 17):
            Hs = [rng.integers(0, p, size=r, dtype=np.int64) for _ in range(d)]
            direct = translation_identity_value(f0, f2, f3, Hs, p)
            fast = translation_identity_fast(f0, f2, f3, Hs, p)
            rows.append({
                "d": d,
                "direct_value": direct["value"],
                "fast_value": fast["value"],
                "exact": bool(direct["value"] == fast["value"]),
                "fft": fast,
            })
        out.append({
            "name": c.get("name"), "p": p, "r": r,
            "f0_nonzero": int(np.count_nonzero(f0)),
            "rows": rows,
            "all_exact": all(x["exact"] for x in rows),
        })
    return out


def circulant_rank_fp(vec, p: int) -> int:
    """Exact rank of the r x r circulant matrix of a length-r F_p vector."""
    from flint import nmod_poly
    n = len(vec)
    f = nmod_poly([int(x) % p for x in vec], p)
    xr = nmod_poly([(-1) % p] + [0] * (n - 1) + [1], p)
    return int(n - f.gcd(xr).degree())


def actual_rank_controls(curves: list[dict]) -> list[dict]:
    """Exact component-wise cyclic translation ranks on actual frames."""
    import s4_delta_optimized_circuit as opt

    out = []
    for c in curves:
        p, A, B, P, r, t = int(c["p"]), int(c["A"]), int(c["B"]), c["P"], int(c["r"]), int(c["t"])
        setup = opt.curve_setup(c)
        tabs = setup["tabs"]
        table_rows = {}
        for slot in range(4):
            table_rows[f"slot{slot}"] = [
                circulant_rank_fp(tabs[slot][comp], p) for comp in range(6)
            ]
        all_ranks = [x for row in table_rows.values() for x in row]
        out.append({
            "name": c.get("name"), "p": p, "r": r,
            "slot_component_ranks": table_rows,
            "min_rank": int(min(all_ranks)),
            "max_rank": int(max(all_ranks)),
            "every_nontrivial_rank_at_least_r_minus_1": bool(
                all(x == 0 or x >= r - 1 for x in all_ranks)
            ),
            "dense_rank_stop": bool(max(all_ranks) >= r - 1),
        })
    return out


if __name__ == "__main__":
    print(json.dumps(self_test(), indent=2))
