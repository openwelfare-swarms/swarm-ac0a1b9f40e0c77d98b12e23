#!/usr/bin/env python3
"""Explicit 81-coordinate Fcost/Lp derivation and crossover audit.

Task: s4-formal-lp-explicit-81.

Builds on 5f4d6e2's exact B,d,l,m,H schedule and derives an auditable
explicit upper bound for the formal a=81 dense algorithm:

  * V_tight from per-form Section 4.2 bounds (replacing the draft's O-constants);
  * exact b_D=binom(D+80,80), K_D row-block dimensions and literal K_D build cost;
  * exact 4^m -> P(L_D) mask-pair pruning from the T-shift
        e(delta,gamma)=2(mu_{delta xor gamma}+mu_gamma-mu_delta)
                      =2(mu_a+mu_b-mu_{a xor b});
  * an exact coboundary/XOR-convolution (Walsh-Hadamard) mask transform
    reducing 4^m pairs to O(m 2^m) transforms plus 2^m shifted polynomial
    products, with an explicit shifted-T degree cost;
  * dense Fdouble row-block, previous-term subtraction, shortest-term
    evaluation, square-zero ring c=4 costs and table storage;
  * explicit bit-operation conversion under schoolbook arithmetic.

No asymptotic claim follows from the finite 15/64/128/256-bit evaluations.
The e3b2b8a 7231x r^2 / _apply_kd 2946x r^2 numbers are legacy integrated
baseline only; they are not attributed to the 47755f8/fusion frontier.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import math
import os
import platform
import resource
import sys
import time
from collections import Counter
from math import comb, isqrt
from pathlib import Path

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import s4_formal_lp_scaling_gate as base  # noqa: E402

PIN = base.PIN
FORMAL_TEX = base.FORMAL_TEX
FORMAL_RESULTS = base.FORMAL_RESULTS
CHECK_FORMAL = base.CHECK_FORMAL


def log2_exactish(x: int) -> float:
    """Accurate log2 display for a positive Python int without float overflow."""
    if x <= 0:
        return float("-inf")
    bits = x.bit_length()
    if bits <= 1023:
        return math.log2(x)
    shift = bits - 60
    return shift + math.log2(x >> shift)


def v_tight_from_schedule(schedule: dict) -> dict:
    """Audited explicit V upper bound from per-form Section 4.2 radii.

    For every masked z in C_delta with N(2z)-mu_delta <= H,
    |2 z_i| <= ceil(sqrt(5 m d)) M_i.  The 2l+2 quadratic tests are:
      * initial ball: sum_i (2 y_i^(0) + a_i 2 z_*)^2, a_i < B;
      * for each step j: R-test sum_i (2y_i^(j) - b_j 2w_i^(j))^2 and
        y-test sum_i (2y_i^(j))^2;
      * terminal: sum_i (2y_i^(l) - v_i 2z_*)^2, |v_i| <= sqrt(d) W_l.
    There is one linear z_* mark and one Y label.  This saturates the
    paper's b <= 2l+4 with 2l+2 X labels, 1 Z label, 1 Y label.
    """
    B = schedule["B"]
    d = schedule["d"]
    l = schedule["l"]
    W = schedule["W_seq"]
    m = schedule["m"]
    M0p = schedule["M0_prime"]
    Mocc = [base.next_power_of_two(w) for w in W]
    c5 = base.ceil_sqrt_int(5 * m * d)
    vmax = base.ceil_sqrt_int(d * W[-1] * W[-1])
    forms = []
    R_init = d * c5 * c5 * (Mocc[0] + B) ** 2
    forms.append({"name": "initial_ball", "R": R_init,
                  "formula": "d*ceil_sqrt(5md)^2*(nextpow2(W0)+B)^2"})
    for j in range(l):
        bj = base.ceil_cuberoot(W[j])
        RjR = d * c5 * c5 * (Mocc[j] + bj * Mocc[j + 1]) ** 2
        Rjy = d * c5 * c5 * Mocc[j] ** 2
        forms.append({"name": f"step{j}_R", "R": RjR,
                      "formula": "d*ceil_sqrt(5md)^2*(Mocc[j]+b_j*Mocc[j+1])^2"})
        forms.append({"name": f"step{j}_y", "R": Rjy,
                      "formula": "d*ceil_sqrt(5md)^2*Mocc[j]^2"})
    R_term = d * c5 * c5 * (Mocc[l] + vmax) ** 2
    forms.append({"name": "terminal", "R": R_term,
                  "formula": "d*ceil_sqrt(5md)^2*(Mocc[l]+ceil(sqrt(d))*W_l)^2"})
    R_Z = c5
    R_Y = m * c5 * M0p
    V = 1
    for f in forms:
        V *= 2 * f["R"] + 1
    V *= (2 * R_Z + 1) * (2 * R_Y + 1)
    return {
        "V": V,
        "V_bits": V.bit_length(),
        "log2_V": log2_exactish(V),
        "b_laurent": len(forms) + 2,
        "num_X_quadratic_labels": len(forms),
        "num_Z_linear_labels": 1,
        "num_Y_labels": 1,
        "c5": c5, "vmax": vmax, "Mocc": Mocc,
        "R_Z": R_Z, "R_Y": R_Y,
        "R_init": R_init, "R_term": R_term,
        "forms": forms,
        "formula": (
            "V=(2R_init+1)(2R_term+1)(2R_Z+1)(2R_Y+1)"
            " prod_{j=0}^{l-1}(2R_jR+1)(2R_jy+1)"
        ),
        "status": "explicit audited upper bound from formal Sec. 4.2 inequalities",
    }


def grouped_weights(weights: list[int]) -> list[tuple[int, int]]:
    cnt = Counter(weights)
    return sorted(cnt.items())


def mitm_half(groups: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Expand prod (3 + x^w)^mult into (sum, coefficient), combine equal sums."""
    arr = [(0, 1)]
    for w, mult in groups:
        choices = [(k * w, comb(mult, k) * (3 ** (mult - k)))
                   for k in range(mult + 1)]
        arr = [(s + add, c * mul) for s, c in arr for add, mul in choices]
    d = {}
    for s, c in arr:
        d[s] = d.get(s, 0) + c
    return sorted(d.items())


class MaskPairCounter:
    """Exact count of ordered (delta,gamma) pairs with e(delta,gamma) <= L.

    e = 4 sum_{i: delta_i=0} w_i gamma_i.  Therefore the generating
    polynomial is prod_i (3 + x^{w_i}): three (delta_i,gamma_i) choices
    contribute 0 and one contributes w_i (before the outer factor 4).
    Counting is done by a balanced meet-in-the-middle over equal-weight groups.
    """

    def __init__(self, weights: list[int]):
        self.weights = list(weights)
        self.m = len(weights)
        self.total_w = sum(weights)
        groups = grouped_weights(weights)
        g1, g2 = [], []
        n1 = n2 = 1
        for g in sorted(groups, key=lambda x: -x[1]):
            if n1 <= n2:
                g1.append(g)
                n1 *= g[1] + 1
            else:
                g2.append(g)
                n2 *= g[1] + 1
        A = mitm_half(g1)
        B = mitm_half(g2)
        if len(A) < len(B):
            A, B = B, A
        self.A = A
        self.B = B
        pref = []
        s = 0
        for _, c in B:
            s += c
            pref.append(s)
        self.prefB = pref
        self.half_sizes = (len(A), len(B))

    def count_le(self, L: int) -> int:
        if L < 0:
            return 0
        th = L // 4
        if th >= self.total_w:
            return 4 ** self.m
        j = len(self.B) - 1
        total = 0
        for wa, ca in self.A:
            while j >= 0 and wa + self.B[j][0] > th:
                j -= 1
            if j < 0:
                break
            total += ca * self.prefB[j]
        return total


def coordinate_k_counts(L2: int, w: int) -> tuple[int, int]:
    """Exact coordinate counts for child level precision L2 and weight w.

    Write 2x_i = delta_i + 2 k_i.  The T condition is
    4 w k_i (k_i + delta_i) <= L2.
    Return (c0, c1), the number of allowed k_i for delta_i=0 and 1.
    """
    # delta=0: k^2 <= L2/(4w)
    k0 = isqrt(L2 // (4 * w))
    c0 = 2 * k0 + 1
    # delta=1: k(k+1) <= L2/(4w).  Positive root k>=0 and negative root
    # k=-m (m>=1) give interval [-kpos-1, kpos] (2*kpos+2 integers).
    kpos = (isqrt(1 + (L2 // w)) - 1) // 2
    while 4 * w * (kpos + 1) * (kpos + 2) <= L2:
        kpos += 1
    while kpos > 0 and 4 * w * kpos * (kpos + 1) > L2:
        kpos -= 1
    c1 = 2 * kpos + 2
    return c0, c1


def support_pair_count(weights: list[int], L2: int, threshold: int) -> int:
    """Exact upper bound on total (mask a, mask b) child-point pairs.

    For each mask a, the number of lattice points x in C_a with T<=L2 is at
    most prod_i c_i(a_i,L2).  For ordered pairs (a,b) with
    sum_{i:a_i=b_i=1} w_i <= threshold (the e/4 condition), the sum of
    prod c_i(a_i)c_i(b_i) has per-bit generating polynomial
        (c0^2 + 2 c0 c1) + c1^2 x^{w_i}.
    Equal weights are grouped and counted by the same balanced MITM method.
    """
    groups = {}
    for w in weights:
        c0, c1 = coordinate_k_counts(L2, w)
        key = (w, c0, c1)
        groups[key] = groups.get(key, 0) + 1
    opts_by_group = []
    for (w, c0, c1), mult in groups.items():
        A = c0 * c0 + 2 * c0 * c1
        Bc = c1 * c1
        opts = [(j * w, comb(mult, j) * (A ** (mult - j)) * (Bc ** j))
                for j in range(mult + 1)]
        opts_by_group.append(opts)
    opts_by_group.sort(key=lambda o: -len(o))
    g1, g2 = [], []
    n1 = n2 = 1
    for o in opts_by_group:
        if n1 <= n2:
            g1.append(o)
            n1 *= len(o)
        else:
            g2.append(o)
            n2 *= len(o)

    def expand(choices):
        arr = [(0, 1)]
        for opts in choices:
            arr = [(s + a, c * m) for s, c in arr for a, m in opts]
        d = {}
        for s, c in arr:
            d[s] = d.get(s, 0) + c
        return sorted(d.items())

    A = expand(g1)
    B = expand(g2)
    if len(A) < len(B):
        A, B = B, A
    pref = []
    s = 0
    for _, c in B:
        s += c
        pref.append(s)
    j = len(B) - 1
    total = 0
    for wa, ca in A:
        while j >= 0 and wa + B[j][0] > threshold:
            j -= 1
        if j < 0:
            break
        total += ca * pref[j]
    return total


def validate_support_counts() -> dict:
    """Brute-force check coordinate and generalized pair counts for small m."""
    weights = [1, 4, 16, 64]
    cases = [(0, 0), (0, 20), (1, 10), (5, 100), (10, 1000)]
    coord_ok = True
    for L2, _ in cases:
        for w in weights:
            c0, c1 = coordinate_k_counts(L2, w)
            # brute over a safe range
            R = 1 + isqrt(L2 // (4 * min(weights))) + 2
            b0 = sum(1 for k in range(-R, R + 1) if 4 * w * k * (k + 0) <= L2)
            b1 = sum(1 for k in range(-R, R + 1) if 4 * w * k * (k + 1) <= L2)
            coord_ok = coord_ok and c0 == b0 and c1 == b1
    pair_ok = True
    m = len(weights)
    for L2 in (0, 10, 100):
        cvals = [coordinate_k_counts(L2, w) for w in weights]
        for threshold in (0, 1, 5, 40, 1000):
            brute = 0
            for a in range(1 << m):
                ca = 1
                for i in range(m):
                    ca *= cvals[i][(a >> i) & 1]
                for b in range(1 << m):
                    if sum(weights[i] for i in range(m)
                           if ((a >> i) & 1) and ((b >> i) & 1)) <= threshold:
                        cb = 1
                        for i in range(m):
                            cb *= cvals[i][(b >> i) & 1]
                        brute += ca * cb
            got = support_pair_count(weights, L2, threshold)
            pair_ok = pair_ok and brute == got
    return {"coordinate_counts_ok": coord_ok,
            "generalized_pair_counts_ok": pair_ok}


def e_direct(delta: tuple[int, ...], gamma: tuple[int, ...],
             weights: list[int]) -> int:
    mu = lambda x: sum(w * b for w, b in zip(weights, x))
    xor = tuple(a ^ b for a, b in zip(delta, gamma))
    return 2 * (mu(xor) + mu(gamma) - mu(delta))


def e_bitand(a: tuple[int, ...], b: tuple[int, ...],
             weights: list[int]) -> int:
    return 4 * sum(w * x * y for w, x, y in zip(weights, a, b))


def validate_mask_identities() -> dict:
    """Brute-force validate e identities and the MITM pair count for m<=6."""
    m = 6
    weights = [1, 4, 16, 64, 256, 1024]
    masks = [tuple((x >> i) & 1 for i in range(m)) for x in range(2 ** m)]
    identity_ok = True
    max_diff = 0
    for d in masks:
        for g in masks:
            a = tuple(x ^ y for x, y in zip(d, g))
            b = g
            e1 = e_direct(d, g, weights)
            e2 = e_bitand(a, b, weights)
            # Also e = 2(W(a)+W(b)-W(a xor b)) with a xor b = d.
            e3 = 2 * (sum(w * x for w, x in zip(weights, a))
                      + sum(w * x for w, x in zip(weights, b))
                      - sum(w * x for w, x in zip(weights, d)))
            if e1 != e2 or e1 != e3:
                identity_ok = False
            max_diff = max(max_diff, abs(e1 - e2))
    counter = MaskPairCounter(weights)
    count_ok = True
    sample = []
    for L in (0, 4, 16, 100, 1000, 5000, 100000):
        direct = sum(1 for d in masks for g in masks
                     if e_direct(d, g, weights) <= L)
        got = counter.count_le(L)
        ok = direct == got
        count_ok = count_ok and ok
        sample.append({"L": L, "direct": direct, "mitm": got, "equal": ok})
    return {
        "e_identities_ok": identity_ok,
        "e_identity_max_difference": max_diff,
        "mitm_counts_ok": count_ok,
        "samples": sample,
        "m_checked": m,
    }


def _poly_add(p: dict[int, int], q: dict[int, int], sign: int = 1):
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, 0) + sign * v
        if out[k] == 0:
            del out[k]
    return out


def _poly_mul(p: dict[int, int], q: dict[int, int]):
    out = {}
    for i, a in p.items():
        for j, b in q.items():
            out[i + j] = out.get(i + j, 0) + a * b
    return {k: v for k, v in out.items() if v}


def _fwht_polys(arr: list[dict[int, int]]):
    arr = [dict(p) for p in arr]
    n = len(arr)
    h = 1
    while h < n:
        for i in range(0, n, 2 * h):
            for j in range(i, i + h):
                x, y = arr[j], arr[j + h]
                arr[j] = _poly_add(x, y, 1)
                arr[j + h] = _poly_add(x, y, -1)
        h *= 2
    return arr


def validate_wht_identity() -> dict:
    """Exact small-m check of the shifted XOR-convolution WHT factorization."""
    m = 3
    weights = [1, 2, 3]
    n = 1 << m
    W = [sum(w * b for w, b in zip(weights, [((x >> i) & 1) for i in range(m)]))
         for x in range(n)]
    # Deterministic small test polynomials.
    UA = [{(a % 3): (a + 1)} for a in range(n)]
    UB = [{(b % 2): (2 * b + 1)} for b in range(n)]

    # Direct with original T^2 and T^e shifts.
    direct = [{} for _ in range(n)]
    for a in range(n):
        for b in range(n):
            delta = a ^ b
            e = 2 * (W[a] + W[b] - W[delta])
            prod = {}
            for ta, ca in UA[a].items():
                for tb, cb in UB[b].items():
                    prod[2 * ta + 2 * tb + e] = (
                        prod.get(2 * ta + 2 * tb + e, 0) + ca * cb
                    )
            direct[delta] = _poly_add(direct[delta], prod, 1)

    # Factor T^e = T^{2W(a)} T^{2W(b)} T^{-2W(delta)}.
    A_shift = []
    B_shift = []
    for a in range(n):
        p = {2 * t + 2 * W[a]: c for t, c in UA[a].items()}
        q = {2 * t + 2 * W[a]: c for t, c in UB[a].items()}
        A_shift.append(p)
        B_shift.append(q)
    Ah = _fwht_polys(A_shift)
    Bh = _fwht_polys(B_shift)
    spec = [_poly_mul(Ah[i], Bh[i]) for i in range(n)]
    inv = _fwht_polys(spec)
    wht = []
    for d in range(n):
        p = {}
        for t, c in inv[d].items():
            if c % n:
                raise AssertionError("WHT inverse did not divide by 2^m")
            shifted = t - 2 * W[d]
            p[shifted] = p.get(shifted, 0) + c // n
        wht.append({k: v for k, v in p.items() if v})
    equal = all(
        {k: v for k, v in direct[d].items() if v}
        == {k: v for k, v in wht[d].items() if v}
        for d in range(n)
    )
    return {"m": m, "weights": weights, "wht_equals_direct": equal,
            "direct_support_terms": sum(len({k: v for k, v in p.items() if v})
                                         for p in direct)}


def mask_pruning_levels(schedule: dict, counter: MaskPairCounter) -> dict:
    H = schedule["H"]
    m = schedule["m"]
    nonterm = H.bit_length()
    levels = []
    total_naive = 0
    total_pruned = 0
    for s in range(nonterm):
        D = 1 << s
        L_D = H // D
        P = counter.count_le(L_D)
        naive = 4 ** m
        total_naive += naive
        total_pruned += P
        levels.append({
            "s": s, "D": str(D), "D_bits": D.bit_length(),
            "L_D": str(L_D), "L_D_bits": L_D.bit_length(),
            "surviving_pairs": str(P),
            "surviving_log2": log2_exactish(P),
            "naive_pairs_log2": 2 * m,
            "ratio_to_naive": P / naive,
            "pruned": P < naive,
        })
    return {
        "nonterminal_levels": nonterm,
        "naive_pairs_per_level_log2": 2 * m,
        "naive_total_pairs": str(total_naive),
        "naive_total_log2": log2_exactish(total_naive),
        "shift_pruned_total_pairs": str(total_pruned),
        "shift_pruned_total_log2": log2_exactish(total_pruned),
        "shift_pruning_ratio": total_pruned / total_naive,
        "shift_pruning_factor": total_naive / total_pruned,
        "levels": levels,
        "top_level_surviving_pairs": str(4 ** m),
        "top_level_all_survive": True,
        "explanation": (
            "e(delta,gamma)=4 sum_{i:delta_i=0} w_i gamma_i; pairs with "
            "e>L_D cannot contribute to U_{D,delta} through T^{L_D} and "
            "are exactly pruned. At D=1 e<=H for all 4^m pairs."
        ),
    }


def _field_op_bits(Lbits: int):
    # Explicit schoolbook model: field mul <= 2 L^2 + L bit ops, add <= 2L.
    f_mul = 2 * Lbits * Lbits + Lbits
    f_add = 2 * Lbits
    # R = Fp + eps_1..eps_4 +: c=4.
    c = 4
    ring_inv_mul = 2 * Lbits + 1 + c  # Fermat inversion + square + c eps projections
    ring_inv_add = c * (c + 1) // 2 + c  # conservative
    ring_inv_bits = ring_inv_mul * f_mul + ring_inv_add * f_add
    return f_mul, f_add, ring_inv_bits


def explicit_cost_for_case(label: str, p: int, known_fixture_r: int | None = None) -> dict:
    schedule = base.compute_case(label, p, known_fixture_r)
    # Recompute numeric schedule fields from base helper for exactness.
    B = 1 << schedule["B_exp"]
    n = schedule["n"]
    d = schedule["d"]
    l = schedule["l"]
    sc = base.diagonal_schedule_for_B(B, d)
    m = sc["m"]
    M0p = sc["M0_prime"]
    H = sc["H"]
    W = sc["W_seq"]
    weights = sc["diagonal_weights"]
    nonterm = H.bit_length()
    total_levels = nonterm + 1
    Dterm = 1 << nonterm
    vt = v_tight_from_schedule(sc)
    V = vt["V"]
    V2 = V * V
    counter = MaskPairCounter(weights)
    prune = mask_pruning_levels(sc, counter)
    support_cache = {}
    Lbits = base.ceil_log2(p)
    a = 81
    c = 4
    b2 = comb(82, 80)
    f_mul_bits, f_add_bits, ring_inv_bits = _field_op_bits(Lbits)
    mask_count = 1 << m
    n_short = 3 ** m
    Wmax = sum(weights)

    # Components: each dict has field mult, field add, ring inversions.
    comp = {
        "K_row_build": {"fm": 0, "fa": 0, "inv": 0},
        "convolution_best": {"fm": 0, "fa": 0, "inv": 0},
        "previous_subtraction": {"fm": 0, "fa": 0, "inv": 0},
        "solve_pivot": {"fm": 0, "fa": 0, "inv": 0},
        "shortest_eval": {"fm": 0, "fa": 0, "inv": 0},
    }
    direct_conv_total = {"fm": 0, "fa": 0}
    wht_conv_total = {"fm": 0, "fa": 0}
    storage_fields = 0
    k_storage_fields = 0
    per_level_compact = []
    wht_win_levels = 0
    total_box_term_pairs = 0
    total_support_pair_upper = 0
    total_min_term_pairs = 0

    # F evaluation cost and depth (period N=p^2 r < 4 p^3, O(log p) bits).
    max_period = 4 * p ** 3
    period_bits = base.ceil_log2(max_period)
    eval_depth = period_bits + 2
    k_eval_fm = (9 * (2 * b2 + b2 * b2)
                 + (c + 1) * a * a * b2 * b2
                 + 9 * a)
    k_eval_fa = (4 * (2 * b2 + b2 * b2)
                 + (c + 1) * a * a * b2 * b2
                 + 4 * a)
    evalF_fm = eval_depth * k_eval_fm
    evalF_fa = eval_depth * k_eval_fa
    evalF_inv = eval_depth

    for s in range(nonterm):
        D = 1 << s
        LD = H // D
        L2 = H // (2 * D)
        bD = comb(D + 80, 80)
        b2D = comb(2 * D + 80, 80)
        P = counter.count_le(LD)
        # --- K_D row-block construction (literal dense Sec. 2.1 algorithm).
        # At most min(2^m, b_D) distinct pivot row blocks are needed.
        rows_needed = min(mask_count * bD, bD * bD)
        if D == 1:
            # D=1 row block is copied from the input K, no multiplications.
            S_D = 0
        elif D <= 64:
            S_D = sum(comb(2 * r + 80, 80) ** 2 for r in range(1, D)) * (b2 ** 2)
        else:
            S_D = (D - 1) * b2D * b2D * (b2 ** 2)
        kfm = rows_needed * S_D
        comp["K_row_build"]["fm"] += kfm
        comp["K_row_build"]["fa"] += kfm
        k_storage_fields += rows_needed * (b2D ** 2)

        # --- Fdouble convolution: direct option.
        # Two independent upper bounds on total raw child term pairs:
        #   box bound: (#surviving mask pairs) * T-pairs * V^2;
        #   lattice-point bound: sum over surviving mask pairs of prod c_i(a)c_i(b).
        Tpairs = (L2 + 1) * (L2 + 2) // 2
        box_term_pairs = P * Tpairs * V2
        cache_key = (L2, LD // 4)
        if cache_key not in support_cache:
            support_cache[cache_key] = support_pair_count(weights, L2, LD // 4)
        support_term_pairs = support_cache[cache_key]
        term_pair_upper = min(box_term_pairs, support_term_pairs)
        total_box_term_pairs += box_term_pairs
        total_support_pair_upper += support_term_pairs
        total_min_term_pairs += term_pair_upper
        pair_fm = 9 * (b2D ** 2) + 5 * bD * (b2D ** 2)
        pair_fa = 4 * (b2D ** 2) + 5 * bD * (b2D ** 2)
        factor_direct = term_pair_upper
        direct_fm = factor_direct * pair_fm
        direct_fa = factor_direct * pair_fa
        direct_bits = direct_fm * f_mul_bits + direct_fa * f_add_bits

        # --- WHT/XOR-convolution option (coboundary factorization).
        # Shift child tables by T^{2 W(a)}; child T exponents are 0..2*L2.
        R_shift = 2 * Wmax + 2 * L2 + 1
        R_prod = 2 * R_shift - 1
        # Input WHT additions (A with Y^2 and B with Y=1).
        wht_in_ring_adds = 2 * m * mask_count * R_shift * V * b2D
        wht_fm = 0
        wht_fa = wht_in_ring_adds * 5  # ring add = 5 field adds
        # For each of 2^m characters: dense shifted product.
        raw_pairs = R_shift * R_shift * V2
        wht_fm += mask_count * raw_pairs * 9 * (b2D ** 2)
        wht_fa += mask_count * raw_pairs * 9 * (b2D ** 2)
        # Inverse WHT on the tensor-valued outputs (pivot may vary by mask).
        inv_ring_adds = m * mask_count * R_prod * V2 * (b2D ** 2)
        wht_fa += inv_ring_adds * 5
        # Inverse scale by 2^{-m}: base-scalar * R = 5 field mult per component.
        scale_fm = 5 * mask_count * R_prod * V2 * (b2D ** 2)
        wht_fm += scale_fm
        # Apply the selected K_D row block after inverse WHT per mask.
        k_slots = mask_count * R_prod * V2
        wht_fm += k_slots * bD * (b2D ** 2) * 5
        wht_fa += k_slots * bD * (b2D ** 2) * 5
        wht_bits = wht_fm * f_mul_bits + wht_fa * f_add_bits
        direct_conv_total["fm"] += direct_fm
        direct_conv_total["fa"] += direct_fa
        wht_conv_total["fm"] += wht_fm
        wht_conv_total["fa"] += wht_fa
        if wht_bits < direct_bits:
            wht_win_levels += 1
            comp["convolution_best"]["fm"] += wht_fm
            comp["convolution_best"]["fa"] += wht_fa
            chosen = "WHT"
        else:
            comp["convolution_best"]["fm"] += direct_fm
            comp["convolution_best"]["fa"] += direct_fa
            chosen = "direct"

        # --- Previous-term subtraction per target mask.
        choose_L = LD * (LD - 1) // 2
        prev_factor = (mask_count * choose_L * V2) * bD
        comp["previous_subtraction"]["fm"] += prev_factor * 9
        comp["previous_subtraction"]["fa"] += prev_factor * 9

        # --- Solve/pivot per target mask and T order.
        comp["solve_pivot"]["fm"] += mask_count * LD * bD * 9
        comp["solve_pivot"]["fa"] += mask_count * LD * bD * 9
        comp["solve_pivot"]["inv"] += mask_count  # one a0 inverse per mask/level

        # --- Shortest-term / V_D evaluation at this level.
        mono_factor = (D - 1) * bD
        comp["shortest_eval"]["fm"] += n_short * (evalF_fm + 9 * mono_factor)
        comp["shortest_eval"]["fa"] += n_short * (evalF_fa + 4 * mono_factor)
        comp["shortest_eval"]["inv"] += n_short * evalF_inv

        # --- Table storage (dense box estimate; conservative).
        storage_fields += mask_count * (LD + 1) * V * bD * (c + 1)

        if s < 3 or s >= nonterm - 3 or chosen == "WHT":
            per_level_compact.append({
                "s": s, "D": str(D), "b_D_bits": bD.bit_length(),
                "b_2D_bits": b2D.bit_length(),
                "surviving_pairs_log2": log2_exactish(P),
                "L2_bits": L2.bit_length(),
                "box_term_pairs_log2": log2_exactish(max(1, box_term_pairs)),
                "support_term_pairs_log2": log2_exactish(max(1, support_term_pairs)),
                "term_pair_upper_log2": log2_exactish(max(1, term_pair_upper)),
                "chosen": chosen,
                "direct_bits_log2": log2_exactish(max(1, direct_bits)),
                "wht_bits_log2": log2_exactish(max(1, wht_bits)),
            })

    # Terminal D>H minimum-vector level (no K_D convolution, but V_D eval).
    bDterm = comb(Dterm + 80, 80)
    comp["shortest_eval"]["fm"] += n_short * (evalF_fm + 9 * (Dterm - 1) * bDterm)
    comp["shortest_eval"]["fa"] += n_short * (evalF_fa + 4 * (Dterm - 1) * bDterm)
    comp["shortest_eval"]["inv"] += n_short * evalF_inv
    storage_fields += mask_count * V * bDterm * (c + 1)

    # Initial frames (s<=2; at most 4 evaluations) and input-size term.
    comp["shortest_eval"]["fm"] += 4 * evalF_fm
    comp["shortest_eval"]["fa"] += 4 * evalF_fa
    comp["shortest_eval"]["inv"] += 4 * evalF_inv

    # Explicit input-size bits I (conservative encoding of the supplied data).
    # K is a dense a x a array of bihomogeneous (2,2) polynomials.
    K_input_bits = a * a * b2 * b2 * Lbits
    # Forms: <=2l+2 dense quadratic forms in m vars + one linear form + weights.
    form_bits = ((2 * l + 2) * (m * (m + 1) // 2) * (2 * (B.bit_length() + 2))
                 + m * (M0p.bit_length() + 2))
    weight_bits = m * (2 * M0p.bit_length() + 2)
    param_bits = 10 * m * (Lbits + B.bit_length() + H.bit_length() + 4)
    I_bits = K_input_bits + form_bits + weight_bits + param_bits

    # Convert stage counts to bit-operation logs.
    component_bits = {}
    total_fm = total_fa = total_inv = 0
    for name, dct in comp.items():
        b = dct["fm"] * f_mul_bits + dct["fa"] * f_add_bits + dct["inv"] * ring_inv_bits
        component_bits[name] = {
            "field_mul": str(dct["fm"]),
            "field_add": str(dct["fa"]),
            "ring_inv": dct["inv"],
            "log2_bit_ops": log2_exactish(max(1, b)),
            "bit_ops": str(b),
        }
        total_fm += dct["fm"]
        total_fa += dct["fa"]
        total_inv += dct["inv"]
    storage_bits = 2 * Lbits * (storage_fields + k_storage_fields) + I_bits
    label_int_bits = (total_levels * n_short * (m + 1) * Lbits)  # conservative O(m) label bookkeeping
    stage_arith_bits = (
        total_fm * f_mul_bits + total_fa * f_add_bits + total_inv * ring_inv_bits
    )
    total_bits = stage_arith_bits + storage_bits + label_int_bits
    route_multiplier = 3 * (d + 1)
    route_bits = total_bits * route_multiplier

    # Useful dense-model lower bounds (literal formal table / K_D row block sizes).
    D_last = 1 << (nonterm - 1)
    bD_last = comb(D_last + 80, 80)
    b2D_last = comb(2 * D_last + 80, 80)
    k_row_block_entries_last = bD_last * b2D_last * b2D_last
    k_row_block_bits_last = k_row_block_entries_last * Lbits
    terminal_one_vector_fields = (c + 1) * bDterm
    terminal_one_vector_bits = terminal_one_vector_fields * Lbits
    terminal_all_vectors_fields = mask_count * (c + 1) * bDterm
    terminal_all_vectors_bits = terminal_all_vectors_fields * Lbits

    # Compare with rho: expected steps ~ sqrt(r) <= sqrt(4p) ~ 2^{p_bits/2}.
    p_bits = p.bit_length()
    rho_group_steps_log2 = p_bits / 2.0
    # Reference bit-cost of one group operation (conservative 32 field mults).
    rho_group_bit_ops_log2 = rho_group_steps_log2 + math.log2(32 * f_mul_bits)
    dense_above_rho = log2_exactish(route_bits) > rho_group_bit_ops_log2

    return {
        "label": label,
        "p": str(p), "p_bits": p_bits, "n": n,
        "schedule": {
            "B": str(B), "B_exp": schedule["B_exp"], "d": d, "l": l,
            "W_l": sc["W_l"], "m": m, "M0_prime": M0p, "H": str(H),
            "nonterminal_levels": nonterm, "total_levels": total_levels,
            "D_last_le_H": str(D_last), "D_terminal_gt_H": str(Dterm),
            "mask_count_2_pow_m": str(mask_count),
            "mask_pairs_naive_4_pow_m": str(4 ** m),
            "shortest_vectors_3_pow_m": str(n_short),
            "c_square_zero": c, "a_coordinates": a,
            "odd_period_bits_upper": period_bits,
            "known_fixture_r": known_fixture_r,
        },
        "V": {
            **vt,
            "V": str(vt["V"]),
            "loose_5f4d_V_bits": base.audited_v_upper(
                B, d, l, W, M0p, m)["V_upper_bits"],
            "tight_le_loose": vt["V"] <= int(base.audited_v_upper(
                B, d, l, W, M0p, m)["V_upper"]),
            "log2_V_scale_unit_diagnostic":
                (l + 1) * math.log2(m * d + 1) + math.log2(B + 1),
        },
        "mask_pruning": {
            **prune,
            "term_pair_box_total": str(total_box_term_pairs),
            "term_pair_box_total_log2": log2_exactish(max(1, total_box_term_pairs)),
            "term_pair_support_upper_total": str(total_support_pair_upper),
            "term_pair_support_upper_total_log2": log2_exactish(max(1, total_support_pair_upper)),
            "term_pair_min_total": str(total_min_term_pairs),
            "term_pair_min_total_log2": log2_exactish(max(1, total_min_term_pairs)),
            "term_pair_min_reduction_vs_box": (
                total_box_term_pairs / total_min_term_pairs
                if total_min_term_pairs else None
            ),
        },
        "wht": {
            "factorization": "e(delta,gamma)=2(mu_a+mu_b-mu_{a xor b})=4 sum w_i a_i b_i; a=delta xor gamma, b=gamma",
            "wht_transform_replaces_4m_pairs": "O(m 2^m) mask adds + 2^m shifted polynomial products",
            "levels_where_wht_beats_direct_under_this_bound": wht_win_levels,
            "nonterminal_levels": nonterm,
            "direct_conv_total_log2": log2_exactish(max(1, direct_conv_total["fm"] * f_mul_bits + direct_conv_total["fa"] * f_add_bits)),
            "wht_conv_total_log2": log2_exactish(max(1, wht_conv_total["fm"] * f_mul_bits + wht_conv_total["fa"] * f_add_bits)),
            "best_conv_total_log2": component_bits["convolution_best"]["log2_bit_ops"],
            "shifted_T_note": "WHT requires T^{2W(a)} shifts of child tables; shifted T-range is 2*sum(w)+2*L2+1, so direct pairing can be cheaper at deep levels where L2 is tiny.",
        },
        "explicit_cost_model": {
            "field_mul_bits": f_mul_bits,
            "field_add_bits": f_add_bits,
            "ring_inv_bits": ring_inv_bits,
            "ring_mul_exact_field_ops": {"mul": 9, "add": 4},
            "ring_add_field_ops": 5,
            "c_square_zero": c,
            "eval_depth_upper": eval_depth,
            "eval_F_field_mul": str(evalF_fm),
            "eval_F_field_add": str(evalF_fa),
            "components": component_bits,
            "storage": {
                "u_table_field_elements": str(storage_fields),
                "k_row_block_field_elements": str(k_storage_fields),
                "u_storage_log2_bits": log2_exactish(max(1, 2 * Lbits * storage_fields)),
                "k_storage_log2_bits": log2_exactish(max(1, 2 * Lbits * k_storage_fields)),
                "input_I_bits": str(I_bits),
                "storage_bits_total": str(storage_bits),
                "storage_log2_bit_ops": log2_exactish(max(1, storage_bits)),
            },
            "label_integer_bookkeeping_bits": str(label_int_bits),
            "total_field_mul": str(total_fm),
            "total_field_add": str(total_fa),
            "total_ring_inv": total_inv,
            "per_box_bit_ops_upper": str(total_bits),
            "per_box_log2_bit_ops_upper": log2_exactish(total_bits),
            "per_box_bit_ops_upper_bits": total_bits.bit_length(),
            "route_multiplier_3_times_d_plus_1": route_multiplier,
            "route_total_bit_ops_upper": str(route_bits),
            "route_total_log2_bit_ops_upper": log2_exactish(route_bits),
            "route_total_bit_ops_upper_bits": route_bits.bit_length(),
        },
        "dense_lower_bounds": {
            "D_last": str(D_last), "D_terminal": str(Dterm),
            "b_D_last_bits": bD_last.bit_length(),
            "b_2D_last_bits": b2D_last.bit_length(),
            "b_D_terminal_bits": bDterm.bit_length(),
            "k_row_block_entries_last_log2": log2_exactish(k_row_block_entries_last),
            "k_row_block_bits_last_log2": log2_exactish(max(1, k_row_block_bits_last)),
            "terminal_one_vector_field_elements_log2": log2_exactish(terminal_one_vector_fields),
            "terminal_one_vector_bits_log2": log2_exactish(max(1, terminal_one_vector_bits)),
            "terminal_all_masks_vector_bits_log2": log2_exactish(max(1, terminal_all_vectors_bits)),
            "note": "literal generic a=81 dense table / K_D row-block size lower bounds; product-frame K4/sparse fusion is a separate structured model",
        },
        "crossover": {
            "rho_expected_group_steps_log2": rho_group_steps_log2,
            "rho_reference_bit_ops_log2": rho_group_bit_ops_log2,
            "route_upper_above_rho": dense_above_rho,
            "route_upper_log2_minus_rho_log2": log2_exactish(route_bits) - rho_group_bit_ops_log2,
            "verdict": (
                "No crossover under literal generic a=81 dense model: explicit "
                "route upper bound is astronomically above rho; dense terminal "
                "vector/K_D row-block lower bounds also exceed rho."
                if dense_above_rho else
                "Literal dense upper bound is below rho; see row for limits."
            ),
        },
        "per_level_compact": per_level_compact,
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--write-json", default=None)
    args = parser.parse_args(argv)
    t0 = time.perf_counter()

    from sympy import isprime, prevprime
    if not isprime(16477):
        raise AssertionError("16477 is not prime")
    cases = [("p16477_15bit", 16477, 16693)]
    for k in (64, 72, 128, 256):
        p = int(prevprime(2 ** k))
        if not isprime(p):
            raise AssertionError(f"prevprime 2^{k} not prime")
        cases.append((f"{k}bit_prevprime", p, None))

    formal_check = base.verify_formal_results()
    proto_cross = base.crosscheck_prototype()
    mask_identity = validate_mask_identities()
    support_validation = validate_support_counts()
    wht_identity = validate_wht_identity()

    rows = [explicit_cost_for_case(lab, p, r) for lab, p, r in cases]

    # Soft sanity / consistency checks recorded in receipt.
    checks = {
        "formal_results_exact": formal_check["stdout_exact_bytes_equal"],
        "prototype_crosscheck": proto_cross["all_match"],
        "mask_e_identities": mask_identity["e_identities_ok"],
        "mask_mitm_exact": mask_identity["mitm_counts_ok"],
        "support_coordinate_counts": support_validation["coordinate_counts_ok"],
        "support_generalized_pairs": support_validation["generalized_pair_counts_ok"],
        "wht_identity_exact": wht_identity["wht_equals_direct"],
        "all_V_tight_le_loose": all(row["V"]["tight_le_loose"] for row in rows),
        "all_naive_above_rho": all(
            row["mask_pruning"]["naive_total_log2"] > row["crossover"]["rho_expected_group_steps_log2"]
            for row in rows
        ),
        "all_route_upper_above_rho": all(
            row["crossover"]["route_upper_above_rho"] for row in rows
        ),
        "all_terminal_vector_lower_above_rho": all(
            row["dense_lower_bounds"]["terminal_one_vector_bits_log2"] >
            row["crossover"]["rho_reference_bit_ops_log2"] for row in rows
        ),
    }

    payload = {
        "gate": "s4-formal-lp-explicit-81",
        "status": (
            "Explicit dense-model upper bound and dense-table lower bounds "
            "computed at 15/64/72/128/256-bit; all are far above rho. "
            "No 256-bit crossover under literal generic a=81 dense model. "
            "Frontier structured/fusion 256-bit cost remains Blocked pending "
            "full 81-coordinate instantiation."
        ),
        "answer_in_one_line": (
            "The mask-pair bound can be pruned exactly by e<=L_D and structurally "
            "by a coboundary XOR/Walsh-Hadamard transform (4^m -> O(m 2^m)); "
            "literal dense a=81 per-box log2 bit-op upper bounds are about "
            + "/".join(str(int(round(row["explicit_cost_model"]["per_box_log2_bit_ops_upper"])))
                       for row in rows[0:1] + rows[3:5] if row["p_bits"] in (15, 128, 256))
            + " at 15/128/256-bit; no crossover."
        ),
        "input_sha256": {
            "formal.tex": base.sha256_file(FORMAL_TEX),
            "formal-results.txt": base.sha256_file(FORMAL_RESULTS),
            "check_formal.py": base.sha256_file(CHECK_FORMAL),
            "s4_formal_lp_scaling_gate.py": base.sha256_file(
                HERE / "s4_formal_lp_scaling_gate.py"),
        },
        "baseline_correction": (
            "e3b2b8a's 7231x r^2 route and _apply_kd 2946x r^2 are legacy "
            "integrated-path baseline only, not the 47755f8/fusion frontier."
        ),
        "formal_results_verification": formal_check,
        "prototype_crosscheck": proto_cross,
        "checks": checks,
        "mask_identity_validation": mask_identity,
        "support_count_validation": support_validation,
        "wht_identity_validation": wht_identity,
        "rows": rows,
        "operation_model": {
            "ring": "R=Fp+eps_1..eps_4, eps_i eps_j=0, c=4; ring mul=9 field mul+4 field add, ring add=5 field add",
            "bit_cost": "schoolbook field mul <= 2L^2+L bits, field add <=2L bits; L=ceil(log2 p)",
            "V": "explicit V_tight from per-form Section 4.2 radii and 2l+2 quadratic +1 linear +1 Y labels",
            "K_D": "literal Section 2.1 dense row-block construction/multiplication; min(2^m,b_D) row blocks worst case",
            "Fdouble": "direct dense pair method and shifted coboundary WHT option; per-level min bit cost is used as explicit upper bound",
            "storage": "dense U tables within box volume V per T-degree plus K row-block storage; read/write bit cost included",
            "preprocessing_excluded": "Schoof point count, residue-weight solve and geometry outside formal table/K_D recursion are additional costs not included in this box/table upper bound",
            "comparison": "rho group operations log2 ~ p_bits/2; group op discounted to log2(32*(2L^2+L)) bits for a conservative bit-op comparison",
        },
        "gaps": [
            "Literal formal K_D row-block construction is D^{240}-scale; the product-frame K4/jet-CP optimization is a different structured algorithm and is not in the generic a=81 theorem.",
            "WHT structural mask transform requires dense shifted T-degree range ~2*sum(w)+2*L2+1; at deep levels direct pairing can be cheaper, so our per-level min is used.",
            "Preprocessing outside the formal table recursion (Schoof point counting, Section 3 residue weights, geometry/frames, final lattice search) is not included in the explicit per-box bit count.",
            "Formal theorem's O_a(1) and Fvol constants are replaced here by a conservative explicit dense model; tighter explicit constants and sparse/factorized implementations remain open.",
            "Frontier current code (47755f8 jet-CP and active contraction-fusion task) has finite exact parity only for small curves/cutoffs; no full 81-coordinate 15/64/128/256-bit execution exists.",
        ],
        "next_implementation_gate": (
            "Instantiate the product-frame/jet-CP contraction-fusion provider at the "
            "actual 81-coordinate formal schedule with the shifted-WHT or shift-pruned "
            "mask loop, and measure total bit cost + exact output on p=16477 and one "
            "64/128/256-bit standardized curve; until then only dense-model bounds exist."
        ),
        "tool_versions": base.get_tool_versions(),
        "wall_seconds": time.perf_counter() - t0,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "child_peak_rss_kib": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        "limits": [
            "Explicit cost is a conservative dense-model upper bound (schoolbook arithmetic, dense boxes, literal K_D construction), not a tight benchmark.",
            "Lower bounds are table/K_D row-block size bounds under the literal generic a=81 formal algorithm; product-frame/sparse optimizations are separate.",
            "Mask WHT factorization is exact but cost depends on shifted T range; per-level min with direct pairing is reported.",
            "No asymptotic, 100x, or 256-bit cryptographic-break claim.",
        ],
    }
    payload["receipt_sha256"] = hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    text = json.dumps(payload, indent=2, sort_keys=True)
    if args.write_json:
        Path(args.write_json).write_text(text + "\n")
    else:
        print(text)
    if not all(checks.values()):
        print("FAILED CHECKS: " +
              ", ".join(k for k, v in checks.items() if not v), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
