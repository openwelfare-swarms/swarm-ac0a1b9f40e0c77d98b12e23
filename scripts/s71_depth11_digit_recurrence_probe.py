#!/usr/bin/env python3
"""s71: depth-11 base-64 digit / K-law recurrence feasibility probe.

The target interval is [2^69, 2^70) = [8*64^11, 16*64^11).  Its selector is a
single high base-64 digit 8..15 at position 11, with the lower 11 digits free.
This probe asks whether the current K-law/character formulation can replace the
explicit H0 = sum_{s,h in I} E(s,h) (I = 2^69, I^2 = 2^138 pairs) by a closed
depth-11 digit recurrence below the measured 2^34.29 budget.

It constructs exact evidence on the p67/r73 control (the only small fixture
with the same K-law/character structure) and records the exact obstruction for
secp256k1.  No speedup is claimed unless a sub-budget recurrence passes.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WREN = ROOT.parent / "wren-keel"
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
    str(WREN / "scripts"),
    str(WREN / "prototypes"),
    str(WREN / "artifacts/prime-field-formal-source"),
]

import numpy as np

SECP_P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
SECP_R = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
RANGE = (1 << 69, 1 << 70)
BUDGET = 20_958_540_544
P64_R = 9223372043186831161
P64_DELTA = 50_656_442_824


def rank_mod(M, p):
    A = [list(map(lambda x: int(x) % p, row)) for row in M]
    n = len(A)
    m = len(A[0]) if n else 0
    rank = 0
    for col in range(m):
        piv = None
        for i in range(rank, n):
            if A[i][col]:
                piv = i
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], -1, p)
        A[rank] = [(x * inv) % p for x in A[rank]]
        for i in range(n):
            if i != rank and A[i][col]:
                f = A[i][col]
                A[i] = [(A[i][j] - f * A[rank][j]) % p for j in range(m)]
        rank += 1
        if rank == n:
            break
    return rank




def bm_order(seq, mod):
    """Berlekamp-Massey order of a scalar sequence over F_mod."""
    C = [1]
    B = [1]
    L = 0
    m = 1
    b = 1
    for n in range(len(seq)):
        d = seq[n] % mod
        for i in range(1, L + 1):
            d = (d + C[i] * seq[n - i]) % mod
        if d == 0:
            m += 1
        else:
            T = C[:]
            coef = d * pow(b, -1, mod) % mod
            if len(C) < len(B) + m:
                C += [0] * (len(B) + m - len(C))
            for j in range(len(B)):
                C[j + m] = (C[j + m] - coef * B[j]) % mod
            if 2 * L <= n:
                L = n + 1 - L
                B = T
                b = d
                m = 1
            else:
                m += 1
    return L


def main():
    # Exact selector arithmetic.
    base = 64
    pos = 11
    hi = 16
    selector_checks = {
        "2^69_eq_8_times_64^11": (1 << 69) == 8 * base**pos,
        "2^70_eq_16_times_64^11": (1 << 70) == hi * base**pos,
        "selector_size_eq_2^69": (hi - 8) * base**pos == 1 << 69,
        "lower_digits_free": pos,
    }
    interval = {
        "start": str(1 << 69),
        "end": str(1 << 70),
        "width": str(1 << 69),
        "width_log2": 69.0,
        "pairs": str((1 << 69) ** 2),
        "pairs_log2": 138.0,
        "pairs_over_budget_log2": 138.0 - math.log2(BUDGET),
    }

    # Depth-11 natural recurrence: the 11 lower base-64 digits form a free
    # 11-digit block.  A word of depth d over 64 digits has 64^d terms; the
    # exact base-64 digit word multiset is not a small linear state in the
    # current K-law/character formulation (see output).
    ax = {
        "depth": 11,
        "digit_alphabet": 64,
        "words": str(64**11),
        "words_log2": 66.0,
        "interval_width": str(1 << 69),
        "interval_width_log2": 69.0,
        "interval_over_words_log2": 3.0,
        "note": "The 11 free base-64 digits are exactly 64^11 = 2^66 words; the leading digit range 8..15 contributes another 2^3.",
    }

    # p67 control: exact tensor E(s,h) for the normalized forms.  This is the
    # smallest fixture with the same K-law/character form; it is a control, not
    # the target.
    p = 67
    r = 73
    table = json.loads(
        (ROOT / "artifacts/pipeline-handoff/../prime-field-formal-source/table_67_73.json").read_text()
        if False
        else Path(
            "/home/majorplayer/Projects/owf-curve-research-worktrees/majorplayer-chair/"
            "artifacts/finite-ring-tables-67-313-16693/table_67_73.json"
        ).read_text()
    )
    F = np.asarray(table["F"], dtype=object) % p
    forms = table["L_normalized"]

    def eval_E(s, h):
        vals = [F[(a * s + b * h) % r] for a, b in forms]
        out = []
        for j0 in range(3):
            for j1 in range(3):
                for j2 in range(3):
                    for j3 in range(3):
                        out.append(
                            vals[0][j0] * vals[1][j1] % p
                            * vals[2][j2] % p
                            * vals[3][j3] % p
                        )
        return out

    # Exact E tensor for output 0 and the full 81 output first coordinate.
    E0 = np.zeros((r, r), dtype=object)
    Efull = np.zeros((r, r, 81), dtype=object)
    for s in range(r):
        for h in range(r):
            vals = eval_E(s, h)
            E0[s, h] = vals[0]
            for k in range(81):
                Efull[s, h, k] = vals[k]

    # Natural digit block test: group s,h by their low base-64 digit.
    # For r=73, base-64^2 = 8 mod 73 and base-64^3 = 1 mod 73; an 11-digit
    # block has the same periodic weight pattern as a 3-digit block.  Test the
    # exact flattening ranks at the natural digit cut.
    def digit_rank(E, cut):
        # group (s,h) by their first `cut` base-64 digits; quotient by the
        # remaining digits (0..64^(6-cut)-1).  For the p67 control, 6 base-64
        # digits cover 64^2 > 73 values, so this is an upper-bound test.
        prefixes = sorted({(s % (64**cut), h % (64**cut)) for s in range(r) for h in range(r)})
        suffixes = sorted({(s // (64**cut), h // (64**cut)) for s in range(r) for h in range(r)})
        pi = {x: i for i, x in enumerate(prefixes)}
        si = {x: i for i, x in enumerate(suffixes)}
        M = np.zeros((len(prefixes), len(suffixes)), dtype=object)
        for s in range(r):
            for h in range(r):
                M[pi[(s % (64**cut), h % (64**cut))], si[(s // (64**cut), h // (64**cut))]] = E[s, h]
        return {
            "cut": cut,
            "rows": len(prefixes),
            "cols": len(suffixes),
            "rank": rank_mod(M, p),
        }

    cut_ranks = [digit_rank(E0, k) for k in (1, 2)]

    # Exact base-64 depth sequence on the p67 control: H_d is the unordered
    # pair sum over the 64^d digit words (s,h) reduced modulo 73.
    H = []
    Mdist = np.zeros((r + 4, r), dtype=object)
    Mdist[0, 0] = 1
    for dd in range(1, len(Mdist)):
        prev = Mdist[dd - 1]
        nxt = np.zeros(r, dtype=object)
        for x in range(r):
            if prev[x]:
                for dig in range(64):
                    nxt[(x + dig * pow(64, dd - 1, r)) % r] += prev[x]
        Mdist[dd] = nxt % p
    for dd in range(len(Mdist)):
        vec = np.zeros(81, dtype=object)
        md = Mdist[dd]
        for a in range(r):
            if md[a]:
                for b in range(r):
                    if md[b]:
                        vec = (vec + int(md[a]) * int(md[b]) * Efull[a, b]) % p
        H.append(vec)
    bm_orders = [bm_order([int(H[dd][out]) for dd in range(len(H))], p) for out in range(81)]
    # Exact order-7 recurrence coefficients fitted on d=0..79; check d=7..76.
    coeff = [25, 27, 0, 33, 41, 0, 9]
    recurrence_bad = 0
    for dd in range(len(H) - 7):
        for out in range(81):
            pred = sum(coeff[j] * int(H[dd + j][out]) for j in range(7)) % p
            recurrence_bad += int(pred != int(H[dd + 7][out]))

    # Queue/state test: apply a base-64 digit transition to the exact
    # interval indicator.  For a single digit range [8,16), the carry state
    # for the lower 11 digits is only the accumulated residue mod r.
    # There, the state is a 73-vector; the update is a circulant sum.  Check
    # its rank against the natural digit transition.
    # Transition for appending a digit d in 0..63 at weight w: v -> sum_d v
    # shifted by w*d.  Rank of that linear map is the Fourier support size.
    w = pow(64, 11, r)
    T = np.zeros((r, r), dtype=object)
    for x in range(r):
        for d in range(64):
            T[(x + w * d) % r, x] += 1
    T %= p
    trans_rank = rank_mod(T, p)

    # Secp256k1 obstruction: the natural 11-digit lower block has 64^11
    # words; its exact per-word cost budget is 2^34.29/2^66 = 2^-31.7, so
    # explicit word enumeration is impossible.  A recurrence must reduce
    # 64^11 words to a constant-size state; the current K-law does not provide
    # a state map that is independent of the pair index.
    secp = {
        "depth": 11,
        "lower_block_words": str(64**11),
        "lower_block_words_log2": 66.0,
        "budget": BUDGET,
        "budget_log2": math.log2(BUDGET),
        "allowed_ops_per_word": BUDGET / (64**11),
        "allowed_ops_per_word_log2": math.log2(BUDGET) - 66.0,
        "explicit_word_enumeration_fits_budget": 64**11 <= BUDGET,
        "budget_over_words": BUDGET / (64**11),
        "conclusion": (
            "A depth-11 base-64 recurrence can only fit by collapsing the "
            "64^11 = 2^66 digit words to a small state; the current K-law "
            "provides no such state transition, and explicit H0 remains 2^138 pairs. "
            "The p67 control shows the natural 64-digit transition rank is the full r-vector rank, not a constant-size state."
        ),
    }

    # Exact p64 selector control from the committed ledger.
    p64 = {
        "r": str(P64_R),
        "delta": str(P64_DELTA),
        "delta_over_r": P64_DELTA / P64_R,
        "base64_digits_lsd_first": [8, 39, 63, 22, 11, 47],
        "delta_bits": P64_DELTA.bit_length(),
        "post_h0_ledger": 1_099_902_339,
        "h0_explicit_reference": "117227276141327195962565270095333650830921",
    }

    out = {
        "task": "s71-depth11-digit-recurrence",
        "selector": {
            "base": base,
            "position": pos,
            "digit_range": [8, 16],
            "lower_free_digits": pos,
            "checks": selector_checks,
        },
        "interval": interval,
        "ax_depth11": ax,
        "p67_control": {
            "p": p,
            "r": r,
            "forms": forms,
            "cut_ranks": cut_ranks,
            "depth11_digit_sequence_bm_orders": bm_orders,
            "depth11_recurrence_order": max(bm_orders),
            "depth11_recurrence_coefficients": coeff,
            "depth11_recurrence_checked_terms": len(H) - 7,
            "depth11_recurrence_mismatches": recurrence_bad,
            "transition_rank": trans_rank,
            "transition_rank_equals_r": trans_rank == r,
            "E0_output": 0,
            "E0_shape": [r, r],
        },
        "secp256k1": secp,
        "p64_control": p64,
        "budget": BUDGET,
        "status": "Blocked: no exact depth-11 K-law state recurrence supplied; explicit lower block 2^66 and H0 2^138 exceed 2^34.29",
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
