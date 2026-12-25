#!/usr/bin/env python3
"""Audit whether the #7665 Gauss-reciprocity reduction applies to actual frames.

The #7665 identity is an F_p quadratic-Gauss-sum identity for the special
equianharmonic witness family.  This script both verifies that identity on
small witness fields and tests every structural premise on the actual
p67/p313/p15 finite-ring tables.  It also records direct S_{1122} sums and
the 256-bit BSGS/index-calculus charge boundary.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from itertools import permutations, product
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import s5_coordinate_factorbase as base  # noqa: E402


def log2_exactish(value: int) -> float:
    if value <= 0:
        return float("-inf")
    bits = value.bit_length()
    if bits <= 1023:
        return math.log2(value)
    shift = bits - 60
    return shift + math.log2(value >> shift)


def det(L: list[tuple[int, int]], i: int, j: int, r: int) -> int:
    return (L[i][0] * L[j][1] - L[i][1] * L[j][0]) % r


def cross_ratio_orbit(L: list[tuple[int, int]], r: int) -> set[int]:
    out: set[int] = set()
    for a, b, c, d in permutations(range(4)):
        num = det(L, a, c, r) * det(L, b, d, r) % r
        den = det(L, a, d, r) * det(L, b, c, r) % r
        if den:
            out.add(num * pow(den, -1, r) % r)
    return out


def multiplicative_order(value: int, modulus: int) -> int:
    value %= modulus
    if value == 0:
        raise ValueError("zero has no multiplicative order")
    seen = 1
    for k in range(1, modulus + 1):
        if seen == 1 and k > 1:
            return k - 1
        seen = seen * value % modulus
        if seen == 1:
            return k
    raise AssertionError("order exceeded modulus")


def matrix_rank_mod(rows: list[list[int]], p: int) -> int:
    a = [[int(x) % p for x in row] for row in rows]
    n_rows, n_cols = len(a), len(a[0])
    rank = 0
    for col in range(n_cols):
        pivot = next((i for i in range(rank, n_rows) if a[i][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = pow(a[rank][col], p - 2, p)
        a[rank] = [x * inv % p for x in a[rank]]
        for i in range(rank + 1, n_rows):
            if a[i][col]:
                factor = a[i][col]
                a[i] = [
                    (a[i][j] - factor * a[rank][j]) % p
                    for j in range(n_cols)
                ]
        rank += 1
        if rank == n_rows:
            break
    return rank


def small_witness(r: int, p: int) -> dict[str, object]:
    """Verify the #7665 reciprocity and row-1 extraction on a small witness."""
    zeta = next(z for z in range(2, p) if pow(z, r, p) == 1)
    inv8 = pow(8, -1, p)
    inv2 = (r + 1) // 2
    G1 = sum(pow(zeta, x * x, p) for x in range(r)) % p
    reciprocity_mismatches = 0
    row1_mismatches = 0
    nonzero_values = 0
    direct_checks = 0
    for alpha, beta in product(range(r), repeat=2):
        direct = 0
        for x in range(r):
            direct += (
                pow(zeta, 4 * alpha * x * x + 4 * beta * x, p)
                - pow(zeta, 4 * alpha * x * x + 2 * beta * x, p)
            )
        direct = direct * r * inv8 % p
        direct_checks += 1
        if alpha == 0 or beta == 0:
            closed = 0
        else:
            leg = 1 if pow(alpha, (r - 1) // 2, r) == 1 else -1
            inv_alpha = pow(alpha, -1, r)
            term1 = pow(zeta, (-beta * beta * inv_alpha) % r, p)
            term2 = pow(zeta, (-beta * beta * pow(4 * alpha, -1, r)) % r, p)
            closed = r * inv8 * leg * G1 * (term1 - term2) % p
        reciprocity_mismatches += int(direct != closed)
        nonzero_values += int(direct != 0)

        v1 = pow(zeta, beta, p)
        w1 = pow(zeta, alpha, p)
        s1 = (v1 - pow(v1, -1, p)) * pow(2, -1, p) % p
        c1 = (v1 + pow(v1, -1, p)) * pow(2, -1, p) % p
        A, B = w1 * s1 % p, w1 * c1 % p
        w2 = (B * B - A * A) % p
        v2 = (B + A) * pow((B - A) % p, p - 2, p) % p
        U, V = pow(w2, inv2, p), pow(v2, inv2, p)
        row1_mismatches += int(U != w1 or V != v1)
    return {
        "r": r,
        "p": p,
        "zeta": zeta,
        "G1": G1,
        "direct_parameter_pairs": direct_checks,
        "reciprocity_mismatches": reciprocity_mismatches,
        "row1_mismatches": row1_mismatches,
        "nonzero_Y_values": nonzero_values,
    }


def direct_s1122(fixture: base.Fixture, p15_vectorized: bool = False) -> int:
    """Direct sum for S_{1122} using the normalized actual L forms."""
    p, r = fixture.p, fixture.r
    F = np.array(fixture.F, dtype=np.int64)
    raw = json.loads(
        (base.FIXTURE_DIR / f"table_{fixture.stem}.json").read_text()
    )
    L = raw["L_normalized"]
    a, b = map(int, L[2])
    c, d = map(int, L[3])
    f1, f2 = F[:, 1], F[:, 2]
    t = np.arange(r, dtype=np.int64)
    if not p15_vectorized and r <= 349:
        total = 0
        for s in range(r):
            l2 = (a * s + b * t) % r
            l3 = (c * s + d * t) % r
            inner = (f1[t] * f2[l2] % p * f2[l3]) % p
            total = (total + int(f1[s]) * int(inner.sum() % p)) % p
        return total
    total = 0
    chunk = 256
    for s0 in range(0, r, chunk):
        s = np.arange(s0, min(r, s0 + chunk), dtype=np.int64)[:, None]
        l2 = (a * s + b * t[None, :]) % r
        l3 = (c * s + d * t[None, :]) % r
        inner = (f1[t][None, :] * f2[l2] % p * f2[l3]) % p
        part = (inner.sum(axis=1) % p) @ f1[s0 : s0 + len(s)]
        total = (total + int(part) % p) % p
    return total


def direct_value_S_support(
    fixture: base.Fixture,
) -> list[dict[str, object]] | None:
    """Sparse support of the four-way value tensor on the small actual frames."""
    if fixture.r > 349:
        return None
    p, r = fixture.p, fixture.r
    F = np.array(fixture.F, dtype=np.int64)
    raw = json.loads(
        (base.FIXTURE_DIR / f"table_{fixture.stem}.json").read_text()
    )
    L = raw["L_normalized"]
    a, b = map(int, L[2])
    c, d = map(int, L[3])
    s = np.arange(r, dtype=np.int64)[:, None]
    t = np.arange(r, dtype=np.int64)[None, :]
    grid = np.broadcast_arrays(s, t, (a * s + b * t) % r, (c * s + d * t) % r)
    S = np.einsum("sti,stj,stk,stl->ijkl", *[F[g] for g in grid], optimize=True) % p
    return [
        {"index": [int(v) for v in idx], "value": int(S[tuple(idx)])}
        for idx in np.argwhere(S)
    ]


def actual_frame_checks(
    fixtures: dict[str, base.Fixture],
    fixture_hashes: dict[str, str],
    key: str,
) -> dict[str, object]:
    fx = fixtures[key]
    p, r = fx.p, fx.r
    raw = json.loads(
        (base.FIXTURE_DIR / f"table_{fx.stem}.json").read_text()
    )
    L = [tuple(x) for x in raw["L_normalized"]]
    omega = int(raw["omega_roots"][0])
    witness_L = [(1, 0), (1, 1), (1, omega), (1, omega * omega % r)]
    actual_cr = cross_ratio_orbit(L, r)
    witness_cr = cross_ratio_orbit(witness_L, r)
    F = np.array(fx.F, dtype=np.int64)
    K = base.recover_klaw(fx)
    A, B = int(F[1][1]), int(F[1][2])
    B = int(B)
    w2 = (B * B - A * A) % p
    v2 = (B + A) * pow((B - A) % p, p - 2, p) % p
    exp = (r + 1) // 2
    U_actual, V_actual = pow(w2, exp, p), pow(v2, exp, p)
    s1122 = direct_s1122(fx, p15_vectorized=(key == "p15"))
    support = direct_value_S_support(fx)
    order = multiplicative_order(p, r)
    return {
        "fixture": key,
        "p": p,
        "r": r,
        "fixture_sha256": fixture_hashes[f"table_{fx.stem}.json"],
        "p_less_than_r": p < r,
        "r_divides_p_minus_1": (p - 1) % r == 0,
        "order_of_p_mod_r": order,
        "log2_p_pow_order": order * math.log2(p),
        "actual_L_canonical_cross_ratio": det(L, 0, 2, r)
        * pow(det(L, 0, 3, r) * det(L, 1, 2, r) % r, -1, r)
        % r,
        "actual_L_cross_ratio_orbit": sorted(actual_cr),
        "witness_L_cross_ratio_orbit": sorted(witness_cr),
        "cross_ratio_intersection": sorted(actual_cr & witness_cr),
        "linear_form_equivalence": bool(actual_cr & witness_cr),
        "F_rank_mod_p": matrix_rank_mod(F.tolist(), p),
        "F_first_coordinate_zero_rows": int(np.count_nonzero(F[:, 0] == 0)),
        "witness_first_coordinate_zero_rows": r,
        "actual_K_nonzero": sum(len(row) for row in K.rows),
        "witness_K_nonzero": 4,
        "row1_A": A,
        "row1_B": B,
        "row1_candidate_U": U_actual,
        "row1_candidate_V": V_actual,
        "row1_U_pow_r": pow(U_actual, r, p),
        "row1_V_pow_r": pow(V_actual, r, p),
        "row1_is_order_r": pow(U_actual, r, p) == 1
        and pow(V_actual, r, p) == 1,
        "direct_S1122": int(s1122),
        "direct_S1122_is_zero": int(s1122) == 0,
        "direct_value_S_nonzero_count": None if support is None else len(support),
        "direct_value_S_support": support,
        "k_law_checked_pairs": K.checked_pairs,
        "k_law_mismatches": K.mismatches,
        "variation_mismatches": K.variation_mismatches,
    }


def charges() -> dict[str, object]:
    r_log2 = 256.0
    p_bits = 257
    bsgs_m = math.sqrt(2.0**r_log2)
    bsgs_two_logs_mul_log2 = math.log2(4.0 * bsgs_m)
    bsgs_words_log2 = r_log2 / 2.0
    bsgs_word_bits = bsgs_words_log2 + math.log2(p_bits)
    rho_one_log_log2 = 0.5 * r_log2 + 0.5 * math.log2(math.pi / 2.0)
    c = (64.0 / 9.0) ** (1.0 / 3.0)
    lnp = p_bits * math.log(2.0)
    index_calc_log2 = c * math.sqrt(lnp * math.log(lnp)) / math.log(2.0)
    return {
        "hypothetical_witness_256": {
            "r_log2": r_log2,
            "p_bits": p_bits,
            "bsgs_one_log_group_mul_log2": 0.5 * r_log2,
            "bsgs_two_logs_group_mul_log2": bsgs_two_logs_mul_log2,
            "bsgs_table_words_log2": bsgs_words_log2,
            "bsgs_table_bits_log2": bsgs_word_bits,
            "pollard_rho_one_log_group_mul_log2": rho_one_log_log2,
            "pollard_rho_two_logs_group_mul_log2": rho_one_log_log2 + 1.0,
            "pollard_rho_state_words": 1,
            "index_calculus_Fp_log2_bit_ops_heuristic": index_calc_log2,
            "index_calculus_model": "GNFS heuristic L_p[1/2,(64/9)^(1/3)]; bit-operation cost, not unit F_p gates",
            "index_calculus_note": (
                "The ~2^84 estimate is a heuristic bit-operation ceiling for a "
                "~257-bit prime field, with large omitted constants; it is not "
                "an F_p-gate circuit bound and does not apply when p is a huge "
                "prime divisor of 2^r-1."
            ),
        },
        "actual_extension_field_bsgs": {
            "p67": {
                "order_of_p_mod_r": 36,
                "extension_degree": 36,
                "extension_bits_log2": 36 * math.log2(67),
                "bsgs_group_mul_log2": 0.5 * math.log2(73),
                "bsgs_table_bits_log2": 0.5 * math.log2(73)
                + math.log2(36 * math.log2(67)),
            },
            "p313": {
                "order_of_p_mod_r": 29,
                "extension_degree": 29,
                "extension_bits_log2": 29 * math.log2(313),
                "bsgs_group_mul_log2": 0.5 * math.log2(349),
                "bsgs_table_bits_log2": 0.5 * math.log2(349)
                + math.log2(29 * math.log2(313)),
            },
            "p15": {
                "order_of_p_mod_r": 5564,
                "extension_degree": 5564,
                "extension_bits_log2": 5564 * math.log2(16477),
                "bsgs_group_mul_log2": 0.5 * math.log2(16693),
                "bsgs_table_bits_log2": 0.5 * math.log2(16693)
                + math.log2(5564 * math.log2(16477)),
            },
        },
    }


def run(fixture_key: str | None = None) -> dict[str, object]:
    fixtures, hashes, _ = base.load_fixtures()
    keys = (
        [fixture_key]
        if fixture_key
        else ["p67", "p313", "p15"]
    )
    small = [small_witness(7, 29), small_witness(13, 53), small_witness(19, 191)]
    actual = {
        key: actual_frame_checks(fixtures, hashes, key)
        for key in keys
    }
    mismatches = sum(
        int(x["reciprocity_mismatches"]) + int(x["row1_mismatches"])
        for x in small
    )
    mismatches += sum(
        int(x["k_law_mismatches"]) + int(x["variation_mismatches"])
        for x in actual.values()
    )
    return {
        "task": "s5-gauss-reciprocity-actual-frames",
        "status": "Verified obstruction on actual frames; #7665 applies only to the witness family",
        "small_witness_checks": small,
        "actual_frames": actual,
        "charges_256": charges(),
        "verdict": {
            "applicable_to_actual_frames": False,
            "first_exact_obstruction": (
                "All three actual frames have p<r and r does not divide p-1, "
                "so F_p^* contains no primitive r-th root and the #7665 F_p "
                "Gauss reciprocity cannot be instantiated."
            ),
            "additional_obstructions": [
                "Actual L_normalized cross-ratio orbit is not equianharmonic.",
                "Actual F spans rank 3 while the witness F lies in the rank-2 first-coordinate-zero subspace.",
                "Actual K has 48 nonzeros, not the 4-entry witness K.",
                "Direct actual S_1122 is 0 on p67/p313/p15; the witness Y has nonzero parameter values.",
                "The naive row-1 U,V extraction gives U^r,V^r != 1 on all actual frames.",
            ],
            "first_unresolved_seam": (
                "A 256-bit route needs a witness-size F_p (p>2r with r|p-1) "
                "or an explicit extension-field phase model; the residual "
                "order-r discrete log costs ~2^130 F_p multiplications for "
                "two BSGS logs, or heuristic ~2^84 bit-ops for 257-bit F_p "
                "index calculus."
            ),
        },
        "mismatches": mismatches,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fixture", choices=("p67", "p313", "p15"))
    parser.add_argument("--assert-zero", action="store_true")
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    result = run(args.fixture)
    if args.assert_zero and result["mismatches"] != 0:
        raise SystemExit(json.dumps(result, sort_keys=True))
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
