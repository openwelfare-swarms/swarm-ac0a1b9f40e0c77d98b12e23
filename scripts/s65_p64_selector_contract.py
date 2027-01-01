#!/usr/bin/env python3
"""Exact p64 final-output selector reduction for s65.

After the auxiliary cancellation, the two-axis residue weight is

    n(s) n(h),  n(t) = 7 + [0 <= t < B],
    B = 64^11 - 7 r = r - Delta.

Therefore

    n(s)n(h) = 64 - 8 I(s) - 8 I(h) + I(s) I(h),

where I(t) is the indicator of the short terminal interval [r-Delta, r).
The deficit has only six base-64 digits.  This script certifies those
identities and the p64 normalized-form alignment used by the direct graph.
"""

from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
P = 9223372037854778803
R = 9223372043186831161
POWER = 64**11
B = POWER - 7 * R
DELTA = R - B
TOP_BIT = 1 << 63


def base_digits(value: int, base: int = 64) -> list[int]:
    digits = []
    while value:
        digits.append(value % base)
        value //= base
    return digits


def main() -> None:
    assert POWER == 8 * TOP_BIT
    assert DELTA == 8 * (R - TOP_BIT)
    assert R == TOP_BIT + 6332055353
    assert B == 9223371992530388337
    assert DELTA == 50656442824
    digits = base_digits(DELTA)
    assert digits == [8, 39, 63, 22, 11, 47]
    assert DELTA < 64**6 <= 64**7

    # The four normalized forms and their alignment are read from the
    # independent s15 p64 alignment receipt.
    alignment = json.loads(
        (ROOT / "reports/s15-64bit-alignment.json").read_text()
    )
    assert alignment["p"] == P and alignment["r"] == R
    forms = alignment["normalized_forms"]
    c, d = alignment["c"], alignment["d"]
    assert forms == [[1, 0], [0, 1], [c, d], [d, (-c) % R]]
    assert (c * c + d * d + 1) % R == 0
    assert alignment["conic_identity"]
    assert alignment["signed_scalar_stabilizer_order"] == 24
    gen = alignment["general_alignment"]
    assert gen["lambda"] == 1
    assert (1 + gen["lambda"] * gen["mu"] +
            (gen["lambda"] - gen["mu"]) * d) % R == 0
    assert gen["u_is_A_z"] and gen["z_is_B_v_plus_C_w"]

    # Pointwise check of the selector identity on boundary representatives
    # from all four regions.
    samples = [0, 1, B - 1, B, R - 1, R - DELTA, R - DELTA - 1]
    pairs = []
    for s in samples:
        for h in samples:
            n_s = 7 + int(0 <= s < B)
            n_h = 7 + int(0 <= h < B)
            i_s = int(B <= s < R)
            i_h = int(B <= h < R)
            direct = n_s * n_h
            decomposed = 64 - 8 * i_s - 8 * i_h + i_s * i_h
            assert direct == decomposed
            pairs.append({
                "s": s,
                "h": h,
                "weight": direct,
                "constant": 64,
                "row_correction": -8 * i_s,
                "column_correction": -8 * i_h,
                "corner": i_s * i_h,
            })

    result = {
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "base64_power": POWER,
        "B": B,
        "deficit": DELTA,
        "deficit_base64_digits": digits,
        "deficit_digit_count": 6,
        "n_rule": "7 + [0 <= t < B] = 8 - [B <= t < r]",
        "weight_decomposition": (
            "n(s)n(h) = 64 - 8 I(s) - 8 I(h) + I(s)I(h), "
            "I(t) = [r-Delta <= t < r]"
        ),
        "normalized_forms": forms,
        "form_checks": {
            "c2_plus_d2_plus_1_mod_r": 0,
            "alignment_lambda": 1,
            "alignment_mu": gen["mu"],
            "u_is_A_z": True,
            "z_is_B_v_plus_C_w": True,
        },
        "boundary_pairs": pairs,
        "scope": (
            "Exact reduction of the p64 selector to one constant "
            "complete-period term, two equal short-strip terms, and one "
            "short box. The strip and corner dimensions have six base-64 "
            "digits. No gate-count claim below the s65 ceiling is made yet."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
