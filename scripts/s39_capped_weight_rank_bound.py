#!/usr/bin/env python3
"""Exact norm-slice rank bound for the p64 capped S133 weight.

Let M_a(s) count signed eleven-digit halves congruent to s mod r with
squared norm a.  Then

    g(s,h) = sum_{a+b <= 90112} M_a(s) M_b(h)
           = M^T P M,

where P is the prefix/triangular cap kernel.  Hence
rank(g) <= number of reachable half norms <= 90113.

The script verifies the half-norm reachability bound exactly with a
bitset convolution of the allowed digit-square set.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path


P = 9223372037854778803
R = 9223372043186831161
CAP = 22 * 64 * 64
HALF_DIGITS = 11


def run() -> dict:
    digit_squares = sorted(
        {digit * digit for digit in range(64)}
        | {digit * digit for digit in range(129, 193)}
    )
    limit = (1 << (CAP + 1)) - 1
    reachable = 1
    for _ in range(HALF_DIGITS):
        following = 0
        for square in digit_squares:
            following |= (reachable << square) & limit
        reachable = following
    distinct_norms = reachable.bit_count()
    if distinct_norms != CAP + 1:
        raise AssertionError(
            ("unexpected half norm count", distinct_norms, CAP + 1)
        )
    return {
        "task": "s39-capped-weight-rank-bound",
        "p": P,
        "r": R,
        "cap": CAP,
        "half_digits": HALF_DIGITS,
        "distinct_allowed_digit_squares": len(digit_squares),
        "reachable_half_norms": distinct_norms,
        "rank_g_upper_bound": distinct_norms,
        "rank_bound_log2": math.log2(distinct_norms),
        "rank_bound_vs_r_ratio_log2": math.log2(R / distinct_norms),
        "identity": (
            "g(s,h)=sum_{a+b<=90112} M_a(s)M_b(h)=M^T P M"
        ),
        "scope": (
            "Exact rank upper bound for the p64 capped weight matrix; the "
            "remaining problem is evaluating the weighted frame contraction."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    result = run()
    text = json.dumps(result, indent=2) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
