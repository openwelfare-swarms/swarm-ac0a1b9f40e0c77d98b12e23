#!/usr/bin/env python3
"""Exact p64 S133 signed-weight samples over the 22 base-64 digits.

The c_R-weighted S133 transfer collapses to the signed digit support

    prod_i ([0 <= d_i < 64] - [129 <= d_i < 192]),
    sum_i d_i^2 <= 90112,

with eleven digits for each of the two plane coordinates.  For a fixed
residue x mod r, only about 25 integer representatives lie in
[0, 192 * (64^11 - 1) / 63].  A small base-64 carry DP recovers every
digit representation of each representative, grouped by squared norm.

This script executes the actual p64 weight at public sample residues and
checks the all-low branch against the exact 8/7 residue multiplicity
`floor((64^11 - 1 - s) / r) + 1`.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
P = 9223372037854778803
R = 9223372043186831161
CAP = 22 * 64 * 64
DIGITS = 11
BASE = 64
POWER = BASE ** DIGITS
LOW = range(64)
HIGH = range(129, 193)
MAX_VALUE = 192 * (POWER - 1) // (BASE - 1)


def digit_representations(
    target: int,
    positions: int = DIGITS,
    base: int = BASE,
) -> dict[int, int]:
    """Signed base-64 representations of target, grouped by squared norm.

    Low digits contribute +1, and high digits 129..192 contribute -1.
    """
    states: dict[tuple[int, int], int] = {(0, 0): 1}
    for q in range(positions):
        target_digit = (target // (base**q)) % base
        following: dict[tuple[int, int], int] = defaultdict(int)
        for (carry, norm), count in states.items():
            residue = (target_digit - carry) % base
            low = residue
            high = 129 + ((residue - 129) % base)
            candidates = ((low, 1), (high, -1))
            for digit, sign in candidates:
                carry_next = (digit + carry - target_digit) // base
                if carry_next < 0:
                    continue
                following[(carry_next, norm + digit * digit)] += sign * count
        states = {
            key: value
            for key, value in following.items()
            if value
        }
    final_carry = target // (base**positions)
    result: dict[int, int] = defaultdict(int)
    for (carry, norm), count in states.items():
        if carry == final_carry:
            result[norm] += count
    return {norm: count for norm, count in result.items() if count}


def half_distribution(
    residue: int,
    p: int = P,
    r: int = R,
) -> dict[int, int]:
    """Signed half-vector norm counts for representations congruent to residue."""
    result: dict[int, int] = defaultdict(int)
    target = residue
    while target <= MAX_VALUE:
        for norm, count in digit_representations(target).items():
            result[norm] += count
        target += r
    return {
        norm: count % p
        for norm, count in result.items()
        if count % p
    }


def half_low_count(residue: int, r: int = R) -> int:
    """Exact number of low 11-digit vectors congruent to residue."""
    if not 0 <= residue < r:
        raise ValueError(residue)
    if residue > POWER - 1:
        return 0
    return 1 + (POWER - 1 - residue) // r


def low_only_distribution(
    residue: int,
    r: int = R,
) -> dict[int, int]:
    """Low-digit-only counterpart used to check the carry DP.

    Reuse the same DP after restricting the high branch by subtracting the
    high count from the signed distribution is not valid, so enumerate the
    at-most-eight ordinary base-64 representatives directly.
    """
    counts: dict[int, int] = defaultdict(int)
    target = residue
    while target < POWER:
        norm = 0
        value = target
        for _ in range(DIGITS):
            digit = value % BASE
            value //= BASE
            norm += digit * digit
        counts[norm] += 1
        target += r
    return dict(counts)


def pair_weight(
    left: dict[int, int],
    right: dict[int, int],
    p: int = P,
    cap: int = CAP,
) -> int:
    """Combine the two eleven-digit halves under the total squared-norm cap."""
    # Prefix sums make each evaluated pair O(number of distinct norms).
    right_items = sorted(right.items())
    norms = [norm for norm, _ in right_items]
    prefix = [0]
    for _, value in right_items:
        prefix.append((prefix[-1] + value) % p)
    total = 0
    for norm, value in left.items():
        limit = cap - norm
        if limit < 0:
            continue
        lo, hi = 0, len(norms)
        while lo < hi:
            mid = (lo + hi) // 2
            if norms[mid] <= limit:
                lo = mid + 1
            else:
                hi = mid
        total = (total + value * prefix[lo]) % p
    return total


def toy_dp_check() -> dict:
    """Compare the carry DP with direct 2-digit enumeration."""
    base = 5
    positions = 2
    low = range(5)
    high = range(10, 15)
    max_value = 14 * (base**positions - 1) // (base - 1)
    mismatches = 0
    checked = 0
    for target in range(max_value + 1):
        brute = 0
        for a in (*low, *high):
            for b in (*low, *high):
                if a + b * base == target:
                    brute += (1 if a < 5 else -1) * (1 if b < 5 else -1)
        states = {(0, 0): 1}
        for q in range(positions):
            target_digit = (target // (base**q)) % base
            following: dict[tuple[int, int], int] = defaultdict(int)
            for (carry, norm), count in states.items():
                residue = (target_digit - carry) % base
                for digit, sign in (
                    (residue, 1),
                    (10 + ((residue - 10) % base), -1),
                ):
                    carry_next = (digit + carry - target_digit) // base
                    following[(carry_next, norm + digit * digit)] += sign * count
            states = following
        final_carry = target // (base**positions)
        got = sum(
            count
            for (carry, _), count in states.items()
            if carry == final_carry
        )
        mismatches += int(got != brute)
        checked += 1
    return {
        "base": base,
        "positions": positions,
        "targets_checked": checked,
        "mismatches": mismatches,
    }


def sample_points() -> list[tuple[int, int]]:
    return [
        (0, 0),
        (1, 0),
        (0, 1),
        (1, 1),
        (R - 1, 0),
        (R - 1, R - 1),
        (POWER % R, (POWER + 1) % R),
        (R // 2, R // 3),
        (1234567890123456789 % R, 987654321098765432 % R),
        (6917529032390123371 % R, 2305843010797016432 % R),
    ]


def run() -> dict:
    toy = toy_dp_check()
    if toy["mismatches"]:
        raise AssertionError(("carry DP toy mismatch", toy))

    cache: dict[int, dict[int, int]] = {}
    low_cache: dict[int, dict[int, int]] = {}
    rows = []
    for left_residue, right_residue in sample_points():
        for residue in (left_residue, right_residue):
            if residue not in cache:
                cache[residue] = half_distribution(residue)
                low_cache[residue] = low_only_distribution(residue)
        left = cache[left_residue]
        right = cache[right_residue]
        weight = pair_weight(left, right)
        low_weight = pair_weight(low_cache[left_residue], low_cache[right_residue])
        low_expected = (
            half_low_count(left_residue) * half_low_count(right_residue)
        ) % P
        if low_weight != low_expected:
            raise AssertionError(
                (
                    "low residue multiplicity mismatch",
                    left_residue,
                    right_residue,
                    low_weight,
                    low_expected,
                )
            )
        rows.append(
            {
                "left": str(left_residue),
                "right": str(right_residue),
                "low_half_count_left": half_low_count(left_residue),
                "low_half_count_right": half_low_count(right_residue),
                "low_weight": low_weight,
                "signed_cap_weight": weight,
                "signed_minus_low": (weight - low_weight) % P,
                "left_distinct_norms": len(left),
                "right_distinct_norms": len(right),
            }
        )
    payload = json.dumps(rows, sort_keys=True).encode()
    return {
        "task": "s31-p64-signed-weight-samples",
        "parameters": {
            "p": P,
            "r": R,
            "digits_per_half": DIGITS,
            "base": BASE,
            "cap": CAP,
            "max_digit_value": MAX_VALUE,
            "max_value_over_r": MAX_VALUE // R + 1,
        },
        "toy_dp": toy,
        "samples_checked": len(rows),
        "sample_rows_sha256": hashlib.sha256(payload).hexdigest(),
        "rows": rows,
        "scope": (
            "Exact public p64 S133 half-distribution and signed-cap weight at "
            "sampled plane residues; not the full-plane scalar recovery."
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
