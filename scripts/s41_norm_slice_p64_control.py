#!/usr/bin/env python3
"""Verify the p64 capped weight norm-slice factorization on sampled points."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import s31_p64_signed_weight_samples as s31  # noqa: E402


def prefix_distribution(distribution: dict[int, int]) -> list[int]:
    prefix = [0] * (s31.CAP + 1)
    running = 0
    for norm in range(s31.CAP + 1):
        running = (running + distribution.get(norm, 0)) % s31.P
        prefix[norm] = running
    return prefix


def run() -> dict:
    cache: dict[int, dict[int, int]] = {}
    prefix_cache: dict[int, list[int]] = {}
    rows = []
    mismatches = 0
    for left, right in s31.sample_points():
        for residue in (left, right):
            if residue not in cache:
                cache[residue] = s31.half_distribution(residue)
                prefix_cache[residue] = prefix_distribution(cache[residue])
        direct = s31.pair_weight(cache[left], cache[right])
        factored = 0
        right_prefix = prefix_cache[right]
        for norm, value in cache[left].items():
            if norm > s31.CAP:
                continue
            factored = (
                factored + value * right_prefix[s31.CAP - norm]
            ) % s31.P
        mismatches += int(direct != factored)
        rows.append(
            {
                "left": str(left),
                "right": str(right),
                "direct": direct,
                "norm_slice": factored,
                "ok": direct == factored,
            }
        )
    if mismatches:
        raise AssertionError(("p64 norm-slice mismatch", mismatches))
    return {
        "task": "s41-norm-slice-p64-control",
        "p": s31.P,
        "r": s31.R,
        "cap": s31.CAP,
        "samples": len(rows),
        "mismatches": mismatches,
        "rows": rows,
        "identity": "g(s,h)=sum_{a+b<=90112}M_a(s)M_b(h)",
        "scope": (
            "Actual p64 carry-DP half distributions and sampled capped "
            "weight entries under the norm-slice factorization."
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
