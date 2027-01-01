#!/usr/bin/env python3
"""Counterexample to a universal coordinate-80 complete-period law."""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TABLE = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
    / "table_16477_16693.json"
)


def main() -> None:
    p, r = 16477, 16693
    data = json.loads(TABLE.read_text())
    frames = np.asarray(data["F"], dtype=np.int64) % p
    forms = data["L_normalized"]
    t_values = np.arange(r, dtype=np.int64)
    patterns = [
        [0, 0, 0, 0],
        [0, 1, 1, 1],
        [1, 0, 1, 1],
        [1, 1, 0, 1],
        [1, 1, 1, 0],
        [0, 2, 0, 2],
        [0, 2, 2, 0],
        [2, 0, 0, 2],
        [2, 0, 2, 0],
        [2, 2, 2, 2],
    ]
    totals = [0] * len(patterns)
    started = time.perf_counter()
    for s in range(r):
        addresses = [
            (a * s + b * t_values) % r for a, b in forms
        ]
        f = [frames[address] for address in addresses]
        for q, pattern in enumerate(patterns):
            product = f[0][:, pattern[0]] * f[1][:, pattern[1]] % p
            product = product * f[2][:, pattern[2]] % p
            product = product * f[3][:, pattern[3]] % p
            totals[q] = (totals[q] + int(product.sum())) % p
    wall = time.perf_counter() - started
    total = totals[-1]
    assert total == 1
    assert totals[:-1] == [0] * 9
    assert (p - 1) // 2 == 8238
    assert total != (p - 1) // 2
    result = {
        "task": "s65-p64-final-coefficients",
        "p": p,
        "r": r,
        "coordinate80": total,
        "ten_universal_candidate_patterns": patterns,
        "ten_pattern_values": totals,
        "degenerate_value_support": [[2, 2, 2, 2]],
        "half_p_minus_one": (p - 1) // 2,
        "wall_seconds": wall,
        "scope": (
            "Executed p15 counterexample: among the ten universal support "
            "candidates only (2,2,2,2) is nonzero, equal to 1 rather than "
            "(p-1)/2. The complete-period value vector is the coordinate-80 "
            "basis vector."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
