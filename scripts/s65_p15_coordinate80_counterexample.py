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
    total = 0
    started = time.perf_counter()
    for s in range(r):
        addresses = [
            (a * s + b * t_values) % r for a, b in forms
        ]
        f = [frames[address][:, 2] for address in addresses]
        product = f[0] * f[1] % p
        product = product * f[2] % p
        product = product * f[3] % p
        total = (total + int(product.sum())) % p
    wall = time.perf_counter() - started
    assert total == 1
    assert (p - 1) // 2 == 8238
    assert total != (p - 1) // 2
    result = {
        "task": "s65-p64-final-coefficients",
        "p": p,
        "r": r,
        "coordinate80": total,
        "half_p_minus_one": (p - 1) // 2,
        "wall_seconds": wall,
        "scope": (
            "Executed p15 counterexample: coordinate80 is 1 rather than "
            "(p-1)/2. The half law observed at p67 and p313 is therefore "
            "not universal over all admissible fixtures."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
