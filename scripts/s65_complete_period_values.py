#!/usr/bin/env python3
"""Exact complete-period value vectors at p67 and p313."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
)


def compute(p: int, r: int, path: Path) -> dict:
    data = json.loads(path.read_text())
    frames = np.asarray(data["F"], dtype=np.int64) % p
    forms = data["L_normalized"]
    points = np.asarray(
        [(s, h) for s in range(r) for h in range(r)], dtype=np.int64
    )
    addresses = np.stack(
        [
            (a * points[:, 0] + b * points[:, 1]) % r
            for a, b in forms
        ],
        axis=1,
    )
    rows = [frames[addresses[:, factor]] for factor in range(4)]
    tensor = (
        np.einsum(
            "na,nb,nc,nd->abcd", *rows, optimize=True, dtype=np.int64
        )
        % p
    )
    nonzero = []
    for index in np.argwhere(tensor):
        a, b, c, d = map(int, index)
        context_index = a + 3 * b + 9 * c + 27 * d
        nonzero.append({
            "components": [a, b, c, d],
            "context_index": context_index,
            "value": int(tensor[a, b, c, d]),
        })
    assert len(nonzero) == 6
    by_context = {item["context_index"]: item["value"] for item in nonzero}
    assert by_context[80] == (p - 1) // 2
    assert set(by_context) == {0, 13, 31, 37, 39, 80}
    return {
        "p": p,
        "r": r,
        "nonzero_count": len(nonzero),
        "support_values": nonzero,
        "value80": by_context[80],
        "value80_formula": "(p-1)/2",
    }


def main() -> None:
    p67 = compute(67, 73, TABLE_DIR / "table_67_73.json")
    p313 = compute(313, 349, TABLE_DIR / "table_313_349.json")
    result = {
        "task": "s65-p64-final-coefficients",
        "p67": p67,
        "p313": p313,
        "p67_p313_observed_law": (
            "complete-period coordinate 80 = (p-1)/2 at these two fixtures; "
            "not universal (p15 counterexample gives 1)"
        ),
        "scope": (
            "Exact executed support/value control. It fixes one of the "
            "three independent complete-period value orbits, leaving two "
            "unknown value scalars."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
