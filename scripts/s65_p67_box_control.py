#!/usr/bin/env python3
"""Exact p67 control for the s65 selector decomposition and compact boxes."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TABLE = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
    / "table_67_73.json"
)


def main() -> None:
    p, r = 67, 73
    cutoff = 55
    data = json.loads(TABLE.read_text())
    frames = np.asarray(data["F"], dtype=np.int64) % p
    derivs = np.asarray(data["dF"], dtype=np.int64) % p
    forms = data["L_normalized"]

    contribution = np.zeros((r, r, 405), dtype=np.int64)
    for s in range(r):
        for h in range(r):
            addresses = [(a * s + b * h) % r for a, b in forms]
            for channel in range(5):
                selected = []
                for factor in range(4):
                    source = (
                        derivs
                        if channel and factor == channel - 1
                        else frames
                    )
                    selected.append(source[addresses[factor]])
                for j0 in range(3):
                    for j1 in range(3):
                        for j2 in range(3):
                            for j3 in range(3):
                                coordinate = (
                                    j0 + 3 * j1 + 9 * j2 + 27 * j3
                                )
                                contribution[s, h, 81 * channel + coordinate] = (
                                    selected[0][j0]
                                    * selected[1][j1]
                                    % p
                                    * selected[2][j2]
                                    % p
                                    * selected[3][j3]
                                    % p
                                )

    n = np.array([1 + int(t < cutoff) for t in range(r)], dtype=np.int64)
    direct = np.einsum("s,h,shc->c", n, n, contribution) % p

    # n = 2 - I_[55,73).  Split the short interval at the base-64 digit
    # boundary: [55,64) and [64,73), two range boxes.
    indicator = np.array(
        [int(cutoff <= t < r) for t in range(r)], dtype=np.int64
    )
    period = contribution.sum(axis=(0, 1)) % p
    strip_s = np.einsum("s,shc->c", indicator, contribution) % p
    strip_h = np.einsum("h,shc->c", indicator, contribution) % p
    corner = np.einsum("s,h,shc->c", indicator, indicator, contribution) % p
    decomposed = (4 * period - 2 * strip_s - 2 * strip_h + corner) % p
    mismatches = int(np.count_nonzero((direct - decomposed) % p))
    assert mismatches == 0
    digest = hashlib.sha256(
        json.dumps(direct.tolist(), separators=(",", ":")).encode()
    ).hexdigest()

    result = {
        "task": "s65-p64-final-coefficients",
        "control": "p67-r73-normalized-box",
        "cutoff": cutoff,
        "short_interval": [cutoff, r],
        "short_interval_base64_boxes": [[55, 64], [64, 73]],
        "corner_product_boxes": 4,
        "decomposition_mismatches": mismatches,
        "normalized_box_sha256": digest,
        "value80": int(direct[80]),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
