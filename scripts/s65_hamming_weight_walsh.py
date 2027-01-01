#!/usr/bin/env python3
"""Closed Walsh transform of the uniform-weight parity selector.

The 22 shaping coordinates have equal T weight one.  With
w(delta)=T^(-2|delta|), the Walsh transform at frequency xi depends only
on h=|xi|:

    What_h = (1 + T^-2)^(m-h) (1 - T^-2)^h.

Only 23 transform polynomials occur, with 23 coefficients each.
"""

from __future__ import annotations

import hashlib
import json
import math


P = 9223372037854778803
M = 22


def polynomial_mul(a: list[int], b: list[int]) -> list[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = (out[i + j] + x * y) % P
    return out


def walsh_weight_polynomial(m: int, h: int) -> list[int]:
    # Variable is q=T^-2.  Factor is (1+q) or (1-q) per mask bit.
    out = [1]
    for i in range(m):
        factor = [1, 1 if i < m - h else P - 1]
        out = polynomial_mul(out, factor)
    return out + [0] * (m + 1 - len(out))


def direct_walsh_check(m: int) -> list[list[int]]:
    """Check the closed formula against polynomial FWHT for small m."""
    size = 1 << m
    # Coefficient j stores sum over masks of T^{-2*|delta|} (-1)^{xi.delta}.
    arrays = [[0] * size for _ in range(m + 1)]
    for xi in range(size):
        for delta in range(size):
            degree = delta.bit_count()
            sign = -1 if (xi & delta).bit_count() & 1 else 1
            arrays[degree][xi] = (arrays[degree][xi] + sign) % P
    rows = []
    for h in range(m + 1):
        mask = next(x for x in range(size) if x.bit_count() == h)
        rows.append([arrays[j][mask] for j in range(m + 1)])
    closed = [walsh_weight_polynomial(m, h) for h in range(m + 1)]
    assert rows == closed
    return closed


def main() -> None:
    control = direct_walsh_check(6)
    table = [walsh_weight_polynomial(M, h) for h in range(M + 1)]
    payload = json.dumps(table, separators=(",", ":")).encode()
    nonzero = sum(value != 0 for row in table for value in row)
    # One conservative incremental chain for the 23 degree-m polynomials:
    # (1+q)^{m-h}(1-q)^h follows from h to h+1 by multiplication by
    # (1-q) and division by (1+q), truncated; <= O(m^2) gates.
    closed_walsh_charge = (M + 1) ** 2

    sweep = M * (1 << M)
    conservative_old_what = (1 << M) - 1
    new_saving = sweep - closed_walsh_charge
    old_saving = sweep - conservative_old_what
    archived = 13 * sweep
    route = archived - new_saving
    ceiling = 1_138_695_161

    result = {
        "task": "s65-p64-final-coefficients",
        "control_bits": 6,
        "control_rows": len(control),
        "control_coefficients": sum(len(row) for row in control),
        "closed_rows": len(table),
        "closed_coefficients": sum(len(row) for row in table),
        "nonzero_coefficients": nonzero,
        "table_sha256": hashlib.sha256(payload).hexdigest(),
        "closed_walsh_setup_charge": closed_walsh_charge,
        "bits22_ledger": {
            "sweep": sweep,
            "archived_13_sweeps": archived,
            "saving_vs_tensor_what": new_saving,
            "previous_saving": old_saving,
            "extra_saving": new_saving - old_saving,
            "route_total": route,
            "margin_before_readout": ceiling - route,
            "margin_after_19845_readout": ceiling - 19_845 - route,
        },
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
