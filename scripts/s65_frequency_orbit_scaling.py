#!/usr/bin/env python3
"""Exact Frobenius-orbit counts for validated frequency contractions."""

from __future__ import annotations

import json


P64_R = 9223372043186831161
GATE = 1138695161


def counts(r: int, index: int):
    order = (r - 1) // index
    return {
        "order": order,
        "period_pairs": (r**2 - 1) // order + 1,
        "strip_triples": (r**3 - 1) // order + 1,
        "corner_quadruples": (r**4 - 1) // order + 1,
    }


def main() -> None:
    controls = {
        "p67": counts(73, 2),
        "p613": counts(661, 4),
        "p13": counts(19, 1),
    }
    assert controls["p67"]["strip_triples"] == 10807
    assert controls["p613"]["period_pairs"] == 2649
    assert controls["p13"]["corner_quadruples"] == 7241
    target = counts(P64_R, 4)
    assert target["order"] == 2305843010796707790
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "control_counts": controls,
        "p64": target,
        "gate": GATE,
        "p64_gate_ratios": {
            "period_pairs": target["period_pairs"] / GATE,
            "strip_triples": target["strip_triples"] / GATE,
            "corner_quadruples": target["corner_quadruples"] / GATE,
        },
        "scope": (
            "Exact frequencies-orbit counts; a direct orbit enumeration "
            "at p64 exceeds the gate, so algebraic radix/K contraction "
            "is mandatory."
        ),
    }, indent=2))


if __name__ == "__main__":
    main()
