#!/usr/bin/env python3
"""Measure where scalar information sits in the uniform p67 405 target."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
WREN = ROOT.parent / "wren-keel"
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
    str(WREN / "scripts"),
    str(WREN / "prototypes"),
]

import s4_quotientnative_lift as qlift  # noqa: E402
import s27_s7_generic_interface as s27  # noqa: E402


P = 67
R = 73
P_POINT = (2, 12)
Q_FIXTURE = (25, 4)


def run() -> dict:
    lift = qlift.QuotientNativeFrameLift(
        P, 0, 2, P_POINT, Q_FIXTURE, R
    )
    frames = np.asarray(
        [lift._fdual(index, 0)[0] for index in range(R)],
        dtype=object,
    ) % P
    derivs = np.asarray(
        [lift._fdual(index, 0)[1] for index in range(R)],
        dtype=object,
    ) % P
    _, av, bv, aw, bw = qlift.fast_quat_basis(R)
    ss = np.arange(R, dtype=np.int64)[:, None]
    hh = np.arange(R, dtype=np.int64)[None, :]

    values = []
    derivative_blocks = []
    supports_value = set()
    supports_derivative = [set() for _ in range(4)]

    for target in range(1, R):
        forms = [
            (
                (int(av[i]) + target * int(bv[i])) % R,
                (int(aw[i]) + target * int(bw[i])) % R,
            )
            for i in range(4)
        ]
        addrs = [
            (forms[i][0] * ss + forms[i][1] * hh) % R
            for i in range(4)
        ]
        channels = []
        for variation in range(5):
            rows = [
                derivs[addrs[i]] if variation and i == variation - 1
                else frames[addrs[i]]
                for i in range(4)
            ]
            tensor = (
                np.einsum(
                    "ijp,ijq,ijr,ijs->pqrs",
                    rows[0],
                    rows[1],
                    rows[2],
                    rows[3],
                    dtype=object,
                )
                .transpose(3, 2, 1, 0)
                .reshape(81)
                % P
            )
            channels.append(
                tuple(
                    int(x)
                    for x in s27.k_order_to_product(
                        [int(x) for x in tensor]
                    )
                )
            )
        values.append(channels[0])
        derivative_blocks.append(
            tuple(value for block in channels[1:] for value in block)
        )
        supports_value.update(i for i, value in enumerate(channels[0]) if value)
        for dd in range(4):
            supports_derivative[dd].update(
                i for i, value in enumerate(channels[dd + 1]) if value
            )

    distinct_value = len(set(values))
    distinct_derivative = len(set(derivative_blocks))
    if distinct_value != 3 or distinct_derivative != R - 1:
        raise AssertionError(
            ("channel information changed", distinct_value, distinct_derivative)
        )
    return {
        "task": "s43-uniform-derivative-carry",
        "p": P,
        "r": R,
        "nonzero_targets": R - 1,
        "distinct_value_only_vectors": distinct_value,
        "distinct_four_derivative_vectors": distinct_derivative,
        "value_support_size": len(supports_value),
        "derivative_support_sizes": [
            len(values) for values in supports_derivative
        ],
        "total_nonzero_support": len(supports_value)
        + sum(len(values) for values in supports_derivative),
        "scope": (
            "p67 uniform plane: the four derivative blocks, not the value "
            "block alone, distinguish all nonzero scalar targets."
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
