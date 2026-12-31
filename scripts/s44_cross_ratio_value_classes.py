#!/usr/bin/env python3
"""Small cross-ratio classification of the uniform p67 value tensor."""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter, defaultdict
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


P = 67
R = 73
P_POINT = (2, 12)
Q_POINT = (25, 4)


def cross_ratio(forms) -> int | None:
    def det(i: int, j: int) -> int:
        return (
            forms[i][0] * forms[j][1] - forms[i][1] * forms[j][0]
        ) % R

    denominator = det(0, 3) * det(1, 2) % R
    if denominator == 0:
        return None
    return det(0, 2) * det(1, 3) % R * pow(denominator, -1, R) % R


def run() -> dict:
    lift = qlift.QuotientNativeFrameLift(
        P, 0, 2, P_POINT, Q_POINT, R
    )
    frames = np.asarray(
        [lift._fdual(index, 0)[0] for index in range(R)],
        dtype=object,
    ) % P
    _, av, bv, aw, bw = qlift.fast_quat_basis(R)
    ss = np.arange(R, dtype=np.int64)[:, None]
    hh = np.arange(R, dtype=np.int64)[None, :]

    by_cross_ratio: dict = defaultdict(list)
    value_classes = Counter()
    for target in range(R):
        forms = [
            (
                (int(av[i]) + target * int(bv[i])) % R,
                (int(aw[i]) + target * int(bw[i])) % R,
            )
            for i in range(4)
        ]
        ratio = cross_ratio(forms)
        addrs = [
            (forms[i][0] * ss + forms[i][1] * hh) % R
            for i in range(4)
        ]
        value0 = int(
            (
                frames[addrs[0], 0]
                * frames[addrs[1], 0]
                % P
                * frames[addrs[2], 0]
                % P
                * frames[addrs[3], 0]
            ).sum(dtype=object)
            % P
        )
        by_cross_ratio[ratio].append(value0)
        value_classes[value0] += 1

    fiber_consistent = all(
        len(set(values)) == 1
        for values in by_cross_ratio.values()
    )
    if not fiber_consistent:
        raise AssertionError("value tensor is not constant on cross-ratio fibers")
    if len(by_cross_ratio) != 20:
        raise AssertionError(
            ("unexpected cross-ratio count", len(by_cross_ratio))
        )
    if set(value_classes) != {0, 27, 40}:
        raise AssertionError(("unexpected value classes", set(value_classes)))

    return {
        "task": "s44-cross-ratio-value-classes",
        "p": P,
        "r": R,
        "targets": R,
        "distinct_cross_ratios": len(by_cross_ratio),
        "cross_ratio_fiber_sizes": sorted(
            Counter(len(values) for values in by_cross_ratio.values()).items()
        ),
        "value_classes": dict(sorted(value_classes.items())),
        "value_constant_on_each_cross_ratio_fiber": fiber_consistent,
        "scope": (
            "p67 uniform value channel factors through 20 cross-ratio "
            "values into the three values 0,27,40."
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
