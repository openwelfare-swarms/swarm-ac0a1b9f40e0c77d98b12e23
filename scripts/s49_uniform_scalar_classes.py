#!/usr/bin/env python3
"""Compare uniform value classes with the six CM twist traces."""

from __future__ import annotations

import argparse
import json
import math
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


TABLE_ROOT = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
)


def find_point(p: int):
    for x in range(p):
        y2 = (x * x * x + 2) % p
        if pow(y2, (p - 1) // 2, p) == 1:
            if p % 4 == 3:
                y = pow(y2, (p + 1) // 4, p)
            else:
                found = next(
                    y for y in range(p) if y * y % p == y2
                )
                y = found
            return x, y
    raise AssertionError("no affine point")


def frames_for(p: int, r: int, stem: str | None = None):
    if stem is not None:
        data = json.loads(
            (TABLE_ROOT / f"table_{stem}.json").read_text()
        )
        frames = np.asarray(data["F"], dtype=object) % p
    else:
        point = find_point(p)
        lift = qlift.QuotientNativeFrameLift(
            p, 0, 2, point, point, r
        )
        frames = np.asarray(
            [lift._frame_at_index(index) for index in range(r)],
            dtype=object,
        ) % p
    return frames


def sample_value_classes(p: int, r: int, frames, targets):
    _, av, bv, aw, bw = qlift.fast_quat_basis(r)
    ss = np.arange(r, dtype=np.int64)[:, None]
    hh = np.arange(r, dtype=np.int64)[None, :]
    values = set()
    for target in targets:
        forms = [
            (
                (int(av[i]) + target * int(bv[i])) % r,
                (int(aw[i]) + target * int(bw[i])) % r,
            )
            for i in range(4)
        ]
        addrs = [
            (forms[i][0] * ss + forms[i][1] * hh) % r
            for i in range(4)
        ]
        product = (
            frames[addrs[0], 0]
            * frames[addrs[1], 0]
            % p
            * frames[addrs[2], 0]
            % p
            * frames[addrs[3], 0]
        )
        values.add(int(product.sum(dtype=object) % p))
    return sorted(values)


def twist_traces(p: int, r: int) -> list[int]:
    trace = p + 1 - r
    numerator = 4 * p - trace * trace
    if numerator % 27:
        raise AssertionError("not a CM trace")
    b = math.isqrt(numerator // 27)
    if trace * trace + 27 * b * b != 4 * p:
        raise AssertionError("CM norm failed")
    if (trace + 9 * b) % 2 or (trace - 9 * b) % 2:
        raise AssertionError("twist parity failed")
    base = [
        trace,
        (trace + 9 * b) // 2,
        (trace - 9 * b) // 2,
    ]
    return sorted(
        {value % p for x in base for value in (x, -x)}
    )


def run() -> dict:
    fixtures = [
        (19, 13, None, list(range(13))),
        (67, 73, "67_73", list(range(73))),
        (313, 349, "313_349", list(range(12))),
        (379, 409, None, list(range(12))),
    ]
    rows = []
    for p, r, stem, targets in fixtures:
        frames = frames_for(p, r, stem)
        values = sample_value_classes(p, r, frames, targets)
        traces = twist_traces(p, r)
        # Absolute mod-p representatives of the nonzero value classes.
        value_classes = sorted(
            {min(value, p - value) for value in values if value}
        )
        row = {
            "p": p,
            "r": r,
            "raw_value_classes": values,
            "signed_scalar_classes": value_classes,
            "sextic_twist_traces_mod_p": traces,
            "scalar_equals_twist_trace": any(
                value in traces for value in values
            ),
        }
        rows.append(row)
    return {
        "task": "s49-uniform-scalar-classes",
        "fixtures": rows,
        "scope": (
            "Compares uniform value-channel scalars with CM sextic-twist "
            "traces; value scalar is not a single twist trace."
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
