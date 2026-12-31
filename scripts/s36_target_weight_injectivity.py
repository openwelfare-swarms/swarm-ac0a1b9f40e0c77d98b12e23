#!/usr/bin/env python3
"""Distinguish the capped S133 selector from the auxiliary uniform plane.

For the actual p67 frame and the four public linear-form orbits

    L_i(t) = (av_i + t*bv_i, aw_i + t*bw_i),  t in Z_r,

the script evaluates the 81-coordinate value tensor under

1. the capped S133 signed weight [0,63] - [129,192], norm <= 90112;
2. the auxiliary uniform plane weight 1.

The capped weight gives 73 distinct value tensors for the 73 targets; the
uniform weight gives only three value-only tensors.  The uniform target
still becomes scalar-bearing through its four derivative channels (s42).
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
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


def frame_table():
    lift = qlift.QuotientNativeFrameLift(
        P, 0, 2, P_POINT, Q_POINT, R
    )
    frames = np.asarray(
        [lift._fdual(index, 0)[0] for index in range(R)],
        dtype=object,
    ) % P
    _, av, bv, aw, bw = qlift.fast_quat_basis(R)
    return frames, av, bv, aw, bw


def form_rows(t: int, av, bv, aw, bw) -> list[tuple[int, int]]:
    return [
        (
            (int(av[i]) + t * int(bv[i])) % R,
            (int(aw[i]) + t * int(bw[i])) % R,
        )
        for i in range(4)
    ]


def value_tensor(
    frames: np.ndarray,
    forms,
    weight: np.ndarray,
) -> np.ndarray:
    ss = np.arange(R, dtype=np.int64)[:, None]
    hh = np.arange(R, dtype=np.int64)[None, :]
    add = [
        (forms[i][0] * ss + forms[i][1] * hh) % R
        for i in range(4)
    ]
    return (
        np.einsum(
            "ij,ijp,ijq,ijr,ijs->pqrs",
            weight,
            frames[add[0]],
            frames[add[1]],
            frames[add[2]],
            frames[add[3]],
            dtype=object,
        )
        .transpose(3, 2, 1, 0)
        .reshape(81)
        % P
    )


def run() -> dict:
    frames, av, bv, aw, bw = frame_table()
    capped = np.asarray(
        json.loads(
            (ROOT / "reports/s23-actual-s133-weight-matrix.json").read_text()
        )["s23_actual_s133_weight"]["weight"],
        dtype=object,
    ) % P
    uniform = np.ones((R, R), dtype=object)

    capped_hashes = Counter()
    uniform_hashes = Counter()
    for t in range(R):
        forms = form_rows(t, av, bv, aw, bw)
        capped_tensor = value_tensor(frames, forms, capped)
        uniform_tensor = value_tensor(frames, forms, uniform)
        # Use bytes of the integer coefficients; never hash-print data.
        capped_hashes[tuple(map(int, capped_tensor))] += 1
        uniform_hashes[tuple(map(int, uniform_tensor))] += 1

    if len(capped_hashes) != R:
        raise AssertionError(
            ("capped S133 weight is not target-injective", len(capped_hashes))
        )
    if len(uniform_hashes) != 3:
        raise AssertionError(
            ("uniform target control changed", len(uniform_hashes))
        )
    return {
        "task": "s36-target-weight-injectivity",
        "p": P,
        "r": R,
        "targets": R,
        "capped_S133_distinct_value_tensors": len(capped_hashes),
        "uniform_distinct_value_tensors": len(uniform_hashes),
        "uniform_class_counts": sorted(uniform_hashes.values(), reverse=True),
        "uniform_class_sizes": dict(
            sorted(Counter(uniform_hashes.values()).items())
        ),
        "capped_is_target_injective": len(capped_hashes) == R,
        "uniform_is_target_injective": len(uniform_hashes) == R,
        "scope": (
            "Finite p67 value-channel comparison of capped versus uniform "
            "weights; full 405 uniform recovery is checked separately in s42."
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
