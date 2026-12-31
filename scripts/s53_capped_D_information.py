#!/usr/bin/env python3
"""Measure scalar information in the capped S133 D/dD image."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CHAIR = ROOT.parent / "majorplayer-chair"
WREN = ROOT.parent / "wren-keel"
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
    str(WREN / "scripts"),
    str(WREN / "prototypes"),
]

import s4_p37_padded_prototype as proto  # noqa: E402
import s52_s133_uniform_boundary as s52  # noqa: E402


def ec_add(p: int, left, right):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        if (y + v) % p == 0:
            return None
        slope = 3 * x * x * pow(2 * y, -1, p) % p
    else:
        slope = (v - y) * pow((u - x) % p, -1, p) % p
    z = (slope * slope - x - u) % p
    return z, (slope * (x - z) - y) % p


def ec_mul(p: int, scalar: int, point):
    result = None
    cursor = point
    while scalar:
        if scalar & 1:
            result = ec_add(p, result, cursor)
        cursor = ec_add(p, cursor, cursor)
        scalar >>= 1
    return result


def run() -> dict:
    p = 67
    r = 73
    data = json.loads(
        (
            CHAIR
            / "artifacts/finite-ring-tables-67-313-16693"
            / "table_67_73.json"
        ).read_text()
    )
    frames = np.asarray(data["F"], dtype=np.int64) % p
    derivs = np.asarray(data["dF"], dtype=np.int64) % p
    weight = np.asarray(
        json.loads(
            (ROOT / "reports/s23-actual-s133-weight-matrix.json").read_text()
        )["s23_actual_s133_weight"]["weight"],
        dtype=np.int64,
    ) % p
    _, _, hsv, _, _ = proto.stream._setup_hs_fast(p, 0, 2)
    hs = np.asarray(hsv, dtype=np.int64) % p

    d_vectors = []
    zero_counts = set()
    old_decoder_successes = 0
    for target in range(r):
        out405 = s52.capped_vector(
            target, frames, derivs, weight
        )
        F, labels, D, dD = proto.contract_405_to_DdD(
            np.asarray(out405, dtype=np.int64), p, hs
        )
        d_vectors.append(
            tuple((int(value[0]), int(value[1])) for value in D)
        )
        zero_counts.add(
            sum(value == F.zero() for value in D)
        )
        if target:
            rec = proto.recover_from_DdD(
                F,
                labels,
                D,
                dD,
                p,
                0,
                (2, 12),
                ec_mul(p, target, (2, 12)),
                r,
            )
            old_decoder_successes += int(
                rec.get("t_hat") == target and rec.get("eq_ok")
            )

    distinct_d = len(set(d_vectors))
    first_components = {
        tuple(value[0] for value in row)
        for row in d_vectors
    }
    d0_values = {row[0] for row in d_vectors}
    if (
        distinct_d,
        len(first_components),
        len(d0_values),
        sorted(zero_counts),
        old_decoder_successes,
    ) != (73, 73, 27, [0, 1], 0):
        raise AssertionError("capped D information changed")
    return {
        "task": "s53-capped-D-information",
        "p": p,
        "r": r,
        "targets": r,
        "distinct_full_D_vectors": distinct_d,
        "distinct_first_component_vectors": len(first_components),
        "distinct_D0_base_field_values": len(d0_values),
        "D_zero_counts": sorted(zero_counts),
        "legacy_zero_decoder_recoveries": old_decoder_successes,
        "legacy_zero_decoder_targets": r - 1,
        "scope": (
            "The capped S133 full 81-label D vector identifies all 73 p67 "
            "targets, even though the zero-label recover_from_DdD decoder "
            "finds no zero pattern and recovers none of the 72 nonzero targets."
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
