#!/usr/bin/env python3
"""Full 405-coordinate scalar control for the uniform p67 plane target.

For every nonzero t in Z_73, form the target-dependent linear forms
L_i(t) and sum the 81 value coordinates plus four separate variation
channels over all plane points.  The value-only tensor has only three
possible vectors, but the full 405 vector is distinct and the existing
405 -> D/dD -> [t_hat]P=Q decoder recovers every target.
"""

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

import s4_p37_padded_prototype as proto  # noqa: E402
import s4_quotientnative_lift as qlift  # noqa: E402
import s27_s7_generic_interface as s27  # noqa: E402


P = 67
R = 73
P_POINT = (2, 12)
Q_FIXTURE = (25, 4)


def ec_add(left, right):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        if (y + v) % P == 0:
            return None
        slope = 3 * x * x * pow(2 * y, -1, P) % P
    else:
        slope = (v - y) * pow((u - x) % P, -1, P) % P
    z = (slope * slope - x - u) % P
    return z, (slope * (x - z) - y) % P


def ec_mul(scalar: int, point):
    result = None
    cursor = point
    while scalar:
        if scalar & 1:
            result = ec_add(result, cursor)
        cursor = ec_add(cursor, cursor)
        scalar >>= 1
    return result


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
    _, _, hsv, _, _ = proto.stream._setup_hs_fast(P, 0, 2)
    hs = np.asarray(hsv, dtype=np.int64) % P
    capped = np.asarray(
        json.loads(
            (ROOT / "reports/s23-actual-s133-weight-matrix.json").read_text()
        )["s23_actual_s133_weight"]["weight"],
        dtype=object,
    ) % P
    power = 64**11
    quotient, remainder = divmod(power, R)
    n_low = np.asarray(
        [quotient + int(index < remainder) for index in range(R)],
        dtype=object,
    ) % P
    literal = np.outer(n_low, n_low) % P

    full_vectors = set()
    value_vectors = set()
    zero_counts = []
    capped_zero_counts = []
    literal_zero_counts = []
    recovered = []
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
        for variation in (0, 1, 2, 3, 4):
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
            # contract_405_to_DdD uses product order j0*27+...
            channels.append(
                s27.k_order_to_product([int(x) for x in tensor])
            )
        out405 = np.asarray(
            [value for channel in channels for value in channel],
            dtype=np.int64,
        )
        full_vectors.add(tuple(map(int, out405)))
        value_vectors.add(tuple(channels[0]))

        F, labels, D, dD = proto.contract_405_to_DdD(
            out405, P, hs
        )
        zero_count = sum(value == F.zero() for value in D)
        zero_counts.append(zero_count)
        target_q = ec_mul(target, P_POINT)
        rec = proto.recover_from_DdD(
            F, labels, D, dD, P, 0, P_POINT, target_q, R
        )
        recovered.append(
            {
                "target": target,
                "t_hat": rec.get("t_hat"),
                "eq_ok": bool(rec.get("eq_ok")),
            }
        )
        for weight_name, weight, destination in (
            ("capped", capped, capped_zero_counts),
            ("literal", literal, literal_zero_counts),
        ):
            weighted = (
                np.einsum(
                    "ij,ijp,ijq,ijr,ijs->pqrs",
                    weight,
                    frames[addrs[0]],
                    frames[addrs[1]],
                    frames[addrs[2]],
                    frames[addrs[3]],
                    dtype=object,
                )
                .transpose(3, 2, 1, 0)
                .reshape(81)
                % P
            )
            weighted_out = np.zeros(405, dtype=np.int64)
            weighted_out[:81] = s27.k_order_to_product(
                [int(x) for x in weighted]
            )
            Fw, _, Dw, _ = proto.contract_405_to_DdD(
                weighted_out, P, hs
            )
            destination.append(sum(value == Fw.zero() for value in Dw))

    if len(full_vectors) != R - 1:
        raise AssertionError(("full405 not distinct", len(full_vectors)))
    if len(value_vectors) != 3:
        raise AssertionError(("value-only class count changed", len(value_vectors)))
    if set(zero_counts) != {65}:
        raise AssertionError(("D zero count changed", set(zero_counts)))
    if any(
        row["t_hat"] != row["target"] or not row["eq_ok"]
        for row in recovered
    ):
        raise AssertionError("uniform scalar recovery failed")
    return {
        "task": "s42-uniform-full405-recovery",
        "p": P,
        "r": R,
        "nonzero_targets": R - 1,
        "distinct_value_only_vectors": len(value_vectors),
        "distinct_full_405_vectors": len(full_vectors),
        "D_zero_counts": sorted(set(zero_counts)),
        "capped_D_zero_counts": sorted(set(capped_zero_counts)),
        "literal_D_zero_counts": sorted(set(literal_zero_counts)),
        "all_t_hat_eq_target": True,
        "all_eq_ok": True,
        "scope": (
            "Complete p67 uniform-plane 405 control: value+four separate "
            "variations recover every nonzero scalar through D/dD."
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
