#!/usr/bin/env python3
"""Compress every complete-plane 405 readout to ten scalar values.

The repeated/opposite coordinates are exact identities, not a fitted
approximation.  This keeps the existing 405-coordinate decoder available
while giving the 64-bit feeder a ten-scalar consumer interface.
"""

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

import s27_s7_generic_interface as s27  # noqa: E402
import s4_p37_padded_prototype as proto  # noqa: E402
import s4_quotientnative_lift as qlift  # noqa: E402


TABLE_ROOT = (
    CHAIR / "artifacts/finite-ring-tables-67-313-16693"
)

# (representative coordinate, positive coordinates, negative coordinates).
TEN_GROUPS = (
    (0, (0,), (13, 31, 37, 39)),
    (80, (80,), ()),
    (
        86,
        (86, 92, 110, 169, 177, 195),
        (262, 264, 288, 379, 381, 387),
    ),
    (
        88,
        (88, 96, 114, 343, 345, 369),
        (167, 173, 191, 298, 300, 306),
    ),
    (
        100,
        (100, 102, 126, 248, 254, 272),
        (217, 219, 225, 331, 339, 357),
    ),
    (134, (134, 233, 320, 403), ()),
    (
        136,
        (136, 138, 144, 181, 183, 207, 250, 258, 276, 329, 335, 353),
        (),
    ),
    (152, (152, 322), (215, 401)),
    (158, (158, 395), (241, 296)),
    (160, (160, 239), (314, 377)),
)


def expand_ten(
    ten: list[int],
    p: int,
    group0_scale: int | None = None,
) -> list[int]:
    if len(ten) != len(TEN_GROUPS):
        raise ValueError("expected ten scalar coordinates")
    if group0_scale is None:
        if p % 4 != 3:
            raise ValueError("p=1 mod 4 needs its explicit group-0 scale")
        group0_scale = p - 2
    group0_scale %= p
    out = [0] * 405
    for group_index, (value, (_rep, positive, negative)) in enumerate(
        zip(ten, TEN_GROUPS)
    ):
        value %= p
        for index in positive:
            out[index] = value
        for index in negative:
            out[index] = (
                (group0_scale * value) % p
                if group_index == 0
                else (-value) % p
            )
    return out


def uniform_vector(
    target: int,
    frames: np.ndarray,
    derivs: np.ndarray,
    p: int,
    r: int,
) -> list[int]:
    _, av, bv, aw, bw = qlift.fast_quat_basis(r)
    ss = np.arange(r, dtype=np.int64)[:, None]
    hh = np.arange(r, dtype=np.int64)[None, :]
    forms = [
        (
            (int(av[i]) + target * int(bv[i])) % r,
            (int(aw[i]) + target * int(bw[i])) % r,
        )
        for i in range(4)
    ]
    addresses = [
        (forms[i][0] * ss + forms[i][1] * hh) % r
        for i in range(4)
    ]
    out: list[int] = []
    for variation in range(5):
        selected = [
            derivs[addresses[i]]
            if variation and i == variation - 1
            else frames[addresses[i]]
            for i in range(4)
        ]
        tensor = (
            np.einsum(
                "ijp,ijq,ijr,ijs->pqrs",
                selected[0],
                selected[1],
                selected[2],
                selected[3],
                dtype=np.int64,
            )
            .transpose(3, 2, 1, 0)
            .reshape(81)
            % p
        )
        out.extend(
            s27.k_order_to_product([int(x) for x in tensor])
        )
    return out


def load_frames(stem: str) -> tuple[int, int, np.ndarray, np.ndarray]:
    data = json.loads(
        (TABLE_ROOT / f"table_{stem}.json").read_text()
    )
    p = int(data["p"])
    r = int(data["r"])
    return (
        p,
        r,
        np.asarray(data["F"], dtype=np.int64) % p,
        np.asarray(data["dF"], dtype=np.int64) % p,
    )


def verify_ten_interface(
    stem: str,
    targets: list[int],
    group0_scale: int | None = None,
    require_full_support: bool = True,
) -> dict:
    p, r, frames, derivs = load_frames(stem)
    mismatches = 0
    support = set()
    for target in targets:
        vector = uniform_vector(target, frames, derivs, p, r)
        ten = [vector[rep] for rep, _, _ in TEN_GROUPS]
        expanded = expand_ten(ten, p, group0_scale)
        mismatches += int(
            np.count_nonzero(
                np.asarray(vector, dtype=np.int64)
                != np.asarray(expanded, dtype=np.int64)
            )
        )
        support.update(index for index, value in enumerate(vector) if value)
    expected_support = {
        index
        for _rep, positive, negative in TEN_GROUPS
        for index in (*positive, *negative)
    }
    if require_full_support and set(support) != expected_support:
        raise AssertionError(
            ("support changed", stem, sorted(set(support) ^ expected_support))
        )
    return {
        "p": p,
        "r": r,
        "targets_checked": len(targets),
        "coordinate_checks": 405 * len(targets),
        "mismatches": mismatches,
        "support_size": len(support),
        "group0_scale": (
            group0_scale if group0_scale is not None else p - 2
        )
        % p,
    }


def verify_lifted_fixture(
    p: int,
    r: int,
    targets: list[int],
) -> dict:
    point = next(
        (
            (x, next(y for y in range(p) if y * y % p == (x * x * x + 2) % p))
            for x in range(p)
            if pow((x * x * x + 2) % p, (p - 1) // 2, p) == 1
        )
    )
    lift = qlift.QuotientNativeFrameLift(p, 0, 2, point, point, r)
    frames = np.asarray(
        [lift._fdual(index, 0)[0] for index in range(r)],
        dtype=np.int64,
    ) % p
    derivs = np.asarray(
        [lift._fdual(index, 0)[1] for index in range(r)],
        dtype=np.int64,
    ) % p
    mismatches = 0
    for target in targets:
        vector = uniform_vector(target, frames, derivs, p, r)
        ten = [vector[rep] for rep, _, _ in TEN_GROUPS]
        expanded = expand_ten(ten, p)
        mismatches += int(
            sum(left != right for left, right in zip(vector, expanded))
        )
    return {
        "p": p,
        "r": r,
        "targets_checked": len(targets),
        "coordinate_checks": 405 * len(targets),
        "mismatches": mismatches,
        "group0_scale": p - 2,
    }


def p67_scalar_recovery() -> dict:
    p, r, frames, derivs = load_frames("67_73")
    _, _, hsv, _, _ = proto.stream._setup_hs_fast(p, 0, 2)
    hs = np.asarray(hsv, dtype=np.int64) % p
    base_point = (2, 12)

    def ec_add(left, right):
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

    def ec_mul(scalar):
        result = None
        cursor = base_point
        while scalar:
            if scalar & 1:
                result = ec_add(result, cursor)
            cursor = ec_add(cursor, cursor)
            scalar >>= 1
        return result

    recovered = 0
    for target in range(1, r):
        vector = uniform_vector(target, frames, derivs, p, r)
        ten = [vector[rep] for rep, _, _ in TEN_GROUPS]
        full = expand_ten(ten, p)
        F, labels, D, dD = proto.contract_405_to_DdD(full, p, hs)
        rec = proto.recover_from_DdD(
            F, labels, D, dD, p, 0, base_point, ec_mul(target), r
        )
        recovered += int(
            rec.get("t_hat") == target and rec.get("eq_ok")
        )
    return {
        "targets": r - 1,
        "recovered": recovered,
        "all_recovered": recovered == r - 1,
    }


def run() -> dict:
    p67 = verify_ten_interface("67_73", list(range(73)))
    if p67["mismatches"]:
        raise AssertionError("p67 ten-scalar interface mismatch")
    p313 = verify_ten_interface(
        "313_349",
        list(range(20)),
        303,
    )
    if p313["mismatches"]:
        raise AssertionError("p313 ten-scalar interface mismatch")
    p379 = verify_lifted_fixture(379, 409, [0, 1, 2, 3, 4, 5, 10, 100])
    if p379["mismatches"]:
        raise AssertionError("p379 ten-scalar interface mismatch")
    recovery = p67_scalar_recovery()
    if not recovery["all_recovered"]:
        raise AssertionError("ten-scalar scalar recovery failed")
    return {
        "task": "s51-uniform-ten-scalar-interface",
        "groups": [
            {
                "representative": rep,
                "positive": list(positive),
                "negative": list(negative),
            }
            for rep, positive, negative in TEN_GROUPS
        ],
        "p67_control": p67,
        "p313_control": p313,
        "p379_control": p379,
        "p67_scalar_recovery": recovery,
        "scope": (
            "Exact p67/p313 interface equivalence: all nonzero 405 "
            "coordinates are fixed field multiples of ten scalar outputs "
            "(group 0 uses p-2 for p=3 mod 4; all others use +/-1)."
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
