#!/usr/bin/env python3
"""Check the uniform p67/p313 405-coordinate support sizes."""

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


def support_for_fixture(stem: str, p: int, targets: list[int]) -> dict:
    table = (
        ROOT.parent
        / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
        / f"table_{stem}.json"
    )
    data = json.loads(table.read_text())
    r = len(data["F"])
    frames = np.asarray(data["F"], dtype=np.int64) % p
    derivs = np.asarray(data["dF"], dtype=np.int64) % p
    _, av, bv, aw, bw = qlift.fast_quat_basis(r)
    ss = np.arange(r, dtype=np.int64)[:, None]
    hh = np.arange(r, dtype=np.int64)[None, :]
    supports = [set() for _ in range(5)]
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
        for variation in range(5):
            selected = [
                derivs[addrs[i]]
                if variation and i == variation - 1
                else frames[addrs[i]]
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
            channel = s27.k_order_to_product([int(x) for x in tensor])
            supports[variation].update(
                i for i, value in enumerate(channel) if value
            )
    return {
        "stem": stem,
        "p": p,
        "r": r,
        "support_sizes": [len(values) for values in supports],
        "per_vector_support_total": sum(len(values) for values in supports),
    }


def run() -> dict:
    p313 = support_for_fixture(
        "313_349", 313, list(range(20))
    )
    if p313["support_sizes"] != [6, 16, 16, 16, 16]:
        raise AssertionError(("p313 uniform support changed", p313))
    return {
        "task": "s47-uniform-support-scale",
        "p313": p313,
        "scope": (
            "Uniform p313 support agrees with p67 at 6 value + 4x16 "
            "variation coordinates per target vector."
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
