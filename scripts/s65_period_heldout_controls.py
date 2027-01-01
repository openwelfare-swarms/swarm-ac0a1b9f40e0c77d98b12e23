#!/usr/bin/env python3
"""Held-out complete-period controls for validating a cubic-period law."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import s65_cubic_period_seam as period  # noqa: E402
import s65_universal_K_small_family as family  # noqa: E402


CONTROLS = [
    (3853, 3739, -113, 9),
    (3739, 3853, 115, 9),
    (2797, 2887, 91, 11),
]


def scalar_period_outputs(p, r, frames, c, d):
    coordinate80 = 0
    coordinate0000 = 0
    coordinate0111 = 0
    horizontal = np.arange(r, dtype=np.int64)
    for vertical in range(r):
        form2 = (c * vertical + d * horizontal) % r
        form3 = (d * vertical - c * horizontal) % r
        f0 = frames[:, 0]
        f1 = frames[:, 1]
        f2 = frames[:, 2]
        coordinate80 = (
            coordinate80
            + int(f2[vertical])
            * int(np.sum(f2 * f2[form2] % p * f2[form3] % p))
        ) % p
        coordinate0000 = (
            coordinate0000
            + int(f0[vertical])
            * int(np.sum(f0 * f0[form2] % p * f0[form3] % p))
        ) % p
        coordinate0111 = (
            coordinate0111
            + int(f0[vertical])
            * int(np.sum(f1 * f1[form2] % p * f1[form3] % p))
        ) % p
    return coordinate80, coordinate0000, coordinate0111


def cubic_field_data(p, r, signed_l, output):
    L = signed_l if signed_l % 3 == 1 else -signed_l
    cubic = [
        (-(r * (L + 3) - 1) // 27) % p,
        (-(r - 1) // 3) % p,
        1,
    ]
    root = [0, 1, 0]
    periods = [
        root,
        period.field_power(root, p, p, cubic),
        period.field_power(root, p * p, p, cubic),
    ]
    omega = pow(period.primitive_root(p), (p - 1) // 3, p)
    branches = []
    for choice in (omega, omega * omega % p):
        fourier = period.add(
            period.add(
                periods[0],
                period.scale(periods[1], choice, p),
                p,
            ),
            period.scale(periods[2], choice * choice % p, p),
            p,
        )
        cube = period.field_power(fourier, 3, p, cubic)
        if cube[1] or cube[2]:
            continue
        branches.append({
            "omega": choice,
            "B": fourier,
            "norm": cube[0],
            "amplitude": output
            * pow((2 * choice + 1) % p, -1, p)
            % p,
        })
    return branches


def main() -> None:
    tensor = family.signed_k_tensor()
    results = []
    for p, r, L, M in CONTROLS:
        rebuilt_r, frame = family.build_frame_map(p, tensor)
        assert rebuilt_r == r
        frames = np.asarray([frame(index) for index in range(r)]) % p
        witness = None
        for c in range(1, r):
            d = family.sqrt_mod(-1 - c * c, r)
            if d is None:
                continue
            coordinate80, coordinate0000, coordinate0111 = (
                scalar_period_outputs(p, r, frames, c, d)
            )
            if coordinate80 == (p - 1) // 2:
                assert coordinate0111 == -2 * coordinate0000 % p
                witness = {
                    "c": c,
                    "d": d,
                    "S2222": coordinate80,
                    "S0000": coordinate0000,
                    "S0111": coordinate0111,
                }
                break
        assert witness is not None
        results.append({
            "p": p,
            "r": r,
            "L": L,
            "M": M,
            "period_outputs": witness,
            "cubic_branches": cubic_field_data(
                p, r, L, witness["S0000"]
            ),
        })
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "heldout_controls": results,
        "scope": (
            "Held-out executable controls for validating the remaining "
            "map from cubic-period data to S0000."
        ),
    }, indent=2))


if __name__ == "__main__":
    main()
