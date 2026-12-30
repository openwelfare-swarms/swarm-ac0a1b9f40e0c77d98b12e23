#!/usr/bin/env python3
"""p67 control for the advisor mixed-child G_mix -> K_D -> 405 interface."""

from __future__ import annotations

import argparse
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

import s27_s7_generic_interface as s27  # noqa: E402


P = 67
R = 73
INV2 = pow(2, -1, R)
WEIGHTS = (1, 1)
CUTOFF = 4


def mu(mask) -> int:
    return sum(WEIGHTS[i] * mask[i] for i in range(2))


def build_a(masks) -> dict:
    """Scalar formal series a_delta(address; T,Y), with no frame factor."""
    result = {mask: {} for mask in masks}
    for mask in masks:
        for z0 in range(-4, 5):
            for z1 in range(-4, 5):
                if z0 % 2 != mask[0] or z1 % 2 != mask[1]:
                    continue
                degree = z0 * z0 + z1 * z1 - mu(mask)
                if degree < 0 or degree > CUTOFF:
                    continue
                address = (z0 * INV2 % R, z1 * INV2 % R)
                key = (degree, z0 + z1)
                result[mask][(address, *key)] = (
                    result[mask].get((address, *key), 0) + 1
                ) % P
    return result


def push_forward(u, v):
    return (
        tuple((u[i] + v[i]) % R for i in range(2)),
        tuple((u[i] - v[i]) % R for i in range(2)),
    )


def solve_symmetric(right, anchor, pivot):
    """Solve X A0^T + A0 X^T = right at a nonzero A0 pivot."""
    a = int(anchor[pivot]) % P
    if not a:
        raise ValueError("pivot is zero")
    inverse_a = pow(a, -1, P)
    inverse_2a2 = pow(2 * a * a, -1, P)
    diagonal = int(right[pivot, pivot]) % P
    column = right[:, pivot]
    result = (
        column * inverse_a - anchor * diagonal * inverse_2a2
    ) % P
    lhs = (
        np.outer(result, anchor) + np.outer(anchor, result)
    ) % P
    if not np.array_equal(lhs, right % P):
        raise AssertionError(("symmetric square-root solve failed",))
    return result.astype(np.int64)


def add_series(dst, key, value):
    dst[key] = (dst.get(key, np.zeros(81, dtype=np.int64)) + value) % P


def add_matrix(dst, key, value):
    dst[key] = (
        dst.get(key, np.zeros((81, 81), dtype=np.int64)) + value
    ) % P


def run() -> dict:
    p, r, frames, derivatives, forms = s27.p67_fixture()
    masks = list(itertools.product((0, 1), repeat=2))
    delta = (0, 0)
    scalar_series = build_a(masks)

    def address_series(mask):
        result = defaultdict(lambda: defaultdict(int))
        for (address, degree, y_degree), coefficient in scalar_series[mask].items():
            result[address][(degree, y_degree)] += coefficient
        return result

    scalar_by_address = {mask: address_series(mask) for mask in masks}

    # G^mix_{2,delta}(u,v), retaining the tagged child series.
    g_mix = defaultdict(lambda: defaultdict(int))
    for gamma in masks:
        child = tuple(delta[i] ^ gamma[i] for i in range(2))
        shift = 2 * (mu(child) + mu(gamma) - mu(delta))
        for u, left_series in scalar_by_address[child].items():
            for v, right_series in scalar_by_address[gamma].items():
                for (e1, y1), c1 in left_series.items():
                    for (e2, y2), c2 in right_series.items():
                        key = (2 * e1 + 2 * e2 + shift, 2 * y1)
                        g_mix[(u, v)][key] = (
                            g_mix[(u, v)][key] + c1 * c2
                        ) % P

    # Exact pi_*G_mix = a_delta a_delta^T check.
    pi_mismatches = 0
    for x, sx in scalar_by_address[delta].items():
        for y, sy in scalar_by_address[delta].items():
            u = tuple((x[i] + y[i]) * INV2 % r for i in range(2))
            v = tuple((x[i] - y[i]) * INV2 % r for i in range(2))
            lhs = {
                key: value % P
                for key, value in g_mix.get((u, v), {}).items()
                if value % P
            }
            rhs = defaultdict(int)
            for (e1, y1), c1 in sx.items():
                for (e2, y2), c2 in sy.items():
                    rhs[(e1 + e2, y1 + y2)] += c1 * c2
            rhs = {
                key: value % P for key, value in rhs.items() if value % P
            }
            if lhs != rhs:
                pi_mismatches += 1

    # Direct U_1,delta series (including variations).
    direct_u = defaultdict(lambda: np.zeros(81, dtype=np.int64))
    direct_var = [
        defaultdict(lambda: np.zeros(81, dtype=np.int64))
        for _ in range(4)
    ]
    for u, series in scalar_by_address[delta].items():
        channels = s27.phi_channels(
            u, frames, derivatives, forms, p, r
        )
        phi = np.asarray(channels[0], dtype=np.int64)
        for key, coefficient in series.items():
            add_series(direct_u, key, coefficient * phi % p)
            for f in range(4):
                add_series(
                    direct_var[f],
                    key,
                    coefficient * np.asarray(channels[f + 1], dtype=np.int64)
                    % p,
                )

    # K4 of B_2(G_mix), keeping the series coefficients T <= CUTOFF.
    lhs_value = defaultdict(lambda: np.zeros((81, 81), dtype=np.int64))
    lhs_var = [
        defaultdict(lambda: np.zeros((81, 81), dtype=np.int64))
        for _ in range(4)
    ]
    for (u, v), series in g_mix.items():
        plus, minus = push_forward(u, v)
        left = s27.phi_channels(plus, frames, derivatives, forms, p, r)
        right = s27.phi_channels(minus, frames, derivatives, forms, p, r)
        value_matrix = np.outer(left[0], right[0]) % p
        var_matrices = []
        for f in range(4):
            var_matrices.append(
                (
                    np.outer(left[f + 1], right[0])
                    + np.outer(left[0], right[f + 1])
                )
                % p
            )
        for key, coefficient in series.items():
            if key[0] > CUTOFF:
                continue
            add_matrix(lhs_value, key, coefficient * value_matrix % p)
            for f in range(4):
                add_matrix(
                    lhs_var[f], key, coefficient * var_matrices[f] % p
                )

    # Direct value and variation matrices from the one-leg series.
    rhs_value = defaultdict(lambda: np.zeros((81, 81), dtype=np.int64))
    rhs_var = [
        defaultdict(lambda: np.zeros((81, 81), dtype=np.int64))
        for _ in range(4)
    ]
    u_keys = sorted(direct_u)
    for k1 in u_keys:
        for k2 in u_keys:
            key = (k1[0] + k2[0], k1[1] + k2[1])
            if key[0] > CUTOFF:
                continue
            add_matrix(
                rhs_value,
                key,
                np.outer(direct_u[k1], direct_u[k2]) % p,
            )
            for f in range(4):
                add_matrix(
                    rhs_var[f],
                    key,
                    (
                        np.outer(direct_var[f][k1], direct_u[k2])
                        + np.outer(direct_u[k1], direct_var[f][k2])
                    )
                    % p,
                )

    matrix_mismatches = 0
    for key in set(lhs_value) | set(rhs_value):
        if key[0] > CUTOFF:
            continue
        matrix_mismatches += int(
            np.count_nonzero(lhs_value[key] != rhs_value[key])
        )
        for f in range(4):
            matrix_mismatches += int(
                np.count_nonzero(lhs_var[f][key] != rhs_var[f][key])
            )

    # Exact one-leg square-root recurrence with variations.
    anchor = direct_u[(0, 0)]
    pivot = next(i for i, value in enumerate(anchor) if value)
    recovered = {(0, 0): anchor.copy()}
    recovered_var = [
        {(0, 0): np.zeros(81, dtype=np.int64)} for _ in range(4)
    ]
    # Constant-term variation equations.
    for f in range(4):
        recovered_var[f][(0, 0)] = solve_symmetric(
            lhs_var[f][(0, 0)], anchor, pivot
        )

    target_keys = sorted(
        [key for key in lhs_value if key[0] <= CUTOFF and key != (0, 0)],
        key=lambda key: (key[0], key[1]),
    )
    for key in target_keys:
        residual = lhs_value[key].copy()
        for k1 in list(recovered):
            k2 = (key[0] - k1[0], key[1] - k1[1])
            if k2 in recovered and k1 != (0, 0) and k2 != (0, 0):
                residual = (
                    residual - np.outer(recovered[k1], recovered[k2])
                ) % P
        recovered[key] = solve_symmetric(residual, anchor, pivot)

        for f in range(4):
            residual_var = lhs_var[f][key].copy()
            for k1 in list(recovered):
                k2 = (key[0] - k1[0], key[1] - k1[1])
                if k2 not in recovered:
                    continue
                if k1 != (0, 0) and k2 != (0, 0):
                    residual_var = (
                        residual_var
                        - np.outer(recovered_var[f][k1], recovered[k2])
                        - np.outer(recovered[k1], recovered_var[f][k2])
                    ) % P
            residual_var = (
                residual_var
                - np.outer(recovered[key], recovered_var[f][(0, 0)])
                - np.outer(recovered_var[f][(0, 0)], recovered[key])
            ) % P
            recovered_var[f][key] = solve_symmetric(
                residual_var, anchor, pivot
            )

    recovered_mismatches = 0
    checked_components = 0
    for key, vector in recovered.items():
        checked_components += 81 * 5
        recovered_mismatches += int(
            np.count_nonzero(vector != direct_u[key])
        )
        for f in range(4):
            recovered_mismatches += int(
                np.count_nonzero(
                    recovered_var[f][key] != direct_var[f][key]
                )
            )

    return {
        "task": "s29-gmix-p67-control",
        "parameters": {
            "p": p,
            "r": r,
            "m": 2,
            "weights": list(WEIGHTS),
            "cutoff": CUTOFF,
            "series_keys": len(recovered),
            "pivot": pivot,
        },
        "pi_identity_mismatches": pi_mismatches,
        "ordered_K4_matrix_mismatches": matrix_mismatches,
        "recovered_components_checked": checked_components,
        "recovered_mismatches": recovered_mismatches,
        "scope": (
            "Actual p67 frame/forms and a truncated m=2 formal series: "
            "tagged mixed-child G_mix, pi identity, ordered K4, and "
            "single-leg value+four-variation extraction."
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
