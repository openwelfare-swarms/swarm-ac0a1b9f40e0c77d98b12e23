#!/usr/bin/env python3
"""Sample the actual p64 G^mix and ordered K_1^tensor4 on real frames.

This connects the exact p64 S133 weight oracle in s31 to the real p64
K-law frame lift and its 81-coordinate four-factor tensor.  It executes:

1. an actual G^mix push check on sampled plane pairs;
2. the full ordered K_1^tensor4 identity on one sampled plane pair;
3. all four separate first-variation K identities on the same pair.

It is a p64 local/consumer check, not the compressed global sum.
"""

from __future__ import annotations

import argparse
import itertools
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
import s30_s133_gmix_actual_p67 as gmix  # noqa: E402
import s31_p64_signed_weight_samples as weight_oracle  # noqa: E402


P = 9223372037854778803
R = 9223372043186831161
PAIRS = list(itertools.combinations_with_replacement(range(3), 2))
FORMS = [
    (6917529032390123371, 2305843010797016432),
    (6917529032389814729, 6917529032390123371),
    (8316572245822315116, 9100319073661129979),
    (9100319073661129979, 906799797364516045),
]


def v2(frame) -> np.ndarray:
    values = [int(x) % P for x in frame]
    return np.asarray(
        [values[i] * values[j] % P for i, j in PAIRS],
        dtype=object,
    )


def dv2(frame, derivative) -> np.ndarray:
    values = [int(x) % P for x in frame]
    dvalues = [int(x) % P for x in derivative]
    return np.asarray(
        [
            (dvalues[i] * values[j] + values[i] * dvalues[j]) % P
            for i, j in PAIRS
        ],
        dtype=object,
    )


def tensor4(vectors: list[np.ndarray]) -> np.ndarray:
    """Four factors in K-law order j0 fastest."""
    return np.einsum(
        "i,j,k,l->ijkl",
        vectors[0],
        vectors[1],
        vectors[2],
        vectors[3],
        dtype=object,
    ).transpose(3, 2, 1, 0).reshape(1296)


def tensor1(vectors: list[np.ndarray]) -> np.ndarray:
    return np.einsum(
        "i,j,k,l->ijkl",
        vectors[0],
        vectors[1],
        vectors[2],
        vectors[3],
        dtype=object,
    ).transpose(3, 2, 1, 0).reshape(81)


def address(point: tuple[int, int], form: tuple[int, int]) -> int:
    return (form[0] * point[0] + form[1] * point[1]) % R


def frame_at(lift, index: int):
    value, derivative = lift._fdual(index % R, 0)
    return [int(x) % P for x in value], [int(x) % P for x in derivative]


def phi2_and_derivs(lift, point: tuple[int, int]):
    raw = [
        frame_at(lift, address(point, form))
        for form in FORMS
    ]
    factors = [v2(value) for value, _ in raw]
    derivatives = [
        dv2(value, derivative)
        for value, derivative in raw
    ]
    value = tensor4(factors)
    var_vectors = []
    for varying in range(4):
        selected = list(factors)
        selected[varying] = derivatives[varying]
        var_vectors.append(tensor4(selected))
    return value, var_vectors


def phi1_and_derivs(lift, point: tuple[int, int]):
    raw = [
        frame_at(lift, address(point, form))
        for form in FORMS
    ]
    values = [np.asarray(value, dtype=object) for value, _ in raw]
    derivatives = [
        np.asarray(derivative, dtype=object)
        for _, derivative in raw
    ]
    value = tensor1(values)
    var_vectors = []
    for varying in range(4):
        selected = list(values)
        selected[varying] = derivatives[varying]
        var_vectors.append(tensor1(selected))
    return value, var_vectors


def pair_weight(left: int, right: int, cache) -> int:
    for residue in (left, right):
        if residue not in cache:
            cache[residue] = weight_oracle.half_distribution(residue)
    return weight_oracle.pair_weight(cache[left], cache[right])


def run() -> dict:
    lift = qlift.QuotientNativeFrameLift(
        P,
        0,
        2,
        (2956600822393573338, 6122711628536858124),
        (2308053982880181385, 2095561697801668726),
        R,
    )
    # Convert the lift's reversed Veronese order to PAIRS.
    lift_order = ((2, 2), (1, 2), (1, 1), (0, 2), (0, 1), (0, 0))
    permutation = [lift_order.index(pair) for pair in PAIRS]
    k_tensor = np.asarray(lift.K6, dtype=object)[
        :, :, permutation, :
    ][:, :, :, permutation] % P

    weight_cache: dict[int, dict[int, int]] = {}
    push_mismatches = 0
    push_checks = 0
    pairs = [
        ((0, 0), (1, 0)),
        ((1, 1), (0, 2)),
        ((1234567890123456789, 987654321098765432), (7, 11)),
        ((R - 1, R - 1), (1, 1)),
    ]
    inv2 = pow(2, -1, R)
    for x, y in pairs:
        u = (
            (x[0] + y[0]) % R * inv2 % R,
            (x[1] + y[1]) % R * inv2 % R,
        )
        v = (
            (x[0] - y[0]) % R * inv2 % R,
            (x[1] - y[1]) % R * inv2 % R,
        )
        plus = ((u[0] + v[0]) % R, (u[1] + v[1]) % R)
        minus = ((u[0] - v[0]) % R, (u[1] - v[1]) % R)
        g_mix = (
            pair_weight(plus[0], plus[1], weight_cache)
            * pair_weight(minus[0], minus[1], weight_cache)
        ) % P
        target = (
            pair_weight(x[0], x[1], weight_cache)
            * pair_weight(y[0], y[1], weight_cache)
        ) % P
        push_mismatches += int(g_mix != target)
        push_checks += 1

    # Full ordered four-factor K identity on one actual p64 plane pair.
    u = (1234567890123456789 % R, 987654321098765432 % R)
    v = (3141592653589793238 % R, 2718281828459045235 % R)
    plus = ((u[0] + v[0]) % R, (u[1] + v[1]) % R)
    minus = ((u[0] - v[0]) % R, (u[1] - v[1]) % R)
    phi2_u, phi2_du = phi2_and_derivs(lift, u)
    phi2_v, phi2_dv = phi2_and_derivs(lift, v)
    b2 = np.outer(phi2_u, phi2_v)
    terminal = gmix.apply_k4_to_b2(b2, k_tensor, p=P)
    phi1_plus, dphi1_plus = phi1_and_derivs(lift, plus)
    phi1_minus, dphi1_minus = phi1_and_derivs(lift, minus)
    terminal_direct = np.outer(phi1_plus, phi1_minus) % P
    value_mismatches = int(
        np.count_nonzero((terminal - terminal_direct) % P)
    )

    variation_mismatches = []
    left_variation_mismatches = []
    right_variation_mismatches = []
    for varying in range(4):
        # Differentiate the left and right tensor legs separately.
        left = gmix.apply_k4_to_b2(
            np.outer(phi2_du[varying], phi2_v), k_tensor, p=P
        )
        right = gmix.apply_k4_to_b2(
            np.outer(phi2_u, phi2_dv[varying]), k_tensor, p=P
        )
        left_output = (
            np.outer(dphi1_plus[varying], phi1_minus)
            + np.outer(phi1_plus, dphi1_minus[varying])
        ) % P
        right_output = (
            np.outer(dphi1_plus[varying], phi1_minus)
            - np.outer(phi1_plus, dphi1_minus[varying])
        ) % P
        left_variation_mismatches.append(
            int(np.count_nonzero((left - left_output) % P))
        )
        right_variation_mismatches.append(
            int(np.count_nonzero((right - right_output) % P))
        )
        # H maps the separate legs to (left+right, left-right).
        combined = (left + right) % P
        variation_mismatches.append(
            int(np.count_nonzero((combined - 2 * np.outer(
                dphi1_plus[varying], phi1_minus
            )) % P))
        )

    return {
        "task": "s32-p64-gmix-frame-sample",
        "p": P,
        "r": R,
        "K_nonzero": int(np.count_nonzero(k_tensor)),
        "sample_push_pairs": push_checks,
        "sample_push_mismatches": push_mismatches,
        "K4_value_entries": 6561,
        "K4_value_mismatches": value_mismatches,
        "K4_first_variation_entries": 4 * 6561,
        "K4_first_variation_mismatches": variation_mismatches,
        "K4_left_variation_mismatches": left_variation_mismatches,
        "K4_right_variation_mismatches": right_variation_mismatches,
        "per_K4_application_charge": {
            "multiplications": 2_974_320,
            "additions": 2_416_635,
        },
        "sample_total_charge": {
            "K4_applications": 9,
            "multiplications": 9 * 2_974_320,
            "additions": 9 * 2_416_635,
        },
        "scope": (
            "Actual p64 S133 weight and frame: sampled G^mix push, one full "
            "ordered K1^tensor4 value matrix, and its four first variations. "
            "Not a global compressed sum or scalar recovery."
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
