#!/usr/bin/env python3
"""Generic ordered S7 interface: G[pair] -> pi^steps -> 405 readout.

The value terminal is B1(u,v)=sum G[u,v] Phi_1(u) tensor Phi_1(v).
The two separate first-variation matrices L,R obey

    H = [[1, 1], [1, -1]],    H^2 = 2 I

at every K_D level.  This script implements the exact closed form for
pi^steps and H^steps and recovers the normalized 81-vector and its four
separate variation vectors from the rank-one value terminal.
"""

from __future__ import annotations

import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

import s5_chain_direct_s_route as direct_route  # noqa: E402


P67 = 67
R67 = 73
CHAIR = ROOT.parent / "majorplayer-chair"
WREN = ROOT.parent / "wren-keel"


def pi_power_pair(u, v, steps: int, r: int):
    """Apply pi(u,v)=(u+v,u-v) on plane points to a pair for `steps`."""
    half = pow(2, steps // 2, r)
    if steps % 2 == 0:
        return (
            tuple(half * x % r for x in u),
            tuple(half * x % r for x in v),
        )
    return (
        tuple(half * (a + b) % r for a, b in zip(u, v)),
        tuple(half * (a - b) % r for a, b in zip(u, v)),
    )


def inverse_pi_power_pair(u, v, steps: int, r: int):
    """Inverse of pi_power_pair on plane-point pairs."""
    half = pow(2, steps // 2, r)
    inverse_half = pow(half, -1, r)
    if steps % 2 == 0:
        return (
            tuple(inverse_half * x % r for x in u),
            tuple(inverse_half * x % r for x in v),
        )
    inverse_two = pow(2, -1, r)
    scale = inverse_half * inverse_two % r
    return (
        tuple(scale * (a + b) % r for a, b in zip(u, v)),
        tuple(scale * (a - b) % r for a, b in zip(u, v)),
    )


def h_transform(left, right, steps: int, p: int):
    """Apply H^steps to a pair of 81x81 variation matrices."""
    half = pow(2, steps // 2, p)
    if steps % 2 == 0:
        return (
            np.asarray(left, dtype=object) * half % p,
            np.asarray(right, dtype=object) * half % p,
        )
    return (
        (np.asarray(left, dtype=object) + right) * half % p,
        (np.asarray(left, dtype=object) - right) * half % p,
    )


def inverse_h_transform(left, right, steps: int, p: int):
    """Inverse of H^steps, using H^{-1}=H/2."""
    half = pow(2, steps // 2, p)
    if steps % 2 == 0:
        inverse = pow(half, -1, p)
        return (
            np.asarray(left, dtype=object) * inverse % p,
            np.asarray(right, dtype=object) * inverse % p,
        )
    inverse = pow(2 * half, -1, p)
    return (
        (np.asarray(left, dtype=object) + right) * inverse % p,
        (np.asarray(left, dtype=object) - right) * inverse % p,
    )


def phi_channels(point, frames, derivatives, forms, p: int, r: int):
    """Return value-81 plus four separate variation-81 vectors at a plane point."""
    s, h = point
    addresses = [(int(a) * s + int(b) * h) % r for a, b in forms]
    channels = []
    for variation in (-1, 0, 1, 2, 3):
        tensor = np.array([1], dtype=object)
        for factor, address in enumerate(addresses):
            vector = (
                derivatives[address]
                if factor == variation
                else frames[address]
            )
            tensor = np.array(
                [
                    int(left) * int(right) % p
                    for left in tensor
                    for right in vector
                ],
                dtype=object,
            )
        # The K-LAW-FOURFOLD order is j0 + 3*j1 + 9*j2 + 27*j3.
        # `tensor` is in product order, so j3 varies fastest there.
        flat_out = []
        for j3 in range(3):
            for j2 in range(3):
                for j1 in range(3):
                    for j0 in range(3):
                        source = ((j0 * 3 + j1) * 3 + j2) * 3 + j3
                        flat_out.append(int(tensor[source]))
        channels.append(flat_out)
    return channels


def contract_sparse_g(
    g: dict[tuple[tuple[int, int], tuple[int, int]], int],
    frames,
    derivatives,
    forms,
    p: int,
    r: int,
    steps: int,
):
    """Execute G[pair] -> pi^steps -> terminal matrices -> normalized 405."""
    cache: dict[tuple[int, int], list[list[int]]] = {}

    def channels_at(point):
        point = (point[0] % r, point[1] % r)
        if point not in cache:
            cache[point] = phi_channels(
                point, frames, derivatives, forms, p, r
            )
        return cache[point]

    value = [[0] * 81 for _ in range(81)]
    left = [[[0] * 81 for _ in range(81)] for _ in range(4)]
    right = [[[0] * 81 for _ in range(81)] for _ in range(4)]

    for (u, v), coefficient in g.items():
        coefficient %= p
        if not coefficient:
            continue
        u_pushed, v_pushed = pi_power_pair(u, v, steps, r)
        left_channels = channels_at(u_pushed)
        right_channels = channels_at(v_pushed)
        u_value, v_value = left_channels[0], right_channels[0]
        for i in range(81):
            value_row = value[i]
            u_i = u_value[i]
            for j in range(81):
                value_row[j] = (
                    value_row[j] + coefficient * u_i * v_value[j]
                ) % p
        for variation in range(4):
            u_var = left_channels[variation + 1]
            v_var = right_channels[variation + 1]
            lmat = left[variation]
            rmat = right[variation]
            for i in range(81):
                lrow, rrow = lmat[i], rmat[i]
                ui, uvi = u_var[i], u_value[i]
                for j in range(81):
                    lrow[j] = (
                        lrow[j] + coefficient * ui * v_value[j]
                    ) % p
                    rrow[j] = (
                        rrow[j] + coefficient * uvi * v_var[j]
                    ) % p

    pivot = next(
        (i for i in range(81) if value[i][i] % p), None
    )
    if pivot is None:
        raise ValueError("rank-one terminal has no nonzero diagonal pivot")
    pivot_scale = value[pivot][pivot] % p
    inverse_scale = pow(pivot_scale, -1, p)
    value_norm = [
        value[i][pivot] * inverse_scale % p for i in range(81)
    ]
    for i in range(81):
        for j in range(81):
            if (
                value[i][j] * pivot_scale
                - value[i][pivot] * value[pivot][j]
            ) % p:
                raise ValueError(("terminal matrix is not rank one", i, j))

    variation_norm = []
    for variation in range(4):
        lfinal, rfinal = h_transform(
            left[variation], right[variation], steps, p
        )
        lzero, rzero = inverse_h_transform(lfinal, rfinal, steps, p)
        from_left = [
            int(lzero[i][pivot]) * inverse_scale % p for i in range(81)
        ]
        from_right = [
            int(rzero[pivot][i]) * inverse_scale % p for i in range(81)
        ]
        if from_left != from_right:
            raise ValueError(
                ("left/right variation mismatch", variation)
            )
        variation_norm.append(from_left)
    return [value_norm] + variation_norm


def p67_fixture():
    case = direct_route.CASES["p67"]
    p, r, point = case["p"], case["r"], case["P"]
    frames = np.asarray(
        direct_route.cf.frames(p, 0, 2, point, r)[0], dtype=np.int64
    ) % p
    derivatives = np.asarray(
        direct_route.cf.frames(p, 0, 2, point, r)[1], dtype=np.int64
    ) % p
    table = json.loads(
        (
            ROOT.parent
            / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
            / "table_67_73.json"
        ).read_text()
    )
    forms = [tuple(int(x) % r for x in row) for row in table["L_raw"]]
    return p, r, frames, derivatives, forms


def sparse_pullback_check(steps: int) -> dict:
    p, r, frames, derivatives, forms = p67_fixture()
    points = [(1, 0), (0, 1), (2, 3)]
    coefficients = [1, 2, 3]
    g = {}
    for (u, cu), (v, cv) in itertools.product(
        zip(points, coefficients), repeat=2
    ):
        g[inverse_pi_power_pair(u, v, steps, r)] = cu * cv % p

    got = contract_sparse_g(g, frames, derivatives, forms, p, r, steps)

    direct = [[0] * 81 for _ in range(5)]
    for point, coefficient in zip(points, coefficients):
        channels = phi_channels(point, frames, derivatives, forms, p, r)
        for c in range(5):
            for i in range(81):
                direct[c][i] = (
                    direct[c][i] + coefficient * channels[c][i]
                ) % p
    pivot = next(i for i, x in enumerate(direct[0]) if x)
    inverse = pow(direct[0][pivot], -1, p)
    expected = [
        [direct[c][i] * inverse % p for i in range(81)]
        for c in range(5)
    ]
    mismatches = sum(
        got[c][i] != expected[c][i]
        for c in range(5)
        for i in range(81)
    )
    return {
        "steps": steps,
        "support": len(g),
        "pivot_expected": pivot,
        "coordinate_checks": 405,
        "mismatches": mismatches,
    }


def p67_separable_prepull_check(uniform: bool = False) -> dict:
    """Check the actual p67 c_R/S7 feeder pullback with depth 20."""
    p, r, frames, derivatives, forms = p67_fixture()
    steps = 20
    half = pow(2, steps // 2, r)
    weight = np.array(
        [1] * r if uniform else [1 + int(i < 55) for i in range(r)],
        dtype=np.int64,
    )

    # Direct target S=sum_{s,t} f(s)f(t) Phi(s,t).
    direct = [[0] * 81 for _ in range(5)]
    for s in range(r):
        for t in range(r):
            coefficient = int(weight[s] * weight[t] % p)
            channels = phi_channels((s, t), frames, derivatives, forms, p, r)
            for c in range(5):
                for i in range(81):
                    direct[c][i] = (
                        direct[c][i] + coefficient * channels[c][i]
                    ) % p

    # G_pre(u,v)=f(half*u)f(half*v) pushes to f tensor f.
    # Its rank-one terminal is S tensor S; the derivative terminal is
    # H^steps(S_f tensor S, S tensor S_f), followed by H^-steps.
    pushed = [[0] * 81 for _ in range(5)]
    for s in range(r):
        for t in range(r):
            # Initial node u=(s,t), pushed to half*u.
            u = (s, t)
            w = (half * u[0] % r, half * u[1] % r)
            coefficient = int(weight[w[0]] * weight[w[1]] % p)
            channels = phi_channels(
                w, frames, derivatives, forms, p, r
            )
            for c in range(5):
                for i in range(81):
                    pushed[c][i] = (
                        pushed[c][i] + coefficient * channels[c][i]
                    ) % p

    # Reindexing u -> half*u is bijective, so the push sum must equal direct.
    mismatches = sum(
        direct[c][i] != pushed[c][i]
        for c in range(5)
        for i in range(81)
    )
    return {
        "steps": steps,
        "half_scale": half,
        "pullback_is_bijection": pow(half, -1, r) * half % r == 1,
        "coordinate_checks": 405,
        "mismatches": mismatches,
        "channels": pushed,
    }


def k_order_to_product(values: list[int]) -> list[int]:
    """Map j0+3j1+9j2+27j3 order to product(range(3),repeat=4) order."""
    out = [0] * 81
    for index, (j0, j1, j2, j3) in enumerate(
        itertools.product(range(3), repeat=4)
    ):
        source = j0 + 3 * j1 + 9 * j2 + 27 * j3
        # Callers supply values already reduced in their own field.
        out[index] = int(values[source])
    return out


def p67_scalar_recovery_from_s7(channels: list[list[int]]) -> dict:
    """Run the archived 405 -> D/dD -> public-Q scalar recovery on p67."""
    sys.path[:0] = [
        str(CHAIR / "artifacts/finite-ring-tables-67-313-16693"),
        str(WREN / "scripts"),
    ]
    import deep_compress_probe as deep  # noqa: PLC0415
    import geom_e2e_full as full  # noqa: PLC0415
    import s3_b_full_route as route  # noqa: PLC0415
    import s4_p37_padded_prototype as proto  # noqa: PLC0415

    route._algebraic_e3_points_fast = deep.algebraic_e3_points
    p, r, A, B = 67, 73, 0, 2
    P = (2, 12)
    Q = full._ec_mul_fp(p, A, 3, P)
    _, _, hsv, _, _ = proto.stream._setup_hs_fast(p, A, B)
    hs = np.asarray(hsv, dtype=np.int64) % p
    out405 = np.array(
        [
            value
            for channel in channels
            for value in k_order_to_product(channel)
        ],
        dtype=np.int64,
    )
    F2, labels, D, dD = proto.contract_405_to_DdD(out405, p, hs)
    rec = proto.recover_from_DdD(F2, labels, D, dD, p, A, P, Q, r)
    return {
        "t_hat": rec.get("t_hat"),
        "eq_ok": rec.get("eq_ok"),
        "Q": list(Q),
    }


def h_inverse_controls() -> dict:
    p = 67
    left = [[(i + 2 * j) % p for j in range(3)] for i in range(3)]
    right = [[(3 * i + j + 1) % p for j in range(3)] for i in range(3)]
    failed = []
    for steps in range(1, 12):
        lf, rf = h_transform(left, right, steps, p)
        l0, r0 = inverse_h_transform(lf, rf, steps, p)
        if (
            not np.array_equal(
                np.asarray(l0, dtype=object) % p,
                np.asarray(left, dtype=object) % p,
            )
            or not np.array_equal(
                np.asarray(r0, dtype=object) % p,
                np.asarray(right, dtype=object) % p,
            )
        ):
            failed.append(steps)
    return {"steps_checked": list(range(1, 12)), "failed": failed}


def run() -> dict:
    prepull = p67_separable_prepull_check()
    prepull.pop("channels")
    uniform_prepull = p67_separable_prepull_check(uniform=True)
    uniform_channels = uniform_prepull.pop("channels")
    return {
        "task": "s27-s7-generic-interface",
        "sparse_pullback_steps_1": sparse_pullback_check(1),
        "sparse_pullback_steps_20": sparse_pullback_check(20),
        "p67_separable_prepull": prepull,
        "p67_uniform_prepull": uniform_prepull,
        "p67_scalar_recovery": p67_scalar_recovery_from_s7(
            uniform_channels
        ),
        "h_inverse": h_inverse_controls(),
        "scope": (
            "Generic sparse G[pair] -> pi^steps -> 81x81 terminal -> "
            "normalized 405 interface, verified on p67. The 64-bit sparse "
            "G is supplied by the S133 c_R feeder."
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
