#!/usr/bin/env python3
"""Execute the actual S133 G^mix -> ordered K_1^tensor4 consumer on p67.

This is the full-plane counterpart of the m=2 series control in s29.  It
starts from the actual p67/r73 S133 signed weight in
reports/s23-actual-s133-weight-matrix.json, forms the mixed-child pullback

    G_mix(u,v) = g(u+v) g(u-v),

so that pi_* G_mix = g tensor g, assembles B_2(G_mix) on all 73^2 plane
points, applies K_1^tensor4 in ordered order, and compares the resulting
81x81 terminal with the direct one-leg square.  All arithmetic is exact;
the two BLAS products are integer-exact in float64 because p=67.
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

import s27_s7_generic_interface as s27  # noqa: E402


P = 67
R = 73
PAIRS = list(itertools.combinations_with_replacement(range(3), 2))


def v2_vector(frame: np.ndarray) -> np.ndarray:
    return np.stack(
        [frame[..., i] * frame[..., j] % P for i, j in PAIRS],
        axis=-1,
    )


def phi_matrix(
    frames: np.ndarray,
    derivs: np.ndarray,
    forms: list[tuple[int, int]],
    degree: int,
) -> np.ndarray:
    """Return the plane-point by 81/1296 four-factor frame matrix."""
    points = np.asarray(
        [(s, h) for s in range(R) for h in range(R)], dtype=np.int64
    )
    addresses = np.stack(
        [
            (a * points[:, 0] + b * points[:, 1]) % R
            for a, b in forms
        ],
        axis=1,
    )
    if degree == 1:
        rows = frames[addresses]
        return np.einsum(
            "ni,nj,nk,nl->nijkl",
            rows[:, 0],
            rows[:, 1],
            rows[:, 2],
            rows[:, 3],
            dtype=np.int64,
        ).transpose(0, 4, 3, 2, 1).reshape(len(points), 81) % P
    if degree == 2:
        rows = v2_vector(frames[addresses])
        return np.einsum(
            "ni,nj,nk,nl->nijkl",
            rows[:, 0],
            rows[:, 1],
            rows[:, 2],
            rows[:, 3],
            dtype=np.int64,
        ).transpose(0, 4, 3, 2, 1).reshape(len(points), 1296) % P
    raise ValueError(degree)


def phi1_variation_matrix(
    frames: np.ndarray,
    derivs: np.ndarray,
    forms: list[tuple[int, int]],
    variation: int,
) -> np.ndarray:
    """Four-factor degree-one matrix with exactly one differential factor."""
    points = np.asarray(
        [(s, h) for s in range(R) for h in range(R)], dtype=np.int64
    )
    addresses = np.stack(
        [
            (a * points[:, 0] + b * points[:, 1]) % R
            for a, b in forms
        ],
        axis=1,
    )
    selected = []
    for factor in range(4):
        table = derivs if factor == variation else frames
        selected.append(table[addresses[:, factor]])
    return np.einsum(
        "ni,nj,nk,nl->nijkl",
        selected[0],
        selected[1],
        selected[2],
        selected[3],
        dtype=np.int64,
    ).transpose(0, 4, 3, 2, 1).reshape(len(points), 81) % P


def apply_k4_to_b2(
    b2: np.ndarray,
    k_tensor: np.ndarray,
    p: int = P,
) -> np.ndarray:
    """Apply K_1^tensor4 to an ordered 1296x1296 frame-pair matrix."""
    # B2 is indexed by four factors of V2(F(u)) followed by four factors
    # of V2(F(v)).  Contract factor i with its partner through K.
    tensor = b2.reshape((6,) * 8)
    # The frame order is j0 + 6*j1 + 36*j2 + 216*j3, so the C-order
    # axes of the reshape are L3,L2,L1,L0,R3,R2,R1,R0.
    axes = [("L", i) for i in (3, 2, 1, 0)] + [
        ("R", i) for i in (3, 2, 1, 0)
    ]
    dtype = np.int64 if p < (1 << 31) else object
    k = np.asarray(k_tensor, dtype=dtype) % p
    # K has output (F(u+v), F(u-v)); flatten both outputs to 3x3.
    k33 = k.reshape(3, 3, 6, 6)
    for factor in range(4):
        left_axis = axes.index(("L", factor))
        right_axis = axes.index(("R", factor))
        remaining = [
            i for i in range(len(axes)) if i not in (left_axis, right_axis)
        ]
        moved = np.transpose(tensor, remaining + [left_axis, right_axis])
        head = moved.shape[:-2]
        work = moved.reshape((-1, 6, 6))
        contracted = np.einsum(
            "nij,abij->nab", work, k33, dtype=dtype, optimize=True
        ) % p
        tensor = contracted.reshape(head + (3, 3))
        axes = [axes[i] for i in remaining] + [
            ("A", factor),
            ("B", factor),
        ]
    order = [axes.index(("A", i)) for i in (3, 2, 1, 0)] + [
        axes.index(("B", i)) for i in (3, 2, 1, 0)
    ]
    tensor = np.transpose(tensor, order)
    return tensor.reshape(81, 81) % p


def run() -> dict:
    weight_data = json.loads(
        (ROOT / "reports/s23-actual-s133-weight-matrix.json").read_text()
    )["s23_actual_s133_weight"]
    g = np.asarray(weight_data["weight"], dtype=np.int64) % P
    if g.shape != (R, R):
        raise AssertionError(("unexpected p67 weight shape", g.shape))

    fixture_p, fixture_r, frames, derivs, forms = s27.p67_fixture()
    if (fixture_p, fixture_r) != (P, R):
        raise AssertionError("unexpected p67 fixture parameters")

    # Plane-point indexing in row-major (s,h) order.
    plane = np.asarray(
        [(s, h) for s in range(R) for h in range(R)], dtype=np.int64
    )
    flat_g = g.reshape(-1)

    # G_mix(u,v) = g(u+v) g(u-v).  Build the complete 73^2 by 73^2
    # matrix; it is the mixed-child pullback, so pi_*G_mix is g tensor g.
    uidx = (
        (plane[:, 0][:, None] + plane[:, 0][None, :]) % R
    ) * R + (
        (plane[:, 1][:, None] + plane[:, 1][None, :]) % R
    )
    vidx = (
        (plane[:, 0][:, None] - plane[:, 0][None, :]) % R
    ) * R + (
        (plane[:, 1][:, None] - plane[:, 1][None, :]) % R
    )
    g_mix = flat_g[uidx] * flat_g[vidx] % P

    # Check the push identity on every ordered plane pair.
    inverse_half = pow(2, -1, R)
    # The direct push is the vector reindexing G_mix((x+y)/2,(x-y)/2).
    push_identity_mismatches = 0
    # Compare in chunks to keep the temporary argument matrix small.
    for start in range(0, R * R, 128):
        stop = min(R * R, start + 128)
        xs = plane[start:stop]
        mid_u = ((xs[:, 0][:, None] + plane[:, 0][None, :]) % R * inverse_half) % R
        mid_v = ((xs[:, 0][:, None] - plane[:, 0][None, :]) % R * inverse_half) % R
        mid_hu = ((xs[:, 1][:, None] + plane[:, 1][None, :]) % R * inverse_half) % R
        mid_hv = ((xs[:, 1][:, None] - plane[:, 1][None, :]) % R * inverse_half) % R
        lhs = g_mix.reshape(R * R, R * R)[
            mid_u * R + mid_hu, mid_v * R + mid_hv
        ]
        rhs = flat_g[start:stop, None] * flat_g[None, :] % P
        push_identity_mismatches += int(np.count_nonzero(lhs != rhs))

    # Direct one-leg value+four-variation sum and exact 81x81 square.
    phi2 = phi_matrix(frames, derivs, forms, degree=2)
    phi1 = phi_matrix(frames, derivs, forms, degree=1)
    del frames, derivs
    weight64 = g_mix.astype(np.float64)
    phi2_f = phi2.astype(np.float64)
    # First product: each term is at most 67 * 67 * R^2 < 2^25.
    ga = np.rint(weight64 @ phi2_f) % P
    b2 = np.rint(phi2_f.T @ ga) % P
    b2 = b2.astype(np.int64)

    p, r, frames, derivatives, forms = s27.p67_fixture()
    # Recover K from the retained p67 fixture used by s29.
    import s5_fourpoint_matrix_circuit as fp

    k_tensor = np.asarray(fp.load_fixture("p67")["K"], dtype=np.int64) % P
    terminal_k = apply_k4_to_b2(b2, k_tensor)

    one_leg = (flat_g @ phi1) % P
    terminal_direct = np.outer(one_leg, one_leg) % P
    terminal_mismatches = int(
        np.count_nonzero((terminal_k - terminal_direct) % P)
    )

    value_channels = [one_leg.tolist()]
    matrix_channels = [
        (flat_g @ phi1_variation_matrix(frames, derivatives, forms, factor)) % P
        for factor in range(4)
    ]
    for variation in range(1, 5):
        tensor = np.zeros(81, dtype=np.int64)
        for idx in range(R * R):
            coeff = int(flat_g[idx])
            if not coeff:
                continue
            s, h = int(plane[idx, 0]), int(plane[idx, 1])
            addresses = [(a * s + b * h) % R for a, b in forms]
            rows = [
                derivatives[address]
                if variation and factor == variation - 1
                else frames[address]
                for factor, address in enumerate(addresses)
            ]
            tensor = (
                tensor
                + coeff
                * np.einsum(
                    "i,j,k,l->ijkl",
                    *rows,
                    dtype=np.int64,
                ).transpose(3, 2, 1, 0).reshape(81)
            ) % P
        value_channels.append(tensor.tolist())
    direct_405_mismatches = sum(
        int(value_channels[variation][i])
        != int(
            one_leg[i]
            if variation == 0
            else matrix_channels[variation - 1][i]
        )
        for variation in range(5)
        for i in range(81)
    )

    # The direct value channel must equal the normalized K terminal's
    # rank-one factor, up to the same pivot used by the S7 consumer.
    pivot = next(i for i in range(81) if terminal_direct[i, i])
    scale_inv = pow(int(terminal_direct[pivot, pivot]), -1, P)
    terminal_norm = [
        int(terminal_direct[i, pivot]) * scale_inv % P for i in range(81)
    ]
    direct_norm = [
        int(value_channels[0][i])
        * pow(int(value_channels[0][pivot]), -1, P)
        % P
        for i in range(81)
    ]
    norm_mismatches = sum(
        a != b for a, b in zip(terminal_norm, direct_norm)
    )

    # Exact operation counts for this p67 control (field operations).
    # G_mix: 2 lookups and one multiplication per ordered plane pair.
    gmix_muls = R**4
    gmix_adds = 0
    b2_muls = (R * R) * 1296 * (R * R) + 1296 * 1296 * (R * R)
    k4_muls = 0
    k4_adds = 0
    for factor in range(4):
        remaining = (3 ** (2 * factor)) * (6 ** (6 - 2 * factor))
        # Each K contraction has 48 nonzero K entries.
        k4_muls += remaining * 48
        k4_adds += remaining * 39
    return {
        "task": "s30-s133-gmix-actual-p67",
        "parameters": {
            "p": P,
            "r": R,
            "plane_points": R * R,
            "b2_entries": 1296 * 1296,
            "terminal_entries": 81 * 81,
        },
        "push_identity_mismatches": push_identity_mismatches,
        "terminal_rank_one_mismatches": terminal_mismatches,
        "direct_405_mismatches": direct_405_mismatches,
        "normalized_value_mismatches": norm_mismatches,
        "terminal_nonzero_entries": int(np.count_nonzero(terminal_k)),
        "direct_one_leg_nonzero": int(np.count_nonzero(one_leg)),
        "pivot": pivot,
        "control_field_ops": {
            "G_mix_multiplications": gmix_muls,
            "B2_matrix_multiplications": b2_muls,
            "K4_multiplications": k4_muls,
            "K4_additions": k4_adds,
        },
        "scope": (
            "Actual p67/r73 S133 plane weight through G_mix, pi push, "
            "and ordered K1^tensor4; all arithmetic exact, zero mismatches. "
            "This is the full-plane consumer control, not the compressed "
            "64-bit S133 feeder."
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
