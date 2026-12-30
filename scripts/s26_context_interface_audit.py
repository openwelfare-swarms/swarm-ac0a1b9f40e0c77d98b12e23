#!/usr/bin/env python3
"""Audit how the 6,561-state scalar context can feed the four-factor target."""

from __future__ import annotations

import argparse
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
import s6_seed_aggregation_closure as closure  # noqa: E402
import s6_sparse_degree_reduction as sparse  # noqa: E402


def build_context(b: int, d: int, m: int, r: int, steps: int, p: int):
    """Build the unweighted scalar-step context and its pushed terminal."""
    columns = [pow(b, j, r) for j in range(d)] + [0] * (m - d - 1) + [0]
    inv2 = pow(2, -1, r)
    steps_residue = [value * inv2 % r for value in columns]
    state: dict[tuple[int, int], int] = {(0, 0): 1}
    for step in steps_residue:
        left_step: dict[tuple[int, int], int] = {}
        for (left, right), value in state.items():
            for destination in (
                closure.fold(left + step, r),
                closure.fold(left - step, r),
            ):
                left_step[(destination, right)] = (
                    left_step.get((destination, right), 0) + value
                )
        new: dict[tuple[int, int], int] = {}
        for key, value in state.items():
            new[key] = new.get(key, 0) + value
        for (left, right), value in left_step.items():
            new[(left, right)] = new.get((left, right), 0) + value
            new[(right, left)] = new.get((right, left), 0) + value
            for destination in (
                closure.fold(right + step, r),
                closure.fold(right - step, r),
            ):
                new[(left, destination)] = (
                    new.get((left, destination), 0) + value
                )
        state = {
            key: value % p for key, value in new.items() if value % p
        }
    g: dict[tuple[int, int], int] = {}
    for (left, right), coefficient in state.items():
        left_values = [left] if left == 0 else [left, (-left) % r]
        right_values = [right] if right == 0 else [right, (-right) % r]
        inverse_multiplicity = pow(
            (1 if left == 0 else 2) * (1 if right == 0 else 2),
            -1,
            p,
        )
        for a in left_values:
            for b in right_values:
                key = ((a + b) % r, (a - b) % r)
                g[key] = (
                    g.get(key, 0) + coefficient * inverse_multiplicity
                ) % p
    g = {key: value for key, value in g.items() if value}
    reduced: dict[tuple[int, int], int] = {}
    for (left, right), coefficient in g.items():
        key = sparse.pi_power(left, right, steps, r)
        reduced[key] = (reduced.get(key, 0) + coefficient) % p
    reduced = {key: value for key, value in reduced.items() if value}
    return g, reduced


def collision_free_p313_audit() -> dict:
    """Use r=349 with B=3,d=4 so the 81 signed nodes do not wrap modulo r."""
    case = direct_route.CASES["p313"]
    p, r, point = case["p"], case["r"], case["P"]
    frames = np.asarray(
        direct_route.cf.frames(p, 0, 10, point, r)[0], dtype=np.int64
    ) % p
    derivatives = np.asarray(
        direct_route.cf.frames(p, 0, 10, point, r)[1], dtype=np.int64
    ) % p
    table = json.loads(
        (
            ROOT.parent
            / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
            / "table_313_349.json"
        ).read_text()
    )
    lam = int(table["lambda"])
    omega = int(table["omega_roots"][0])
    omega2 = omega * omega % r

    g, reduced = build_context(3, 4, 37, r, 51, p)
    left_nodes = sorted({u for u, _ in reduced})
    right_nodes = sorted({v for _, v in reduced})
    cartesian = len(reduced) == len(left_nodes) * len(right_nodes)
    uniform = len(set(reduced.values())) == 1

    def bvec(x: int) -> list[int]:
        x %= r
        ox = omega * x % r
        o2x = omega2 * x % r
        lx = lam * x % r
        w = [frames[:, i] for i in range(3)] + [
            derivatives[:, i] for i in range(3)
        ]
        deriv = w[3:]
        out = [
            int(w[0][x] * w[0][ox] % p * w[2][o2x] % p),
            int(w[0][x] * w[1][ox] % p * w[2][o2x] % p),
            int(w[1][x] * w[1][ox] % p * w[2][o2x] % p),
            int(w[2][x] * w[2][ox] % p * w[2][o2x] % p),
            int(3 * deriv[0][x] % p * w[0][ox] % p * w[0][o2x] % p),
            int(
                (
                    deriv[0][x] * w[0][ox] % p * w[1][o2x]
                    + w[0][x] * deriv[0][ox] % p * w[1][o2x]
                    + w[0][x] * w[0][ox] % p * deriv[1][o2x]
                )
                % p
            ),
        ]
        for i in (0, 1, 5):
            for j, k, ell in (
                (0, 0, 1),
                (0, 1, 1),
                (0, 2, 2),
                (1, 1, 1),
                (1, 2, 2),
            ):
                out.append(
                    int(
                        w[i][lx]
                        * w[j][x]
                        % p
                        * w[k][x]
                        % p
                        * w[ell][x]
                        % p
                    )
                )
        for i in (2, 3, 4):
            for j, k, ell in (
                (0, 0, 2),
                (0, 1, 2),
                (1, 1, 2),
                (2, 2, 2),
            ):
                out.append(
                    int(
                        w[i][lx]
                        * w[j][x]
                        % p
                        * w[k][x]
                        % p
                        * w[ell][x]
                        % p
                    )
                )
        return out

    direct_psi, _ = direct_route.direct_psi33(
        frames,
        derivatives,
        p,
        r,
        lam,
        omega,
    )
    summed = [0] * 33
    for u in left_nodes:
        values = bvec(u)
        for index in range(33):
            summed[index] = (summed[index] + values[index]) % p

    # Scalar K-law terminal and the direct weighted box for scalar F.
    scalar_sum = sum(
        (frames[u] for u in left_nodes), np.zeros(3, dtype=np.int64)
    ) % p
    direct_box = sum(
        (frames[x % r] for x in range(81)), np.zeros(3, dtype=np.int64)
    ) % p

    forms = np.asarray(table["L_raw"], dtype=np.int64) % r

    def frame81(s: int, h: int) -> np.ndarray:
        output = np.array([1], dtype=np.int64)
        for a, b in forms:
            output = (
                np.einsum("i,j->ij", output, frames[(int(a) * s + int(b) * h) % r])
                .reshape(-1)
                % p
            )
        return output

    coefficient = next(iter(reduced.values()))
    grid = np.zeros(81, dtype=np.int64)
    for s, h in reduced:
        grid = (grid + coefficient * frame81(s, h)) % p
    direct_plane = np.zeros(81, dtype=np.int64)
    for s in range(r):
        for h in range(r):
            direct_plane = (direct_plane + frame81(s, h)) % p
    direct_box2 = np.zeros(81, dtype=np.int64)
    for s in range(81):
        for h in range(81):
            direct_box2 = (direct_box2 + frame81(s, h)) % p

    return {
        "fixture": "p313/r349",
        "b": 3,
        "d": 4,
        "steps": 51,
        "source_support": len(g),
        "pushed_support": len(reduced),
        "left_nodes": len(left_nodes),
        "right_nodes": len(right_nodes),
        "cartesian_support": cartesian,
        "uniform_coefficient": uniform,
        "omega": omega,
        "lambda": lam,
        "psi33_direct_sum": direct_psi,
        "psi33_node_sum": summed,
        "psi33_coordinate_mismatches": int(
            sum(a != b for a, b in zip(direct_psi, summed))
        ),
        "scalar_node_sum": [int(x) for x in scalar_sum],
        "scalar_direct_box_0_81": [int(x) for x in direct_box],
        "scalar_box_mismatches": int(
            sum(a != b for a, b in zip(scalar_sum, direct_box))
        ),
        "cartesian_grid_vs_direct_plane_mismatches": int(
            np.count_nonzero(grid != direct_plane)
        ),
        "cartesian_grid_vs_direct_box81_mismatches": int(
            np.count_nonzero(grid != direct_box2)
        ),
        "cartesian_grid_vs_direct_plane_ratio_count": len(
            {
                int(grid[i]) * pow(int(direct_plane[i]), -1, p) % p
                for i in range(81)
                if grid[i] and direct_plane[i]
            }
        ),
    }


def p64_terminal_shape() -> dict:
    """Read the already verified 64-bit scalar context shape."""
    receipt = json.loads(
        (ROOT / "reports/s6-ordered-readout-interface.json").read_text()
    )
    terminal = receipt["terminal64"]
    return {
        "context_support_s": terminal["context_support_s"],
        "unique_frame_evaluations": terminal["unique_frame_evaluations"],
        "terminal_rank": terminal["terminal_rank"],
        "terminal_nonzero_entries": terminal["terminal_nonzero_entries"],
        "scope": (
            "Scalar-direction K_D witness; terminal is 3x3 and has only "
            "B1[2,2]. It does not by itself provide the four-factor 81x81 "
            "terminal in K-LAW-C_R-S7-CONTEXT."
        ),
    }


def run() -> dict:
    return {
        "task": "s26-context-interface-audit",
        "collision_free_p313": collision_free_p313_audit(),
        "p64_scalar_terminal": p64_terminal_shape(),
        "status": (
            "The 81-node collision-free pushed state is not itself a "
            "quadrature for Psi, the direct box, or the Cartesian-grid "
            "four-factor plane sum; the exact G/Phi/endpoint interface "
            "remains to be supplied by the formal box construction."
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
