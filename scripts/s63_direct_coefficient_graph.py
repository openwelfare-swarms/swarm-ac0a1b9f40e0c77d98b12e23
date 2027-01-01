#!/usr/bin/env python3
"""Direct p67 coefficient graph from K, seed, forms and selector.

The graph emits the 405 final coordinates directly:

  C[channel, coordinate] =
      sum_(s,h) w(s,h) product_(i=0..3) U_i(L_i(s,h)),

where channel zero uses F in all four factors and channel i replaces just
factor i by dF.  No G_mix, B_D, K_D or 33-state object is formed.

The p67 selector is supplied as its exact evaluated residue weights.  This
script verifies the direct output graph and its arithmetic gates; derivation
of the selector from its digit rule is a separate charged stage.
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

import s11_seed_multiplier_referee as s11  # noqa: E402
import s27_s7_generic_interface as s27  # noqa: E402


P = 67
R = 73
PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


class Count:
    def __init__(self) -> None:
        self.mul = 0
        self.add = 0
        self.sub = 0
        self.inv = 0

    def total(self) -> int:
        return self.mul + self.add + self.sub

    def as_dict(self) -> dict:
        return {
            "mul": self.mul,
            "add": self.add,
            "sub": self.sub,
            "inverse": self.inv,
            "total_field_gates": self.total(),
        }


def counted_rows(k_law: list, seed: list[int], count: Count):
    """Replay s11's row generator while charging every field operation."""

    def mul(a, b):
        count.mul += 1
        return a * b % P

    def add(a, b):
        count.add += 1
        return (a + b) % P

    def sub(a, b):
        count.sub += 1
        return (a - b) % P

    def inv(a):
        count.inv += 1
        # p - 2 = 65 = 2^6 + 1: six squarings and one multiplication.
        count.mul += 7
        return pow(a, -1, P)

    def v2(x):
        return [mul(x[i], x[j]) for i, j in PAIRS]

    def dv2(x, dx):
        return [
            add(mul(dx[i], x[j]), mul(x[i], dx[j]))
            for i, j in PAIRS
        ]

    def act(x, y):
        output = []
        for row in k_law:
            acc = 0
            for n, (i, j, coefficient) in enumerate(row):
                z = mul(x[i], y[j])
                if coefficient != 1:
                    z = mul(z, coefficient)
                acc = z if n == 0 else add(acc, z)
            output.append(acc)
        return output

    ladder = [seed]
    for _ in range(9):
        volume = v2(ladder[-1])
        ladder.append(act(volume, volume)[2::3])
    assert ladder[-1] == seed

    c0 = inv(seed[0])
    d0 = []
    for value in act([0, 0, 0, 0, 1, 0], v2(seed))[::3]:
        d0.append(sub(0, mul(value, c0)))

    d_scaled = d0
    for value in ladder[:-1]:
        d_scaled = act(dv2(value, d_scaled), v2(value))[2::3]
    z_norm = sub(0, mul(d_scaled[0], inv(511 % P)))

    frames = [[0, 0, 1], seed]
    derivs = [
        [0, 1, 0],
        [add(a, mul(mul(c0, z_norm), b)) for a, b in zip(d0, seed)],
    ]
    for n in range(2, R):
        a, b = (n + 1) // 2, n // 2
        offset = 0 if n % 2 else 2
        f = act(v2(frames[a]), v2(frames[b]))[offset::3]
        d = act(dv2(frames[a], derivs[a]), v2(frames[b]))[offset::3]
        if n % 2:
            f = [mul(x, c0) for x in f]
            d = [mul(sub(x, mul(z_norm, y)), c0) for x, y in zip(d, f)]
        frames.append(f)
        derivs.append(d)
    return frames, derivs


def direct_outputs(frames, derivs, forms, weight):
    """Execute the direct coefficient graph and count output-stage gates."""
    outputs = [[0] * 81 for _ in range(5)]
    points = 0
    scale_mul = pair_mul = combine_mul = accumulate_add = 0

    for s in range(R):
        for h in range(R):
            w = int(weight[s, h]) % P
            if not w:
                continue
            points += 1
            addresses = [
                (a * s + b * h) % R for a, b in forms
            ]
            f = [frames[address] for address in addresses]
            d = [derivs[address] for address in addresses]

            # Scale the two possible first-factor vectors by the selector
            # weight, avoiding five separate full-tensor weight products.
            if w == 1:
                sf0 = f[0]
                sd0 = d[0]
            else:
                scale_mul += 6
                sf0 = [(w * x) % P for x in f[0]]
                sd0 = [(w * x) % P for x in d[0]]

            pair_mul += 54

            def pair(a, b):
                return [a[i] * b[j] % P for i in range(3) for j in range(3)]

            p01 = pair(sf0, f[1])
            p01_d0 = pair(sd0, f[1])
            p01_d1 = pair(sf0, d[1])
            p23 = pair(f[2], f[3])
            p23_d2 = pair(d[2], f[3])
            p23_d3 = pair(f[2], d[3])

            for channel, (left, right) in enumerate(
                [
                    (p01, p23),
                    (p01_d0, p23),
                    (p01_d1, p23),
                    (p01, p23_d2),
                    (p01, p23_d3),
                ]
            ):
                combine_mul += 81
                out = outputs[channel]
                for j0 in range(3):
                    for j1 in range(3):
                        a = left[3 * j0 + j1]
                        for j2 in range(3):
                            for j3 in range(3):
                                index = j0 + 3 * j1 + 9 * j2 + 27 * j3
                                term = a * right[3 * j2 + j3] % P
                                if points == 1:
                                    out[index] = term
                                else:
                                    out[index] = (out[index] + term) % P
    accumulate_add = points * 405 - 405
    output_count = {
        "nonzero_selector_points": points,
        "first_factor_weight_mul": scale_mul,
        "pair_mul": pair_mul,
        "tensor_combine_mul": combine_mul,
        "output_accumulate_add": accumulate_add,
        "total_output_gates": (
            scale_mul + pair_mul + combine_mul + accumulate_add
        ),
    }
    return outputs, output_count


def reference_p67(frames, derivs, forms, weight):
    """Independent matrix form of the same definition, for comparison."""
    frames = np.asarray(frames, dtype=np.int64)
    derivs = np.asarray(derivs, dtype=np.int64)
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
    flat_w = (weight.reshape(-1) % P).astype(np.int64)
    reference = []
    for channel in range(5):
        rows_per_factor = []
        for factor in range(4):
            source = derivs if channel and factor == channel - 1 else frames
            rows_per_factor.append(source[addresses[:, factor]])
        full = np.empty((len(points), 81), dtype=np.int64)
        for n in range(len(points)):
            factor_arrays = [rows_per_factor[k][n] for k in range(4)]
            for j0 in range(3):
                for j1 in range(3):
                    for j2 in range(3):
                        for j3 in range(3):
                            index = j0 + 3 * j1 + 9 * j2 + 27 * j3
                            full[n, index] = (
                                factor_arrays[0][j0]
                                * factor_arrays[1][j1]
                                % P
                                * factor_arrays[2][j2]
                                % P
                                * factor_arrays[3][j3]
                                % P
                            )
        reference.append((flat_w @ full % P).tolist())
    return reference


def main():
    k_law = s11.parse_k()
    seed = [59, 51, 38]
    count = Count()
    frames, derivs = counted_rows(k_law, seed, count)
    p, r, fixture_frames, fixture_derivs, forms = s27.p67_fixture()
    assert (p, r) == (P, R)
    assert frames == fixture_frames.tolist()
    assert derivs == fixture_derivs.tolist()

    data = json.loads(
        (ROOT / "reports/s23-actual-s133-weight-matrix.json").read_text()
    )["s23_actual_s133_weight"]
    weight = np.asarray(data["weight"], dtype=np.int64) % P

    outputs, output_count = direct_outputs(
        frames, derivs, forms, weight
    )
    reference = reference_p67(frames, derivs, forms, weight)
    mismatches = sum(
        int(a != b)
        for left, right in zip(outputs, reference)
        for a, b in zip(left, right)
    )
    payload = json.dumps(outputs, separators=(",", ":")).encode()
    result = {
        "task": "s63-direct-coefficient-graph",
        "public_inputs": ["K", "seed", "forms", "p67 evaluated selector"],
        "seed": seed,
        "form_count": len(forms),
        "selector_nonzero": int(np.count_nonzero(weight)),
        "frame_seed_setup_gates": count.as_dict(),
        "output_graph_gates": output_count,
        "total_graph_gates": count.total() + output_count["total_output_gates"],
        "allocated_405_mismatches": mismatches,
        "outputs_sha256": hashlib.sha256(payload).hexdigest(),
        "scope": (
            "Direct 405-coordinate p67 control from public K, seed and forms "
            "plus the evaluated selector. No G_mix, B_D, K_D or 33-state "
            "node is formed. The digit-rule-to-selector setup is not yet "
            "charged in this control."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
