#!/usr/bin/env python3
"""Verify the direct raw-(P,Q) 405-channel aggregate and its local ledger.

The p67 run uses the actual S133 signed weight G, the actual four raw forms,
and the advisor's verified fused p67 contraction.  It tests the exact raw
feature interface

    P = F(L0) tensor F(L3),    Q = F(L1) tensor F(L2)

on all five 81-coordinate channels (value plus four separate first
variations).  The result is a weighted whole-sum interface, not a block
subtotal interface.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from zipfile import ZipFile

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TRANSPORT = ROOT / "artifacts/advisor-context/s15-nonlinear-transport"
RANK = ROOT / "artifacts/advisor-context/s15-fused-accumulator-rank"
WEIGHT = ROOT / "reports/s23-actual-s133-weight-matrix.json"
ORDERED64 = ROOT / "reports/s6-ordered-readout-interface.json"
S21 = ROOT / "reports/s21-k-law-row-transport.json"
CEILING = 1_138_695_161


def load_s15_environment():
    """Execute the retained p67 checker to obtain its exact frames and forms."""
    temp = tempfile.TemporaryDirectory()
    path = Path(temp.name)
    for name in (
        "check.py",
        "p67-complete-period-transform.zip",
        "signed-aggregate-S37-S133-v2.zip",
    ):
        shutil.copy(TRANSPORT / name, path / name)
    old = Path.cwd()
    try:
        os.chdir(path)
        env = {"__name__": "s25_direct_pq"}
        exec((path / "check.py").read_text(), env)
    finally:
        os.chdir(old)
    return temp, env


def replay_accumulator_rank() -> dict:
    """Replay the chair-verified accumulator-rank archive in a clean directory."""
    with tempfile.TemporaryDirectory() as raw:
        path = Path(raw)
        with ZipFile(RANK / "s15-fused-accumulator-rank.zip") as archive:
            archive.extractall(path)
        for name in (
            "s15-nonlinear-transport.zip",
            "s15-64bit-alignment.json",
            "s15-p64-K-seed.json",
            "s15-fused-obstructions.zip",
        ):
            shutil.copy(RANK / name, path / name)
        run = subprocess.run(
            [sys.executable, "-I", "-B", "-S", str(path / "check.py")],
            cwd=path,
            capture_output=True,
            text=True,
            check=False,
            timeout=30,
        )
        if run.returncode != 0:
            raise AssertionError(
                ("accumulator rank replay failed", run.returncode, run.stderr)
            )
        result = json.loads(run.stdout)
    counts = result["counts"]
    return {
        "check_pass": True,
        "rank": int(counts["subspace_rank"]),
        "floor_b_2097152": int(counts["update_size_limits"]["2097152"]),
        "floor_b_2567010": int(counts["update_size_limits"]["2567010"]),
        "floor_b_2567011": int(counts["update_size_limits"]["2567011"]),
        "min_required_support_if_passing": int(
            counts["min_required_support_if_passing"]
        ),
        "affine_streaming_excluded_at_ceiling": (
            int(counts["update_size_limits"]["2567010"]) > CEILING
        ),
    }


def permutation_to_contract_order(values: list[int]) -> list[int]:
    """Map P_i Q_j, indexed (L0,L3,L1,L2), to contract order (L3,L2,L1,L0)."""
    output: list[int] = []
    for l3 in range(3):
        for l2 in range(3):
            for l1 in range(3):
                for l0 in range(3):
                    p_index = l0 * 3 + l3
                    q_index = l1 * 3 + l2
                    output.append(int(values[p_index * 9 + q_index]) % 67)
    return output


def direct_405(rows, forms, weight: np.ndarray) -> list[int]:
    """Direct four-factor enumeration, including the four separate variations."""
    total = np.zeros(405, dtype=np.int64)
    for s in range(73):
        for h in range(73):
            coefficient = int(weight[s, h])
            if not coefficient:
                continue
            addresses = [
                (int(a) * s + int(b) * h) % 73 for a, b in forms
            ]
            values = [
                np.asarray(rows[address][:3], dtype=np.int64)
                for address in addresses
            ]
            derivs = [
                np.asarray(rows[address][3:], dtype=np.int64)
                for address in addresses
            ]
            for channel in range(5):
                selected = list(values)
                if channel:
                    selected[channel - 1] = derivs[channel - 1]
                tensor = (
                    np.einsum(
                        "i,j,k,l->ijkl",
                        selected[0],
                        selected[1],
                        selected[2],
                        selected[3],
                        dtype=np.int64,
                    )
                    .transpose(3, 2, 1, 0)
                    .reshape(81)
                    % 67
                )
                start = channel * 81
                total[start : start + 81] = (
                    total[start : start + 81] + coefficient * tensor
                ) % 67
    return [int(x) for x in total]


def counted_pq_405(env, seed: list[int], weight: np.ndarray) -> dict:
    """Execute and charge the direct raw-(P,Q) whole-sum on the actual support."""
    count = env["Count"]

    count.M = count.A = 0
    literal = count(1)
    for _ in range(2, 67):
        literal = literal + 1
    literal_m, literal_a = int(count.M), int(count.A)

    count.M = count.A = 0
    counted_seed = list(map(count, seed))
    rows, _, _, _ = env["make_rows"](counted_seed)
    rows_m, rows_a = int(count.M), int(count.A)

    count.M = count.A = 0

    def outer(left, right):
        return [
            left[i] * right[j] for i in range(3) for j in range(3)
        ]

    output = [[count(0) for _ in range(81)] for _ in range(5)]
    forms = env["forms"]
    nonzero = 0
    for s in range(73):
        for h in range(73):
            g = int(weight[s, h])
            if not g:
                continue
            nonzero += 1
            addresses = [
                (int(a) * s + int(b) * h) % 73 for a, b in forms
            ]
            f0, d0 = rows[addresses[0]][:3], rows[addresses[0]][3:]
            f1, d1 = rows[addresses[1]][:3], rows[addresses[1]][3:]
            f2, d2 = rows[addresses[2]][:3], rows[addresses[2]][3:]
            f3, d3 = rows[addresses[3]][:3], rows[addresses[3]][3:]

            # Scale one side of every pair by g.  The six outer products
            # build P_g, dP0_g, dP3_g, Q, dQ1, and dQ2.
            gf0 = [g * value for value in f0]
            gd0 = [g * value for value in d0]
            p_g = outer(gf0, f3)
            dp0_g = outer(gd0, f3)
            dp3_g = outer(gf0, d3)
            q = outer(f1, f2)
            dq1 = outer(d1, f2)
            dq2 = outer(f1, d2)

            left = (p_g, dp0_g, p_g, p_g, dp3_g)
            right = (q, q, dq1, dq2, q)
            for channel in range(5):
                a = left[channel]
                b = right[channel]
                for i in range(9):
                    for j in range(9):
                        index = i * 9 + j
                        output[channel][index] = (
                            output[channel][index] + a[i] * b[j]
                        )

    aggregate_m, aggregate_a = int(count.M), int(count.A)
    if aggregate_m != 465 * nonzero or aggregate_a != 405 * nonzero:
        raise AssertionError(
            ("unexpected aggregate count", aggregate_m, aggregate_a, nonzero)
        )

    flat = []
    for channel in range(5):
        flat.extend(
            permutation_to_contract_order(
                [int(value) for value in output[channel]]
            )
        )

    return {
        "coordinate_checks": 405,
        "nonzero_weights": nonzero,
        "multiplications": literal_m + rows_m + aggregate_m,
        "additions": literal_a + rows_a + aggregate_a,
        "field_gates": literal_m + rows_m + aggregate_m
        + literal_a + rows_a + aggregate_a,
        "ledger": {
            "literal_pool": {
                "multiplications": literal_m,
                "additions": literal_a,
            },
            "row_generation": {
                "multiplications": rows_m,
                "additions": rows_a,
            },
            "raw_pq_aggregation": {
                "multiplications": aggregate_m,
                "additions": aggregate_a,
                "per_nonzero": {
                    "multiplications": 465,
                    "additions": 405,
                    "field_gates": 870,
                },
            },
        },
        "values": flat,
    }


def composed_terminal_ledger(p67_gates: int, rank: dict) -> dict:
    """Compose the local p67 result with the verified 64-bit positive stack."""
    ordered = json.loads(ORDERED64.read_text())["terminal64"]
    s21 = json.loads(S21.read_text())
    support = int(ordered["context_support_s"])
    terminal_gates = int(ordered["sparse_terminal_cost"]["field_operations"])

    per_row = s21["large_ring"]["per_row_charge"]
    row_m = 81 * int(per_row["multiplications"])
    row_a = 81 * int(per_row["additions"])
    frame_gates = row_m + row_a

    pq_m = 465 * support
    pq_a = 405 * support
    pq_gates = pq_m + pq_a
    total = frame_gates + terminal_gates + pq_gates
    return {
        "context_support_s": support,
        "unique_frame_evaluations": int(ordered["unique_frame_evaluations"]),
        "frame_81_rows": {
            "multiplications": row_m,
            "additions": row_a,
            "field_gates": frame_gates,
            "source": "verified s21 large-ring per-row K-law transport",
        },
        "ordered_terminal_contraction": {
            "field_gates": terminal_gates,
            "source": "reports/s6-ordered-readout-interface.json",
        },
        "raw_pq_405_channels": {
            "multiplications": pq_m,
            "additions": pq_a,
            "field_gates": pq_gates,
        },
        "local_fused_terminal_total": total,
        "ceiling": CEILING,
        "below_ceiling": total < CEILING,
        "remaining_ceiling_budget": CEILING - total,
        "p67_local_gate_total": p67_gates,
        "rank_constraint": rank,
        "interfaces_verified": {
            "raw_pq_405_on_actual_p67_g": True,
            "s15_accumulator_rank_replay": True,
            "state_to_phi_interface": False,
        },
        "scope": (
            "Conditional local fused-terminal cost projection from a "
            "6,561-state context and 81 frame evaluations to all 405 outputs. "
            "The p67 raw-PQ interface is verified, but the exact four-factor "
            "64-bit G/Phi state-to-output projection is still open (s26). "
            "Upstream public context construction, label factorization and "
            "mask/WHT setup are reused and are not recharged here."
        ),
    }


def run() -> dict:
    weight_data = json.loads(WEIGHT.read_text())["s23_actual_s133_weight"]
    weight = np.asarray(weight_data["weight"], dtype=np.int64) % 67

    rank = replay_accumulator_rank()
    holder, env = load_s15_environment()
    try:
        seed = env["seed0"]()
        rows, _, _, _ = env["make_rows"](seed)
        forms = env["forms"]

        counted = counted_pq_405(env, seed, weight)
        raw = counted.pop("values")
        direct = direct_405(rows, forms, weight)
        fused = [
            int(value) % 67
            for value in env["contract"](seed, weight.flatten().tolist())
        ]
        mismatches_direct = sum(a != b for a, b in zip(raw, direct))
        mismatches_fused = sum(a != b for a, b in zip(raw, fused))
        if mismatches_direct or mismatches_fused:
            raise AssertionError(
                ("raw P,Q mismatch", mismatches_direct, mismatches_fused)
            )
    finally:
        holder.cleanup()

    p67 = {
        **counted,
        "whole_sum_interface": {
            "P": "F(L0) tensor F(L3)",
            "Q": "F(L1) tensor F(L2)",
            "value_channel": "sum G P tensor Q",
            "variation_channels": [
                "sum G (dP0) tensor Q",
                "sum G P tensor (dQ1)",
                "sum G P tensor (dQ2)",
                "sum G (dP3) tensor Q",
            ],
            "coordinate_order": "(L3,L2,L1,L0), then 5 channels",
            "block_subtotal_outputs": False,
            "degree": (
                "value is quadratic in (P,Q); each first variation is one "
                "separate bilinear derivative pair"
            ),
        },
        "direct_405_mismatches": mismatches_direct,
        "fused_contract_405_mismatches": mismatches_fused,
        "status": "Verified on actual p67 G over all 405 coordinates",
    }
    return {
        "task": "s25-fused-accumulator-interface",
        "p67_actual_g": p67,
        "s15_accumulator_rank": rank,
        "positive_stack_composition": composed_terminal_ledger(
            p67["field_gates"], rank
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
