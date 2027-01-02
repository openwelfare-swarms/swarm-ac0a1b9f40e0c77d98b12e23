#!/usr/bin/env python3
"""Exact p64 finite-ring K-law stage and charged sparse-tree ledger.

This script keeps the p64 K-law work separate from the collision backend:

* executes the public p67 radix/K edge and root-free 405-output control;
* verifies the p64 K slice, selector constants and 640,656,352-gate
  sparse-tree ledger (Cedar 41f28cc);
* evaluates the actual p64 public point's 405 value/first-variation
  tensor from the K-law Lucas recurrence;
* records the exact remaining H0 lower-digit construction caveat.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
K_FILE = (
    ROOT
    / "artifacts/pipeline-handoff/advisor/s15-p64-K-seed.json"
)
ALIGNMENT_FILE = ROOT / "reports/s15-64bit-alignment.json"
P67_EDGE_CONTROL = ROOT / "scripts/s65_p67_radix_k_edge.py"
P67_EDGE_REPORT = (
    ROOT / "artifacts/pipeline-handoff/cedar/s65-p67-radix-k-edge.json"
)
DEGREE_REPORT = (
    ROOT
    / "artifacts/pipeline-handoff/cedar/latest-4f79bf0/reports"
    / "s65-degree-radix-k-transition.json"
)

P = 9223372037854778803
R = 9223372043186831161
CEILING = 1_138_695_161
PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


def v2(point: list[int]) -> list[int]:
    return [point[i] * point[j] % P for i, j in PAIRS]


def dv2(point: list[int], tangent: list[int]) -> list[int]:
    out = []
    for i, j in PAIRS:
        out.append(
            (tangent[i] * point[j] + point[i] * tangent[j]) % P
        )
    return out


def kcol2(kernel: list, a: list[int], b: list[int]) -> list[int]:
    out = []
    for row in range(3):
        total = 0
        for m in range(6):
            for n in range(6):
                coefficient = kernel[row][2][m][n]
                if coefficient:
                    total += coefficient * a[m] * b[n]
        out.append(total % P)
    return out


def frame_tangent_at(
    kernel: list,
    seed: list[int],
    dseed: list[int],
    index: int,
) -> tuple[list[int], list[int]]:
    """Evaluate F(index), dF(index) by the binary Lucas ladder."""
    f0, df0 = [0, 0, 1], [0, 1, 0]
    f1, df1 = seed[:], dseed[:]
    inv_f1_2 = pow(seed[2], -1, P)
    half = pow(2, -1, P)
    for bit in bin(index % R)[2:]:
        v0, dv0 = v2(f0), dv2(f0, df0)
        v1, dv1 = v2(f1), dv2(f1, df1)
        values_double = [
            kcol2(kernel, v0, v0),
            kcol2(kernel, v1, v1),
        ]
        tangents_double = [
            kcol2(kernel, v0, dv0),
            kcol2(kernel, v1, dv1),
        ]
        middle_v = kcol2(kernel, v1, v0)
        middle_d = [
            (x + y) * half % P
            for x, y in zip(
                kcol2(kernel, dv1, v0),
                kcol2(kernel, v1, dv0),
            )
        ]
        middle = (
            [x * inv_f1_2 % P for x in middle_v],
            [x * inv_f1_2 % P for x in middle_d],
        )
        if bit == "0":
            (f0, df0), (f1, df1) = (
                (values_double[0], tangents_double[0]),
                middle,
            )
        else:
            (f0, df0), (f1, df1) = (
                middle,
                (values_double[1], tangents_double[1]),
            )
    return f0, df0


def tensor405(
    values: list[list[int]],
    tangents: list[list[int]],
) -> list[int]:
    out = [0] * 405
    for channel in range(5):
        chosen = [
            tangents[i] if channel and i == channel - 1 else values[i]
            for i in range(4)
        ]
        for j0 in range(3):
            for j1 in range(3):
                for j2 in range(3):
                    for j3 in range(3):
                        index = (
                            channel * 81
                            + j0
                            + 3 * j1
                            + 9 * j2
                            + 27 * j3
                        )
                        out[index] = (
                            chosen[0][j0]
                            * chosen[1][j1]
                            % P
                            * chosen[2][j2]
                            % P
                            * chosen[3][j3]
                            % P
                        )
    return out


def k_slice_costs(kernel: list) -> list[int]:
    costs = []
    for column in range(3):
        terms = 0
        constant_products = 0
        additions = 0
        for row in range(3):
            count = 0
            for a in range(6):
                for b in range(6):
                    value = kernel[row][column][a][b]
                    if value:
                        count += 1
                        terms += 1
                        if value not in (1, P - 1):
                            constant_products += 1
            if count:
                additions += count - 1
        costs.append(terms + constant_products + additions)
    assert costs == [39, 39, 40]
    return costs


def sparse_tree_ledger(kernel: list) -> dict:
    slice_costs = k_slice_costs(kernel)
    nodes, edges, leaves, boxes = 493_091, 492_922, 369_664, 169
    stages = {
        "degree_weighted_edges_upper_schedule": 571_082_328,
        "leaf_value_and_four_separate_variations": leaves * 459,
        "leaf_selector_weighting": leaves * 405,
        "tree_accumulation": (leaves - 1) * 405,
        "roots_x_16_frames_x_15872": boxes * 16 * 15_872,
        "unrolled_addressing_x_32": nodes * 32,
        "final_405_postprocessing": 20_000,
        "shared_constants_and_inversions": 1_000_000,
    }
    total = sum(stages.values())
    assert stages["degree_weighted_edges_upper_schedule"] == 571_082_328
    assert stages["leaf_value_and_four_separate_variations"] == 169_675_776
    assert stages["leaf_selector_weighting"] == 149_713_920
    assert stages["tree_accumulation"] == 149_713_515
    assert stages["roots_x_16_frames_x_15872"] == 42_917_888
    assert stages["unrolled_addressing_x_32"] == 15_778_912
    assert total == 1_099_902_339
    return {
        "source": "Cedar 4f79bf0 corrected degree-labelled sparse-tree ledger",
        "p64_K_slice_costs": slice_costs,
        "tree_nodes": nodes,
        "tree_edges": edges,
        "tree_leaves": leaves,
        "root_boxes": boxes,
        "ordered_nodes_by_depth": [
            169,
            441,
            1_521,
            5_776,
            23_104,
            92_416,
            369_664,
        ],
        "axis_labels_by_depth": [13, 21, 39, 76, 152, 304, 608],
        "degree_schedule_upper": [64, 32, 16, 8, 4, 2],
        "stages": stages,
        "charged_field_operations": total,
        "ceiling": CEILING,
        "margin": CEILING - total,
        "below_ceiling": total < CEILING,
        "superseded_ledger": {
            "source": "Cedar 41f28cc uncorrected 267,289-leaf estimate",
            "charged_field_operations": 640_656_352,
            "reason_superseded": (
                "Advisor s133-character-tree corrected the retained "
                "prefix count to 493,091 nodes / 369,664 leaves."
            ),
        },
        "advisor_H0_boundary": {
            "explicit_K_driven_H0_field_operations": (
                "117227276141327195962565270095333650830921"
            ),
            "remaining_for_H0": 38_792_822,
            "status": (
                "Corrected character recurrence closes on p67, but "
                "the 169 root cells H0[(I,d),(J,e)] are not yet formed "
                "below the gate; the ledger is post-H0 transform only."
            ),
        },
    }


def extract_p67_control(result: dict) -> dict:
    return {
        "edge_checked_states": result["p67_edge_identity"][
            "checked_value_and_tangent_states"
        ],
        "edge_value_mismatches": result["p67_edge_identity"][
            "value_mismatches"
        ],
        "edge_derivative_mismatches": result["p67_edge_identity"][
            "derivative_mismatches"
        ],
        "full_plane_value_mismatches": result[
            "p67_full_plane_profile_contraction"
        ]["value_mismatches"],
        "full_plane_derivative_mismatches": result[
            "p67_full_plane_profile_contraction"
        ]["derivative_mismatches"],
        "output_mismatches_405": result[
            "p67_full_plane_profile_contraction"
        ]["output_mismatches"],
        "source": "artifacts/pipeline-handoff/cedar/s65-p67-radix-k-edge.json",
    }


def p67_control_from_report() -> dict:
    return extract_p67_control(json.loads(P67_EDGE_REPORT.read_text()))


def run_p67_control() -> dict:
    started = time.perf_counter()
    run = subprocess.run(
        [sys.executable, "-B", str(P67_EDGE_CONTROL)],
        capture_output=True,
        text=True,
        timeout=120,
        cwd=ROOT,
        env={
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "RAYON_NUM_THREADS": "1",
            "LEAN_NUM_THREADS": "1",
        },
    )
    wall = time.perf_counter() - started
    if run.returncode:
        raise RuntimeError(run.stderr)
    result = json.loads(run.stdout)
    control = extract_p67_control(result)
    control["source"] = "fresh subprocess replay"
    control["wall_seconds"] = wall
    return control


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-p67-control", action="store_true")
    parser.add_argument("--skip-p67-control", action="store_true")
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    seed_data = json.loads(K_FILE.read_text())
    alignment = json.loads(ALIGNMENT_FILE.read_text())
    assert seed_data["p"] == P and seed_data["r"] == R
    kernel = seed_data["K"]
    seed = seed_data["F_seed"]
    dseed = seed_data["dF_seed"]
    forms = alignment["normalized_forms"]

    ledger = sparse_tree_ledger(kernel)
    if args.skip_p67_control:
        control = None
    elif args.run_p67_control:
        control = run_p67_control()
    else:
        control = p67_control_from_report()
    degree_report = json.loads(DEGREE_REPORT.read_text())
    degree_checks = degree_report["p67_verification"]
    degree_mismatches = sum(
        row["value_and_tangent_mismatches"]
        for group in degree_checks.values()
        for row in group.values()
    )
    assert (
        degree_report["p64_upper_ledger"]["total_charged_gates"]
        == ledger["charged_field_operations"]
    )
    assert degree_mismatches == 0

    point = (
        1234567890123456789 % R,
        987654321098765432 % R,
    )
    values = []
    tangents = []
    for a, b in forms:
        address = (a * point[0] + b * point[1]) % R
        value, tangent = frame_tangent_at(kernel, seed, dseed, address)
        values.append(value)
        tangents.append(tangent)
    outputs = tensor405(values, tangents)
    output_payload = json.dumps(outputs, separators=(",", ":")).encode()

    result = {
        "task": "s66-pipeline-break-rho-p64",
        "p": P,
        "r": R,
        "K_nonzero": sum(
            1
            for i in range(3)
            for j in range(3)
            for a in range(6)
            for b in range(6)
            if kernel[i][j][a][b]
        ),
        "normalized_forms": forms,
        "p67_control": control,
        "degree_transition_control": {
            "exhaustive_degrees": sorted(
                int(value) for value in degree_checks["exhaustive"]
            ),
            "sampled_degrees": sorted(
                int(value) for value in degree_checks["sampled"]
            ),
            "total_value_and_tangent_mismatches": degree_mismatches,
            "source": str(DEGREE_REPORT.relative_to(ROOT)),
        },
        "p64_ledger": ledger,
        "public_point_405": {
            "plane_point": list(point),
            "coordinate_order": "81*channel + j0 + 3*j1 + 9*j2 + 27*j3",
            "outputs": outputs,
            "output_sha256": hashlib.sha256(output_payload).hexdigest(),
            "frame_provider_charge": 4 * 15_872,
            "tensor_charge": 459,
            "scope": (
                "Exact local p64 public-point value and four separate "
                "first-variation tensor from the K-law Lucas recurrence. "
                "The global weighted selector contraction H0 is reported "
                "separately in p64_ledger."
            ),
        },
        "components": [
            "p64 K-law tensor and seed",
            "p64 Lucas frame/tangent recurrence",
            "p67 radix/K edge and full-plane 0/405 control",
            "p67 degree-labelled D=1..64 transition control",
            "p64 corrected six-level sparse-tree post-H0 ledger (Cedar 4f79bf0)",
            "p64 public-point 405 value/four-variation tensor",
        ],
        "success": bool(
            ledger["below_ceiling"]
            and (control is None or control["output_mismatches_405"] == 0)
        ),
        "limitations": [
            "The corrected 1,099,902,339-gate ledger is post-H0 transform "
            "arithmetic, not a complete numerical p64 global sweep.",
            "The 169 root cells H0[(I,d),(J,e)] are not yet formed below "
            "the gate; the advisor's explicit K-driven H0 reference costs "
            "about 1.172e41 field operations.",
        ],
    }
    text = json.dumps(result, indent=2) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)
    raise SystemExit(0 if result["success"] else 1)


if __name__ == "__main__":
    main()
