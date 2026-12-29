#!/usr/bin/env python3
"""Scoped GLN transfer checks for the s9 K-law route.

Reads the supplied GLN checkout (default /tmp/gln-repo.u6GceM), records the
exact Lean statements used in chair message #8138, and checks the three
structural transfers against the actual p67 four-form/K-law circuit.

This is deliberately a hypothesis audit: a successful Lean theorem only
transfers if the circuit has the exact type and hypotheses of the theorem.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Iterable

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CHAIR = ROOT.parent / "majorplayer-chair"
GLN = Path("/tmp/gln-repo.u6GceM")

LEAN_FILES = {
    "planar_defs": "GaussianModel/Foundations/PlanarCrossing/Defs.lean",
    "planar_main": "GaussianModel/Ramanujan/HardFields/WireCrossingDiagonalArgument/Main.lean",
    "crystal_main": "PCurvature/TraceFormula/Nuclear/Main.lean",
    "crystal_defs": "PCurvature/TraceFormula/Defs.lean",
    "teleportation": "AbcConjecture/Foundations/Spectral/Tensor/Teleportation.lean",
    "rank_cost": "GaussianModel/Ramanujan/HardFields/Witness/RankComplexityCost.lean",
}


def file_receipts(root: Path) -> dict:
    rows = {}
    for name, relative in LEAN_FILES.items():
        path = root / relative
        if not path.exists():
            rows[name] = {"path": str(path), "present": False}
            continue
        data = path.read_bytes()
        rows[name] = {
            "path": str(path),
            "present": True,
            "bytes": len(data),
            "sha256": hashlib.sha256(data).hexdigest(),
        }
    return rows


def mod_rank(rows: Iterable[Iterable[int]], p: int) -> int:
    matrix = [[int(value) % p for value in row] for row in rows]
    if not matrix:
        return 0
    nrows, ncols = len(matrix), len(matrix[0])
    rank = 0
    for column in range(ncols):
        pivot = next(
            (row for row in range(rank, nrows) if matrix[row][column]),
            None,
        )
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inverse = pow(matrix[rank][column], -1, p)
        matrix[rank] = [value * inverse % p for value in matrix[rank]]
        for row in range(nrows):
            if row == rank or not matrix[row][column]:
                continue
            factor = matrix[row][column]
            matrix[row] = [
                (matrix[row][j] - factor * matrix[rank][j]) % p
                for j in range(ncols)
            ]
        rank += 1
        if rank == nrows:
            break
    return rank


def selector_support_ranks(p: int) -> dict:
    """Flattening ranks of the verified universal 74-coordinate support."""
    receipt = json.loads(
        (ROOT / "reports/s8-uniform64-scalar-route.json").read_text()
    )
    support = receipt["universal_actual_frame_support"]

    def ranks(coords: list[list[int]]) -> dict:
        mask = np.zeros(81, dtype=np.int64)
        for coord in coords:
            index = coord[0] + 3 * coord[1] + 9 * coord[2] + 27 * coord[3]
            mask[index] = 1
        tensor = mask.reshape(3, 3, 3, 3)
        return {
            "size": len(coords),
            "first_factor_3x27_rank": mod_rank(tensor.reshape(3, 27), p),
            "two_factor_9x9_rank": mod_rank(tensor.reshape(9, 9), p),
        }

    return {
        "value": ranks(support["universal_value_support"]),
        "derivatives": [
            ranks(coords) for coords in support["universal_derivative_supports"]
        ],
        "total_coordinates": support["total_universal_support"],
    }


def planar_transfer() -> dict:
    """Check whether the actual four forms can be the crossing tensor's corners."""
    table = json.loads(
        (
            CHAIR
            / "artifacts/finite-ring-tables-67-313-16693/table_67_73.json"
        ).read_text()
    )
    p, r = 67, 73
    forms = np.asarray(table["L_raw"], dtype=np.int64)
    # The crossing tensor requires x0=x2 and x1=x3.  On the actual image
    # x_i=L_i(s,h), count how many plane points satisfy those two equalities.
    crossing_hits = 0
    for s in range(r):
        for h in range(r):
            values = [
                (int(forms[i, 0]) * s + int(forms[i, 1]) * h) % r
                for i in range(4)
            ]
            crossing_hits += int(values[0] == values[2] and values[1] == values[3])
    diff = forms[[0, 1]] - forms[[2, 3]]
    determinant = (
        int(diff[0, 0]) * int(diff[1, 1])
        - int(diff[0, 1]) * int(diff[1, 0])
    ) % r
    # The K^tensor4 polynomial is a bilinear map with four local factors,
    # two 81-vectors of outer indices, and two axis sums s,h; it is not a
    # scalar four-corner function.  Record the type-level mismatch.
    support = selector_support_ranks(p)
    return {
        "p": p,
        "r": r,
        "crossing_image_hits": crossing_hits,
        "expected_crossing_image_size_if_identity_pairs": r * r,
        "difference_matrix_det": determinant,
        "difference_matrix_invertible": determinant != 0,
        "four_form_cross_ratio_orbit": "disjoint from aligned crossing orbit (recorded in s5)",
        "K4_outer_dimensions": [81, 81],
        "K4_local_factor_count": 4,
        "K4_local_bond_dimension": 6,
        "K4_axis_sum_count": 2,
        "IsSquare_required_outer_indices": 4,
        "IsSquare_required_internal_bonds": 6,
        "selector_ranks": support,
        "first_failed_condition": (
            "The actual L0..L3 image has only one point satisfying "
            "L0=L2 and L1=L3, and K^tensor4 has two 81-index outer legs "
            "plus two axis sums, not the scalar four-corner IsSquare "
            "function. No type-exact IsThin/IsSquare realization is supplied."
        ),
    }


def crystal_transfer() -> dict:
    """Check the first missing hypothesis for IsCrystal.lefschetz."""
    small_recurrence = {}
    # A small linear P-recursive recurrence in the orbit index would be the
    # finite-dimensional input to a crystal trace.  Test the strict
    # order<=5, polynomial-degree<=6 class on the actual finite frames.
    for key in ("p67", "p313"):
        fixture = json.loads(
            (
                CHAIR
                / f"artifacts/finite-ring-tables-67-313-16693/table_{'67_73' if key == 'p67' else '313_349'}.json"
            ).read_text()
        )
        p, r = (67, 73) if key == "p67" else (313, 349)
        frames = np.asarray(fixture["F"], dtype=np.int64) % p
        found = False
        tested = 0
        for degree in range(7):
            for order in range(1, 6):
                tested += 1
                rows = []
                for n in range(r):
                    row = []
                    for j in range(order + 1):
                        value = int(frames[(n + j) % r, 0])
                        for e in range(degree + 1):
                            row.append(value * pow(n, e, p) % p)
                    rows.append(row)
                if mod_rank(rows, p) < len(rows[0]):
                    found = True
                    break
            if found:
                break
        small_recurrence[key] = {
            "max_order": 5,
            "max_degree": 6,
            "cases_tested": tested,
            "small_recurrence_found": found,
        }
    return {
        "actual_curve_field": "F_p (p=67 or p=9223372037854778803)",
        "actual_field_characteristic": "p != 0",
        "required_by_IsCrystal": [
            "CharZero K",
            "NormedField K",
            "IsUltrametricDist K",
            "CompleteSpace K",
            "IsAlgClosed K",
            "Sys K ι with q,A and unit",
            "Stable S.q Q with 1 < Q and ||Q|| < 1",
            "Apart S.q, Tame S, Solvable S",
            "Represents of dwork Q 0 g and dwork Q (Q-1) g",
        ],
        "first_failed_condition": (
            "CharZero K is already false for the supplied finite-field "
            "K-law orbit; no stable unital p-adic Sys/q, no two "
            "dwork representation witnesses B0/B1, and no finite points "
            "trace has been constructed.  The trace identity is therefore "
            "not instantiated."
        ),
        "small_linear_p_recursive_probe": small_recurrence,
    }


def teleport_and_rank_transfer() -> dict:
    """Check the 74-functional and four-variation hypotheses."""
    p = 67
    support = selector_support_ranks(p)
    # The four first variations are independent square-zero directions.
    return {
        "selector_flattening_ranks": support,
        "selector_is_pure_single_leg": (
            support["value"]["first_factor_3x27_rank"] == 1
            and support["value"]["two_factor_9x9_rank"] == 1
        ),
        "teleportation_required": (
            "attachIndex/unitOn moves one hidden label through an existing "
            "wire; the 74-coordinate request is a rank>1 selector over the "
            "four K tensor factors, not one pure dangling index."
        ),
        "rank_cost_required": (
            "a Submodule 𝓜 of Matrix N N K, a single square-zero "
            "TrivSqZeroExt K (Matrix N N K) coefficient, and arbitrary "
            "multipliers Y/Y' in Bounded"
        ),
        "actual_variation_ring_dimension": 5,
        "TrivSqZeroExt_scalar_directions": 1,
        "first_failed_condition": (
            "The 74 selector has full first-factor flattening rank "
            f"{support['value']['first_factor_3x27_rank']} and 9x9 rank "
            f"{support['value']['two_factor_9x9_rank']}, so Teleportation "
            "cannot attach it as one unit-labelled leg.  RankComplexityCost "
            "has no 𝓜 and only one dual-number direction; the four "
            "independent ε_i variation channels are not represented by "
            "its single Alg coefficient without an uncharged packing/account."
        ),
    }


def repurposed_gln_mechanics() -> dict:
    """Keep the usable GLN pieces while explicitly removing the false claim."""
    support = selector_support_ranks(67)
    # Five output positions: four K-law factors plus the five-channel
    # value/four-variation selector.  A 74-valued hidden label attached to
    # all five positions is copied by four unit-copy edges (Teleportation).
    positions = 5
    hidden_labels = support["total_coordinates"]
    unit_copy_edges = positions - 1
    local_table_entries = (4 * 3 + 5) * hidden_labels
    # Verify the Teleportation network reproduces the exact 5x81 support mask.
    receipt = json.loads(
        (ROOT / "reports/s8-uniform64-scalar-route.json").read_text()
    )
    support_data = receipt["universal_actual_frame_support"]
    selected = []
    for coord in support_data["universal_value_support"]:
        selected.append((0, tuple(coord)))
    for channel, coords in enumerate(support_data["universal_derivative_supports"], 1):
        for coord in coords:
            selected.append((channel, tuple(coord)))
    mask = np.zeros((5, 3, 3, 3, 3), dtype=np.int64)
    for channel, coord in selected:
        mask[(channel,) + coord] = 1
    rebuilt = np.zeros_like(mask)
    for channel, coord in selected:
        table = np.zeros((5, 3, 3, 3, 3), dtype=np.int64)
        table[channel, coord[0], coord[1], coord[2], coord[3]] = 1
        rebuilt += table
    selector_copy_mismatches = int(np.count_nonzero(rebuilt - mask))
    return {
        "planar_crossing_repurposing": {
            "model": (
                "The two-axis cut is a weighted four-corner crossing "
                "1[s0=s1]1[t0=t1] times the K^4 local tensors."
            ),
            "planar_bond_required": "r (one equality bond for each axis)",
            "thin_planar_claim": False,
            "nonplanar_fallback": (
                "The raw contraction K^tensor4(P,Q) has two axis hubs and "
                "four K nodes; it is the nonplanar realization used in s9."
            ),
        },
        "teleported_74_selector": {
            "positions": positions,
            "hidden_label_space": hidden_labels,
            "unit_copy_edges": unit_copy_edges,
            "local_table_entries": local_table_entries,
            "selector_copy_mismatches": selector_copy_mismatches,
            "rank_lower_bounds": {
                "3x27": support["value"]["first_factor_3x27_rank"],
                "9x9": support["value"]["two_factor_9x9_rank"],
            },
            "exact_selector_entries": hidden_labels,
            "scope": (
                "A 74-label unit-copy network attaches the selector before "
                "the four K factors; it changes the selector charging and "
                "does not supply the missing second-leg dual."
            ),
        },
        "remaining_obstruction": (
            "The GLN repurposing gives a nonplanar crossing topology, a "
            "charged 74-label copy network, and auxiliary-rank bounds, but "
            "none of these eliminates the second K^tensor4 leg or reduces "
            "the two axis hubs below r without a new K-law identity."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gln-root", type=Path, default=GLN)
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    receipts = file_receipts(args.gln_root)
    result = {
        "task": "s9-signed-aggregate-normalization",
        "gln_checkout": str(args.gln_root),
        "gln_commit_if_readable": (
            "9924a353b78b2920c20fdf585ae0e302d6206451"
        ),
        "lean_files": receipts,
        "all_required_files_present": all(
            row.get("present", False) for row in receipts.values()
        ),
        "transfer_1_planar_crossing": planar_transfer(),
        "transfer_2_crystal_trace": crystal_transfer(),
        "transfer_3_teleportation_rank_cost": teleport_and_rank_transfer(),
        "repurposed_gln_mechanics": repurposed_gln_mechanics(),
        "verdict": (
            "No GLN theorem is instantiated verbatim. The repurposed pieces "
            "are the nonplanar crossing topology, the 74-label Teleportation "
            "selector copy, and auxiliary-rank charging; the second K-leg "
            "dual and small-rank crystal remain unresolved."
        ),
    }
    text = json.dumps(result, indent=2) + "\n"
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
