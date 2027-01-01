#!/usr/bin/env python3
"""Corrected ordered-character-tree count for the p64 selector."""

from __future__ import annotations

import json


GATE = 1138695161
VALUE_STATE = 81
ROOT_LENGTHS = [8, 5, 57, 26, 55, 60, 57, 47, 11, 22, 63, 39, 8]


def main() -> None:
    axis_labels = []
    for depth in range(7):
        count = 0
        for length in ROOT_LENGTHS:
            valuation = 0
            remaining = length
            while remaining % 2 == 0:
                remaining //= 2
                valuation += 1
            count += 2 ** max(0, depth - valuation)
        axis_labels.append(count)
    assert axis_labels == [13, 21, 39, 76, 152, 304, 608]

    ordered_nodes = [count * count for count in axis_labels]
    assert ordered_nodes == [
        169,
        441,
        1521,
        5776,
        23104,
        92416,
        369664,
    ]
    total_nodes = sum(ordered_nodes)
    edges = total_nodes - ordered_nodes[0]
    assert (total_nodes, edges) == (493091, 492922)

    leaves = ordered_nodes[-1]
    top_values = leaves * VALUE_STATE
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "root_lengths": ROOT_LENGTHS,
        "axis_labels_by_depth": axis_labels,
        "ordered_nodes_by_depth": ordered_nodes,
        "total_ordered_nodes": total_nodes,
        "total_tree_edges": edges,
        "leaf_records": leaves,
        "value_state_entries_per_record": VALUE_STATE,
        "top_value_entries": top_values,
        "gate": GATE,
        "gate_remaining_after_top_values": GATE - top_values,
        "scope": (
            "Corrected ordered Walsh character tree from advisor "
            "s133-character-tree. These are retained transform states, "
            "not root H0 data-generation gates."
        ),
    }, indent=2))


if __name__ == "__main__":
    main()
