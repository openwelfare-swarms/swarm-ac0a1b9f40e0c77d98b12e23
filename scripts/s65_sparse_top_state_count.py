#!/usr/bin/env python3
"""Top-interface state count for the sparse compact-box frequency records."""

from __future__ import annotations

import json


GATE = 1138695161
VALUE_STATE = 81
LEVELS = 6


def main() -> None:
    # Frequencies per compact box summed over Walsh support sizes:
    # support-size census (1,2,4) -> weighted frequency records.
    per_component = {
        "short_axis": 2 * 1 + 4 * 2,
        "full_axis": 3 * 1 + 4 * 2,
        "corner": 4 * 1 + 16 * 2 + 16 * 4,
        "strip": 6 * 1 + 20 * 2 + 16 * 4,
        "period": 9 * 1 + 24 * 2 + 16 * 4,
    }
    assert per_component["short_axis"] == 10
    assert per_component["full_axis"] == 11
    assert per_component["corner"] == 100
    assert per_component["strip"] == 110
    assert per_component["period"] == 121
    per_level = (
        per_component["period"]
        + 2 * per_component["strip"]
        + per_component["corner"]
    )
    assert per_level == 441
    total_records = per_level * LEVELS
    assert total_records == 2646
    top_values = total_records * VALUE_STATE
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "frequency_records_by_component": per_component,
        "records_per_support_level": per_level,
        "support_levels": LEVELS,
        "total_character_records": total_records,
        "value_state_entries_per_record": VALUE_STATE,
        "top_value_entries": top_values,
        "gate": GATE,
        "gate_remaining_after_top_values": GATE - top_values,
        "scope": (
            "Sparse compact-box character records replace dense mask "
            "materialization at the radix top interface; transition "
            "arithmetic is still to be charged."
        ),
    }, indent=2))


if __name__ == "__main__":
    main()
