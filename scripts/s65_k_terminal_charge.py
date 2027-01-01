#!/usr/bin/env python3
"""Charge five scalar K1^tensor4 channels against the fused-WHT margin."""

from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    sample = json.loads(
        (ROOT / "reports/s32-p64-gmix-frame-sample.json").read_text()
    )
    per = sample["per_K4_application_charge"]
    m_one, a_one = per["multiplications"], per["additions"]
    one = m_one + a_one

    # K has field constants.  Its action on the square-zero value vector is
    # componentwise, so value plus four separate first variations requires
    # five scalar applications, not nine L/R leg applications.
    channels = 5
    five_m = channels * m_one
    five_a = channels * a_one
    five_total = five_m + five_a

    ceiling = 1_138_695_161
    walsh_setup = 529
    dense_readout = 19_845
    sweep = 22 * (1 << 22)
    fused_route = 13 * sweep - (sweep - walsh_setup)
    margin = ceiling - fused_route - dense_readout - five_total

    assert one == 5_390_955
    assert five_m == 14_871_600
    assert five_a == 12_083_175
    assert five_total == 26_954_775
    assert fused_route == 1_107_296_785
    assert margin == 4_423_756

    result = {
        "task": "s65-p64-final-coefficients",
        "source": "reports/s32-p64-gmix-frame-sample.json",
        "one_scalar_K4_application": {
            "multiplications": m_one,
            "additions": a_one,
            "gates": one,
        },
        "five_channel_forward_mode_charge": {
            "channels": channels,
            "multiplications": five_m,
            "additions": five_a,
            "gates": five_total,
        },
        "fused_wht_route": fused_route,
        "after_dense_readout_and_five_K4_channels": margin,
        "scope": (
            "Constant K contractions act componentwise on the value and "
            "four separate variation matrices. The count is the verified "
            "single-K4 charge from s32 times five; frame preparation, pi "
            "wiring and seed setup must still fit in the remainder."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
