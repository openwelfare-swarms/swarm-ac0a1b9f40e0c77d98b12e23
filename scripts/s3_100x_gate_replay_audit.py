#!/usr/bin/env python3
"""Audit a replay JSON from tooling/s3_100x_acceptance_gate.py (dfb0b10).

Checks exact thresholds, full-route wall/F2 ratios, the p67 partial-F2 trap,
repeat equality, negative controls and the Blocked verdict.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path


def audit(receipt: dict) -> dict:
    checks = receipt["checks"]
    rows = receipt["fixture_results"]
    canonical = rows["canonical"]
    b = canonical["baseline"]
    c = canonical["candidate"]

    base_f2 = b["f2_counts"]["total"]
    cand_f2 = c["f2_counts"]["total"]
    f2_ratio = base_f2 / cand_f2
    f2_max_int = base_f2 // 100
    f2_100x_pass = cand_f2 * 100 <= base_f2

    base_wall = b["wall_seconds"]
    cand_wall = c["wall_seconds"]
    wall_ratio = base_wall / cand_wall
    wall_threshold = base_wall / 100.0
    wall_100x_pass = wall_ratio >= 100.0

    p67 = rows["p67_r73"]
    p67_f2 = p67["ratios"]["f2_total"]
    p67_wall = p67["ratios"]["wall"]
    p67_trap = p67_f2 >= 100.0 and p67_wall < 100.0

    fixtures = {}
    for name, row in rows.items():
        ck = row["checks"]
        fixtures[name] = {
            "baseline_f2_total": row["baseline"]["f2_counts"]["total"],
            "candidate_f2_total": row["candidate"]["f2_counts"]["total"],
            "f2_ratio": row["ratios"]["f2_total"],
            "baseline_wall_median_s": row["baseline"]["wall_seconds"],
            "candidate_wall_median_s": row["candidate"]["wall_seconds"],
            "wall_ratio": row["ratios"]["wall"],
            "wall_min_observed_pair": row["ratios"]["wall_min_observed_pair"],
            "wall_max_observed_pair": row["ratios"]["wall_max_observed_pair"],
            "all_21_equal": ck["all_21_equal"],
            "reference_D_dD_K_equal": ck.get("reference_D_dD_K_equal"),
            "public_scalar_verified": ck["public_scalar_verified"],
            "candidate_ok": ck["candidate_ok"],
            "no_q_index": ck["no_q_index"],
            "baseline_two_pass_equal": ck["baseline_two_pass_equal"],
            "candidate_two_pass_equal": ck["candidate_two_pass_equal"],
            "baseline_timing_repeats_equal": ck["baseline_timing_repeats_equal"],
            "candidate_timing_repeats_equal": ck["candidate_timing_repeats_equal"],
            "baseline_output_sha256": row["baseline"]["output_sha256"],
            "candidate_output_sha256": row["candidate"]["output_sha256"],
        }

    out = {
        "gate": "s3-100x-gate-replay-audit",
        "audited_gate_commit": "dfb0b10b7ecd01d51459df20ac380105d871c81b",
        "frozen_revision": "4db063b8dc1576adcc02ea3759137819d7f728f1",
        "canonical": {
            "baseline_f2_total": base_f2,
            "candidate_f2_total": cand_f2,
            "f2_ratio": f2_ratio,
            "f2_100x_max_integer": f2_max_int,
            "f2_100x_pass": f2_100x_pass,
            "baseline_wall_median_s": base_wall,
            "candidate_wall_median_s": cand_wall,
            "wall_ratio": wall_ratio,
            "wall_100x_threshold_s": wall_threshold,
            "wall_100x_pass": wall_100x_pass,
        },
        "p67_partial_count_trap": {
            "f2_ratio": p67_f2,
            "f2_100x_pass": p67_f2 >= 100.0,
            "wall_ratio": p67_wall,
            "wall_100x_pass": p67_wall >= 100.0,
            "trap_confirmed": p67_trap,
        },
        "fixtures": fixtures,
        "checks": checks,
        "negative_controls": receipt["negative_controls"],
        "verdict": receipt["verdict"],
        "audit_conclusion": (
            "Verified finite exact F2 counts/output/repeat/negative checks; "
            "full-route 100x remains Blocked; p67 partial F2 crosses 100x while wall does not"
        ),
    }
    return out


def main() -> int:
    path = Path(sys.argv[1])
    receipt = json.loads(path.read_text())
    out = audit(receipt)
    c = out["canonical"]
    assert c["f2_100x_max_integer"] == 4401
    assert c["f2_100x_max_integer"] * 100 <= c["baseline_f2_total"]
    assert (c["f2_100x_max_integer"] + 1) * 100 > c["baseline_f2_total"]
    assert out["p67_partial_count_trap"]["trap_confirmed"]
    assert out["verdict"]["status"] == "Blocked"
    assert out["checks"]["full_route_100x_pass"] is False
    assert out["checks"]["canonical_wall_ratio_ge_100"] is False
    assert out["checks"]["canonical_f2_only_ratio_ge_100"] is False
    assert out["checks"]["negative_controls_pass"] is True
    assert out["checks"]["instrumentation_two_pass_equal"] is True
    assert out["checks"]["timing_repeat_outputs_equal"] is True
    assert all(
        x["all_21_equal"]
        and x["public_scalar_verified"]
        and x["candidate_ok"]
        and x["no_q_index"]
        and x["baseline_two_pass_equal"]
        and x["candidate_two_pass_equal"]
        and x["baseline_timing_repeats_equal"]
        and x["candidate_timing_repeats_equal"]
        and x["baseline_output_sha256"] == x["candidate_output_sha256"]
        for x in out["fixtures"].values()
    )
    assert out["fixtures"]["canonical"]["reference_D_dD_K_equal"] is True
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
