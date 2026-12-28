#!/usr/bin/env python3
"""End-to-end 64-bit ledger: actual setup plus measured rho baseline.

The fixture and rho solver take only public (p,A,B,P,Q,r).  The script
records what the current O(log r) QuotientNative setup actually executes,
composes it with the exact rho scalar recovery, and compares both with the
current formal/seed-aggregation 64-bit lower bound.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
WREN = ROOT.parent / "wren-keel"
KAPPA = ROOT.parent / "kappa-quill"
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

import s6_burkett_formal_route as formal_route  # noqa: E402
import s6_seed_aggregation_closure as closure  # noqa: E402


FIXTURE = {
    "p": 9223372037854778803,
    "A": 0,
    "B": 2,
    "P": [2956600822393573338, 6122711628536858124],
    "Q": [4020367408607334044, 2958899958361699228],
    "r": 9223372043186831161,
    "p_bits": 64,
    "r_bits": 64,
}


def log2_exactish(value: int) -> float:
    shift = max(0, value.bit_length() - 60)
    return shift + math.log2(value >> shift)


def run_lift() -> dict:
    cmd = [
        sys.executable,
        "-B",
        str(WREN / "scripts" / "s4_quotientnative_64bit_probe.py"),
    ]
    env = os.environ.copy()
    env.update(
        {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "RAYON_NUM_THREADS": "1",
            "LEAN_NUM_THREADS": "1",
        }
    )
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-2000:])
    return json.loads(proc.stdout)


def run_rho() -> dict:
    cmd = [
        sys.executable,
        "-B",
        str(KAPPA / "prototypes" / "rho64_route.py"),
        "--p",
        str(FIXTURE["p"]),
        "--A",
        str(FIXTURE["A"]),
        "--P",
        str(FIXTURE["P"][0]),
        str(FIXTURE["P"][1]),
        "--Q",
        str(FIXTURE["Q"][0]),
        str(FIXTURE["Q"][1]),
        "--r",
        str(FIXTURE["r"]),
    ]
    env = os.environ.copy()
    env.update(
        {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "RAYON_NUM_THREADS": "1",
            "LEAN_NUM_THREADS": "1",
        }
    )
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-2000:])
    return json.loads(proc.stdout)


def formal_64bit_bound() -> dict:
    p = FIXTURE["p"]
    schedule = formal_route.formal_schedule(p)
    weights, _ = closure.formal_weights(p)
    limit = schedule["H"]
    levels = 0
    while limit >= 4:
        levels += 1
        limit //= 2
    top_d = 1 << (levels - 1)
    d = schedule["d"]
    m = schedule["m"]
    active = set(range(d)) | {m - 1}
    folded = (3 ** (d + 1) + 1) // 2
    phase = 3 * folded
    symmetric = phase * (phase + 1) // 2
    zero = Counter(
        weights[idx] for idx in range(m) if idx not in active
    )
    active_classes = Counter(
        weights[idx] for idx in range(m) if idx in active
    )
    zero_profiles = math.prod(count + 1 for count in zero.values())
    active_profiles = math.prod(
        count + 1 for count in active_classes.values()
    )
    layers = zero_profiles * active_profiles
    support = symmetric * layers
    transition = m * 27 * support
    b_d = (top_d + 1) * (top_d + 2) // 2
    readout = b_d * b_d
    return {
        "m": m,
        "d": d,
        "H": str(schedule["H"]),
        "top_D": str(top_d),
        "top_D_log2": log2_exactish(top_d),
        "active_M_columns": d + 1,
        "folded_address_upper": folded,
        "phase_address_upper": phase,
        "symmetric_state_width_upper": symmetric,
        "T_layer_upper": layers,
        "coefficient_support_upper": str(support),
        "transition_field_ops_upper": str(transition),
        "transition_log2": log2_exactish(transition),
        "explicit_value_readout_words": str(readout),
        "explicit_value_readout_log2": log2_exactish(readout),
        "readout_words_over_rho_steps_log2": (
            log2_exactish(readout) - log2_exactish(1_138_695_161)
        ),
        "direct_full_box_pairs": str(FIXTURE["r"] ** 2),
        "direct_full_box_pairs_log2": log2_exactish(FIXTURE["r"] ** 2),
        "scope": (
            "Actual 64-bit formal schedule. D=2^51 < p, so no Fermat "
            "exponent collapse; explicit readout is charged as b_D^2."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--rho-json", type=Path)
    parser.add_argument("--lift-json", type=Path)
    parser.add_argument("--run-rho", action="store_true")
    parser.add_argument("--run-lift", action="store_true")
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    if args.run_rho or args.rho_json is None:
        rho = run_rho()
    else:
        rho = json.loads(args.rho_json.read_text())
    if args.run_lift or args.lift_json is None:
        lift = run_lift()
    else:
        lift = json.loads(args.lift_json.read_text())

    h16_setup = (
        lift["init_wall_seconds"]
        + lift["levels"]["H16"]["wall_seconds"]
        + lift["ball64"]["H16"]["wall_seconds"]
    )
    h40_setup = (
        lift["init_wall_seconds"]
        + lift["levels"]["H40"]["wall_seconds"]
        + lift["ball64"]["H40"]["wall_seconds"]
    )
    rho_wall = rho["rho_wall_seconds"]
    formal = formal_64bit_bound()
    receipt = {
        "fixture": FIXTURE,
        "rho": {
            "steps": rho["rho_steps"],
            "steps_log2": log2_exactish(rho["rho_steps"]),
            "sqrt_r": math.sqrt(FIXTURE["r"]),
            "sqrt_r_log2": math.log2(FIXTURE["r"]) / 2,
            "steps_over_sqrt_r": rho["rho_steps"] / math.sqrt(FIXTURE["r"]),
            "wall_seconds": rho_wall,
            "throughput_steps_per_second": rho[
                "rho_throughput_steps_per_second"
            ],
            "child_rss_kib": rho["rho_child_rss_kib"],
            "t_hat": rho["t_hat"],
            "eq_ok": rho["eq_ok"],
            "t_from_B_ok": rho["t_from_B_ok"],
        },
        "quotientnative_setup": {
            "init_and_lift_H16_seconds": lift["init_wall_seconds"]
            + lift["levels"]["H16"]["wall_seconds"],
            "ball_H16_seconds": lift["ball64"]["H16"]["wall_seconds"],
            "setup_H16_seconds": h16_setup,
            "setup_H40_seconds": h40_setup,
            "peak_rss_kib": lift["peak_rss_kib"],
            "recursive_evals_H16": lift["levels"]["H16"]["recursive_evals"],
            "plane_pairs_H16": lift["levels"]["H16"]["plane_pairs"],
            "bucket_count_H16": lift["ball64"]["H16"]["bucket_count"],
            "t_hat": None,
            "scope": "O(log r) lift + H16/H40 ball state; no scalar output",
        },
        "composed_end_to_end": {
            "pure_rho_wall_seconds": rho_wall,
            "setup_H16_plus_rho_wall_seconds": h16_setup + rho_wall,
            "setup_H40_plus_rho_wall_seconds": h40_setup + rho_wall,
            "speedup_over_rho_H16": rho_wall / (h16_setup + rho_wall),
            "speedup_over_rho_H40": rho_wall / (h40_setup + rho_wall),
            "overhead_fraction_H16": h16_setup / rho_wall,
            "t_hat": rho["t_hat"],
            "eq_ok": rho["eq_ok"],
        },
        "formal_seed_aggregation_64": formal,
        "comparison": {
            "rho_steps_log2": log2_exactish(rho["rho_steps"]),
            "setup_H16_is_faster_than_rho_by": rho_wall / h16_setup,
            "readout_minus_rho_steps_log2": (
                formal["explicit_value_readout_log2"]
                - log2_exactish(rho["rho_steps"])
            ),
            "direct_r2_minus_rho_steps_log2": (
                formal["direct_full_box_pairs_log2"]
                - log2_exactish(rho["rho_steps"])
            ),
        },
        "verdict": {
            "rho_recovers_64bit_t": bool(rho["eq_ok"]),
            "our_route_beats_rho_end_to_end": False,
            "compositional_penalty": (
                "QuotientNative setup is fast but incomplete; composing it "
                "with rho makes the end-to-end wall time slightly slower."
            ),
            "formal_route_64bit_above_rho": True,
            "dominant_formal_term": (
                "Explicit D=2^51 value readout has b_D^2=2^202 entries, "
                "while rho used 2^30.09 steps."
            ),
        },
    }
    print(json.dumps(receipt["comparison"], indent=2))
    print(json.dumps(receipt["composed_end_to_end"], indent=2))
    print(json.dumps(receipt["verdict"], indent=2))
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
