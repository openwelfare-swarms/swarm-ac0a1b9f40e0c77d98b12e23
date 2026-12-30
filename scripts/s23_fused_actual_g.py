#!/usr/bin/env python3
"""Replay the s15 fused contraction against the actual p67 S133 weight."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import tempfile
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
ARTIFACT = ROOT / "artifacts/advisor-context/s15-nonlinear-transport"


def run(weight_path: Path) -> dict:
    data = json.loads(weight_path.read_text())
    weight = data.get("weight", data.get("s23_actual_s133_weight", {}).get("weight"))
    if weight is None:
        raise ValueError("weight JSON has no weight matrix")
    weight = np.asarray(weight, dtype=np.int64) % 67
    with tempfile.TemporaryDirectory() as temp:
        temp_path = Path(temp)
        for name in (
            "check.py",
            "p67-complete-period-transform.zip",
            "signed-aggregate-S37-S133-v2.zip",
        ):
            shutil.copy(ARTIFACT / name, temp_path / name)
        old = Path.cwd()
        try:
            os.chdir(temp_path)
            env = {"__name__": "s23_fused_replay"}
            exec((temp_path / "check.py").read_text(), env)
        finally:
            os.chdir(old)
        seed = env["seed0"]()
        rows, _, _, _ = env["make_rows"](seed)
        forms = env["forms"]
        flat_weight = weight.flatten().tolist()
        fused = env["contract"](seed, flat_weight)

        direct = np.zeros(405, dtype=np.int64)
        for s in range(73):
            for h in range(73):
                coefficient = int(weight[s, h])
                if not coefficient:
                    continue
                addresses = [
                    (int(a) * s + int(b) * h) % 73 for a, b in forms
                ]
                values = np.asarray(
                    [rows[address][:3] for address in addresses],
                    dtype=np.int64,
                )
                derivs = np.asarray(
                    [rows[address][3:] for address in addresses],
                    dtype=np.int64,
                )
                for channel in range(5):
                    selected = values.copy()
                    if channel:
                        selected[channel - 1] = derivs[channel - 1]
                    tensor = np.einsum(
                        "i,j,k,l->ijkl",
                        selected[0],
                        selected[1],
                        selected[2],
                        selected[3],
                        dtype=np.int64,
                    ).transpose(3, 2, 1, 0).reshape(81) % 67
                    direct[channel * 81 : (channel + 1) * 81] = (
                        direct[channel * 81 : (channel + 1) * 81]
                        + coefficient * tensor
                    ) % 67
        mismatches = int(
            np.count_nonzero(np.asarray(fused, dtype=np.int64) % 67 != direct)
        )
        if mismatches:
            raise AssertionError(("fused actual-G mismatch", mismatches))

        count_type = env["Count"]
        count_type.M = count_type.A = 0
        wrapped_seed = list(map(count_type, seed))
        ledger: dict = {}
        env["contract"](
            wrapped_seed, flat_weight, log=ledger, check=False
        )
        return {
            "p": 67,
            "r": 73,
            "coordinate_checks": 405,
            "mismatches": mismatches,
            "multiplications": int(count_type.M),
            "additions": int(count_type.A) + 65,
            "field_gates": int(count_type.M + count_type.A + 65),
            "value_constraint_80": int(fused[80]) % 67,
            "scope": (
                "Actual p67 G replay through the advisor's coupled fused "
                "contraction; p67 verification ledger, not a 64-bit circuit."
            ),
        }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--weight-json",
        type=Path,
        default=ROOT / "reports/s23-actual-s133-weight-matrix.json",
    )
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    result = {"task": "s23-fused-actual-g", "fused": run(args.weight_json)}
    text = json.dumps(result, indent=2) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
