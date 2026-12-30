#!/usr/bin/env python3
"""Replay the mixed-child G/Phi interface and large-cycle obstruction."""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
CONTEXT = ROOT / "artifacts/advisor-context"
INTERFACE_ZIP = CONTEXT / "s26-five-file-interface/s26-five-file-interface.zip"
CYCLE_ZIP = (
    CONTEXT / "s15-large-cycle-obstruction/s15-large-cycle-obstruction.zip"
)
S15_INPUTS = CONTEXT / "s15-fused-accumulator-rank"

EXPECTED = {
    "interface": "cd60b5f862707d574cf56718bd1eb585dc6d795de87146cccb58435a5a441eae",
    "cycle": "22841a050970d43114d980e7b66c7dc9e5c7f5e500e70636f55c682430b54483",
}


def _sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def replay_interface() -> dict:
    if _sha(INTERFACE_ZIP) != EXPECTED["interface"]:
        raise AssertionError("s26 interface archive hash mismatch")
    with tempfile.TemporaryDirectory() as raw:
        path = Path(raw)
        with ZipFile(INTERFACE_ZIP) as archive:
            archive.extractall(path)
        run = subprocess.run(
            [
                sys.executable,
                "-I",
                "-B",
                "-S",
                str(path / "verify.py"),
                str(CONTEXT),
            ],
            capture_output=True,
            text=True,
            check=True,
            timeout=30,
        )
    data = json.loads(run.stdout)
    if data["p67_witness"]["mismatches"] != 0:
        raise AssertionError("mixed-child p67 witness mismatch")
    return {
        "sha256": EXPECTED["interface"],
        "p67_witness_components": data["p67_witness"]["reconstructed_components"],
        "p67_witness_mismatches": data["p67_witness"]["mismatches"],
        "S133_depth": data["S133"],
        "S37_depth": data["S37"],
        "p67_depth": data["p67_depth"],
        "folded_rank": data["folded_S133"]["rank"],
        "folded_free_columns": data["folded_S133"]["free_columns"],
        "full_box_minor": data["full_box_example"]["one_step_minor_row_major"],
        "full_box_det": data["full_box_example"]["determinant"],
    }


def replay_cycle() -> dict:
    if _sha(CYCLE_ZIP) != EXPECTED["cycle"]:
        raise AssertionError("large-cycle obstruction archive hash mismatch")
    with tempfile.TemporaryDirectory() as raw:
        path = Path(raw)
        with ZipFile(CYCLE_ZIP) as archive:
            archive.extractall(path)
        for name in (
            "s15-nonlinear-transport.zip",
            "s15-64bit-alignment.json",
            "s15-p64-K-seed.json",
            "s15-fused-obstructions.zip",
        ):
            shutil.copy(S15_INPUTS / name, path / name)
        run = subprocess.run(
            [sys.executable, "-I", "-B", "-S", str(path / "check.py")],
            cwd=path,
            capture_output=True,
            text=True,
            check=True,
            timeout=30,
        )
    data = json.loads(run.stdout)
    floors = data["counts"]["gate_floors"]
    return {
        "sha256": EXPECTED["cycle"],
        "distinct_mask_positions": data["counts"]["distinct_mask_positions"],
        "first_not_excluded_block_size": data["counts"][
            "first_size_not_excluded_by_count"
        ],
        "floor_at_2_pow_24": floors["16777216"],
        "floor_at_19378608": floors["19378608"],
    }


def run() -> dict:
    return {
        "task": "s28-mixed-child-interface",
        "mixed_child_interface": replay_interface(),
        "large_cycle_obstruction": replay_cycle(),
        "status": (
            "The five-file mixed-child interface and large-cycle "
            "obstruction replay cleanly. The p67 direct field-valued "
            "matrix identification is not sufficient; G^mix must carry "
            "the tagged child substitutions."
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
