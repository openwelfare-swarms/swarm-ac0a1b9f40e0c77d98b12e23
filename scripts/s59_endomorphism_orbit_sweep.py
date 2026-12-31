#!/usr/bin/env python3
"""Run fresh 64-bit scalars through the 12-element endomorphism orbit."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import s59_endomorphism_orbit_rho as orbit  # noqa: E402


def run(seeds: list[int], max_steps: int, timeout: float) -> dict:
    rows = []
    for seed in seeds:
        result = orbit.run(seed, max_steps, timeout)
        rows.append(
            {
                "seed": seed,
                "found": result["found"],
                "eq_ok": result["eq_ok"],
                "updates": result["updates"],
                "wall_seconds": result["wall_seconds"],
                "peak_rss_kib": result["peak_rss_kib"],
                "solver_stdout": result["solver_stdout"],
            }
        )
    return {
        "task": "s59-endomorphism-orbit-sweep",
        "max_steps_per_thread": max_steps,
        "fresh_scalars": len(rows),
        "rho_step_ceiling": orbit.RHO_STEPS,
        "hits": sum(row["found"] and row["eq_ok"] for row in rows),
        "rows": rows,
        "scope": (
            "Fresh public-input 64-bit scalar attempts using the unit "
            "orbit plus the norm-3 endomorphism mu=1-lambda."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--count", type=int, default=7)
    parser.add_argument("--max-steps", type=int, default=556_003)
    parser.add_argument("--timeout", type=float, default=60.0)
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    result = run(
        list(range(1, args.count + 1)),
        args.max_steps,
        args.timeout,
    )
    text = json.dumps(result, indent=2) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
