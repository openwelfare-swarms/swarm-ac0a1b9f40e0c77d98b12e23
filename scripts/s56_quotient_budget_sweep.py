#!/usr/bin/env python3
"""Replay fresh 64-bit scalars at the matched rho update ceiling."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import s55_glv_quotient_rho as quotient  # noqa: E402


def run(seeds: list[int], max_steps: int, timeout: float) -> dict:
    rows = []
    for seed in seeds:
        result = quotient.run(seed, max_steps, timeout)
        rows.append(
            {
                "seed": seed,
                "starts_updates": result["updates"],
                "found": result["found"],
                "eq_ok": result["eq_ok"],
                "wall_seconds": result["wall_seconds"],
                "peak_rss_kib": result["peak_rss_kib"],
                "solver_stdout": result["solver_stdout"],
            }
        )
    return {
        "task": "s56-quotient-budget-sweep",
        "max_steps_per_thread": max_steps,
        "fresh_scalars": len(rows),
        "rho_step_ceiling": quotient.RHO_STEPS,
        "all_updates_below_ceiling": all(
            row["starts_updates"] < quotient.RHO_STEPS
            for row in rows
        ),
        "hits": sum(row["found"] and row["eq_ok"] for row in rows),
        "rows": rows,
        "scope": (
            "Fresh public-input 64-bit scalar attempts stopped at the "
            "largest whole-thread step boundary below the matched rho "
            "step ceiling."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--count", type=int, default=15
    )
    parser.add_argument("--max-steps", type=int, default=560_000)
    parser.add_argument("--timeout", type=float, default=40.0)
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
