#!/usr/bin/env python3
"""Burkett formal-route driver and 81-coordinate parity bridge.

This composes:
  * the exact Sections 1--4 formal-route schedule from formal.tex;
  * the pinned check_formal.py six-line replay;
  * the full [0,r)^2 (T,Y)-support Fseries 81-coordinate bridge on p67/p313;
  * the explicit 256-bit schedule gate against Pollard rho.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
BRINE = ROOT.parent / "brine-loom"
VENV = Path("/home/majorplayer/Projects/owf-curve-setup/.venv")
VENV_SITE = VENV / "lib/python3.14/site-packages"
VENV_PY = VENV / "bin/python"

for path in (
    VENV_SITE,
    BRINE / "prototypes",
    BRINE / "scripts",
    BRINE / "artifacts/prime-field-formal-source",
    BRINE / "src",
):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

import formal_fseries_full_box as ff  # noqa: E402


FORMAL_DIR = ROOT / "artifacts/prime-field-formal-source"
FORMAL_TEX = FORMAL_DIR / "formal.tex"
FORMAL_RESULTS = FORMAL_DIR / "formal-results.txt"
CHECK_FORMAL = FORMAL_DIR / "check_formal.py"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ceil_log2(x: int) -> int:
    return 0 if x <= 1 else (x - 1).bit_length()


def ceil_cuberoot(x: int) -> int:
    lo, hi = 0, 1
    while hi ** 3 < x:
        hi *= 2
    while lo < hi:
        mid = (lo + hi) // 2
        if mid ** 3 >= x:
            hi = mid
        else:
            lo = mid + 1
    return lo


def ceil_sqrt_n_log2_n(n: int) -> int:
    """Smallest k with k^2 >= n log2(n), using 2^(k^2) >= n^n."""
    target = n ** n
    k = 0
    while (1 << (k * k)) < target:
        k += 1
    return k


def least_even_d(B: int, p: int) -> int:
    kb = B.bit_length() - 1
    exponent = 1
    while (1 << (kb * exponent)) < 4 * p:
        exponent += 1
    return exponent if exponent % 2 == 0 else exponent + 1


def default_steps(B: int) -> int:
    target = ceil_log2(2 * B)
    ell = 0
    while target * (2 ** ell) > 3 ** ell:
        ell += 1
    return ell


def next_power_of_two(x: int) -> int:
    return 1 if x <= 1 else 1 << (x - 1).bit_length()


def formal_schedule(p: int) -> dict:
    n = 4 + ceil_log2(p)
    B = 1 << ceil_sqrt_n_log2_n(n)
    d = least_even_d(B, p)
    ell = default_steps(B)
    W = [2 * B]
    for _ in range(ell):
        W.append(ceil_cuberoot(125 * W[-1] * W[-1]))
    M0 = next_power_of_two(W[0])
    m = 1 + d * (ell + 1)
    H = 4 * m * d * M0 * M0
    nonterminal_levels = H.bit_length()
    masks = 1 << m
    mask_pairs = 1 << (2 * m)
    pair_evaluations = mask_pairs * nonterminal_levels
    return {
        "p_bits": ceil_log2(p),
        "n": n,
        "B": B,
        "d": d,
        "l": ell,
        "W_seq": W,
        "W_l": W[-1],
        "m": m,
        "M0_prime": M0,
        "H": H,
        "H_bits": H.bit_length(),
        "mask_count": masks,
        "mask_pairs": mask_pairs,
        "mask_pairs_log2": float(2 * m),
        "nonterminal_levels": nonterminal_levels,
        "total_levels": nonterminal_levels + 1,
        "pair_evaluations_upper": str(pair_evaluations),
        "pair_evaluations_log2": 2 * m + math.log2(nonterminal_levels),
    }


def replay_formal_results() -> dict:
    expected = FORMAL_RESULTS.read_text().strip().splitlines()
    env = dict(os.environ)
    env.update(
        {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "RAYON_NUM_THREADS": "1",
            "LEAN_NUM_THREADS": "1",
            "PYTHONPATH": os.pathsep.join(
                [
                    str(VENV_SITE),
                    str(FORMAL_DIR),
                ]
            ),
        }
    )
    proc = subprocess.run(
        [str(VENV_PY), str(CHECK_FORMAL)],
        cwd=str(FORMAL_DIR),
        capture_output=True,
        text=True,
        env=env,
    )
    got = proc.stdout.strip().splitlines()
    return {
        "exit_code": proc.returncode,
        "exact": proc.returncode == 0 and got == expected,
        "expected_lines": len(expected),
        "observed_lines": len(got),
        "formal_tex_sha256": sha256(FORMAL_TEX),
        "formal_results_sha256": sha256(FORMAL_RESULTS),
        "check_formal_sha256": sha256(CHECK_FORMAL),
    }


def run_elliptic_bridge(name: str, curve: dict) -> dict:
    contraction, route_row, _ = ff.analyze_curve(curve, k4_checks=False)
    return {
        "name": name,
        "p": curve["p"],
        "r": curve["r"],
        "points": contraction["points"],
        "support_keys": contraction["support_keys"],
        "support_keys_over_points": contraction["support_keys_over_points"],
        "r2_traversed": contraction["r2_traversed"],
        "D81_exact": bool(contraction["D_81_exact_vs_4db"]),
        "dD81_exact": bool(contraction["dD_81_exact_vs_4db"]),
        "c_alpha_beta_exact": bool(
            contraction["c_alpha_beta_analytic_exact"]
        ),
        "frame_bridge_exact": bool(
            contraction[
                "route_common_fac_frame_equals_cf_tensor_frame"
            ]
        ),
        "route_ok": bool(route_row["route_ok"]),
        "route_eq_ok": bool(route_row["route_eq_ok"]),
        "route_f2_total": route_row["route_f2_total"],
        "t_hat": route_row["t_hat"],
        "t_hat_ok": bool(route_row["t_hat_matches_t"]),
        "K_rank": route_row["K_rank"],
        "K_rows": route_row["K_rows"],
        "B_orthogonal": bool(route_row["B_orthogonal"]),
        "plane_or_witness": bool(route_row["plane_or_witness"]),
        "no_q_index": bool(route_row["no_q_index"]),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    p67 = {"name": "p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3}
    p313 = {"name": "p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17}
    schedules = {
        "p67": formal_schedule(67),
        "p313": formal_schedule(313),
        "p15": formal_schedule(16477),
        "bits_64": formal_schedule(
            18446744073709551557
        ),
        "bits_256": formal_schedule(
            115792089237316195423570985008687907853269984665640564039457584007913129639747
        ),
    }
    formal = replay_formal_results()
    bridge = {
        "p67": run_elliptic_bridge("p67_r73", p67),
        "p313": run_elliptic_bridge("p313_r349", p313),
    }
    s256 = schedules["bits_256"]
    rho_log2 = 128.0
    above_rho = s256["pair_evaluations_log2"] > rho_log2
    data = {
        "task": "s6-burkett-formal-route",
        "method": (
            "exact formal.tex Sections 1--4 parameter schedule; pinned "
            "check_formal replay; full [0,r)^2 Fseries 81-coordinate "
            "value/four-derivative bridge on p67/p313; 256-bit rho gate"
        ),
        "formal_results_exact": formal["exact"],
        "formal_results": formal,
        "formal_schedule": schedules,
        "elliptic_bridge": bridge,
        "p15": {
            "schedule": "exact in formal_schedule.p15",
            "full_formal_81_executed": False,
            "note": (
                "accepted p15 public route is already recorded by the "
                "existing 0fa546e/a25ebb5 receipt; this run audits the exact "
                "formal schedule and executes the 81 Fseries bridge through p313"
            ),
        },
        "findings": {
            "naive_256_schedule_above_rho": above_rho,
            "rho_log2_steps": rho_log2,
            "pair_evaluations_log2": s256["pair_evaluations_log2"],
            "pair_evaluations_over_rho_log2": (
                s256["pair_evaluations_log2"] - rho_log2
            ),
            "full_high_dimensional_masks_executed": False,
            "high_dimensional_table_entries_in_fcost": True,
            "scope": (
                "the 2^140.71 pair count is the paper's own 4^m times "
                "nonterminal-level schedule before any table-entry, V, "
                "a=81 K_D, or linear-algebra cost"
            ),
        },
        "limits": [
            "the 81-coordinate Fseries bridge still traverses r^2 points",
            "p15 full 81-coordinate Fseries and the 2^67-mask high-dimensional formal table were not executed",
            "4^67*105 is an upper-bound schedule count, not a benchmark",
            "the asymptotic Lp[1/2,O(1)] claim is not refuted; its draft constants do not close the 256-bit rho gate",
        ],
    }
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(
            json.dumps(data, indent=2, sort_keys=True) + "\n"
        )
    else:
        print(json.dumps(data, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
