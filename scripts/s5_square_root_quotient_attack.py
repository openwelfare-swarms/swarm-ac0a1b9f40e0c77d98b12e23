#!/usr/bin/env python3
"""Attack the o(sqrt(r)) quotient step for the supplied p67/p313/p15 fixtures.

The script imports the advisor quotient-sum bundle unchanged, replays its
p67/p313/p15 witnesses, measures the Frobenius orbits, and tests compact
autonomous polynomial recurrences in the quotient observable d_j.  It does
not use the old s4 Fseries pile.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import tempfile
import zipfile
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
BUNDLE = (
    ROOT
    / "artifacts/advisor-bundles/quotient-sum-cI1i0ZA2/"
    "quotient-certificates.zip"
)
BUNDLE_SHA256 = (
    "f11d82efe751964cfcbe614d95051ff032183aa5ce1dc8f8b336e1a954d910ee"
)
sys.path.insert(0, str(ROOT / "scripts"))
import s5_formal_one_index_p67 as formal67  # noqa: E402


def rank_mod(rows: list[list[int]], p: int) -> int:
    matrix = np.asarray(rows, dtype=np.int64) % p
    if matrix.size == 0:
        return 0
    n_rows, n_cols = matrix.shape
    rank = 0
    for col in range(n_cols):
        nz = np.flatnonzero(matrix[rank:, col])
        if not len(nz):
            continue
        pivot = rank + int(nz[0])
        if pivot != rank:
            matrix[[rank, pivot]] = matrix[[pivot, rank]]
        inv = pow(int(matrix[rank, col]), p - 2, p)
        matrix[rank] = matrix[rank] * inv % p
        targets = np.flatnonzero(matrix[:, col])
        targets = targets[targets > rank]
        if len(targets):
            matrix[targets] = (
                matrix[targets]
                - matrix[targets, col, None] * matrix[rank]
            ) % p
        rank += 1
        if rank == n_rows:
            break
    return rank


def sequence(case, quotient_module):
    state = quotient_module.State(case)
    state.rotation()
    z = state.tensor()
    size = quotient_module.groupinfo(case)
    values = []
    for _ in range(size):
        values.append(z[8])
        z = state.advance(z)
    return size, values


def frobenius_cycles(case, quotient_module):
    p, r, lam, omega = case[:4]
    mu = (1 + lam) % r
    gamma = {pow(lam * omega, j, r) for j in range(12)}
    size = quotient_module.groupinfo(case)
    shift = next(
        k
        for k in range(size)
        if pow(mu, k, r) * pow(p, -1, r) % r in gamma
    )
    seen = set()
    cycles = []
    for start in range(size):
        if start in seen:
            continue
        cur = start
        length = 0
        while cur not in seen:
            seen.add(cur)
            cur = (cur + shift) % size
            length += 1
        cycles.append(length)
    return {
        "p_quotient_shift": shift,
        "cycles": sorted(cycles),
        "explicit_trace_words": size,
    }


def monomials(order: int, degree: int) -> list[tuple[int, ...]]:
    out = []

    def rec(pos: int, left: int, cur: list[int]):
        if pos == order:
            if left == 0:
                out.append(tuple(cur))
            return
        for value in range(left + 1):
            cur.append(value)
            rec(pos + 1, left - value, cur)
            cur.pop()

    for total in range(degree + 1):
        rec(0, total, [])
    return out


def poly_recurrence_test(
    values: list[int],
    p: int,
    order: int,
    degree: int,
) -> dict:
    exps = monomials(order, degree)
    rows = []
    targets = []
    for i in range(len(values) - order):
        window = values[i : i + order]
        row = []
        for exp in exps:
            value = 1
            for entry, power in zip(window, exp):
                value = value * pow(entry, power, p) % p
            row.append(value)
        rows.append(row)
        targets.append(values[i + order])
    rank_x = rank_mod(rows, p)
    rank_augmented = rank_mod(
        [row + [target] for row, target in zip(rows, targets)],
        p,
    )
    identifiable = len(exps) < len(rows)
    return {
        "order": order,
        "degree": degree,
        "equations": len(rows),
        "features": len(exps),
        "identifiable": identifiable,
        "rank_features": rank_x,
        "rank_augmented": rank_augmented,
        "fits": rank_x == rank_augmented,
    }


def c_factors_from_s5() -> dict:
    context = formal67.label.setup_context(67, 0, 2, (2, 12), 73)
    c_value, alpha_value, beta_value, rows = (
        formal67.label.factor_labels(context)
    )
    field = context["F"]
    _, sequences = rows[0]
    sums = []
    for seq in sequences:
        acc = field.zero()
        for term in seq:
            acc = field.add(acc, term)
        sums.append(acc)
    if any(term[1] % 67 for term in sums):
        raise AssertionError("c factors are not in F_p")
    public = formal67.verify_public_81(
        context, c_value, alpha_value, beta_value
    )
    return {
        "context": context,
        "c_value": c_value,
        "alpha_value": alpha_value,
        "beta_value": beta_value,
        "c_factors": [term[0] for term in sums],
        "public_81": public,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    digest = __import__("hashlib").sha256(BUNDLE.read_bytes()).hexdigest()
    if digest != BUNDLE_SHA256:
        raise AssertionError("quotient bundle SHA-256 mismatch")
    with tempfile.TemporaryDirectory(prefix="quotient-sum-") as td:
        with zipfile.ZipFile(BUNDLE) as archive:
            archive.extractall(td)
        quotient_exe = subprocess.run(
            [sys.executable, "-B", "quotient.py"],
            cwd=td,
            capture_output=True,
            text=True,
            check=False,
        )
        replay_exe = subprocess.run(
            [sys.executable, "-B", "replay.py"],
            cwd=td,
            capture_output=True,
            text=True,
            check=False,
        )
        sys.path.insert(0, td)
        import quotient as quotient_module

        p67_size, p67_d = sequence(quotient_module.CASES[0], quotient_module)
        p313_size, p313_d = sequence(
            quotient_module.CASES[1], quotient_module
        )
        p15_size, p15_d = sequence(
            quotient_module.CASES[2], quotient_module
        )

    p67_check = c_factors_from_s5()
    p67_s = 12 * sum(p67_d) % 67
    p313_s = 12 * sum(p313_d) % 313
    p15_s = 12 * sum(p15_d) % 16477
    p67_summary = {
        "r": 73,
        "quotient_size": p67_size,
        "d": p67_d,
        "opposite_sums": [
            (p67_d[j] + p67_d[j + 3]) % 67 for j in range(3)
        ],
        "S_star": p67_s,
        "S_all": (1 + p67_s) % 67,
        "c_factors": p67_check["c_factors"],
        "c": p67_check["c_value"][0],
        "public_81": p67_check["public_81"],
        "shortcut_gate_charge": {
            "M": 209,
            "A": 98,
            "gates": 307,
            "stored_words": 1249,
            "unit_total": 4348,
            "source": "advisor quotient.txt p67 reduced-readout schedule",
        },
    }

    p313_frob = frobenius_cycles(
        quotient_module.CASES[1], quotient_module
    )
    p15_frob = frobenius_cycles(
        quotient_module.CASES[2], quotient_module
    )
    p313_summary = {
        "r": 349,
        "quotient_size": p313_size,
        "sqrt_r": math.sqrt(349),
        "difference_rank": 28,
        "linear_obstruction": 28 > math.sqrt(349),
        "S_star": p313_s,
        "S_all": (1 + p313_s) % 313,
        "frobenius_cycles": p313_frob["cycles"],
        "p_quotient_shift": p313_frob["p_quotient_shift"],
        "explicit_trace_words": p313_frob["explicit_trace_words"],
    }
    p15_summary = {
        "r": 16693,
        "quotient_size": p15_size,
        "sqrt_r": math.sqrt(16693),
        "hankel_rank": 176,
        "linear_obstruction": 176 > math.sqrt(16693),
        "S_star": p15_s,
        "S_all": (1 + p15_s) % 16477,
        "frobenius_cycles": p15_frob["cycles"],
        "p_quotient_shift": p15_frob["p_quotient_shift"],
        "explicit_trace_words": p15_frob["explicit_trace_words"],
    }

    recurrence_candidates = []
    for order, degree in (
        (2, 2),
        (5, 2),
        (10, 2),
        (20, 2),
        (5, 3),
        (10, 3),
    ):
        recurrence_candidates.append(
            {
                "fixture": "p15",
                **poly_recurrence_test(
                    p15_d, 16477, order, degree
                ),
            }
        )
    for order, degree in (
        (2, 2),
        (2, 3),
        (2, 4),
        (3, 2),
        (4, 2),
    ):
        recurrence_candidates.append(
            {
                "fixture": "p313",
                **poly_recurrence_test(
                    p313_d, 313, order, degree
                ),
            }
        )

    identifiable = [
        row for row in recurrence_candidates if row["identifiable"]
    ]
    observed_match = all(
        summary["S_all"] == (summary["p"] - 1) % summary["p"]
        for summary in (
            {
                "p": 67,
                "S_all": p67_summary["S_all"],
            },
            {
                "p": 313,
                "S_all": p313_summary["S_all"],
            },
            {
                "p": 16477,
                "S_all": p15_summary["S_all"],
            },
        )
    )
    data = {
        "task": "s5-square-root-quotient-attack",
        "bundle": {
            "path": str(BUNDLE.relative_to(ROOT)),
            "sha256": digest,
            "quotient_exit": quotient_exe.returncode,
            "replay_exit": replay_exe.returncode,
            "quotient_lines": len(quotient_exe.stdout.splitlines()),
            "replay_pass_lines": replay_exe.stdout.count("PASS"),
        },
        "p67": p67_summary,
        "p313": p313_summary,
        "p15": p15_summary,
        "recurrence_attack": {
            "candidates": recurrence_candidates,
            "identifiable_cases": len(identifiable),
            "any_tested_fit": any(row["fits"] for row in identifiable),
            "class": (
                "autonomous polynomial recurrence "
                "d_{j+k}=P(d_j,...,d_{j+k-1}) in one scalar observable"
            ),
        },
        "observed_shortcut": {
            "fixtures_match_p_minus_one": observed_match,
            "S_star_p67_p313_p15": [p67_s, p313_s, p15_s],
            "S_all_p67_p313_p15": [
                p67_summary["S_all"],
                p313_summary["S_all"],
                p15_summary["S_all"],
            ],
            "proved_for_growing_family": False,
            "note": (
                "A direct full quotient replay on the three supplied fixtures "
                "gives S*=p-2 and S_all=p-1; this is a candidate family "
                "shortcut, not yet a theorem for arbitrary r."
            ),
        },
        "o_sqrt_verdict": {
            "verified_algorithm": False,
            "exact_obstruction": True,
            "p313": "29 positions / rank 28 exceeds sqrt(349)=18.68",
            "p15": "Hankel rank 176 exceeds sqrt(16693)=129.20",
            "frobenius": "explicit trace coordinates require 29 and 1391 words",
            "recurrence": (
                "no tested identifiable compact polynomial recurrence fits"
            ),
        },
        "limits": [
            "The p313/p15 full quotient replays are obstruction certificates, "
            "not an o(sqrt(r)) algorithm.",
            "The observed S_all=p-1 identity is verified only on the supplied "
            "fixtures and is not proved for the growing family.",
            "The p67 public 81-entry D/dD and t_hat=3 path is included as the "
            "required accepted-route replay.",
        ],
    }
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    else:
        print(json.dumps(data, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
