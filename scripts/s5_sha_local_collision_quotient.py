#!/usr/bin/env python3
"""SHA-style sparse-differential/quiet-tail and mask affine-hull search.

This targets the actual K-law quotient frames and the diagonal mask weights
used by the formal Laurent recurrence.  It does not assume S_all=-1.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
import tempfile
import zipfile
from collections import Counter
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
import s6_burkett_formal_route as s6  # noqa: E402


def log2_exactish(value: int) -> float:
    if value <= 0:
        return float("-inf")
    bits = value.bit_length()
    if bits <= 1023:
        return math.log2(value)
    shift = bits - 60
    return shift + math.log2(value >> shift)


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


def longest_cyclic_run(bits: list[bool]) -> tuple[int, int]:
    n = len(bits)
    if all(bits):
        return n, 0
    doubled = bits + bits
    best = 0
    best_start = 0
    cur = 0
    for index, value in enumerate(doubled):
        if value:
            cur += 1
            if cur > best:
                best = cur
                best_start = (index - cur + 1) % n
        else:
            cur = 0
    return best, best_start


def quotient_sequences(quotient_module):
    sequences = {}
    for name, case in zip(("p67", "p313", "p15"), quotient_module.CASES):
        state = quotient_module.State(case)
        state.rotation()
        z = state.tensor()
        size = quotient_module.groupinfo(case)
        values = []
        for _ in range(size):
            values.append(tuple(z))
            z = state.advance(z)
        sequences[name] = (size, values)
    return sequences


def state_search(size: int, states: list[tuple[int, ...]], p: int) -> dict:
    min_support = 10
    support_witness = None
    max_coordinate_quiet = 0
    quiet_witness = None
    for k in range(1, size):
        for j in range(size):
            delta = [
                (states[(j + k) % size][c] - states[j][c]) % p
                for c in range(9)
            ]
            support = sum(value != 0 for value in delta)
            if support < min_support:
                min_support = support
                support_witness = {"shift": k, "start": j}
    for k in range(1, size):
        for coord in range(9):
            equal = [
                states[(j + k) % size][coord] == states[j][coord]
                for j in range(size)
            ]
            run, start = longest_cyclic_run(equal)
            if run > max_coordinate_quiet:
                max_coordinate_quiet = run
                quiet_witness = {
                    "shift": k,
                    "coordinate": coord,
                    "start": start,
                }
    linear_shifts = (
        list(range(1, size))
        if size <= 100
        else [1, 13, 107, 553, size - 1]
    )
    max_linear_quiet = 0
    linear_witness = None
    for k in linear_shifts:
        # Consecutive windows, capped at the 9-dimensional state bound.
        for start in range(size):
            for length in range(1, min(10, size) + 1):
                rows = [
                    [
                        (
                            states[(start + t + k) % size][c]
                            - states[(start + t) % size][c]
                        )
                        % p
                        for c in range(9)
                    ]
                    for t in range(length)
                ]
                if rank_mod(rows, p) < 9:
                    if length > max_linear_quiet:
                        max_linear_quiet = length
                        linear_witness = {
                            "shift": k,
                            "start": start,
                            "length": length,
                        }
                else:
                    break
    return {
        "m": size,
        "min_state_support": min_support,
        "support_witness": support_witness,
        "max_coordinate_quiet_run": max_coordinate_quiet,
        "coordinate_quiet_witness": quiet_witness,
        "max_linear_quiet_window": max_linear_quiet,
        "linear_quiet_witness": linear_witness,
        "linear_shifts_checked": linear_shifts,
    }


def next_power_of_two(value: int) -> int:
    return 1 if value <= 1 else 1 << (value - 1).bit_length()


def diagonal_weights(p: int) -> dict:
    schedule = s6.formal_schedule(p)
    d = schedule["d"]
    wave = schedule["W_seq"]
    m = schedule["m"]
    bounds = [1]
    bounds += [next_power_of_two(wave[0])] * d
    for j in range(len(wave) - 1):
        bounds += [next_power_of_two(wave[j + 1])] * d
    if len(bounds) != m:
        raise AssertionError("diagonal schedule length mismatch")
    m0 = max(bounds)
    weights = [(m0 // value) ** 2 for value in bounds]
    groups = Counter(weights)
    pairs = sum(count // 2 for count in groups.values())
    unpaired_bits = sum(count % 2 for count in groups.values())
    hull_dimension = m - pairs - unpaired_bits
    distinct_mu = 1
    for count in groups.values():
        distinct_mu *= count + 1
    return {
        "p": p,
        "m": m,
        "M0_prime": m0,
        "weights": weights,
        "equal_weight_groups": sorted(groups.values()),
        "pair_constraints": pairs,
        "unpaired_bits": unpaired_bits,
        "max_differential_support": 2 * pairs,
        "balanced_hull_dimension": hull_dimension,
        "balanced_hull_size": 1 << hull_dimension,
        "single_pair_quiet_masks": 1 << (m - 1),
        "all_pair_quiet_masks": 1 << (m - pairs),
        "distinct_mu": distinct_mu,
        "distinct_mu_log2": log2_exactish(distinct_mu),
        "total_masks": 1 << m,
    }


def four_factor_ops(m: int, n_masks: int) -> dict:
    fw = 6**4
    ow = 9**4
    sym_unique = fw * (fw + 1) // 2
    blocks = 6**6 + 9 * 6**4 + 9**2 * 6**2 + 9**3
    mults = (
        sym_unique * n_masks
        + 48 * blocks * n_masks
        + ow
    )
    adds = (
        fw * m * n_masks
        + 39 * blocks * n_masks
        + ow * (n_masks - 1)
    )
    shifts = fw * (n_masks - 1) + ow
    total = mults + adds + shifts
    peak_words = fw * n_masks + (
        fw * fw + blocks * 9 + ow
    )
    return {
        "masks": str(n_masks),
        "field_multiplications": str(mults),
        "field_additions": str(adds),
        "shifts": str(shifts),
        "total_field_operations": str(total),
        "log2_total_field_operations": log2_exactish(total),
        "peak_words": str(peak_words),
        "log2_word_bits": log2_exactish(peak_words * 256),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    digest = hashlib.sha256(BUNDLE.read_bytes()).hexdigest()
    if digest != BUNDLE_SHA256:
        raise AssertionError("quotient bundle hash mismatch")
    with tempfile.TemporaryDirectory(prefix="sha-quotient-") as td:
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

        sequences = quotient_sequences(quotient_module)

    p67_size, p67_states = sequences["p67"]
    p313_size, p313_states = sequences["p313"]
    p15_size, p15_states = sequences["p15"]
    p67_d = [state[8] for state in p67_states]
    context = formal67.label.setup_context(67, 0, 2, (2, 12), 73)
    c_value, alpha_value, beta_value, factor_rows = (
        formal67.label.factor_labels(context)
    )
    field = context["F"]
    _, factor_sequences = factor_rows[0]
    c_factors = []
    for seq in factor_sequences:
        acc = field.zero()
        for term in seq:
            acc = field.add(acc, term)
        c_factors.append(acc[0])
    public_81 = formal67.verify_public_81(
        context, c_value, alpha_value, beta_value
    )

    p7_frames, _ = formal67.cf.frames(7, 0, 3, (1, 2), 13)
    p7_gamma = {
        pow(5 * 3, j, 13) for j in range(12)
    }
    p7_sum = (
        1
        + 4
        * sum(
            int(p7_frames[x, 2])
            * int(p7_frames[(5 * x) % 13, 2])
            for x in (1, 2, 4)
        )
    ) % 7

    mask = {
        "p67": diagonal_weights(67),
        "p15": diagonal_weights(16477),
        "bits256": diagonal_weights(2**256 - 189),
    }
    p67_original = four_factor_ops(15, 1 << 15)
    p67_hull = four_factor_ops(15, 1 << 7)
    bits256_original = four_factor_ops(67, 1 << 67)
    bits256_hull = four_factor_ops(67, 1 << 33)
    absolute_mask_collapse = four_factor_ops(67, 1)
    k256_log2 = 256.0 - 0.5 * math.log2(256.0 * math.log(2.0))
    cost_ceiling = {
        "p67": {
            "one_key_original": p67_original,
            "one_key_hull": p67_hull,
            "one_key_original_log2": p67_original[
                "log2_total_field_operations"
            ],
            "one_key_hull_log2": p67_hull[
                "log2_total_field_operations"
            ],
            "fixed47_total_original_log2": (
                p67_original["log2_total_field_operations"]
                + math.log2(47)
            ),
            "fixed47_total_hull_log2": (
                p67_hull["log2_total_field_operations"]
                + math.log2(47)
            ),
        },
        "bits256": {
            "one_key_original": bits256_original,
            "one_key_hull": bits256_hull,
            "one_key_original_log2": bits256_original[
                "log2_total_field_operations"
            ],
            "one_key_hull_log2": bits256_hull[
                "log2_total_field_operations"
            ],
            "laurent_K_log2": k256_log2,
            "total_rhs_original_log2": (
                bits256_original["log2_total_field_operations"]
                + k256_log2
            ),
            "total_rhs_hull_log2": (
                bits256_hull["log2_total_field_operations"]
                + k256_log2
            ),
            "absolute_mask_collapse_log2": (
                absolute_mask_collapse["log2_total_field_operations"]
                + k256_log2
            ),
            "absolute_mask_collapse": absolute_mask_collapse,
            "hull_below_2_128": (
                bits256_hull["log2_total_field_operations"]
                + k256_log2
                < 128.0
            ),
        },
    }
    data = {
        "task": "s5-sha-local-collision-quotient",
        "bundle": {
            "path": str(BUNDLE.relative_to(ROOT)),
            "sha256": digest,
            "quotient_exit": quotient_exe.returncode,
            "replay_exit": replay_exe.returncode,
        },
        "state_search": {
            "p67": state_search(p67_size, p67_states, 67),
            "p313": state_search(p313_size, p313_states, 313),
            "p15": state_search(p15_size, p15_states, 16477),
        },
        "p67_regression": {
            "d": p67_d,
            "opposite_sums": [
                (p67_d[j] + p67_d[j + 3]) % 67 for j in range(3)
            ],
            "S_star": 12 * sum(p67_d) % 67,
            "S_all": (1 + 12 * sum(p67_d)) % 67,
            "c_factors": c_factors,
            "c": c_value[0],
            "public_81": public_81,
        },
        "p7_counterexample": {
            "p": 7,
            "r": 13,
            "lambda": 5,
            "omega": 3,
            "abs_gamma": len(p7_gamma),
            "S_all": p7_sum,
            "S_all_is_minus_one": p7_sum == 6,
        },
        "mask_affine_hull": mask,
        "cost_ceiling": cost_ceiling,
        "o_sqrt_verdict": {
            "verified_algorithm": False,
            "family_ceiling": True,
            "reason": (
                "K-law state differences have support >=8/9 and no coordinate "
                "quiet tail >1; the constant-mu equal-weight hull reduces "
                "the mask class count by 34 bits at 256-bit, but "
                "K(r)=r/sqrt(ln r) still leaves the RHS above 2^307, and "
                "even ideal mask collapse remains above 2^274."
            ),
        },
    }
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    else:
        print(json.dumps(data, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
