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


def lpoly_add(a: dict[int, int], b: dict[int, int], p: int, sign: int = 1):
    out = dict(a)
    for exponent, coeff in b.items():
        out[exponent] = (out.get(exponent, 0) + sign * coeff) % p
        if out[exponent] == 0:
            del out[exponent]
    return out


def lpoly_mul(a: dict[int, int], b: dict[int, int], p: int):
    out: dict[int, int] = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            exponent = ea + eb
            out[exponent] = (out.get(exponent, 0) + ca * cb) % p
    return {e: c for e, c in out.items() if c}


def lpoly_shift(a: dict[int, int], amount: int, p: int):
    return {
        exponent + amount: coeff
        for exponent, coeff in a.items()
        if coeff % p
    }


def tensor_product(left: list[dict], right: list[dict], p: int):
    return [
        [lpoly_mul(x, y, p) for y in right]
        for x in left
    ]


def tensor_add(left, right, p: int, sign: int = 1):
    return [
        [
            lpoly_add(left[i][j], right[i][j], p, sign)
            for j in range(len(left[i]))
        ]
        for i in range(len(left))
    ]


def tensor_shift(tensor, amount: int, p: int):
    return [
        [lpoly_shift(entry, amount, p) for entry in row]
        for row in tensor
    ]


def weighted_mask_check(m: int, weights: list[int], p: int = 67):
    """Compare the direct mask sum with the weighted Walsh transform."""
    n = 1 << m
    mu = [
        sum(weights[i] for i in range(m) if (delta >> i) & 1)
        for delta in range(n)
    ]
    # Deterministic asymmetric vector input makes tensor ordering visible.
    vectors = []
    for delta in range(n):
        vec = []
        for i in range(2):
            coeff = (delta * (i + 1) + i + 2) % p or 1
            vec.append({(delta + 1) * (i + 1): coeff})
        vectors.append(vec)

    def zero_tensor():
        return [[{}, {}], [{}, {}]]

    direct = []
    for delta in range(n):
        acc = zero_tensor()
        for gamma in range(n):
            exponent = 2 * (
                mu[delta ^ gamma] + mu[gamma] - mu[delta]
            )
            term = tensor_product(
                vectors[delta ^ gamma], vectors[gamma], p
            )
            term = tensor_shift(term, exponent, p)
            acc = tensor_add(acc, term, p)
        direct.append(acc)

    transformed_inputs = []
    for x in range(n):
        vec = []
        for component in range(2):
            poly: dict[int, int] = {}
            for delta in range(n):
                sign = -1 if (x & delta).bit_count() & 1 else 1
                weighted = lpoly_shift(
                    vectors[delta][component], 2 * mu[delta], p
                )
                poly = lpoly_add(poly, weighted, p, sign)
            vec.append(poly)
        transformed_inputs.append(vec)

    pointwise = [
        tensor_product(vec, vec, p)
        for vec in transformed_inputs
    ]
    inv_n = pow(n, -1, p)
    transformed = []
    for delta in range(n):
        acc = zero_tensor()
        for x in range(n):
            sign = -1 if (x & delta).bit_count() & 1 else 1
            acc = tensor_add(acc, pointwise[x], p, sign)
        scaled = [
            [
                {
                    e: c * inv_n % p
                    for e, c in entry.items()
                    if c * inv_n % p
                }
                for entry in row
            ]
            for row in acc
        ]
        scaled = tensor_shift(scaled, -2 * mu[delta], p)
        transformed.append(scaled)

    disagreements = 0
    for delta in range(n):
        for i in range(2):
            for j in range(2):
                disagreements += int(
                    direct[delta][i][j] != transformed[delta][i][j]
                )

    # The sum over gamma of one isolated pair checks right-mask ordering.
    ordering_checks = 0
    ordering_disagreements = 0
    for gamma in range(n):
        iso = [[{}, {}] for _ in range(n)]
        iso[0][0] = {0: 1}
        iso[gamma][1] = {2 * gamma + 3: 1}
        direct_iso = zero_tensor()
        delta = gamma
        for g in range(n):
            exponent = 2 * (
                mu[delta ^ g] + mu[g] - mu[delta]
            )
            term = tensor_shift(
                tensor_product(iso[delta ^ g], iso[g], p),
                exponent,
                p,
            )
            direct_iso = tensor_add(direct_iso, term, p)
        transformed_iso = []
        for x in range(n):
            vec = []
            for component in range(2):
                poly: dict[int, int] = {}
                for d in range(n):
                    sign = -1 if (x & d).bit_count() & 1 else 1
                    poly = lpoly_add(
                        poly,
                        lpoly_shift(iso[d][component], 2 * mu[d], p),
                        p,
                        sign,
                    )
                vec.append(poly)
            transformed_iso.append(vec)
        acc_iso = zero_tensor()
        for x in range(n):
            sign = -1 if (x & delta).bit_count() & 1 else 1
            acc_iso = tensor_add(
                acc_iso,
                tensor_product(
                    transformed_iso[x], transformed_iso[x], p
                ),
                p,
                sign,
            )
        acc_iso = [
            [
                {
                    e: c * inv_n % p
                    for e, c in entry.items()
                    if c * inv_n % p
                }
                for entry in row
            ]
            for row in acc_iso
        ]
        acc_iso = tensor_shift(acc_iso, -2 * mu[delta], p)
        ordering_checks += 1
        for i in range(2):
            for j in range(2):
                ordering_disagreements += int(
                    direct_iso[i][j] != acc_iso[i][j]
                )

    return {
        "m": m,
        "masks": n,
        "direct_ordered_terms": n * n,
        "forward_additions": m * n,
        "inverse_additions": m * n,
        "tensor_disagreements": disagreements,
        "ordering_checks": ordering_checks,
        "ordering_disagreements": ordering_disagreements,
    }


def weighted_mask_counts(m: int) -> dict:
    n = 1 << m
    direct = n * n
    forward = m * n
    inverse = m * n
    pointwise_tensors = n
    kd_applications = n
    forward_shifts = n - 1
    inverse_shifts = n - 1
    inverse_normalizations = n
    total = (
        forward
        + inverse
        + pointwise_tensors
        + kd_applications
        + forward_shifts
        + inverse_shifts
        + inverse_normalizations
    )
    return {
        "m": m,
        "masks": n,
        "direct_ordered_terms": direct,
        "forward_additions": forward,
        "inverse_additions": inverse,
        "pointwise_tensor_products": pointwise_tensors,
        "kd_applications": kd_applications,
        "nonidentity_forward_shifts": forward_shifts,
        "nonidentity_inverse_shifts": inverse_shifts,
        "inverse_normalizations": inverse_normalizations,
        "total_mask_operations": total,
        "total_mask_operations_formula": "139*N-2",
        "total_mask_operations_log2": math.log2(total),
        "below_2_128": total < (1 << 128),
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
    weighted_small = [
        weighted_mask_check(m, [1, 2, 3, 5][:m], 67)
        for m in (2, 3, 4)
    ]
    weighted_67 = weighted_mask_counts(67)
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
            "value/four-derivative bridge on p67/p313; exact weighted "
            "Walsh-Hadamard mask-algebra checks; 256-bit rho gate"
        ),
        "formal_results_exact": formal["exact"],
        "formal_results": formal,
        "formal_schedule": schedules,
        "weighted_mask_transform": {
            "identity_basis": (
                "R[z_i]/(z_i^2-T^{4w_i}); evaluation z_i=+/-T^{2w_i}"
            ),
            "small_exact_checks": weighted_small,
            "m67_counts": weighted_67,
            "total_ordered_terms_checked": sum(
                row["direct_ordered_terms"] for row in weighted_small
            ),
            "total_ordering_checks": sum(
                row["ordering_checks"] for row in weighted_small
            ),
            "total_disagreements": sum(
                row["tensor_disagreements"]
                + row["ordering_disagreements"]
                for row in weighted_small
            ),
        },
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
            "weighted_mask_schedule_below_rho": weighted_67["below_2_128"],
            "rho_log2_steps": rho_log2,
            "pair_evaluations_log2": s256["pair_evaluations_log2"],
            "pair_evaluations_over_rho_log2": (
                s256["pair_evaluations_log2"] - rho_log2
            ),
            "weighted_mask_total_log2": weighted_67[
                "total_mask_operations_log2"
            ],
            "weighted_mask_removes_pair_gate": weighted_67[
                "below_2_128"
            ],
            "full_high_dimensional_masks_executed": False,
            "high_dimensional_table_entries_in_fcost": True,
            "scope": (
                "2^140.71 is the direct 4^m times nonterminal-level count; "
                "weighted mask work is 139*2^67-2, but dense tensor-entry, "
                "V, a=81 K_D, and linear-algebra costs remain separate"
            ),
        },
        "limits": [
            "the 81-coordinate Fseries bridge still traverses r^2 points",
            "p15 full 81-coordinate Fseries and the 2^67-mask high-dimensional formal table were not executed",
            "4^67*105 is the direct mask-pair schedule, not the weighted transform count or a benchmark",
            "the asymptotic Lp[1/2,O(1)] claim is not refuted; the weighted mask stage passes 2^128 while the full dense charge remains open",
            "weighted transform makes mask-level work 139*2^67-2, but dense tensor-entry/K_D cost remains to be charged",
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
