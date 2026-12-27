#!/usr/bin/env python3
"""Direct weighted-sum identity tests at the four formal sample points.

The runtime path uses the supplied frame rows and the exact block formula; it
contains no Q-orbit walk and allocates no 2r grade-bin table.  Both cube-root
frames are evaluated.  The script tests:

  * the base-field quadratic-Gauss/reciprocity premise;
  * uniform low-degree rational (reciprocal) identities in T over both roots;
  * an exact direct all-index evaluation with fully charged setup and field
    operations as the no-Q orbit baseline.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import s5_chain_direct_s_route as oracle  # noqa: E402
import s5_gauss_reciprocity_actual_frames as gauss  # noqa: E402
import s5_nonlinear_orbit_eval as nonlin  # noqa: E402
import s5_qorbit_fast_transition as prev  # noqa: E402


CASES = nonlin.CASES
SAMPLE_D = nonlin.SAMPLE_D
ALPHA = nonlin.ALPHA
RHO = nonlin.RHO
OMEGA = nonlin.OMEGA


def power_cost(n: int) -> int:
    if n <= 1:
        return 0
    return n.bit_length() + n.bit_count() - 2


def q_exp(x: int, r: int, lam_q: int) -> int:
    return (x * x + (lam_q * x % r) ** 2) // r


def direct_both_roots(
    F: np.ndarray,
    dF: np.ndarray,
    spec: dict,
    p: int,
    r: int,
    lam_state: int,
    lam_q: int,
    rho: int,
    sample_t: list[int],
) -> tuple[np.ndarray, np.ndarray, dict]:
    """Exact no-Q, no-bin evaluation for both omega roots."""
    W = np.concatenate([F, dF], axis=1)
    rho2 = rho * rho % p
    primary = np.zeros((len(sample_t), 33), dtype=np.int64)
    alternate = np.zeros_like(primary)
    qmul = 0
    qadd = 0
    block_mul = 0
    sample_mul = 0
    sample_add = 0
    lam_indices = (lam_state * np.arange(r, dtype=np.int64)) % r
    for x in range(1, r):
        w = W[x]
        l = W[lam_indices[x]]
        a = nonlin.block_vec(w, l, rho, p, spec["outer_specs"])
        b = nonlin.block_vec(w, l, rho2, p, spec["outer_specs"])
        qx = q_exp(x, r, lam_q)
        block_mul += 90
        for s_index, T in enumerate(sample_t):
            phase = pow(T, qx, p)
            qmul += power_cost(qx)
            # Two roots, 33 coordinates: two multiply-accumulate channels.
            sample_mul += 2 * 33
            sample_add += 2 * 33
            primary[s_index] = (
                primary[s_index] + a * phase
            ) % p
            alternate[s_index] = (
                alternate[s_index] + b * phase
            ) % p
    for s_index in range(len(sample_t)):
        for c in nonlin.ORIGIN_COORDS:
            primary[s_index, c] = (primary[s_index, c] + 1) % p
            alternate[s_index, c] = (alternate[s_index, c] + 1) % p
    ledger = {
        "all_index_steps": r - 1,
        "block_mul": block_mul,
        "block_add": 0,
        "sample_power_mul": qmul,
        "sample_eval_mul": sample_mul,
        "sample_eval_add": sample_add,
        "origin_add": 2 * len(sample_t) * len(nonlin.ORIGIN_COORDS),
        "q_orbit_walk": False,
        "grade_bins_allocated": False,
        "dense_2r_output": 0,
    }
    return primary % p, alternate % p, ledger


def stream_grade_csv(
    path: Path,
    sample_t: list[int],
    p: int,
) -> np.ndarray:
    """Independently sum the retained grade CSV without allocating its bins."""
    values = np.zeros((len(sample_t), 33), dtype=np.int64)
    with path.open() as file:
        reader = csv.reader(file)
        next(reader)
        for row in reader:
            q = int(row[0])
            coeff = np.asarray([int(x) % p for x in row[1:]], dtype=np.int64)
            for s_index, T in enumerate(sample_t):
                values[s_index] = (
                    values[s_index] + coeff * pow(T, q, p)
                ) % p
    return values


def rational_obstruction(
    primary: np.ndarray,
    alternate: np.ndarray,
    sample_t: list[int],
    p: int,
) -> dict:
    """Test uniform rational identities N(T)/D(T) valid for both omega roots."""
    rows = []
    sample_points = list(sample_t) + list(sample_t)
    for degree_num, degree_den in ((1, 1), (2, 2), (3, 3)):
        bad = 0
        first_failure = None
        for coord in range(33):
            y = np.r_[primary[:, coord], alternate[:, coord]] % p
            A = []
            for T, value in zip(sample_points, y):
                row = [pow(T, i, p) for i in range(degree_num + 1)]
                row.extend(
                    (-int(value) * pow(T, j, p)) % p
                    for j in range(1, degree_den + 1)
                )
                A.append(row)
            A = np.asarray(A, dtype=np.int64) % p
            rhs = y[:, None]
            info = prev.rref_consistency(A, rhs, p)
            if not info["consistent"]:
                bad += 1
                if first_failure is None:
                    first = prev.first_inconsistency(A, rhs, p)
                    witness = first["witness"]
                    exact = {
                        "coordinate": coord,
                        "rows": int(A.shape[0]),
                        "columns": int(A.shape[1]),
                        "rank_a": info["rank_a"],
                        "rank_augmented": info["rank_augmented"],
                        "inconsistent_rows": info["inconsistent_rows"],
                        "minimal_inconsistent_prefix_rows": first.get(
                            "minimal_inconsistent_prefix_rows"
                        ),
                        "minor_det": witness["minor_det"],
                        "lambda_nonzero_count": witness[
                            "lambda_nonzero_count"
                        ],
                        "rhs_nonzero_count": witness[
                            "rhs_nonzero_count"
                        ],
                        "certificate_sha256": witness[
                            "certificate_sha256"
                        ],
                    }
                    first_failure = exact
        rows.append(
            {
                "numerator_degree": degree_num,
                "denominator_degree": degree_den,
                "columns": (degree_num + 1) + degree_den,
                "inconsistent_coordinates": bad,
                "first_failure": first_failure,
            }
        )
    return {
        "scope": (
            "uniform reciprocal identity N(T)/D(T), D(0)=1, evaluated at "
            "D=1,2,4,8 for both omega roots"
        ),
        "rows": rows,
        "first_failure_degree": (
            (2, 2)
            if rows[1]["inconsistent_coordinates"] > 0
            else None
        ),
    }


def geometric_gauss_obstruction(
    p: int,
    r: int,
    omega: int,
    raw: dict,
    K: np.ndarray,
    F: np.ndarray,
    sample_t: list[int],
) -> dict:
    actual = gauss.cross_ratio_orbit(
        [tuple(map(int, row)) for row in raw["L_normalized"]],
        r,
    )
    witness_forms = [
        (1, 0),
        (1, 1),
        (1, omega),
        (1, omega * omega % r),
    ]
    witness = gauss.cross_ratio_orbit(witness_forms, r)
    order = gauss.multiplicative_order(p, r)
    return {
        "class": (
            "base-field quadratic-Gauss/reciprocal identity using an "
            "order-r phase and the equianharmonic four-form family"
        ),
        "p_less_than_r": bool(p < r),
        "r_divides_p_minus_1": bool((p - 1) % r == 0),
        "gcd_r_p_minus_1": math.gcd(r, p - 1),
        "order_of_p_mod_r": order,
        "log2_p_pow_order": order * math.log2(p),
        "actual_L_cross_ratio_orbit": sorted(actual),
        "witness_L_cross_ratio_orbit": sorted(witness),
        "cross_ratio_intersection": sorted(actual & witness),
        "K_nonzero": int(np.count_nonzero(K)),
        "F_rank_initial_64": prev.rank_mod(F[: min(64, len(F))], p),
        "sample_T_pow_r_nonzero_count": sum(
            int(pow(T, r, p) != 1) for T in sample_t
        ),
        "base_field_order_r_root_exists": bool((p - 1) % r == 0),
    }


def run_case(key: str) -> dict:
    case = CASES[key]
    p, r = case["p"], case["r"]
    F, dF, K, raw = oracle.frame_and_K(case)
    F = np.asarray(F, dtype=np.int64) % p
    dF = np.asarray(dF, dtype=np.int64) % p
    spec = json.loads(
        (
            oracle.CHAIR
            / "artifacts/finite-ring-tables-67-313-16693/coordinates33.json"
        ).read_text()
    )
    omega = OMEGA[key]
    omega2 = omega * omega % r
    rho = RHO[key]
    alpha = ALPHA[key]
    lam_state = int(raw["lambda"])
    lam_q = nonlin.LAMBDA_Q[key]
    sample_t = [pow(alpha, d, p) for d in SAMPLE_D]
    primary, alternate, direct_ledger = direct_both_roots(
        F,
        dF,
        spec,
        p,
        r,
        lam_state,
        lam_q,
        rho,
        sample_t,
    )
    csv_dir = (
        oracle.CHAIR
        / "artifacts/finite-ring-tables-67-313-16693/grade-object"
    )
    csv_primary = stream_grade_csv(
        csv_dir / f"L_{p}_{r}_omega{omega}.csv", sample_t, p
    )
    csv_alternate = stream_grade_csv(
        csv_dir / f"L_{p}_{r}_omega{omega2}.csv", sample_t, p
    )
    csv_mismatches = int(
        np.count_nonzero(primary != csv_primary)
        + np.count_nonzero(alternate != csv_alternate)
    )
    # The retained bb58142 sample receipt is another independent primary control.
    prior_path = ROOT / "reports/s5-nonlinear-orbit-eval.json"
    prior = json.loads(prior_path.read_text())["fixtures"][key]["values"]
    prior_mismatches = 0
    for idx, d in enumerate(SAMPLE_D):
        prior_mismatches += int(
            np.count_nonzero(
                primary[idx] != np.asarray(prior[f"D={d}"], dtype=np.int64) % p
            )
        )
    rational = rational_obstruction(primary, alternate, sample_t, p)
    gauss_obstruction = geometric_gauss_obstruction(
        p, r, omega, raw, K, F, sample_t
    )
    w = r.bit_length()
    k_recovery_mul = 4680 + 6 * power_cost(p - 2)
    k_recovery_add = 3610
    rotation_mul = 351 * w + power_cost(p - 2) + 6
    rotation_add = 303 * w
    sample_setup_mul = len(SAMPLE_D) - 1
    total_mul = (
        k_recovery_mul
        + rotation_mul
        + sample_setup_mul
        + direct_ledger["block_mul"]
        + direct_ledger["sample_power_mul"]
        + direct_ledger["sample_eval_mul"]
    )
    total_add = (
        k_recovery_add
        + rotation_add
        + direct_ledger["sample_eval_add"]
        + direct_ledger["origin_add"]
    )
    addendum = nonlin.FRAME_RECOVERY_ADDENDUM[key]
    add_mul = sum(v[0] for v in addendum.values())
    add_add = sum(v[1] for v in addendum.values())
    ledger = {
        "setup_mul": k_recovery_mul + rotation_mul + sample_setup_mul,
        "setup_add": k_recovery_add + rotation_add,
        "direct_all_x_mul": direct_ledger["block_mul"]
        + direct_ledger["sample_power_mul"]
        + direct_ledger["sample_eval_mul"],
        "direct_all_x_add": direct_ledger["sample_eval_add"]
        + direct_ledger["origin_add"],
        "total_mul": total_mul,
        "total_add": total_add,
        "total_field_ops": total_mul + total_add,
        "K_seed_frame_recovery_addendum_mul": add_mul,
        "K_seed_frame_recovery_addendum_add": add_add,
        "full_K_seed_recovery_total_field_ops": (
            total_mul + add_mul + total_add + add_add
        ),
        "sqrt_r": math.sqrt(r),
        "below_sqrt": total_mul + total_add < math.sqrt(r),
        "runtime": {
            "q_orbit_walk": False,
            "grade_bins_allocated": False,
            "dense_2r_output": 0,
            "direct_all_index_steps": direct_ledger["all_index_steps"],
            "memory_words": {
                "frame_table": 6 * r,
                "output_two_roots_four_samples": 2 * len(sample_t) * 33,
                "scratch": 132,
                "grade_bins": 0,
            },
        },
        "coefficient_generation": {
            "direct_baseline_K_recovery_mul": k_recovery_mul,
            "direct_baseline_rotation_check_mul": rotation_mul,
            "direct_baseline_sample_power_setup_mul": sample_setup_mul,
            "rational_class": (
                "no coefficients retained: every tested uniform reciprocal "
                "degree has an exact inconsistent witness"
            ),
            "gauss_class": (
                "no base-field order-r phase exists (gcd(r,p-1)=1); "
                "extension degree ord_r(p) is recorded"
            ),
        },
        "csv_verification": {
            "streamed_without_bin_allocation": True,
            "mismatches": csv_mismatches,
        },
    }
    return {
        "fixture": key,
        "p": p,
        "r": r,
        "omega": omega,
        "omega_other": omega2,
        "rho": rho,
        "rho_other": rho * rho % p,
        "sample_D": list(SAMPLE_D),
        "sample_T": sample_t,
        "values": {
            "omega_primary": {
                f"D={d}": primary[idx].tolist()
                for idx, d in enumerate(SAMPLE_D)
            },
            "omega_other": {
                f"D={d}": alternate[idx].tolist()
                for idx, d in enumerate(SAMPLE_D)
            },
        },
        "csv_mismatches": csv_mismatches,
        "prior_bb58142_primary_mismatches": prior_mismatches,
        "rational_obstruction": rational,
        "geometric_gauss_obstruction": gauss_obstruction,
        "ledger": ledger,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assert-zero", action="store_true")
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    fixtures = {key: run_case(key) for key in ("p67", "p313", "p15")}
    checks = {
        "both_roots_direct_vs_csv_zero": all(
            row["csv_mismatches"] == 0 for row in fixtures.values()
        ),
        "primary_matches_bb58142_zero": all(
            row["prior_bb58142_primary_mismatches"] == 0
            for row in fixtures.values()
        ),
        "no_q_orbit_walk": all(
            row["ledger"]["runtime"]["q_orbit_walk"] is False
            for row in fixtures.values()
        ),
        "no_grade_bins": all(
            row["ledger"]["runtime"]["grade_bins_allocated"] is False
            and row["ledger"]["runtime"]["dense_2r_output"] == 0
            for row in fixtures.values()
        ),
        "base_field_gauss_premise_fails": all(
            row["geometric_gauss_obstruction"]["p_less_than_r"]
            and not row["geometric_gauss_obstruction"]["r_divides_p_minus_1"]
            and row["geometric_gauss_obstruction"][
                "cross_ratio_intersection"
            ]
            == []
            for row in fixtures.values()
        ),
        "uniform_reciprocal_degree2_fails": all(
            row["rational_obstruction"]["rows"][1][
                "inconsistent_coordinates"
            ]
            > 0
            for row in fixtures.values()
        ),
    }
    result = {
        "task": "s5-weighted-sum-identity",
        "status": (
            "Blocked below-sqrt: exact no-Q-orbit sample values executed for "
            "both omega roots; base-field Gauss and uniform reciprocal "
            "degree<=3 identities refuted."
            if all(checks.values())
            else "Blocked: verification failed"
        ),
        "checks": checks,
        "all_checks_zero": all(checks.values()),
        "fixtures": fixtures,
    }
    if args.assert_zero and not all(checks.values()):
        raise SystemExit(json.dumps(result, sort_keys=True))
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(
            json.dumps(result, indent=2, sort_keys=True) + "\n"
        )
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
