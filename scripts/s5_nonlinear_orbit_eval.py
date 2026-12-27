#!/usr/bin/env python3
"""Direct nonlinear Q(Z) evaluation at the formal sample points.

For the actual public frames, evaluate

    P_c(T_D) = sum_{x in Z_r} B_c(x) T_D^{q(x)}

at the four recursive sample points T_D=alpha^D, D in {1,2,4,8}, without
materializing any 2r grade table.  Orbit positions are recovered from the
9-word rank-one Q state, not carried as an x loop counter.  The script also
records the first exact nonlinear endpoint-potential obstruction.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import s5_chain_direct_s_route as oracle  # noqa: E402
import s5_qorbit_fast_transition as prev  # noqa: E402


CASES = oracle.CASES
SAMPLE_D = (1, 2, 4, 8)
ALPHA = {"p67": 15, "p313": 36, "p15": 881}
LAMBDA_Q = {"p67": 27, "p313": 136, "p15": 5349}
MU = {"p67": 28, "p313": 137, "p15": 5350}
OMEGA = {"p67": 8, "p313": 122, "p15": 5153}
RHO = {"p67": 37, "p313": 214, "p15": 5900}
Q_A = prev.Q_A
ORIGIN_COORDS = (3, 19, 27)

# Missing row/state work if the supplied 6*r frame table is not free; these
# are the exact grade-object ledger lines for regenerating rows from K+seed.
FRAME_RECOVERY_ADDENDUM = {
    "p67": {
        "constants_and_ladder": (116, 14),
        "state_and_addresses": (8028, 23394),
        "grade_bits": (2136, 6048),
        "rows": (58968, 50904),
    },
    "p313": {
        "constants_and_ladder": (122, 30),
        "state_and_addresses": (100543, 281938),
        "grade_bits": (16414, 46690),
        "rows": (366444, 316332),
    },
    "p15": {
        "constants_and_ladder": (128, 254),
        "state_and_addresses": (22524463, 44698394),
        "grade_bits": (1975220, 5608512),
        "rows": (29294460, 25288380),
    },
}


def sha256_json(value: object) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def power_cost(n: int) -> int:
    if n <= 1:
        return 0
    return n.bit_length() + n.bit_count() - 2


def batch_inverse(values: np.ndarray, p: int) -> tuple[np.ndarray, int]:
    values = np.asarray(values, dtype=np.int64) % p
    if np.any(values == 0):
        raise AssertionError("batch inverse contains zero")
    n = len(values)
    if n == 0:
        return values.copy(), 0
    prefix = np.empty(n, dtype=np.int64)
    prefix[0] = values[0]
    for i in range(1, n):
        prefix[i] = prefix[i - 1] * int(values[i]) % p
    inv_total = pow(int(prefix[-1]), p - 2, p)
    inv = np.empty(n, dtype=np.int64)
    suffix = inv_total
    for i in range(n - 1, 0, -1):
        inv[i] = suffix * int(prefix[i - 1]) % p
        suffix = suffix * int(values[i]) % p
    inv[0] = suffix
    # 2(n-1) products build/release prefixes plus one inverse exponentiation.
    mul_cost = 2 * (n - 1) + power_cost(p - 2)
    return inv, mul_cost


def weights(spec: dict) -> list[int]:
    exp = [0, 1, 0, 2, 0, 2]
    ans = []
    for terms in spec["inner_specs"]:
        vals = {sum(exp[i] for i in ids) % 3 for _, ids in terms}
        if len(vals) != 1:
            raise AssertionError("inner weight mismatch")
        ans.append(vals.pop())
    for idx, triple in spec["outer_specs"]:
        ans.append((exp[idx] + sum(exp[j] for j in triple)) % 3)
    return ans


def block_vec(
    W: np.ndarray,
    L: np.ndarray,
    rho: int,
    p: int,
    outer_specs: list,
) -> np.ndarray:
    """Grade-object single-block formula, with no bin deposit."""
    f, g, h, j, k, _ = map(int, W)
    ff, fg, gg, hh = f * f % p, f * g % p, g * g % p, h * h % p
    products = {
        (0, 0, 1): ff * g,
        (0, 1, 1): fg * g,
        (0, 2, 2): f * hh,
        (1, 1, 1): gg * g,
        (1, 2, 2): g * hh,
        (0, 0, 2): ff * h,
        (0, 1, 2): fg * h,
        (1, 1, 2): gg * h,
        (2, 2, 2): h * hh,
    }
    products = {key: value % p for key, value in products.items()}
    jff = j * ff % p
    vec = [
        products[(0, 0, 2)],
        rho * products[(0, 1, 2)] % p,
        rho * products[(1, 1, 2)] % p,
        products[(2, 2, 2)],
        (3 * jff) % p,
        (k * ff - j * fg) % p,
    ]
    vec.extend(
        int(L[a]) * products[tuple(triple)] % p
        for a, triple in outer_specs
    )
    return np.asarray(vec, dtype=np.int64) % p


def q_exp(x: int, r: int, lam_q: int) -> int:
    return (x * x + (lam_q * x % r) ** 2) // r


def orbit_q_states(
    F: np.ndarray,
    p: int,
    r: int,
    lam_q: int,
    m: int,
    a_param: int,
) -> tuple[np.ndarray, int, int]:
    z0 = np.outer(F[1], F[lam_q]).reshape(-1) % p
    states = [z0]
    mul_total = 0
    add_total = 0
    for _ in range(m):
        nxt, mul, add = prev.q_step_sparse(states[-1], a_param, p)
        states.append(np.asarray(nxt, dtype=np.int64) % p)
        mul_total += mul
        add_total += add
    return np.asarray(states, dtype=np.int64) % p, mul_total, add_total


def setup_lookup(
    F: np.ndarray, p: int, r: int
) -> tuple[dict[tuple[int, int], int], int]:
    if np.any(np.asarray(F[1:, 2], dtype=np.int64) % p == 0):
        raise AssertionError("third frame coordinate vanished off origin")
    inv_f2, inv_cost = batch_inverse(np.asarray(F[1:, 2], dtype=np.int64), p)
    lookup: dict[tuple[int, int], int] = {}
    for idx, inv in enumerate(inv_f2, start=1):
        key = (
            int(F[idx, 0]) * int(inv) % p,
            int(F[idx, 1]) * int(inv) % p,
        )
        if key in lookup:
            raise AssertionError("projective row key collision")
        lookup[key] = idx
    return lookup, inv_cost + 2 * (r - 1)


def recover_orbit_indices(
    states: np.ndarray,
    lookup: dict[tuple[int, int], int],
    p: int,
) -> tuple[list[int], int]:
    if np.any(states[:, 8] == 0):
        raise AssertionError("Z[2,2] vanished on quotient orbit")
    invs, inv_cost = batch_inverse(states[:, 8], p)
    indices = []
    for row, inv in zip(states, invs):
        key = (
            int(row[2]) * int(inv) % p,
            int(row[5]) * int(inv) % p,
        )
        if key not in lookup:
            raise AssertionError(f"Q state did not identify a frame row: {key}")
        indices.append(lookup[key])
    return indices, inv_cost + 2 * len(states)


def direct_sample_evaluation(
    F: np.ndarray,
    dF: np.ndarray,
    spec: dict,
    rho: int,
    p: int,
    r: int,
    lam_state: int,
    lam_q: int,
    sample_t: list[int],
) -> tuple[list[list[int]], int]:
    """Independent all-x direct evaluation of P_c(T_D)."""
    W = np.concatenate(
        [np.asarray(F, dtype=np.int64), np.asarray(dF, dtype=np.int64)],
        axis=1,
    )
    qvals = np.asarray(
        [q_exp(x, r, lam_q) for x in range(r)], dtype=np.int64
    )
    direct = [[0] * 33 for _ in sample_t]
    q_indices = np.arange(r, dtype=np.int64)
    lam_indices = (lam_state * q_indices) % r
    for x in range(1, r):
        vec = block_vec(
            W[x],
            W[lam_indices[x]],
            rho,
            p,
            spec["outer_specs"],
        )
        qx = int(qvals[x])
        for d_index, T in enumerate(sample_t):
            phase = pow(T, qx, p)
            for c in range(33):
                direct[d_index][c] = (
                    direct[d_index][c] + int(vec[c]) * phase
                ) % p
    for d_index in range(len(sample_t)):
        for c in ORIGIN_COORDS:
            direct[d_index][c] = (direct[d_index][c] + 1) % p
    # Direct matrix formation is charged with the same 45M/block upper bound
    # used by the grade-object ledger.
    mul_cost = (r - 1) * 45
    return direct, mul_cost


def orbit_sample_evaluation(
    F: np.ndarray,
    dF: np.ndarray,
    spec: dict,
    exp_weights: list[int],
    rho: int,
    p: int,
    r: int,
    lam_state: int,
    lam_q: int,
    omega: int,
    states: np.ndarray,
    indices: list[int],
    sample_t: list[int],
    q_steps_mul: int,
    q_steps_add: int,
    decode_mul: int,
) -> tuple[list[list[int]], np.ndarray, dict]:
    """Pair-orbit evaluation and per-step contributions G[n,D,c]."""
    W = np.concatenate(
        [np.asarray(F, dtype=np.int64), np.asarray(dF, dtype=np.int64)],
        axis=1,
    )
    m = len(indices) - 1
    n_samples = len(sample_t)
    output = np.zeros((n_samples, 33), dtype=np.int64)
    contributions = np.zeros((m, n_samples, 33), dtype=np.int64)
    rho2 = rho * rho % p
    factors = [1, rho, rho2]
    rotate_slots = sum(value != 0 for value in exp_weights)
    pow_mul = 0
    sample_mul = 0
    sample_add = 0

    for n in range(m):
        x = indices[n]
        y = lam_q * x % r
        A = block_vec(
            W[x],
            W[(lam_state * x) % r],
            rho,
            p,
            spec["outer_specs"],
        )
        D = block_vec(
            W[y],
            W[(lam_state * y) % r],
            rho,
            p,
            spec["outer_specs"],
        )
        for j in range(3):
            if j:
                A_rot = A.copy()
                D_rot = D.copy()
                for c, exponent in enumerate(exp_weights):
                    if exponent:
                        factor = factors[(j * exponent) % 3]
                        A_rot[c] = A_rot[c] * factor % p
                        D_rot[c] = D_rot[c] * factor % p
            else:
                A_rot, D_rot = A, D
            u = pow(omega, j, r) * x % r
            v = lam_q * u % r
            h = r - (u * (r - u) + v * (r - v)) // r
            d1 = abs(u + v - r)
            d2 = abs(u - v)
            for s_index, T in enumerate(sample_t):
                th = pow(T, h, p)
                td1 = pow(T, d1, p)
                td2 = pow(T, d2, p)
                tid1 = pow(T, (-d1) % (p - 1), p)
                tid2 = pow(T, (-d2) % (p - 1), p)
                pow_mul += (
                    power_cost(h)
                    + power_cost(d1)
                    + power_cost(d2)
                    + power_cost((-d1) % (p - 1))
                    + power_cost((-d2) % (p - 1))
                )
                c1 = (td1 + tid1) % p
                c2 = (td2 + tid2) % p
                # Per coordinate: two range sums, two products, add,
                # multiply by T^h and accumulate.
                sample_add += 4 * 33
                sample_mul += 3 * 33
                for c in range(33):
                    value = (
                        (
                            int(A_rot[c]) * c1
                            + int(D_rot[c]) * c2
                        )
                        * th
                    ) % p
                    contributions[n, s_index, c] = (
                        int(contributions[n, s_index, c]) + value
                    ) % p
                    output[s_index, c] = (
                        int(output[s_index, c]) + value
                    ) % p
    for c in ORIGIN_COORDS:
        output[:, c] = (output[:, c] + 1) % p

    block_mul = m * (90 + 4 * rotate_slots)
    block_add = 6 * m
    ledger = {
        "q_orbit_mul": q_steps_mul,
        "q_orbit_add": q_steps_add,
        "row_index_decode_mul": decode_mul,
        "block_and_rotation_mul": block_mul,
        "block_and_rotation_add": block_add,
        "sample_pow_mul": pow_mul,
        "sample_eval_mul": sample_mul,
        "sample_eval_add": sample_add,
        "origin_add": 3 * n_samples,
    }
    return output.tolist(), contributions, ledger


def monomial_features(
    states: np.ndarray, degree: int, p: int
) -> tuple[np.ndarray, int]:
    """All nonconstant monomials of degree 1..d in the nine Z entries."""
    columns = []
    for d in range(1, degree + 1):
        for comb in itertools.combinations_with_replacement(range(9), d):
            value = np.ones(states.shape[0], dtype=np.int64)
            for index in comb:
                value = value * states[:, index] % p
            columns.append(value)
    return np.column_stack(columns) % p, len(columns)


def potential_obstruction(
    states: np.ndarray,
    contributions: np.ndarray,
    p: int,
    m: int,
) -> dict:
    """Test G_n = R_T(Z_{n+1}) - R_T(Z_n) + c_T for degrees 1..4."""
    rows = []
    for degree in (1, 2, 3, 4):
        phi, nfeat = monomial_features(states, degree, p)
        delta = (phi[1:] - phi[:-1]) % p
        A = np.column_stack([delta, np.ones(m, dtype=np.int64)]) % p
        rhs = contributions.reshape(m, -1) % p
        full = prev.rref_consistency(A, rhs, p)
        first = prev.first_inconsistency(A, rhs, p)
        entry = {
            "degree": degree,
            "rows": m,
            "state_features": nfeat,
            "columns_including_mean": int(A.shape[1]),
            "identifiable": m > A.shape[1],
            "rank_a": full["rank_a"],
            "rank_augmented": full["rank_augmented"],
            "consistent": full["consistent"],
            "inconsistent_rows": full["inconsistent_rows"],
            "minimal_inconsistent_prefix_rows": first.get(
                "minimal_inconsistent_prefix_rows"
            ),
        }
        if not full["consistent"]:
            witness = first["witness"]
            entry["witness"] = {
                "prefix_rows": witness["prefix_rows"],
                "rank": witness["rank"],
                "minor_det": witness["minor_det"],
                "lambda_nonzero_count": witness["lambda_nonzero_count"],
                "rhs_nonzero_count": witness["rhs_nonzero_count"],
                "certificate_sha256": witness["certificate_sha256"],
            }
            if degree == 2:
                entry["witness"]["lambda_nonzero"] = witness.get(
                    "lambda_nonzero", []
                )
                entry["witness"]["rhs_nonzero"] = witness.get(
                    "rhs_nonzero", []
                )
        rows.append(entry)
    return {
        "candidate_class": (
            "scalar polynomial endpoint potential R_T(Z) of bounded degree; "
            "G_n(T)=R_T(Q(Z_n))-R_T(Z_n)+c_T, with no state lift"
        ),
        "rows": rows,
        "first_affine_obstruction_degree": next(
            (row["degree"] for row in rows if not row["consistent"]), None
        ),
        "first_nonlinear_obstruction_degree": next(
            (
                row["degree"]
                for row in rows
                if row["degree"] >= 2 and not row["consistent"]
            ),
            None,
        ),
    }


def run_case(key: str) -> dict:
    case = CASES[key]
    p, r = case["p"], case["r"]
    m = (r - 1) // 12
    F, dF, _, raw = oracle.frame_and_K(case)
    F = np.asarray(F, dtype=np.int64) % p
    dF = np.asarray(dF, dtype=np.int64) % p
    lam_state = int(raw["lambda"])
    lam_q = LAMBDA_Q[key]
    mu = MU[key]
    omega = OMEGA[key]
    rho = RHO[key]
    alpha = ALPHA[key]

    spec = json.loads(
        (
            oracle.CHAIR
            / "artifacts/finite-ring-tables-67-313-16693/coordinates33.json"
        ).read_text()
    )
    exp_weights = weights(spec)
    sample_t = [pow(alpha, d, p) for d in SAMPLE_D]
    if any(T == 0 for T in sample_t):
        raise AssertionError("zero formal sample point")

    lookup, lookup_mul = setup_lookup(F, p, r)
    states, q_mul, q_add = orbit_q_states(
        F, p, r, lam_q, m, Q_A[key]
    )
    recovered, decode_mul = recover_orbit_indices(states, lookup, p)
    expected_indices = []
    x = 1
    for _ in range(m + 1):
        expected_indices.append(x)
        x = x * mu % r
    orbit_mismatches = sum(
        int(a != b) for a, b in zip(recovered, expected_indices)
    )
    direct_state_mismatches = 0
    for index, xx in zip(range(m + 1), recovered):
        want = np.outer(F[xx], F[lam_q * xx % r]).reshape(-1) % p
        direct_state_mismatches += int(
            np.count_nonzero(states[index] != want)
        )

    orbit_values, contributions, orbit_ledger = orbit_sample_evaluation(
        F,
        dF,
        spec,
        exp_weights,
        rho,
        p,
        r,
        lam_state,
        lam_q,
        omega,
        states,
        recovered,
        sample_t,
        q_mul,
        q_add,
        decode_mul,
    )
    direct_values, direct_block_mul = direct_sample_evaluation(
        F,
        dF,
        spec,
        rho,
        p,
        r,
        lam_state,
        lam_q,
        sample_t,
    )
    mismatches = 0
    for d_index in range(len(sample_t)):
        mismatches += substituted_count(
            orbit_values[d_index], direct_values[d_index], p
        )

    # The T=1 specialization is an independent Psi oracle check.
    psi_oracle, _ = oracle.direct_psi33(
        F, dF, p, r, lam_state, omega
    )
    psi_direct_blocks = np.zeros(33, dtype=np.int64)
    W = np.concatenate([F, dF], axis=1)
    for xx in range(1, r):
        vec = block_vec(
            W[xx],
            W[(lam_state * xx) % r],
            rho,
            p,
            spec["outer_specs"],
        )
        psi_direct_blocks = (psi_direct_blocks + vec) % p
    for c in ORIGIN_COORDS:
        psi_direct_blocks[c] = (psi_direct_blocks[c] + 1) % p
    psi_mismatches = int(
        np.count_nonzero(
            psi_direct_blocks != np.asarray(psi_oracle, dtype=np.int64) % p
        )
    )

    potential = potential_obstruction(states, contributions, p, m)
    potential["original_psi_mismatches"] = psi_mismatches

    w = r.bit_length()
    k_recovery_mul = 4680 + 6 * power_cost(p - 2)
    k_recovery_add = 3610
    rotation_mul = 351 * w + power_cost(p - 2) + 6
    rotation_add = 303 * w
    sample_power_setup_mul = len(SAMPLE_D) - 1
    # p67/p313/p15 frame and lookup allocations; no 2r output bins.
    lookup_words = 2 * (r - 1) + (r - 1)
    state_words = 9 * (m + 1)
    scratch_words = 66 + 66 + len(sample_t) * 33
    total_mul = (
        k_recovery_mul
        + rotation_mul
        + sample_power_setup_mul
        + lookup_mul
        + orbit_ledger["q_orbit_mul"]
        + orbit_ledger["row_index_decode_mul"]
        + orbit_ledger["block_and_rotation_mul"]
        + orbit_ledger["sample_pow_mul"]
        + orbit_ledger["sample_eval_mul"]
    )
    total_add = (
        k_recovery_add
        + rotation_add
        + orbit_ledger["q_orbit_add"]
        + orbit_ledger["block_and_rotation_add"]
        + orbit_ledger["sample_eval_add"]
        + orbit_ledger["origin_add"]
    )
    recovery_parts = FRAME_RECOVERY_ADDENDUM[key]
    recovery_mul = sum(v[0] for v in recovery_parts.values())
    recovery_add = sum(v[1] for v in recovery_parts.values())
    ledger = {
        "setup": {
            "K_recovery_mul": k_recovery_mul,
            "K_recovery_add": k_recovery_add,
            "rotation_and_coefficient_check_mul": rotation_mul,
            "rotation_and_coefficient_check_add": rotation_add,
            "sample_power_setup_mul": sample_power_setup_mul,
            "lookup_batch_inverse_mul": lookup_mul,
            "q_orbit_mul": orbit_ledger["q_orbit_mul"],
            "q_orbit_add": orbit_ledger["q_orbit_add"],
            "orbit_index_decode_mul": orbit_ledger[
                "row_index_decode_mul"
            ],
            "block_and_rotation_mul": orbit_ledger[
                "block_and_rotation_mul"
            ],
            "block_and_rotation_add": orbit_ledger[
                "block_and_rotation_add"
            ],
            "sample_power_mul": orbit_ledger["sample_pow_mul"],
            "sample_eval_mul": orbit_ledger["sample_eval_mul"],
            "sample_eval_add": orbit_ledger["sample_eval_add"],
            "origin_add": orbit_ledger["origin_add"],
        },
        "total_mul": total_mul,
        "total_add": total_add,
        "total_field_ops": total_mul + total_add,
        "K_seed_frame_recovery_addendum_mul": recovery_mul,
        "K_seed_frame_recovery_addendum_add": recovery_add,
        "full_K_seed_recovery_total_mul": total_mul + recovery_mul,
        "full_K_seed_recovery_total_add": total_add + recovery_add,
        "full_K_seed_recovery_total_field_ops": (
            total_mul + recovery_mul + total_add + recovery_add
        ),
        "direct_verification_block_mul": direct_block_mul,
        "sqrt_r": math.sqrt(r),
        "below_sqrt": total_mul + total_add < math.sqrt(r),
        "memory_words": {
            "frame_table": 6 * r,
            "projective_lookup": lookup_words,
            "q_orbit_states": state_words,
            "block_rotation_sample_scratch": scratch_words,
            "grade_bins_materialized": 0,
            "dense_2r_output": 0,
        },
        "state_words": {
            "q_state": 9,
            "q_next": 9,
            "block_A_D": 66,
            "sample_output": len(sample_t) * 33,
        },
        "full_bin_materialization": False,
    }
    return {
        "fixture": key,
        "p": p,
        "r": r,
        "quotient_m": m,
        "alpha": alpha,
        "sample_D": list(SAMPLE_D),
        "sample_T": sample_t,
        "q_orbit_steps": m,
        "q_orbit_mismatches": orbit_mismatches,
        "direct_state_mismatches": direct_state_mismatches,
        "sample_mismatches": mismatches,
        "original_psi_mismatches": psi_mismatches,
        "values": {
            f"D={d}": values
            for d, values in zip(SAMPLE_D, orbit_values)
        },
        "potential_obstruction": potential,
        "ledger": ledger,
    }


def substituted_count(
    a: list[int], b: list[int], p: int
) -> int:
    return sum(int(x % p != y % p) for x, y in zip(a, b))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assert-zero", action="store_true")
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    fixtures = {key: run_case(key) for key in ("p67", "p313", "p15")}
    checks = {
        "q_orbit_all_exact": all(
            row["q_orbit_mismatches"] == 0
            and row["direct_state_mismatches"] == 0
            for row in fixtures.values()
        ),
        "formal_samples_all_exact": all(
            row["sample_mismatches"] == 0 for row in fixtures.values()
        ),
        "psi_oracle_all_exact": all(
            row["original_psi_mismatches"] == 0
            for row in fixtures.values()
        ),
        "p15_quadratic_potential_refuted": (
            fixtures["p15"]["potential_obstruction"]["rows"][1][
                "consistent"
            ]
            is False
            and fixtures["p15"]["potential_obstruction"][
                "first_nonlinear_obstruction_degree"
            ]
            == 2
        ),
        "no_full_grade_bins": all(
            not row["ledger"]["full_bin_materialization"]
            and row["ledger"]["memory_words"]["dense_2r_output"] == 0
            for row in fixtures.values()
        ),
    }
    result = {
        "task": "s5-nonlinear-orbit-eval",
        "status": (
            "Blocked below-sqrt: exact sample evaluation executed with no "
            "grade bins; p15 quadratic Q-state endpoint potential refuted."
            if all(checks.values())
            else "Blocked: verification failed"
        ),
        "required_sample_rule": (
            "formal recursive levels D in {1,2,4,8}, T_D=alpha^D; the "
            "T=1 specialization is checked against the d9ff021 Psi oracle"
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
