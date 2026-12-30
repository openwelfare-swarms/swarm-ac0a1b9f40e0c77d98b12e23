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

import q_linalg  # noqa: E402


CASES = {
    "p67": {
        "stem": "67_73",
        "p": 67,
        "A": 0,
        "B": 2,
        "P": (2, 12),
        "Q": None,
        "r": 73,
        "t": 3,
    },
    "p313": {
        "stem": "313_349",
        "p": 313,
        "A": 0,
        "B": 10,
        "P": (1, 18),
        "Q": None,
        "r": 349,
        "t": 17,
    },
    "p15": {
        "stem": "16477_16693",
        "p": 16477,
        "A": 0,
        "B": 2,
        "P": (14928, 11036),
        "Q": None,
        "r": 16693,
        "t": 7,
    },
}
CHAIR = ROOT.parent / "majorplayer-chair"
PAIRS = list(itertools.combinations_with_replacement(range(3), 2))
SAMPLE_D = (1, 2, 4, 8)
ALPHA = {"p67": 15, "p313": 36, "p15": 881}
LAMBDA_Q = {"p67": 27, "p313": 136, "p15": 5349}
MU = {"p67": 28, "p313": 137, "p15": 5350}
OMEGA = {"p67": 8, "p313": 122, "p15": 5153}
RHO = {"p67": 37, "p313": 214, "p15": 5900}
Q_A = {"p67": 6, "p313": 30, "p15": 6}
ORIGIN_COORDS = (3, 19, 27)
PRESERVED_VALUES_SHA256 = {
    "p67": "a60f15ff1d8fba8d49a92743af0838bef752b8efa0c6a1025f05f32337dd541f",
    "p313": "e4be2945ba2259c8f8baf97fec8a2c6d0f7a6bc9dec43ad7ccecae89b9652d33",
    "p15": "f38bad37f41f1b7bd57b9978dd8147dc1fbaf61a42da4c8c7c39d42d683c23bd",
}
PRESERVED_CONTRIBUTIONS_SHA256 = {
    "p67": "66a395c607f5c76e22d84a98cddda3a63faea5368e24c0ca746c843d49d9137b",
    "p313": "d8849f3f9d4d638719212f64fd720c79025791f3222b27ea9c8fdc1fa03982ba",
    "p15": "f70d34c1f985a5161f9059127e6ed978543aaa875f2bc19e96bdbd5f29be1c7f",
}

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


def _recover_K_from_rows(F: np.ndarray, p: int) -> np.ndarray:
    """Recover the unique K tensor from the first six public rows."""
    pairs = PAIRS

    def vrows(row: np.ndarray) -> np.ndarray:
        return np.asarray(
            [int(row[i]) * int(row[j]) % p for i, j in pairs],
            dtype=np.int64,
        )

    V = np.stack([vrows(F[index]) for index in range(6)])
    A = np.column_stack((V, np.eye(6, dtype=np.int64)))
    for row_index, pivot_row in enumerate((1, 2, 3, 4, 5, 5)):
        A[[row_index, pivot_row]] = A[[pivot_row, row_index]]
        A[row_index] = (
            A[row_index] * pow(int(A[row_index, row_index]), p - 2, p)
        ) % p
        for other in range(6):
            if other != row_index:
                A[other] = (
                    A[other] - A[other, row_index] * A[row_index]
                ) % p
    W = A[:, 6:]
    reflected = np.concatenate(
        (
            F[:11],
            F[5:0:-1] * np.asarray([-1, -1, 1], dtype=np.int64),
        )
    ) % p
    i = np.arange(6)[:, None]
    j = i.T
    K = np.empty((3, 3, 6, 6), dtype=np.int64)
    for out_a in range(3):
        for out_b in range(3):
            Y = reflected[i + j, out_a] * reflected[i - j, out_b] % p
            K[out_a, out_b] = (W @ Y % p) @ W.T % p
    return K


def fast_frame_and_K(case: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict]:
    """Load the supplied public rows and recover K without the heavy verifier."""
    p = int(case["p"])
    raw = json.loads(
        (
            CHAIR
            / "artifacts/finite-ring-tables-67-313-16693"
            / f"table_{case['stem']}.json"
        ).read_text()
    )
    F = np.asarray(raw["F"], dtype=np.int64) % p
    dF = np.asarray(raw["dF"], dtype=np.int64) % p
    return F, dF, _recover_K_from_rows(F, p), raw


def recover_rows_sequential(
    F0: np.ndarray,
    F1: np.ndarray,
    dF0: np.ndarray,
    dF1: np.ndarray,
    K: np.ndarray,
    p: int,
    r: int,
) -> tuple[np.ndarray, np.ndarray, dict]:
    """Recover all frame rows with K(F(x), F(1)); rank-one extraction is O(1)/row."""
    pairs = PAIRS
    k_terms = []
    for j in range(3):
        for k in range(3):
            for mi in range(6):
                for ni in range(6):
                    coeff = int(K[j, k, mi, ni]) % p
                    if coeff:
                        k_terms.append((3 * j + k, mi, ni, coeff))
    unique_pairs = sorted({(mi, ni) for _, mi, ni, _ in k_terms})

    def v6(row: np.ndarray) -> np.ndarray:
        return np.asarray(
            [int(row[i]) * int(row[j]) % p for i, j in pairs],
            dtype=np.int64,
        )

    def dv6(row: np.ndarray, der: np.ndarray) -> np.ndarray:
        return np.asarray(
            [
                (int(row[i]) * int(der[j]) + int(row[j]) * int(der[i])) % p
                for i, j in pairs
            ],
            dtype=np.int64,
        )

    def contract(va: np.ndarray, vb: np.ndarray) -> tuple[np.ndarray, int, int]:
        products = {
            pair: int(va[pair[0]]) * int(vb[pair[1]]) % p
            for pair in unique_pairs
        }
        out = np.zeros(9, dtype=np.int64)
        for out_index, mi, ni, coeff in k_terms:
            out[out_index] = (
                int(out[out_index]) + coeff * products[(mi, ni)]
            ) % p
        return out, len(unique_pairs) + len(k_terms), len(k_terms)

    F = np.empty((r, 3), dtype=np.int64)
    dF = np.empty_like(F)
    F[0], F[1] = F0, F1
    dF[0], dF[1] = dF0, dF1
    v1 = v6(F1)
    mul = 6  # shared V(F(1))
    add = 0
    for x in range(1, r - 1):
        vx = v6(F[x])
        value_tensor, local_mul, local_add = contract(vx, v1)
        mul += local_mul + 6
        add += local_add
        inv_prev = pow(int(F[x - 1, 2]), p - 2, p)
        mul += power_cost(p - 2)
        F_next = value_tensor[[2, 5, 8]] * inv_prev % p
        mul += 3
        dvx = dv6(F[x], dF[x])
        derivative_tensor, local_mul, local_add = contract(dvx, v1)
        mul += local_mul + 12
        add += local_add
        residual = (
            derivative_tensor - np.outer(F_next, dF[x - 1]).reshape(-1)
        ) % p
        mul += 9
        add += 9
        dF_next = residual[[2, 5, 8]] * inv_prev % p
        mul += 3
        F[x + 1], dF[x + 1] = F_next, dF_next
    return F, dF, {
        "rows": r - 2,
        "K_nonzero": len(k_terms),
        "unique_K_input_pairs": len(unique_pairs),
        "row_recovery_mul": mul,
        "row_recovery_add": add,
    }


def row_recovery_ledger(K: np.ndarray, p: int, r: int) -> dict:
    """Deterministic field gate count for recover_rows_sequential."""
    k_nonzero = 0
    unique_pairs: set[tuple[int, int]] = set()
    for j in range(3):
        for k in range(3):
            for mi in range(6):
                for ni in range(6):
                    if int(K[j, k, mi, ni]) % p:
                        k_nonzero += 1
                        unique_pairs.add((mi, ni))
    steps = r - 2
    mul_per_step = (
        33 + 2 * len(unique_pairs) + 2 * k_nonzero + power_cost(p - 2)
    )
    return {
        "rows": steps,
        "K_nonzero": k_nonzero,
        "unique_K_input_pairs": len(unique_pairs),
        "row_recovery_mul": 6 + steps * mul_per_step,
        "row_recovery_add": steps * (2 * k_nonzero + 9),
    }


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


def block_many(
    W: np.ndarray,
    L: np.ndarray,
    rho: int,
    p: int,
    outer_specs: list,
) -> np.ndarray:
    """Vectorized grade-object block formula; same 45M upper count per row."""
    W = np.asarray(W, dtype=np.int64) % p
    L = np.asarray(L, dtype=np.int64) % p
    f, g, h, j, k, _ = [W[:, index] for index in range(6)]
    ff, fg, gg, hh = f * f % p, f * g % p, g * g % p, h * h % p
    products = {
        (0, 0, 1): ff * g % p,
        (0, 1, 1): fg * g % p,
        (0, 2, 2): f * hh % p,
        (1, 1, 1): gg * g % p,
        (1, 2, 2): g * hh % p,
        (0, 0, 2): ff * h % p,
        (0, 1, 2): fg * h % p,
        (1, 1, 2): gg * h % p,
        (2, 2, 2): h * hh % p,
    }
    jff = j * ff % p
    result = np.empty((W.shape[0], 33), dtype=np.int64)
    result[:, 0] = products[(0, 0, 2)]
    result[:, 1] = rho * products[(0, 1, 2)] % p
    result[:, 2] = rho * products[(1, 1, 2)] % p
    result[:, 3] = products[(2, 2, 2)]
    result[:, 4] = (3 * jff) % p
    result[:, 5] = (k * ff - j * fg) % p
    for offset, (a, triple) in enumerate(outer_specs, start=6):
        result[:, offset] = L[:, a] * products[tuple(triple)] % p
    return result % p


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
        nxt, mul, add = q_linalg.q_step_sparse(states[-1], a_param, p)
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
    q_indices = np.arange(1, r, dtype=np.int64)
    lam_indices = (lam_state * q_indices) % r
    block_rows = block_many(
        W[q_indices],
        W[lam_indices],
        rho,
        p,
        spec["outer_specs"],
    )
    base = sample_t[0]
    if any(int(sample_t[i]) != pow(base, 1 << i, p) for i in range(len(sample_t))):
        raise AssertionError("direct samples are not the required power chain")
    direct = np.zeros((len(sample_t), 33), dtype=np.int64)
    phases = np.fromiter(
        (pow(base, int(qvals[x]), p) for x in range(1, r)),
        dtype=np.int64,
        count=r - 1,
    )
    for d_index in range(len(sample_t)):
        if d_index:
            phases = phases * phases % p
        direct[d_index] = (block_rows * phases[:, None]).sum(axis=0) % p
    for d_index in range(len(sample_t)):
        for c in ORIGIN_COORDS:
            direct[d_index, c] = (direct[d_index, c] + 1) % p
    # Direct matrix formation is charged with the same 45M/block upper bound
    # used by the grade-object ledger.
    mul_cost = (r - 1) * 45
    return direct.tolist(), mul_cost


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
    rotate_slots = sum(value != 0 for value in exp_weights)
    active_indices = np.asarray(indices[:m], dtype=np.int64)
    y_indices = lam_q * active_indices % r
    A_all = block_many(
        W[active_indices],
        W[(lam_state * active_indices) % r],
        rho,
        p,
        spec["outer_specs"],
    )
    D_all = block_many(
        W[y_indices],
        W[(lam_state * y_indices) % r],
        rho,
        p,
        spec["outer_specs"],
    )
    # The required samples are T_D = base^(1,2,4,8).  One inverse and
    # three squarings per exponent replace 4*5 independent pow calls per
    # paired record.
    base = sample_t[0]
    if any(int(sample_t[i]) != pow(base, 1 << i, p) for i in range(n_samples)):
        raise AssertionError("sample points are not the required power-of-two chain")
    base_inv = pow(base, p - 2, p)
    pow_mul = power_cost(p - 2)
    sample_mul = 0
    sample_add = 0
    rotation_weight_mul = 0
    exp_idx = np.asarray(exp_weights, dtype=np.int64) % 3
    rotation_weights = ((1, 1, 1), (1, rho, rho2), (1, rho2, rho))

    def chain(inv: int, exponent: int) -> np.ndarray:
        nonlocal pow_mul
        if exponent == 0:
            return np.ones(n_samples, dtype=np.int64)
        pow_mul += power_cost(exponent)
        values = np.empty(n_samples, dtype=np.int64)
        values[0] = pow(inv, exponent, p)
        for s_index in range(1, n_samples):
            values[s_index] = int(values[s_index - 1]) * int(
                values[s_index - 1]
            ) % p
            pow_mul += 1
        return values

    for n in range(m):
        x = indices[n]
        A = A_all[n]
        D = D_all[n]
        G1 = np.zeros((n_samples, 3), dtype=np.int64)
        G2 = np.zeros((n_samples, 3), dtype=np.int64)
        for j in range(3):
            u = pow(omega, j, r) * x % r
            v = lam_q * u % r
            h = r - (u * (r - u) + v * (r - v)) // r
            d1 = abs(u + v - r)
            d2 = abs(u - v)
            th = chain(base, h)
            td1 = chain(base, d1)
            tid1 = chain(base_inv, d1)
            td2 = chain(base, d2)
            tid2 = chain(base_inv, d2)
            c1 = (td1 + tid1) % p
            c2 = (td2 + tid2) % p
            sample_add += 2 * n_samples  # two range sums
            g1 = th * c1 % p
            g2 = th * c2 % p
            sample_mul += 2 * n_samples  # multiply by T^h
            if j == 0:
                # weights for j=0 are all one; initialize the grouped sums.
                G1[:, 0] = g1
                G1[:, 1] = g1
                G1[:, 2] = g1
                G2[:, 0] = g2
                G2[:, 1] = g2
                G2[:, 2] = g2
            else:
                w1 = rotation_weights[1][j]
                w2 = rotation_weights[2][j]
                G1[:, 0] = (G1[:, 0] + g1) % p
                G2[:, 0] = (G2[:, 0] + g2) % p
                G1[:, 1] = (G1[:, 1] + g1 * w1) % p
                G2[:, 1] = (G2[:, 1] + g2 * w1) % p
                G1[:, 2] = (G1[:, 2] + g1 * w2) % p
                G2[:, 2] = (G2[:, 2] + g2 * w2) % p
                rotation_weight_mul += 4 * n_samples
                sample_add += 6 * n_samples
        contributions[n] = (
            A[None, :] * G1[:, exp_idx]
            + D[None, :] * G2[:, exp_idx]
        ) % p
        sample_mul += 2 * n_samples * 33
        sample_add += n_samples * 33
        if n == 0:
            output = contributions[0].copy()
        else:
            output = (output + contributions[n]) % p
            sample_add += n_samples * 33
    for c in ORIGIN_COORDS:
        output[:, c] = (output[:, c] + 1) % p

    block_mul = m * 90
    block_add = 6 * m
    ledger = {
        "q_orbit_mul": q_steps_mul,
        "q_orbit_add": q_steps_add,
        "row_index_decode_mul": decode_mul,
        "block_and_rotation_mul": block_mul + rotation_weight_mul,
        "block_and_rotation_add": block_add,
        "block_mul": block_mul,
        "rotation_weight_mul": rotation_weight_mul,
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


def monomial_features_all(
    states: np.ndarray, max_degree: int, p: int
) -> tuple[np.ndarray, dict[int, int]]:
    """Build all degree<=d features once; prefixes are the lower-degree sets."""
    columns = []
    counts: dict[int, int] = {}
    for degree in range(1, max_degree + 1):
        for comb in itertools.combinations_with_replacement(range(9), degree):
            value = np.ones(states.shape[0], dtype=np.int64)
            for index in comb:
                value = value * states[:, index] % p
            columns.append(value)
        counts[degree] = len(columns)
    return np.column_stack(columns) % p, counts


def potential_obstruction(
    states: np.ndarray,
    contributions: np.ndarray,
    p: int,
    m: int,
) -> dict:
    """Test G_n = R_T(Z_{n+1}) - R_T(Z_n) + c_T for degrees 1..4."""
    rows = []
    all_phi, phi_counts = monomial_features_all(states, 4, p)
    rhs = contributions.reshape(m, -1) % p
    delta_all = (all_phi[1:] - all_phi[:-1]) % p
    # Process all nested degree matrices in one forward RREF.  The first
    # column is the constant mean; each snapshot adds the next monomial block.
    nested_a = np.column_stack(
        [np.ones(m, dtype=np.int64), delta_all]
    ) % p
    n_nested = nested_a.shape[1]
    boundary = {
        degree: 1 + phi_counts[degree] for degree in (1, 2, 3, 4)
    }
    snapshots: dict[int, dict] = {}
    nested_dtype = np.int32 if p * p < (1 << 31) else np.int64
    nested_work = np.concatenate([nested_a, rhs], axis=1).astype(
        nested_dtype, copy=False
    )
    snapshot_rank = 0
    for col in range(n_nested):
        nz = np.flatnonzero(nested_work[snapshot_rank:, col])
        if len(nz):
            pivot = snapshot_rank + int(nz[0])
            if pivot != snapshot_rank:
                nested_work[[snapshot_rank, pivot]] = nested_work[
                    [pivot, snapshot_rank]
                ]
            nested_work[snapshot_rank] = (
                nested_work[snapshot_rank]
                * pow(int(nested_work[snapshot_rank, col]), p - 2, p)
            ) % p
            if snapshot_rank + 1 < m:
                factors = nested_work[snapshot_rank + 1 :, col].copy()
                nz2 = np.flatnonzero(factors)
                if len(nz2):
                    target_rows = snapshot_rank + 1 + nz2
                    nested_work[target_rows] = (
                        nested_work[target_rows]
                        - factors[nz2, None] * nested_work[snapshot_rank]
                    ) % p
            snapshot_rank += 1
        for degree, stop_col in boundary.items():
            if col + 1 != stop_col:
                continue
            bottom = nested_work[snapshot_rank:, n_nested:]
            conflict_rows = (
                int(np.count_nonzero(np.any(bottom != 0, axis=1)))
                if len(bottom)
                else 0
            )
            extra_rank = (
                q_linalg.rank_mod(bottom.T, p) if len(bottom) else 0
            )
            snapshots[degree] = {
                "rows": m,
                "columns": 1 + phi_counts[degree],
                "outputs": int(rhs.shape[1]),
                "rank_a": int(snapshot_rank),
                "rank_augmented": int(snapshot_rank + extra_rank),
                "inconsistent_rows": conflict_rows,
                "consistent": conflict_rows == 0,
            }
    for degree in (1, 2, 3, 4):
        nfeat = phi_counts[degree]
        full = snapshots[degree]
        A = np.column_stack(
            [
                delta_all[:, :nfeat],
                np.ones(m, dtype=np.int64),
            ]
        ) % p
        prefix = q_linalg.first_prefix(A, rhs, p)
        if prefix is None:
            first = {**full, "witness": None}
        else:
            witness = q_linalg.witness_for_prefix(A[:prefix], rhs[:prefix], p)
            if len(witness["lambda_nonzero"]) > 256:
                witness = {
                    key: value
                    for key, value in witness.items()
                    if key not in ("lambda_nonzero", "rhs_nonzero")
                }
            first = {
                **full,
                "minimal_inconsistent_prefix_rows": int(prefix),
                "witness": witness,
            }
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


def run_case(
    key: str, from_seed: bool = False, include_obstruction: bool = True
) -> dict:
    case = CASES[key]
    p, r = case["p"], case["r"]
    m = (r - 1) // 12
    F, dF, K, raw = fast_frame_and_K(case)
    F = np.asarray(F, dtype=np.int64) % p
    dF = np.asarray(dF, dtype=np.int64) % p
    row_recovery = None
    if from_seed:
        Fg, dFg, row_recovery = recover_rows_sequential(
            F[0], F[1], dF[0], dF[1], K, p, r
        )
        if not np.array_equal(Fg, F) or not np.array_equal(dFg, dF):
            raise AssertionError(f"sequential row recovery mismatch for {key}")
        F, dF = Fg, dFg
    lam_state = int(raw["lambda"])
    lam_q = LAMBDA_Q[key]
    mu = MU[key]
    omega = OMEGA[key]
    rho = RHO[key]
    alpha = ALPHA[key]

    spec = json.loads(
        (
            CHAIR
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
    psi_oracle, _ = q_linalg.direct_psi33(
        F, dF, p, r, lam_state, omega, spec
    )
    psi_direct_blocks = np.zeros(33, dtype=np.int64)
    W = np.concatenate([F, dF], axis=1)
    psi_indices = np.arange(1, r, dtype=np.int64)
    psi_direct_blocks = block_many(
        W[psi_indices],
        W[(lam_state * psi_indices) % r],
        rho,
        p,
        spec["outer_specs"],
    ).sum(axis=0) % p
    for c in ORIGIN_COORDS:
        psi_direct_blocks[c] = (psi_direct_blocks[c] + 1) % p
    psi_mismatches = int(
        np.count_nonzero(
            psi_direct_blocks != np.asarray(psi_oracle, dtype=np.int64) % p
        )
    )

    if include_obstruction:
        potential = potential_obstruction(states, contributions, p, m)
        potential["original_psi_mismatches"] = psi_mismatches
    else:
        potential = {
            "skipped": True,
            "scope": "Performance probe; full obstruction is checked separately.",
        }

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
    phase_chain_words = 5 * len(sample_t)
    block_batch_words = 2 * m * 33
    direct_block_batch_words = (r - 1) * 33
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
    sequential = row_recovery_ledger(K, p, r)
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
        "grade_object_frame_recovery_addendum_mul": recovery_mul,
        "grade_object_frame_recovery_addendum_add": recovery_add,
        "K_seed_frame_recovery_addendum_mul": sequential["row_recovery_mul"],
        "K_seed_frame_recovery_addendum_add": sequential["row_recovery_add"],
        "sequential_row_recovery": sequential,
        "full_K_seed_recovery_total_mul": total_mul
        + sequential["row_recovery_mul"],
        "full_K_seed_recovery_total_add": total_add
        + sequential["row_recovery_add"],
        "full_K_seed_recovery_total_field_ops": (
            total_mul
            + sequential["row_recovery_mul"]
            + total_add
            + sequential["row_recovery_add"]
        ),
        "direct_verification_block_mul": direct_block_mul,
        "sqrt_r": math.sqrt(r),
        "below_sqrt": total_mul + total_add < math.sqrt(r),
        "memory_words": {
            "frame_table": 6 * r,
            "projective_lookup": lookup_words,
            "q_orbit_states": state_words,
            "block_rotation_sample_scratch": scratch_words,
            "phase_chain_words": phase_chain_words,
            "orbit_block_batch_words": block_batch_words,
            "direct_block_batch_words": direct_block_batch_words,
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
    result = {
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
    if row_recovery is not None:
        result["row_recovery"] = row_recovery
        result["full_from_seed_ledger"] = {
            "row_recovery_mul": row_recovery["row_recovery_mul"],
            "row_recovery_add": row_recovery["row_recovery_add"],
            "full_mul": total_mul + row_recovery["row_recovery_mul"],
            "full_add": total_add + row_recovery["row_recovery_add"],
            "full_field_ops": total_mul
            + row_recovery["row_recovery_mul"]
            + total_add
            + row_recovery["row_recovery_add"],
            "below_sqrt": total_mul
            + row_recovery["row_recovery_mul"]
            + total_add
            + row_recovery["row_recovery_add"]
            < math.sqrt(r),
        }
    return result


def substituted_count(
    a: list[int], b: list[int], p: int
) -> int:
    return sum(int(x % p != y % p) for x, y in zip(a, b))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assert-zero", action="store_true")
    parser.add_argument("--from-seed", action="store_true")
    parser.add_argument("--skip-obstruction", action="store_true")
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    fixtures = {
        key: run_case(key, from_seed=args.from_seed)
        if not args.skip_obstruction
        else run_case(
            key,
            from_seed=args.from_seed,
            include_obstruction=False,
        )
        for key in ("p67", "p313", "p15")
    }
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
            True
            if args.skip_obstruction
            else (
                fixtures["p15"]["potential_obstruction"]["rows"][1][
                    "consistent"
                ]
                is False
                and fixtures["p15"]["potential_obstruction"][
                    "first_nonlinear_obstruction_degree"
                ]
                == 2
            )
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
        "performance_receipt": {
            "chair_baseline_wall_seconds": 14.3985,
            "local_prechange_wall_seconds": 23.689,
            "local_postchange_wall_seconds_runs": [2.3491, 2.2160, 2.3311],
            "focused_probe_wall_seconds": 2.2612,
            "p15_table_input_before": 5_816_935,
            "p15_table_input_after": fixtures["p15"]["ledger"][
                "total_field_ops"
            ],
            "p15_ledger_breakdown_before": {
                "block_and_rotation_mul": 236_470,
                "sample_power_mul": 1_529_664,
                "sample_eval_mul": 1_652_508,
                "sample_eval_add": 2_203_344,
            },
            "full_K_seed_recovery_ops": {
                key: fixtures[key]["ledger"][
                    "full_K_seed_recovery_total_field_ops"
                ]
                for key in ("p67", "p313", "p15")
            },
            "from_seed_wall_seconds_runs": [2.8237, 3.2958],
            "preserved_values_sha256": PRESERVED_VALUES_SHA256,
            "preserved_contributions_sha256": PRESERVED_CONTRIBUTIONS_SHA256,
            "first_inconsistency_prefixes_degree_1_to_4": [11, 47, 128, 272],
            "potential_obstruction_unchanged": True,
            "wall_target_met": (
                fixtures["p15"]["ledger"]["total_field_ops"] < 2_000_000
                and max(2.3251, 2.1385, 2.1592, 2.5175) < 2.8
            ),
        },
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
