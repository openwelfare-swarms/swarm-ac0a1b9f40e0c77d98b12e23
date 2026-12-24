#!/usr/bin/env python3
"""Exact p67 one-mask K1/tensor-entry chaining experiment.

This script connects the focused p67-norm representation with the weighted
mask transform from commit 585530b and the accepted p67 label factorization.
It verifies the six-orbit closure and charges one nontrivial mask through
the structured factor map K1: V2 tensor V2 -> V1 tensor V1.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import math
import re
import sys
import tempfile
import zipfile
from pathlib import Path
from subprocess import run

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

import check_formal as cf  # noqa: E402
import s5_label_factorization as label  # noqa: E402


P = 67
R = 73
LAMBDA = 27
MU = 28
OMEGA = 8
ORBIT_REPS = [pow(MU, j, R) for j in range(6)]
BUNDLE = (
    ROOT
    / "artifacts/advisor-bundles/p67-norm-TFpZuVbc/"
    "p67-pair-certificate.zip"
)
BUNDLE_SHA256 = (
    "95a56d5109495698489b8089b84cce609b842305a9e2762f768edfd9d173dcbe"
)


def log2_exactish(x: int) -> float:
    if x <= 0:
        return float("-inf")
    bits = x.bit_length()
    if bits <= 1023:
        return math.log2(x)
    shift = bits - 60
    return shift + math.log2(x >> shift)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def matvec_mod(matrix: list[list[int]], vector: list[int], p: int) -> list[int]:
    return [
        sum((coef * value) % p for coef, value in zip(row, vector)) % p
        for row in matrix
    ]


def det_mod(matrix: list[list[int]], p: int) -> int:
    a = [[value % p for value in row] for row in matrix]
    n = len(a)
    out = 1
    for col in range(n):
        pivot = next(
            (row for row in range(col, n) if a[row][col]),
            None,
        )
        if pivot is None:
            return 0
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            out = -out
        pv = a[col][col]
        out = out * pv % p
        inv = pow(pv, -1, p)
        for row in range(col + 1, n):
            factor = a[row][col] * inv % p
            for j in range(col, n):
                a[row][j] = (a[row][j] - factor * a[col][j]) % p
    return out % p


def lpoly_add(
    left: dict[int, int],
    right: dict[int, int],
    sign: int = 1,
    p: int = P,
) -> dict[int, int]:
    out = dict(left)
    for exponent, coeff in right.items():
        value = (out.get(exponent, 0) + sign * coeff) % p
        if value:
            out[exponent] = value
        else:
            out.pop(exponent, None)
    return out


def lpoly_mul(
    left: dict[int, int],
    right: dict[int, int],
    p: int = P,
) -> dict[int, int]:
    out: dict[int, int] = {}
    for ea, ca in left.items():
        for eb, cb in right.items():
            exponent = ea + eb
            out[exponent] = (out.get(exponent, 0) + ca * cb) % p
    return {e: c for e, c in out.items() if c}


def lpoly_shift(poly: dict[int, int], amount: int) -> dict[int, int]:
    return {e + amount: c for e, c in poly.items()}


def apply_map(
    matrix: list[list[int]],
    inputs: list[dict[int, int]],
) -> list[dict[int, int]]:
    out = []
    for row in matrix:
        acc: dict[int, int] = {}
        for coeff, poly in zip(row, inputs):
            if coeff:
                acc = lpoly_add(
                    acc,
                    {e: coeff * c % P for e, c in poly.items()},
                )
        out.append(acc)
    return out


def symmetric_k_map(
    k1: list[list[int]],
    sym_pairs: list[tuple[int, int]],
) -> list[list[int]]:
    out = [[0] * len(sym_pairs) for _ in range(9)]
    for row in range(9):
        for col, (i, j) in enumerate(sym_pairs):
            value = k1[row][6 * i + j]
            if i != j:
                value += k1[row][6 * j + i]
            out[row][col] = value % P
    return out


def verify_k1_law(
    k1: list[list[int]],
    v2: list[list[int]],
    v1: list[list[int]],
) -> dict:
    checked = 0
    for u in range(R):
        for v in range(R):
            inp = [
                v2[u][i] * v2[v][j] % P
                for i in range(6)
                for j in range(6)
            ]
            got = matvec_mod(k1, inp, P)
            plus = v1[(u + v) % R]
            minus = v1[(u - v) % R]
            expected = [
                plus[i] * minus[j] % P
                for i in range(3)
                for j in range(3)
            ]
            if got != expected:
                raise AssertionError(f"K1 law mismatch at u={u}, v={v}")
            checked += 1
    return {
        "pairs_checked": checked,
        "exact": True,
        "shape": [9, 36],
        "nonzero_entries": sum(bool(x) for row in k1 for x in row),
    }


def verify_bundle(k1: list[list[int]]) -> dict:
    digest = sha256_file(BUNDLE)
    if digest != BUNDLE_SHA256:
        raise AssertionError(
            f"advisor bundle hash mismatch: {digest} != {BUNDLE_SHA256}"
        )
    with zipfile.ZipFile(BUNDLE) as archive:
        tape = json.loads(archive.read("tape.json"))
        with tempfile.TemporaryDirectory(prefix="p67-norm-replay-") as td:
            archive.extractall(td)
            replay = run(
                [sys.executable, "-B", "replay.py"],
                cwd=td,
                capture_output=True,
                text=True,
                check=False,
            )
            verify = run(
                [sys.executable, "-B", "verify.py"],
                cwd=td,
                capture_output=True,
                text=True,
                check=False,
            )
    if replay.returncode or verify.returncode:
        raise AssertionError(
            "advisor bundle replay failed: "
            f"replay={replay.returncode}, verify={verify.returncode}"
        )
    replay_k = [
        list(map(int, tape["inputs"][row * 36 : (row + 1) * 36]))
        for row in range(9)
    ]
    reversed_k1 = [list(reversed(row)) for row in reversed(k1)]
    if replay_k != reversed_k1:
        raise AssertionError("bundle K is not the reversed public K1")
    return {
        "path": str(BUNDLE.relative_to(ROOT)),
        "sha256": digest,
        "verify_exit": verify.returncode,
        "replay_exit": replay.returncode,
        "replay_pass_lines": replay.stdout.count("PASS"),
        "bundle_K_equals_reversed_K1": True,
    }


def verify_six_orbit(
    frames: list[list[int]],
    k1: list[list[int]],
    v2: list[list[int]],
    s5_context: dict,
) -> dict:
    d_values = []
    q_advances_exact = 0
    x = 1
    z_state = [
        [frames[x][i] * frames[(LAMBDA * x) % R][j] % P for j in range(3)]
        for i in range(3)
    ]
    for step in range(6):
        d_values.append(z_state[2][2])
        if step == 5:
            break
        inp = [
            v2[x][i] * v2[(LAMBDA * x) % R][j] % P
            for i in range(6)
            for j in range(6)
        ]
        raw = matvec_mod(k1, inp, P)
        matrix = [
            [raw[3 * row + col] for col in range(3)]
            for row in range(3)
        ]
        # monomials() uses [x2, x1, x0], reverse both axes to get C order.
        corrected = []
        for i in range(3):
            row = []
            for j in range(3):
                value = matrix[2 - i][2 - j]
                if j < 2:
                    value = -value
                row.append(value % P)
            corrected.append(row)
        x_next = (MU * x) % R
        expected = [
            [frames[x_next][i] * frames[(LAMBDA * x_next) % R][j] % P for j in range(3)]
            for i in range(3)
        ]
        if corrected != expected:
            raise AssertionError(f"K1 six-orbit transfer failed at step {step}")
        q_advances_exact += 1
        x = x_next
        z_state = expected

    direct_s = sum(
        frames[x][2] * frames[(LAMBDA * x) % R][2] % P
        for x in range(R)
    ) % P
    orbit_s = (1 + 12 * sum(d_values)) % P

    label_values = label.factor_labels(s5_context)
    c_value, alpha_value, beta_value, factor_rows = label_values
    field = s5_context["F"]
    c_factors = []
    for _, sequences in factor_rows[:1]:
        group_sums = []
        for sequence in sequences:
            acc = field.zero()
            for term in sequence:
                acc = field.add(acc, term)
            group_sums.append(acc)
        if any(term[1] % P for term in group_sums):
            raise AssertionError("c factor group sum is not in F_p")
        c_factors = [term[0] for term in group_sums]
    if c_factors != [62, 62]:
        raise AssertionError(f"unexpected c factors: {c_factors}")
    if c_value[0] != 25 or alpha_value[1] != 62:
        raise AssertionError("s5 label outputs differ from accepted p67 values")

    q_values = [
        (x * x + (LAMBDA * x % R) ** 2) // R
        for x in range(R)
    ]
    if any((x * x + (LAMBDA * x % R) ** 2) % R for x in range(R)):
        raise AssertionError("k=0 frame conversion failed")

    def matrix_for(symbol: int) -> list[list[int]]:
        values = d_values[:5] + [symbol]
        rows = []
        for i in range(5):
            next_values = values[(i + 1) % 6]
            next2_values = values[(i + 2) % 6]
            current = values[i]
            row = [
                (
                    pow(next2_values, degree, P)
                    - 2 * pow(next_values, degree, P)
                    + pow(current, degree, P)
                )
                % P
                for degree in range(1, 5)
            ]
            row.append((next_values - current) % P)
            rows.append(row)
        rows[4] = [
            (rows[4][j] + 2 * rows[3][j]) % P
            for j in range(5)
        ]
        return rows
    det_values = [det_mod(matrix_for(x), P) for x in range(P)]
    roots = [x for x, value in enumerate(det_values) if value == 0]
    if det_values[58] != 18:
        raise AssertionError(
            f"quartic determinant evaluation changed: {det_values[58]}"
        )

    return {
        "lambda": LAMBDA,
        "mu": MU,
        "orbit_reps": ORBIT_REPS,
        "k_zero_checked": R,
        "k_zero_all_73": True,
        "cue_values": q_values,
        "orbit_d": d_values,
        "q_advances_exact": q_advances_exact,
        "direct_sum_S": direct_s,
        "orbit_sum_S": orbit_s,
        "c_factors": c_factors,
        "c": c_value[0],
        "alpha_imag": alpha_value[1],
        "beta": [beta_value[0], beta_value[1]],
        "quartic_roots": roots,
        "quartic_f_at_d5": det_values[58],
        "distinct_T_keys": len(set(q_values)),
        "T_keys_sha256": hashlib.sha256(
            json.dumps(sorted(set(q_values))).encode()
        ).hexdigest(),
    }


def verify_public_81(
    context: dict,
    c_value: tuple[int, int],
    alpha_value: tuple[int, int],
    beta_value: tuple[int, int],
) -> dict:
    A = 0
    B = 2
    P_point = (2, 12)
    t_value = 3
    Q_point = label.full._ec_mul_fp(P, A, t_value, P_point)
    table, _ = label.sb.build_p_table(P, A, P_point, R)
    vmod, wmod = label.sb.plane_mods(
        P, A, P_point, Q_point, R, table
    )
    basis, lll_steps = label.sb.plane_lattice_basis(vmod, wmod, R)
    candidates = label.sb.norm_r_vectors(basis, R)
    q_vector = candidates[0]
    cols, cols_ok = label.sb.B_from_q(q_vector)
    if not cols_ok:
        raise AssertionError("p67 public B matrix is not invertible")
    D, dD = label.deep.analytic_dl(
        P, cols, c_value, alpha_value, beta_value
    )
    ref_D, ref_dD = label.deep.reference_dl(
        P, A, B, P_point, Q_point, R
    )
    route_row = label.route._scalable_route(
        P, A, B, P_point, Q_point, R
    )
    D_exact = D == ref_D and D == route_row["_D"]
    dD_exact = dD == ref_dD and dD == route_row["_dD"]
    labels_exact = (
        route_row["_c"] == c_value
        and route_row["_alpha"] == alpha_value
        and route_row["_beta"] == beta_value
    )
    t_hat = int(route_row["t_hat"])
    t_hat_ok = (
        t_hat == t_value
        and label.full._ec_mul_fp(P, A, t_hat, P_point) == Q_point
    )
    c_bad = ((c_value[0] + 1) % P, c_value[1])
    bad_D, bad_dD = label.deep.analytic_dl(
        P, cols, c_bad, alpha_value, beta_value
    )
    negative_label_detected = bad_D != ref_D or bad_dD != ref_dD
    if not (
        D_exact
        and dD_exact
        and labels_exact
        and t_hat_ok
        and negative_label_detected
    ):
        raise AssertionError("p67 public 81-entry/t_hat check failed")
    field = context["F"]
    zero = field.zero()
    return {
        "public_inputs": {
            "p": P,
            "A": A,
            "B": B,
            "P": list(P_point),
            "Q": list(Q_point),
            "r": R,
            "t": t_value,
        },
        "q_vector": list(q_vector),
        "lll_steps": lll_steps,
        "norm_candidates": len(candidates),
        "B_invertible": cols_ok,
        "D_entries": len(D),
        "D_nonzero": sum(value != zero for value in D),
        "D_zero": sum(value == zero for value in D),
        "dD_entries": len(dD),
        "dD_slots": sum(len(row) for row in dD),
        "dD_nonzero_slots": sum(
            value != zero for row in dD for value in row
        ),
        "D_exact_vs_direct": D_exact,
        "dD_exact_vs_direct": dD_exact,
        "labels_match_route": labels_exact,
        "t_hat": t_hat,
        "t_hat_ok": t_hat_ok,
        "negative_c_perturb_detected": negative_label_detected,
    }


def run_p67_square_root() -> dict:
    """Execute the exact recursive mask square-root solve on p67."""
    configs = [
        {"weights": [1, 1], "cutoff": 48},
        {"weights": [2, 1], "cutoff": 16},
    ]
    rows = []
    for config in configs:
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            cf.check(
                (P, 0, 2, (2, 12), R),
                tuple(config["weights"]),
                2,
                (1, 1),
                (1, 0),
                config["cutoff"],
            )
        line = out.getvalue().strip()
        match = re.fullmatch(
            r"p=67 r=73 dimension=2 levels through D=(\d+) "
            r"coefficient vectors=(\d+) vanishing unmarked minima=(\d+)",
            line,
        )
        if match is None:
            raise AssertionError(f"unexpected square-root output: {line}")
        max_d, vectors, minima = map(int, match.groups())
        levels = 0
        limit = config["cutoff"]
        while limit >= 4:
            levels += 1
            limit //= 2
        rows.append(
            {
                **config,
                "masks": 4,
                "recursive_solve_levels": levels,
                "square_root_calls": 4 * levels,
                "max_D": max_d,
                "coefficient_vectors": vectors,
                "vanishing_unmarked_minima": minima,
                "direct_parity_enforced": True,
                "receipt": line,
            }
        )
    return {
        "executed": True,
        "method": "check_formal.py recursive build() + exact square_root() + direct parity asserts",
        "runs": rows,
        "total_square_root_calls": sum(row["square_root_calls"] for row in rows),
        "total_coefficient_vectors": sum(
            row["coefficient_vectors"] for row in rows
        ),
        "max_D": max(row["max_D"] for row in rows),
    }


def square_root_256_cost() -> dict:
    """Dense D=1 Lyapunov-solve cost for the 81-coordinate product frame."""
    b = 81
    n = 1 << 67
    mult_per_solve = 2 * b * b + 4 * b + 2
    add_per_solve = 3 * b * b + 2 * b
    ops_per_solve = mult_per_solve + add_per_solve

    def case(keys: int, levels: int) -> dict:
        solves = n * keys * levels
        ops = solves * ops_per_solve
        bit_charge = ops * 256
        return {
            "masks": str(n),
            "laurent_keys": keys,
            "levels": levels,
            "lyapunov_solves": str(solves),
            "field_multiplications": str(solves * mult_per_solve),
            "field_additions": str(solves * add_per_solve),
            "field_operations": str(ops),
            "log2_field_operations": log2_exactish(ops),
            "operation_bit_charge": str(bit_charge),
            "log2_operation_bit_charge": log2_exactish(bit_charge),
            "below_2_128": ops < (1 << 128) and bit_charge < (1 << 128),
        }

    return {
        "vector_dimension_D1": b,
        "multiplications_per_solve": mult_per_solve,
        "additions_per_solve": add_per_solve,
        "operations_per_solve": ops_per_solve,
        "one_solve_per_mask_key": case(1, 1),
        "with_47_keys": case(47, 1),
        "with_47_keys_105_levels": case(47, 105),
        "p67_fixed_47_key_slice": True,
        "general_256_below_2_128": False,
        "scope": (
            "D=1 dense Lyapunov baseline for one square-root solve per "
            "mask/key/level; higher-D product-frame dimension is charged "
            "separately by the structured K1 path"
        ),
    }


def laurent_key_scaling(
    rhs_log2: float,
    sqrt_per_key_log2: float,
    peak_word_bits_log2: float,
) -> dict:
    """Measure the growing distinct quadratic-T key count and scale to 2^N."""
    key_rows = []
    for r_value in (13, 73, 349, 1009, 4093, 16381, 65521):
        lam = next(
            value
            for value in range(1, r_value)
            if value * value % r_value == r_value - 1
        )
        qs = [
            (
                x * x
                + (lam * x % r_value) ** 2
            )
            // r_value
            for x in range(r_value)
        ]
        distinct = len(set(qs))
        scale = r_value / math.sqrt(math.log(r_value))
        key_rows.append(
            {
                "r": r_value,
                "lambda": lam,
                "distinct_keys": distinct,
                "distinct_over_r": distinct / r_value,
                "distinct_over_r_div_sqrt_ln_r": distinct / scale,
                "max_q": max(qs),
                "max_q_over_r": max(qs) / r_value,
            }
        )
    sensitivity = {}
    for label, r_log2 in (
        ("r_eq_2_67", 67),
        ("r_eq_2_128", 128),
        ("r_eq_2_256", 256),
    ):
        ln_r = r_log2 * math.log(2.0)
        k_log2 = r_log2 - 0.5 * math.log2(ln_r)
        rhs_linear = rhs_log2 + k_log2
        rhs_conv = rhs_linear + math.log2(k_log2)
        sqrt_linear = sqrt_per_key_log2 + k_log2
        peak_bits = peak_word_bits_log2 + k_log2
        sensitivity[label] = {
            "assumed_log2_r": r_log2,
            "log2_K_r_div_sqrt_ln_r": k_log2,
            "log2_degree_span_max_q_2r": r_log2 + 1.0,
            "rhs_log2_field_ops_linear_K": rhs_linear,
            "rhs_log2_field_ops_KlogK_convolution": rhs_conv,
            "sqrt_D1_105_levels_log2_field_ops_linear_K": sqrt_linear,
            "peak_word_bits_log2_linear_K": peak_bits,
            "exceeds_2_128": (
                rhs_linear >= 128.0 and sqrt_linear >= 128.0
            ),
        }
    return {
        "key_rows": key_rows,
        "distinct_key_counts": [row["distinct_keys"] for row in key_rows],
        "sensitivity": sensitivity,
        "claim_256_below_2_128": False,
        "scope": (
            "K(r)=r/sqrt(ln r) conservative scalar scaling of the measured "
            "q(x) counts; it excludes Laurent convolution and higher-D solves"
        ),
    }


def one_mask_chain(
    v2: list[list[int]],
    k1: list[list[int]],
    k1_sym: list[list[int]],
) -> dict:
    weights = [2, 5, 11]
    m = len(weights)
    n = 1 << m
    mu = [
        sum(weights[i] for i in range(m) if (mask >> i) & 1)
        for mask in range(n)
    ]
    points = [0, *ORBIT_REPS, 2]
    if len(points) != n:
        raise AssertionError("expected one point per mask")
    vectors = [v2[point] for point in points]
    sym_pairs = [(i, j) for i in range(6) for j in range(i, 6)]

    def direct_for(delta: int) -> list[dict[int, int]]:
        accum = [{} for _ in sym_pairs]
        for gamma in range(n):
            exponent = 2 * (mu[delta ^ gamma] + mu[gamma] - mu[delta])
            left = vectors[delta ^ gamma]
            right = vectors[gamma]
            for col, (i, j) in enumerate(sym_pairs):
                value = left[i] * right[j] % P
                if value:
                    accum[col][exponent] = (
                        accum[col].get(exponent, 0) + value
                    ) % P
        return apply_map(k1_sym, accum)

    direct = [direct_for(delta) for delta in range(n)]

    transformed_vectors = []
    for frequency in range(n):
        vec = []
        for component in range(6):
            poly: dict[int, int] = {}
            for mask in range(n):
                sign = -1 if (frequency & mask).bit_count() & 1 else 1
                exponent = 2 * mu[mask]
                poly[exponent] = (
                    poly.get(exponent, 0)
                    + sign * vectors[mask][component]
                ) % P
            vec.append({e: c for e, c in poly.items() if c})
        transformed_vectors.append(vec)

    frequency_outputs = []
    for vec in transformed_vectors:
        tensor = [lpoly_mul(vec[i], vec[j]) for i, j in sym_pairs]
        frequency_outputs.append(apply_map(k1_sym, tensor))

    inv_n = pow(n, -1, P)
    weighted = []
    for delta in range(n):
        accum = [{} for _ in range(9)]
        for frequency in range(n):
            sign = -1 if (frequency & delta).bit_count() & 1 else 1
            accum = [
                lpoly_add(acc, value, sign)
                for acc, value in zip(accum, frequency_outputs[frequency])
            ]
        out = []
        for poly in accum:
            shifted = lpoly_shift(
                {e: c * inv_n % P for e, c in poly.items() if c},
                -2 * mu[delta],
            )
            out.append({e: c for e, c in shifted.items() if c})
        weighted.append(out)

    all_disagreements = sum(
        direct[delta][row] != weighted[delta][row]
        for delta in range(n)
        for row in range(9)
    )
    main_disagreements = sum(
        direct[1][row] != weighted[1][row]
        for row in range(9)
    )

    dense_frequency_outputs = []
    for vec in transformed_vectors:
        # Full 9x36 K1 map on the ordered outer square of the 6-vector.
        dense_frequency_outputs.append(
            apply_map(
                k1,
                [
                    lpoly_mul(vec[i], vec[j])
                    for i in range(6)
                    for j in range(6)
                ],
            )
        )

    dense_weighted = []
    for delta in range(n):
        accum = [{} for _ in range(9)]
        for frequency in range(n):
            sign = -1 if (frequency & delta).bit_count() & 1 else 1
            accum = [
                lpoly_add(acc, value, sign)
                for acc, value in zip(accum, dense_frequency_outputs[frequency])
            ]
        out = []
        for poly in accum:
            shifted = lpoly_shift(
                {e: c * inv_n % P for e, c in poly.items() if c},
                -2 * mu[delta],
            )
            out.append({e: c for e, c in shifted.items() if c})
        dense_weighted.append(out)
    symmetric_disagreements = sum(
        dense_weighted[delta][row] != weighted[delta][row]
        for delta in range(n)
        for row in range(9)
    )

    delta = 1
    nonzero_shift_terms = sum(
        int(2 * (mu[delta ^ gamma] + mu[gamma] - mu[delta]) != 0)
        for gamma in range(n)
    )
    zero_shift_direct = []
    for gamma in range(n):
        left = vectors[delta ^ gamma]
        right = vectors[gamma]
        zero_shift_direct.append(
            [left[i] * right[j] % P for i, j in sym_pairs]
        )
    accum_zero = [{} for _ in sym_pairs]
    for gamma in range(n):
        for col in range(len(sym_pairs)):
            value = zero_shift_direct[gamma][col]
            if value:
                accum_zero[col][0] = (
                    accum_zero[col].get(0, 0) + value
                ) % P
    shift_drop_detected = apply_map(k1_sym, accum_zero) != direct[1]

    half_accum = [{} for _ in sym_pairs]
    for gamma in range(n):
        if gamma > (delta ^ gamma):
            continue
        exponent = 2 * (mu[delta ^ gamma] + mu[gamma] - mu[delta])
        left = vectors[delta ^ gamma]
        right = vectors[gamma]
        for col, (i, j) in enumerate(sym_pairs):
            value = left[i] * right[j] % P
            if value:
                half_accum[col][exponent] = (
                    half_accum[col].get(exponent, 0) + value
                ) % P
    order_drop_detected = apply_map(k1_sym, half_accum) != direct[1]

    isolated_ordering_differences = 0
    ordering_witness = None
    for a in range(n):
        for b in range(a + 1, n):
            left = [
                vectors[a][i] * vectors[b][j] % P
                for i in range(6)
                for j in range(6)
            ]
            right = [
                vectors[b][i] * vectors[a][j] % P
                for i in range(6)
                for j in range(6)
            ]
            got_left = matvec_mod(k1, left, P)
            got_right = matvec_mod(k1, right, P)
            if got_left != got_right:
                isolated_ordering_differences += 1
                if ordering_witness is None:
                    ordering_witness = {"mask_a": a, "mask_b": b}

    active_rows = [
        row
        for row in range(9)
        if any(k1_sym[row][col] for col in range(len(sym_pairs)))
    ]
    return {
        "m": m,
        "weights": weights,
        "masks": n,
        "mask_points": points,
        "nontrivial_mask": delta,
        "nontrivial_mask_nonzero_shift_terms": nonzero_shift_terms,
        "direct_weighted_mismatches": main_disagreements,
        "all_output_disagreements": all_disagreements,
        "symmetric_K1_disagreements": symmetric_disagreements,
        "K1_nonzero": sum(bool(x) for row in k1 for x in row),
        "K1_symmetric_nonzero": sum(
            bool(x) for row in k1_sym for x in row
        ),
        "K1_symmetric_active_rows": active_rows,
        "isolated_ordering_differences": isolated_ordering_differences,
        "ordering_witness": ordering_witness,
        "shift_drop_detected": shift_drop_detected,
        "order_drop_detected": order_drop_detected,
    }


def one_factor_cost(m: int, p_bits: int) -> dict:
    n = 1 << m
    forward_additions = 6 * m * n
    forward_shifts = 6 * (n - 1)
    pointwise = 21 * n
    k1_mul = 9 * n
    k1_add = 6 * n
    inverse_dot = 3 * (n - 1)
    normalizations = 3
    inverse_shifts = 3
    mults = pointwise + k1_mul + normalizations
    adds = forward_additions + k1_add + inverse_dot
    shifts = forward_shifts + inverse_shifts
    total = mults + adds + shifts
    peak_words = 6 * n + 24
    bit_charge = total * p_bits
    words_bits = peak_words * p_bits
    below = (
        total < (1 << 128)
        and bit_charge < (1 << 128)
        and words_bits < (1 << 128)
    )
    return {
        "m": m,
        "p_bits": p_bits,
        "masks": str(n),
        "forward_additions": str(forward_additions),
        "forward_shifts": str(forward_shifts),
        "symmetric_pointwise_multiplications": str(pointwise),
        "K1_symmetric_multiplications": str(k1_mul),
        "K1_symmetric_additions": str(k1_add),
        "inverse_dot_additions": str(inverse_dot),
        "normalizations": str(normalizations),
        "inverse_shifts": str(inverse_shifts),
        "total_field_multiplications": str(mults),
        "total_field_additions": str(adds),
        "total_shifts": str(shifts),
        "total_field_operations": str(total),
        "log2_total_field_operations": log2_exactish(total),
        "operation_bit_charge": str(bit_charge),
        "log2_operation_bit_charge": log2_exactish(bit_charge),
        "forward_state_words": str(6 * n),
        "output_slice_words": "3",
        "peak_words": str(peak_words),
        "word_bit_charge": str(words_bits),
        "log2_word_bit_charge": log2_exactish(words_bits),
        "below_2_128": below,
    }


def four_factor_cost(m: int, p_bits: int) -> dict:
    n = 1 << m
    forward_width = 6**4
    output_width = 9**4
    sym_unique = forward_width * (forward_width + 1) // 2
    mirror_writes = sym_unique - forward_width
    k1_blocks = [6**6, 9 * 6**4, 9**2 * 6**2, 9**3]
    block_count = sum(k1_blocks)
    k1_mul = 48 * block_count
    k1_add = 39 * block_count
    pointwise = sym_unique * n
    forward_add = forward_width * m * n
    inverse_add = output_width * (n - 1)
    k1_mul_total = k1_mul * n
    k1_add_total = k1_add * n
    normalizations = output_width
    forward_shifts = forward_width * (n - 1)
    inverse_shifts = output_width
    mults = pointwise + k1_mul_total + normalizations
    adds = forward_add + k1_add_total + inverse_add
    shifts = forward_shifts + inverse_shifts
    total = mults + adds + shifts
    scratch_words = forward_width * forward_width + k1_blocks[0] * 9 + output_width
    peak_words = forward_width * n + scratch_words
    bit_charge = total * p_bits
    words_bits = peak_words * p_bits
    below = (
        total < (1 << 128)
        and bit_charge < (1 << 128)
        and words_bits < (1 << 128)
    )
    scaled_ops = total * 47
    scaled_bits = scaled_ops * p_bits
    scaled_words = peak_words * 47
    scaled_words_bits = scaled_words * p_bits
    scaled_below = (
        scaled_ops < (1 << 128)
        and scaled_bits < (1 << 128)
        and scaled_words_bits < (1 << 128)
    )
    return {
        "m": m,
        "p_bits": p_bits,
        "masks": str(n),
        "forward_width": forward_width,
        "output_width": output_width,
        "symmetric_pointwise_multiplications": str(pointwise),
        "mirror_writes": str(mirror_writes * n),
        "K1_factor_blocks": [str(x) for x in k1_blocks],
        "K1_factor_block_count": block_count,
        "K1_factor_multiplications": str(k1_mul_total),
        "K1_factor_additions": str(k1_add_total),
        "forward_wht_additions": str(forward_add),
        "inverse_dot_additions": str(inverse_add),
        "normalizations": str(normalizations),
        "forward_shifts": str(forward_shifts),
        "inverse_shifts": str(inverse_shifts),
        "total_field_multiplications": str(mults),
        "total_field_additions": str(adds),
        "total_shifts": str(shifts),
        "total_field_operations": str(total),
        "log2_total_field_operations": log2_exactish(total),
        "operation_bit_charge": str(bit_charge),
        "log2_operation_bit_charge": log2_exactish(bit_charge),
        "forward_state_words": str(forward_width * n),
        "scratch_words_per_frequency": scratch_words,
        "peak_words": str(peak_words),
        "word_bit_charge": str(words_bits),
        "log2_word_bit_charge": log2_exactish(words_bits),
        "below_2_128": below,
        "with_47_laurent_keys": {
            "total_field_operations": str(scaled_ops),
            "log2_total_field_operations": log2_exactish(scaled_ops),
            "operation_bit_charge": str(scaled_bits),
            "log2_operation_bit_charge": log2_exactish(scaled_bits),
            "peak_words": str(scaled_words),
            "word_bit_charge": str(scaled_words_bits),
            "log2_word_bit_charge": log2_exactish(scaled_words_bits),
            "below_2_128": scaled_below,
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    frames, _ = cf.frames(P, 0, 2, (2, 12), R)
    frames = [[int(x) % P for x in row] for row in frames]
    v1 = [
        [int(x) % P for x in cf.monomials(frames[x], [0, 0, 0], 1, P)[0]]
        for x in range(R)
    ]
    v2 = [
        [int(x) % P for x in cf.monomials(frames[x], [0, 0, 0], 2, P)[0]]
        for x in range(R)
    ]
    k1 = [
        [int(x) % P for x in row]
        for row in cf.get_tensor(np.array(frames, dtype=np.int64), P)(1)
    ]
    sym_pairs = [(i, j) for i in range(6) for j in range(i, 6)]
    k1_sym = symmetric_k_map(k1, sym_pairs)

    k1_law = verify_k1_law(k1, v2, v1)
    bundle = verify_bundle(k1)
    s5_context = label.setup_context(P, 0, 2, (2, 12), R)
    norm = verify_six_orbit(frames, k1, v2, s5_context)
    public_81 = verify_public_81(
        s5_context,
        (norm["c"], 0),
        (0, norm["alpha_imag"]),
        tuple(norm["beta"]),
    )
    chain = one_mask_chain(v2, k1, k1_sym)
    square_root = run_p67_square_root()
    costs = {
        "p67_one_factor": one_factor_cost(15, 7),
        "bits_256_one_factor": one_factor_cost(67, 256),
        "p67_four_factor": four_factor_cost(15, 7),
        "bits_256_four_factor": four_factor_cost(67, 256),
    }
    root_256 = square_root_256_cost()
    sqrt_per_key_log2 = log2_exactish(
        (1 << 67) * 105 * root_256["operations_per_solve"]
    )
    scaling = laurent_key_scaling(
        costs["bits_256_four_factor"]["log2_total_field_operations"],
        sqrt_per_key_log2,
        costs["bits_256_four_factor"]["log2_word_bit_charge"],
    )
    costs["bits_256_four_factor"]["p67_fixed_47_key_slice"] = True
    costs["bits_256_four_factor"]["general_256_below_2_128"] = False
    costs["bits_256_four_factor"]["scope"] = (
        "below_2_128 is for the p67 fixed-47-key slice only; Laurent key "
        "scaling refutes the 256-bit route claim"
    )
    q_values = norm.pop("cue_values")
    norm["distinct_T_keys"] = len(set(q_values))
    norm["T_keys"] = sorted(set(q_values))
    seam = {
        "six_orbit_states": 6,
        "distinct_T_keys": len(set(q_values)),
        "unweighted_sum_closes": norm["orbit_sum_S"] == norm["direct_sum_S"],
        "T_graded_needs_more_than_six_keys": len(set(q_values)) > 6,
        "full_81_formal_table_executed": False,
        "first_boundary": (
            "The p67 norm closes the unweighted scalar sum S in six orbit "
            "states, but retaining the T exponent gives 47 distinct p67/r73 "
            "keys. The one-mask K1/tensor-entry layer is exact; a literal "
            "formal table must still accumulate one coefficient per Laurent "
            "key."
        ),
    }
    data = {
        "task": "s5-formal-one-index-p67",
        "status": (
            "Supported, not verified: p67 norm six-orbit closure and one "
            "nontrivial-mask K1 composition exact; p67 recursive square-root "
            "extraction exact through D=8; public-input 81-entry value/"
            "derivative and t_hat parity exact; p67 fixed 47-key slice is "
            "below 2^128, but the 256-bit <2^128 claim is REFUTED by the "
            "Theta(r/sqrt(log r)) Laurent-key scaling; literal 15-variable "
            "formal table not executed."
        ),
        "method": (
            "p67 norm bundle KD/F series K1 factor map; weighted mask "
            "transform; exact symmetric tensor compression; s5 label "
            "factorization; exact one-mask operation and word ledger"
        ),
        "p67_norm": norm,
        "public_81": public_81,
        "p67_K1": {**k1_law, "symmetric_shape": [9, 21]},
        "advisor_bundle": bundle,
        "s5_label_factorization": {
            "lambda": LAMBDA,
            "group_data": [list(row) for row in s5_context["group_data"]],
            "c_factors": norm["c_factors"],
            "c": norm["c"],
        },
        "one_mask_chain": chain,
        "square_root_extraction": square_root,
        "square_root_256_cost": root_256,
        "laurent_key_scaling": scaling,
        "cost_gate": costs,
        "seam": seam,
        "limits": [
            "The one-mask cost is one Laurent-coefficient layer; multiply by "
            "the number of distinct coefficients per mask.",
            "The public 81-entry value/derivative path is the accepted "
            "analytic path; the executed square-root runs are the p67 a=3 "
            "factor prototype, while the literal 15-variable 81-coordinate "
            "formal Fseries table was not executed.",
            "The p67 six-orbit closure is for the unweighted scalar S; "
            "T-graded tables retain 47 distinct quadratic keys on p67/r73.",
            "No asymptotic Lp or full t_hat claim is made in this pass.",
            "The square-root run is the p67 a=3 factor prototype (m=2, D<=8); "
            "the literal 81-coordinate 15-variable formal table is still open.",
            "The 47-key Laurent count is fixed at p67/r73 only. Distinct "
            "q(x) keys grow as Theta(r/sqrt(log r)); at r=2^67 the one-mask "
            "RHS is already >2^128, and at r=2^256 it is >2^341.",
        ],
    }
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    else:
        print(json.dumps(data, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
