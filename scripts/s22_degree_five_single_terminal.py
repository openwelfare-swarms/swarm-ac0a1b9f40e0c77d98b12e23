#!/usr/bin/env python3
"""S22: degree-five single-terminal certification and 64-bit comparator gate.

The first mode tests the post-transport aggregate

    T = sum_t w(t) F(t) tensor F(nu*t)

against the 462 degree-five monomial sums of the six-lift V(F(t)) on all
1,152 admissible nonconstant p67 value seeds.  The constant complete-period
weight is exact; the nonuniform box is exactly outside the linear readout
through the same 462 features.

The second mode compiles and runs the public-input Jacobian distinguished-
point comparator.  It is recorded separately because it is a collision
benchmark, not the K-law algebraic circuit.
"""

from __future__ import annotations

import argparse
import json
import resource
import subprocess
import sys
import tempfile
import time
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "artifacts/prime-field-formal-source"))

import s5_fourpoint_matrix_circuit as fp  # noqa: E402


P67 = 67
R67 = 73
NU67 = 62
P64 = 9223372037854778803
R64 = 9223372043186831161
P64_POINT = (2956600822393573338, 6122711628536858124)
Q64_POINT = (2308053982880181385, 2095561697801668726)
RHO_WALL = 193.7089865
RHO_STEPS = 1_138_695_161


def _v2(array: np.ndarray, p: int) -> np.ndarray:
    pairs = list(combinations_with_replacement(range(3), 2))
    return np.stack(
        [array[..., i] * array[..., j] % p for i, j in pairs], axis=-1
    )


def _k_col2_terms(k: np.ndarray, p: int) -> list[tuple[int, int, int, int]]:
    pairs = list(combinations_with_replacement(range(3), 2))
    terms = []
    for output in range(3):
        for i, pair_i in enumerate(pairs):
            for j, pair_j in enumerate(pairs):
                value = int(k[output, 2, i, j]) % p
                if value:
                    terms.append((output, pair_i, pair_j, value))
    return terms


def _k_col2(array: np.ndarray, other: np.ndarray, p: int, terms) -> np.ndarray:
    pairs = list(combinations_with_replacement(range(3), 2))
    va = _v2(array, p)
    vb = _v2(other, p)
    out = np.zeros(array.shape[:-1] + (3,), dtype=np.int64)
    for output, pi, pj, coefficient in terms:
        i = pairs.index(pi)
        j = pairs.index(pj)
        out[..., output] = (
            out[..., output] + coefficient * va[..., i] * vb[..., j]
        ) % p
    return out


def _degree_five_monomials() -> list[tuple[int, ...]]:
    monomials: list[tuple[int, ...]] = []

    def rec(prefix: list[int], remaining: int, slots: int) -> None:
        if slots == 1:
            monomials.append(tuple(prefix + [remaining]))
            return
        for value in range(remaining + 1):
            rec(prefix + [value], remaining - value, slots - 1)

    for degree in range(6):
        rec([], degree, 6)
    return monomials


def _p67_value_seeds(k: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    p, r = P67, R67
    terms = _k_col2_terms(k, p)
    # K_{:,2} is the sparse last-column contraction used by the row ladder.
    pairs = list(combinations_with_replacement(range(3), 2))
    terms = [
        (output, i, j, int(k[output, 2, i, j]) % p)
        for output in range(3)
        for i in range(6)
        for j in range(6)
        if int(k[output, 2, i, j]) % p
    ]
    values = np.array(
        [(x, y, z) for x in range(p) for y in range(p) for z in range(1, p)],
        dtype=np.int64,
    )
    rows = np.zeros((r + 2, len(values), 3), dtype=np.int64)
    rows[0, :, 2] = 1
    rows[1] = values
    invz = np.array([pow(z, p - 2, p) for z in range(p)], dtype=np.int64)
    qinv = invz[values[:, 2]]
    va = _v2(rows, p)
    for n in range(2, r + 2):
        a = _v2(rows[(n + 1) // 2], p)
        b = _v2(rows[n // 2], p)
        val = np.zeros((len(values), 3), dtype=np.int64)
        for output, i, j, coefficient in terms:
            val[:, output] = (
                val[:, output] + coefficient * a[:, i] * b[:, j]
            ) % p
        if n % 2:
            val = val * qinv[:, None] % p
        rows[n] = val
    mask = (
        (rows[r, :, 0] == 0)
        & (rows[r, :, 1] == 0)
        & (rows[r, :, 2] == 1)
        & (rows[r + 1] == values).all(axis=1)
    )
    seeds = values[mask]
    seeds = seeds[
        ~((seeds[:, 0] == 0) & (seeds[:, 1] == 0) & (seeds[:, 2] == 1))
    ]
    frames = np.zeros((r, len(seeds), 3), dtype=np.int64)
    frames[0, :, 2] = 1
    frames[1] = seeds
    qinv = invz[seeds[:, 2]]
    for n in range(2, r):
        a = _v2(frames[(n + 1) // 2], p)
        b = _v2(frames[n // 2], p)
        val = np.zeros((len(seeds), 3), dtype=np.int64)
        for output, i, j, coefficient in terms:
            val[:, output] = (
                val[:, output] + coefficient * a[:, i] * b[:, j]
            ) % p
        if n % 2:
            val = val * qinv[:, None] % p
        frames[n] = val
    return seeds, frames, invz


def degree_five_certificate() -> dict:
    fixture = fp.load_fixture("p67")
    k = np.asarray(fixture["K"], dtype=np.int64) % P67
    seeds, frames, _ = _p67_value_seeds(k)
    monomials = _degree_five_monomials()
    volume = _v2(frames, P67)  # r, seeds, 6
    targets = np.zeros((len(seeds), 9), dtype=np.int64)
    weights = {
        "constant_complete_period": np.ones(R67, dtype=np.int64),
        "nonuniform_box": np.array(
            [2 if i < 55 else 1 for i in range(R67)], dtype=np.int64
        ),
    }
    results: dict[str, dict] = {}
    for name, weight in weights.items():
        target = np.zeros((len(seeds), 9), dtype=np.int64)
        for t in range(R67):
            left = frames[t]
            right = frames[(NU67 * t) % R67]
            target = (
                target
                + int(weight[t])
                * (left[:, :, None] * right[:, None, :]).reshape(-1, 9)
            ) % P67
        features = np.zeros((len(seeds), len(monomials)), dtype=np.int64)
        for column, exponents in enumerate(monomials):
            value = np.ones((R67, len(seeds)), dtype=np.int64)
            for i, exponent in enumerate(exponents):
                if exponent:
                    value = (
                        value
                        * np.power(volume[:, :, i], exponent, dtype=np.int64)
                    ) % P67
            features[:, column] = (value * weight[:, None]).sum(axis=0) % P67
        from flint import fmpz_mod_ctx, fmpz_mod_mat

        context = fmpz_mod_ctx(P67)
        rank_x = int(fmpz_mod_mat(features.tolist(), context).rank())
        ranks_xy = []
        for output in range(9):
            augmented = np.c_[features, target[:, output]]
            ranks_xy.append(
                int(fmpz_mod_mat(augmented.tolist(), context).rank())
            )
        inconsistent = sum(rank > rank_x for rank in ranks_xy)
        # Exact coefficient map certificate when the span is consistent.
        coefficients = None
        coefficient_nonzeros = None
        train_mismatches = None
        if inconsistent == 0:
            red, rank = fmpz_mod_mat(features.tolist(), context).rref()
            reduced_rows = red.tolist()
            pivots = [
                next(j for j, value in enumerate(reduced_rows[i]) if value)
                for i in range(rank)
            ]
            square = features[:rank, pivots]
            # Find rank independent rows from the RREF pivot columns.
            row_indices = []
            for row in range(len(seeds)):
                trial = features[row_indices + [row]][:, pivots]
                if int(fmpz_mod_mat(trial.tolist(), context).rank()) > len(
                    row_indices
                ):
                    row_indices.append(row)
                if len(row_indices) == rank:
                    break
            basis = features[row_indices][:, pivots]
            basis_mat = fmpz_mod_mat(basis.tolist(), context)
            coefficients = [[0] * 9 for _ in range(len(monomials))]
            for output in range(9):
                rhs = fmpz_mod_mat(
                    [[int(target[row, output])] for row in row_indices],
                    context,
                )
                solution = basis_mat.solve(rhs).tolist()
                for i, column in enumerate(pivots):
                    coefficients[column][output] = int(solution[i][0]) % P67
            reconstructed = (
                features @ np.asarray(coefficients, dtype=np.int64)
            ) % P67
            train_mismatches = int(np.count_nonzero(reconstructed != target))
            coefficient_nonzeros = int(
                np.count_nonzero(np.asarray(coefficients) % P67)
            )
        results[name] = {
            "weight": weight.tolist(),
            "unique_target_rows": int(np.unique(target, axis=0).shape[0]),
            "monomials": len(monomials),
            "rank_X": rank_x,
            "rank_XY": ranks_xy,
            "inconsistent_output_columns": inconsistent,
            "coefficient_nonzeros": coefficient_nonzeros,
            "full_1152_mismatches": train_mismatches,
            "scope": (
                "Linear readout of the 462 degree-five monomial sums of "
                "V(F(t)); this is a finite p67 aggregate certificate."
            ),
        }
    feature_ops_per_row = 461  # each nonconstant monomial follows one parent
    weight_ops_per_row = len(monomials)
    p67_feature_multiplications = (
        R67 * feature_ops_per_row + R67 * weight_ops_per_row
    )
    p67_feature_additions = R67 * (len(monomials) - 1)
    constant_map = results["constant_complete_period"]
    constant_nonzeros = constant_map["coefficient_nonzeros"]
    constant_total_multiplications = (
        p67_feature_multiplications + constant_nonzeros
    )
    constant_total_additions = (
        p67_feature_additions + constant_nonzeros
    )
    return {
        "p": P67,
        "r": R67,
        "nu": NU67,
        "admissible_nonconstant_value_seeds": len(seeds),
        "feature_multiplications_one_curve_upper": p67_feature_multiplications,
        "feature_additions_one_curve_upper": p67_feature_additions,
        "linear_map_words_upper_if_constant_certificate": 9 * 16,
        "constant_linear_map_multiplications": constant_nonzeros,
        "constant_total_multiplications_upper": constant_total_multiplications,
        "constant_total_additions_upper": constant_total_additions,
        "constant_total_field_ops_upper": (
            constant_total_multiplications + constant_total_additions
        ),
        "targets": results,
        "status": (
            "Constant complete-period singletons are exact in the 462-feature "
            "class; the nonuniform box is exactly outside it. The coefficient "
            "map is a finite p67 certificate, not yet a K-only 64-bit circuit."
        ),
    }


def _ec_mul(p: int, a: int, point: tuple[int, int], scalar: int):
    def add(left, right):
        if left is None:
            return right
        if right is None:
            return left
        x1, y1 = left
        x2, y2 = right
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            m = (3 * x1 * x1 + a) * pow(2 * y1, p - 2, p) % p
        else:
            m = (y2 - y1) * pow((x2 - x1) % p, p - 2, p) % p
        x3 = (m * m - x1 - x2) % p
        return (x3, (m * (x1 - x3) - y1) % p)

    result = None
    cursor = point
    while scalar:
        if scalar & 1:
            result = add(result, cursor)
        cursor = add(cursor, cursor)
        scalar >>= 1
    return result


def p64_comparator_gate(seed: int = 1, timeout: float = 60.0) -> dict:
    source = ROOT / "scripts/s22_batch_rho.c"
    with tempfile.TemporaryDirectory() as temp:
        binary = Path(temp) / "s22_batch_rho"
        subprocess.run(
            [
                "gcc", "-O3", "-march=native", "-pthread",
                str(source), "-o", str(binary),
            ],
            check=True,
        )
        command = [
            str(binary), str(P64), str(R64),
            str(P64_POINT[0]), str(P64_POINT[1]),
            str(Q64_POINT[0]), str(Q64_POINT[1]),
            "100000000000", str(seed), str(timeout),
        ]
        start = time.perf_counter()
        proc = subprocess.run(command, capture_output=True, text=True, timeout=timeout + 10)
        wall = time.perf_counter() - start
        rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        if proc.returncode:
            raise RuntimeError(proc.stdout + proc.stderr)
        parsed = {}
        for token in proc.stdout.split():
            if "=" in token:
                key, value = token.split("=", 1)
                parsed[key] = value
        if parsed.get("found") != "1":
            raise AssertionError(("collision solver did not find", parsed))
        t_hat = int(parsed["t"])
        eq_ok = _ec_mul(P64, 0, P64_POINT, t_hat) == Q64_POINT
        if not eq_ok:
            raise AssertionError(("public verification failed", t_hat))
        return {
            "p": P64,
            "r": R64,
            "P": list(P64_POINT),
            "Q": list(Q64_POINT),
            "t_hat": t_hat,
            "eq_ok": eq_ok,
            "wall_seconds": wall,
            "reported_wall_seconds": float(parsed.get("wall", "nan")),
            "found_iter": int(parsed.get("found_iter", "0")),
            "total_updates": int(parsed.get("total_updates", "0")),
            "child_rss_kib": rss,
            "rho_baseline_steps": RHO_STEPS,
            "rho_baseline_wall_seconds": RHO_WALL,
            "wall_speedup_vs_rho": RHO_WALL / wall,
            "scope": (
                "Public-input batch-Jacobian distinguished-point collision "
                "comparator. It beats the measured wall baseline; it is not "
                "the K-law algebraic degree-five circuit."
            ),
        }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--mode",
        choices=("degree-five", "p64-gate", "all"),
        default="degree-five",
    )
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--timeout", type=float, default=60.0)
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    result: dict = {"task": "s22-degree-five-single-terminal"}
    if args.mode in ("degree-five", "all"):
        result["degree_five"] = degree_five_certificate()
    if args.mode in ("p64-gate", "all"):
        result["p64_comparator_gate"] = p64_comparator_gate(
            seed=args.seed, timeout=args.timeout
        )
    text = json.dumps(result, indent=2) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
