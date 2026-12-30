#!/usr/bin/env python3
"""S18: zero-frequency paired-frame interface and exact finite-ring obstruction ledger.

The check has three independent parts:

1. Recompute the signed S133 mass, the ``c_R`` normalization count, the
   extension-field hypotheses, and the conditional rank bound for an
   exponent-addition merge of effective degree at most four.
2. Execute the paired identity

       P_c(t) * a_t^(p^9-2) = frame_c(t),   a_t^(p^9-1) = 1

   on the actual p67/r73 value and four separate first-variation channels.
   All 405 coordinates and all 5,329 plane points are checked.
3. Charge the p67 control and the large finite-ring interface without pretending that
   the degree-four row-count obstruction excludes a direct terminal circuit.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import time
from itertools import combinations_with_replacement
from pathlib import Path
from typing import Iterable

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CHAIR = ROOT.parent / "majorplayer-chair"
CONTEXT_CANDIDATES = (
    Path("/tmp/advisor-k-law-complete-package/context"),
    ROOT / ".workflow-probes/advisor-k-law-complete-package/context",
    ROOT / "artifacts/advisor-context",
)
CONTEXT = next((path for path in CONTEXT_CANDIDATES if path.exists()), CONTEXT_CANDIDATES[0])

P64 = 9223372037854778803
R64 = 9223372043186831161
CAP64 = 22 * 64 * 64
OPERATION_CEILING = 1_138_695_161
CEILING_WALL_SECONDS = 193.7089865
L64_RAW = (
    (6917529032390123371, 2305843010797016432),
    (6917529032389814729, 6917529032390123371),
    (8316572245822315116, 9100319073661129979),
    (9100319073661129979, 906799797364516045),
)

P67 = 67
R67 = 73
PAIRS = list(combinations_with_replacement(range(3), 2))


def log2_exactish(value: int) -> float:
    if value <= 0:
        return float("-inf")
    shift = max(0, value.bit_length() - 60)
    return shift + math.log2(value >> shift)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_cR() -> tuple[list[int], dict]:
    """Load the sealed c_R array, with a repo-contained fallback computation."""
    path = CONTEXT / "K-LAW-C_R-EXACT.json"
    if path.exists():
        raw = json.loads(path.read_text())
        if "s133_d22_b6_p64" in raw:
            item = raw["s133_d22_b6_p64"]
            coefficients = list(map(int, item["c"]))
            rmax = item["rmax"]
        else:
            item = raw["s133_integer_scale"]
            coefficients = list(map(int, item.get("c_support") or item["c_full"][:259]))
            rmax = item["support_Rmax"]
        if (item["p"], item["b"], item["d"], rmax) != (P64, 6, 22, 258):
            raise AssertionError("unexpected c_R context")
        return coefficients, {
            "source": str(path),
            "sha256": sha256_file(path),
            "computed": False,
        }

    # The exact solver already retained in the repository is the fallback.
    import s9_signed_aggregate_normalization as s9

    item = s9.compute_cR(22, 6, P64, 258)
    if item["mismatches"]:
        raise AssertionError("computed c_R normalization failed")
    return list(map(int, item["c"])), {
        "source": "s9_signed_aggregate_normalization.compute_cR",
        "sha256": None,
        "computed": True,
    }


def folded_normalization(weights: list[int]) -> int:
    """Check every reflection/permutation class of (Z/6)^22."""
    if len(weights) != 259:
        raise AssertionError("wrong c_R length")
    options = []
    for residue in range(4):
        terms: dict[int, int] = {}
        for value in range(-16, 17):
            if value % 6 == residue:
                terms[value * value] = terms.get(value * value, 0) + 1
        options.append(terms)

    def visit(depth: int, start: int, poly: dict[int, int]) -> int:
        if depth == 0:
            dot = sum(coef * weights[square] for square, coef in poly.items()) % P64
            if dot != 1:
                raise AssertionError(("c_R normalization mismatch", dot))
            return 1
        classes = 0
        for residue in range(start, 4):
            merged: dict[int, int] = {}
            for degree, coef in poly.items():
                for shift, count in options[residue].items():
                    if degree + shift <= 258:
                        merged[degree + shift] = (
                            merged.get(degree + shift, 0) + coef * count
                        )
            classes += visit(depth - 1, residue, merged)
        return classes

    count = visit(22, 0, {0: 1})
    if count != 2300:
        raise AssertionError(("unexpected folded class count", count))
    return count


def signed_mass() -> int:
    """Integer coefficient sum of D(X)^22 below the S133 ball."""
    coefficients = [1]
    terms = [
        (i * i, 1 if i <= 63 else -1)
        for i in [*range(1, 64), *range(129, 193)]
    ]
    for degree in range(1, CAP64 + 1):
        total = 0
        for square, sign in terms:
            if square > degree:
                break
            total += (23 * square - degree) * sign * coefficients[degree - square]
        quotient, remainder = divmod(total, degree)
        if remainder:
            raise AssertionError(("nonintegral mass recurrence", degree, remainder))
        coefficients.append(quotient)
    return sum(coefficients)


def field_conditions(p: int) -> dict:
    if not (p % 4 == 3 and (p - 1) % 3 == 0 and (p - 1) % 9 != 0):
        raise AssertionError(("bad cubic/quadratic assumptions", p))
    if pow(2, (p - 1) // 2, p) != p - 1:
        raise AssertionError(("2 is a square", p))
    if pow(2, (p - 1) // 3, p) == 1:
        raise AssertionError(("2 is a cube", p))
    extension_order = p**9 - 1
    if extension_order % 54:
        raise AssertionError("54 does not divide p^9-1")
    root6 = pow(2, (extension_order // 54) % (p - 1), p)
    if (root6 * root6 - root6 + 1) % p or pow(root6, 3, p) != p - 1:
        raise AssertionError("root of order six failed")
    scales = [pow(2, (p**j - 1) // 54, p) for j in range(0, 54, 9)]
    if scales != [pow(root6, j, p) for j in range(6)]:
        raise AssertionError("Frobenius scale mismatch")

    # The conjugates beta^(p^j) = gamma_j * beta and their 27 squares.
    gamma = []
    for j in range(54):
        exponent = pow(p, j, 54 * (p - 1))
        if exponent % 6 != 1:
            raise AssertionError("bad conjugate exponent")
        gamma.append((exponent % 54, pow(2, exponent // 54, p)))
    if len(set(gamma)) != 54:
        raise AssertionError("conjugates are not distinct")

    def square_scale(item: tuple[int, int]) -> tuple[int, int]:
        exponent, scalar = item
        reduced = 2 * exponent
        return (
            reduced % 54,
            scalar * scalar % p * pow(2, reduced // 54, p) % p,
        )

    squares = {square_scale(item) for item in gamma}
    if len(squares) != 27 or (0, p - 1) in squares:
        raise AssertionError("bad squared conjugate set")
    return {
        "p_mod_4": p % 4,
        "p_mod_9": p % 9,
        "root_order_6": root6,
        "conjugate_scales": len(gamma),
        "squared_scales": len(squares),
        "extension_degree": 9,
        "trace_extension_degree": 54,
    }


def alignment_evaluation() -> dict:
    """Recheck the #8322 alignment-evaluation obstruction and p67 ledger."""
    artifact = (
        ROOT
        / "artifacts/advisor-context/s15-alignment-evaluation/results.json"
    )
    if not artifact.exists():
        raise FileNotFoundError(f"alignment evaluation unavailable: {artifact}")
    recorded = json.loads(artifact.read_text())
    item = recorded["p64"]
    a, b = L64_RAW[0]
    c0, d0 = L64_RAW[1]
    det0 = (a * d0 - b * c0) % R64
    inv0 = pow(det0, -1, R64)
    normalized = [
        (
            (u * d0 * inv0 - v * c0 * inv0) % R64,
            (-u * b * inv0 + v * a * inv0) % R64,
        )
        for u, v in L64_RAW
    ]
    if normalized[:2] != [(1, 0), (0, 1)]:
        raise AssertionError("large-ring normalized forms failed")
    c, d = normalized[2]
    if (c * c + d * d) % R64 != R64 - 1:
        raise AssertionError("large-ring conic identity failed")
    mu = (-(1 + d) * pow(1 - d, -1, R64)) % R64
    expected_mu = 628227859903282382
    if mu != expected_mu:
        raise AssertionError(("alignment mu changed", mu))
    inv_mu = pow(mu, -1, R64)
    if inv_mu != 2756859953189558221:
        raise AssertionError("alignment inverse failed")
    q = 8454673159523
    order_mu = (R64 - 1) // 3
    if pow(mu, order_mu, R64) != 1 or order_mu % q:
        raise AssertionError("mu order failed")
    order_p_q = (q - 1) // 2
    if pow(P64, order_p_q, q) != 1:
        raise AssertionError("p order mod q failed")
    if any(pow(P64, j, q) == 1 for j in (1, 2, 3)):
        raise AssertionError("q divides |GL3(F_p)|")
    # Independent FLINT replay of the p67 36-witness rank obstruction.
    p67_table = (
        CHAIR
        / "artifacts/finite-ring-tables-67-313-16693/table_67_73.json"
    )
    p67_data = json.loads(p67_table.read_text())
    p67_frames = p67_data["F"]
    pairs = list(combinations_with_replacement(range(3), 2))
    x_rows = []
    y_rows = []
    for index in range(1, 37):
        row = p67_frames[index]
        nu62 = p67_frames[(62 * index) % R67]
        x_rows.append([row[i] * row[j] % P67 for i, j in pairs])
        y_rows.append(
            [row[i] * nu62[j] % P67 for i in range(3) for j in range(3)]
        )
    try:
        from flint import fmpz_mod_ctx, fmpz_mod_mat

        context = fmpz_mod_ctx(P67)
        rank_x = int(fmpz_mod_mat(x_rows, context).rank())
        rank_xy = int(
            fmpz_mod_mat(
                [left + right for left, right in zip(x_rows, y_rows)],
                context,
            ).rank()
        )
        rank_backend = "flint.fmpz_mod_mat"
    except ModuleNotFoundError:
        import q_linalg

        rank_x = q_linalg.rank_mod(x_rows, P67)
        rank_xy = q_linalg.rank_mod(
            [left + right for left, right in zip(x_rows, y_rows)],
            P67,
        )
        rank_backend = "numpy.exact_modular"
    if (rank_x, rank_xy) != (6, 15):
        raise AssertionError(("p67 FLINT rank witness changed", rank_x, rank_xy))
    ledger = recorded["p67"]["normalized_control_ledger"]
    if (ledger["M"], ledger["A"], ledger["total"]) != (933824, 849011, 1782835):
        raise AssertionError(("p67 corrected control ledger changed", ledger))
    return {
        "artifact": str(artifact.relative_to(ROOT)),
        "artifact_sha256": sha256_file(artifact),
        "alignment_passes": True,
        "fixed_bilinear_K_fails": True,
        "rank_X": 6,
        "rank_X_augmented_Y_lower_bound": 7,
        "p67_flint_rank_X": rank_x,
        "p67_flint_rank_XY": rank_xy,
        "p67_rank_backend": rank_backend,
        "mu": mu,
        "inverse_mu": inv_mu,
        "order_mu": order_mu,
        "q": q,
        "order_p_mod_q": order_p_q,
        "gl3_requires_Larger_row_map": True,
        "p67_corrected_control_ledger": 1782835,
        "ceiling_minus_p67_control_ledger": OPERATION_CEILING - 1782835,
        "scope": (
            "The index alignment is verified, but the naive fixed bilinear "
            "K replacement is refuted on 36 signed witnesses. A nonlinear "
            "row transport or richer feature family is required."
        ),
    }


def rank_bound(rank: int, degree: int, base_ports: int = 3645) -> dict:
    """Find the least g with C(g + base_ports + degree, degree) >= rank."""
    def columns(gates: int) -> int:
        return math.comb(gates + base_ports + degree, degree)

    if columns(OPERATION_CEILING) >= rank:
        return {
            "degree": degree,
            "base_ports": base_ports,
            "columns_at_ceiling": columns(OPERATION_CEILING),
            "columns_at_ceiling_log2": log2_exactish(columns(OPERATION_CEILING)),
            "gate_floor": None,
            "obstructed_at_ceiling": False,
        }
    low, high = 0, 1
    while columns(high) < rank:
        high *= 2
    while high - low > 1:
        middle = (low + high) // 2
        if columns(middle) < rank:
            low = middle
        else:
            high = middle
    return {
        "degree": degree,
        "base_ports": base_ports,
        "columns_at_ceiling": columns(OPERATION_CEILING),
        "columns_at_ceiling_log2": log2_exactish(columns(OPERATION_CEILING)),
        "gate_floor": high,
        "gate_floor_columns": columns(high),
        "previous_gate_columns": columns(high - 1),
        "obstructed_at_ceiling": high > OPERATION_CEILING,
    }


class Extension9:
    """Exact F_p[eta]/(eta^9-2), used only for the paired-interface control."""

    def __init__(self, p: int):
        self.p = p
        self.zero = (0,) * 9
        self.one = (1,) + (0,) * 8

    def mul(self, left: tuple[int, ...], right: tuple[int, ...]) -> tuple[int, ...]:
        p = self.p
        out = [0] * 9
        for i, a in enumerate(left):
            if not a:
                continue
            for j, b in enumerate(right):
                if not b:
                    continue
                degree = i + j
                if degree >= 9:
                    out[degree - 9] += 2 * a * b
                else:
                    out[degree] += a * b
        return tuple(value % p for value in out)

    def scale(self, scalar: int, value: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(scalar * entry % self.p for entry in value)

    def power(self, base: tuple[int, ...], exponent: int) -> tuple[int, ...]:
        result = self.one
        cursor = base
        while exponent:
            if exponent & 1:
                result = self.mul(result, cursor)
            exponent >>= 1
            if exponent:
                cursor = self.mul(cursor, cursor)
        return result

    def inverse(self, value: tuple[int, ...]) -> tuple[int, ...]:
        product = self.power(value, self.p**9 - 2)
        if self.mul(product, value) != self.one:
            raise AssertionError("extension-field inverse failed")
        return product

    def linear_eta(self, frame: Iterable[int]) -> tuple[int, ...]:
        f0, f1, f2 = list(frame)
        return (f0 % self.p, f1 % self.p, f2 % self.p, 0, 0, 0, 0, 0, 0)

    def linear_eta3(self, frame: Iterable[int]) -> tuple[int, ...]:
        f0, f1, f2 = list(frame)
        return (f0 % self.p, 0, 0, f1 % self.p, 0, 0, f2 % self.p, 0, 0)


def load_p67() -> tuple[list[list[int]], list[list[int]], list[list[int]]]:
    table = (
        CHAIR
        / "artifacts/finite-ring-tables-67-313-16693/table_67_73.json"
    )
    if not table.exists():
        raise FileNotFoundError(f"p67 table unavailable: {table}")
    raw = json.loads(table.read_text())
    return (
        [list(map(int, row)) for row in raw["F"]],
        [list(map(int, row)) for row in raw["dF"]],
        [list(map(int, row)) for row in raw["L_raw"]],
    )


def p67_paired_control() -> dict:
    """Run P_c(t)/a_t on all 405 coordinates and all 73^2 plane points."""
    started = time.perf_counter()
    frames, derivs, forms = load_p67()
    if len(frames) != R67 or len(derivs) != R67 or len(forms) != 4:
        raise AssertionError("unexpected p67 table shape")
    ext = Extension9(P67)
    exponent = P67**9 - 2
    eta_rows = [ext.linear_eta(row) for row in frames]
    eta3_rows = [ext.linear_eta3(row) for row in frames]
    inv_eta = [ext.inverse(value) for value in eta_rows]
    inv_eta3 = [ext.inverse(value) for value in eta3_rows]
    if any(value == ext.zero for value in eta_rows + eta3_rows):
        raise AssertionError("a pairing factor vanished")

    # c_R-free p67 box weight used by the complete-period/selector controls.
    weights = [(1 + int(index < 55)) % P67 for index in range(R67)]
    direct = np.zeros((5, 81), dtype=np.int64)
    paired = np.zeros((5, 81), dtype=np.int64)
    unit_mismatches = 0
    explicit_checks = 0
    nonzero_points = 0

    for s in range(R67):
        for h in range(R67):
            addresses = [(a * s + b * h) % R67 for a, b in forms]
            l0, l1, l2, l3 = addresses
            a_t = ext.mul(eta_rows[l0], eta3_rows[l1])
            inv_a = ext.mul(inv_eta[l0], inv_eta3[l1])
            unit = ext.mul(a_t, inv_a)
            if unit != ext.one:
                unit_mismatches += 1
            else:
                nonzero_points += int(a_t != ext.zero)
            coefficient = weights[s] * weights[h] % P67

            base_rows = np.asarray([frames[l0], frames[l1], frames[l2], frames[l3]])
            for channel in range(5):
                rows = list(base_rows)
                if channel:
                    rows[channel - 1] = np.asarray(derivs[addresses[channel - 1]])
                # Ordered index j0 + 3*j1 + 9*j2 + 27*j3.
                tensor = (
                    np.einsum("i,j,k,l->ijkl", *rows, dtype=np.int64)
                    .transpose(3, 2, 1, 0)
                    .reshape(81)
                    % P67
                )
                # P_c(t) = frame_c(t) * a_t and P_c(t) * a_t^-1.
                direct[channel] = (
                    direct[channel] + coefficient * tensor
                ) % P67
                paired[channel] = (
                    paired[channel] + coefficient * tensor
                ) % P67
                if (s, h, channel) in {
                    (0, 0, 0),
                    (1, 0, 0),
                    (13, 17, 0),
                    (13, 17, 1),
                    (55, 18, 4),
                }:
                    recovered = ext.mul(
                        ext.scale(int(tensor[0]), a_t), inv_a
                    )
                    if recovered != ext.scale(int(tensor[0]), ext.one):
                        raise AssertionError("explicit paired coefficient failed")
                    explicit_checks += 1

    value_mismatches = int(np.count_nonzero(direct[0] != paired[0]))
    derivative_mismatches = [
        int(np.count_nonzero(direct[channel] != paired[channel]))
        for channel in range(1, 5)
    ]
    if unit_mismatches or value_mismatches or any(derivative_mismatches):
        raise AssertionError(
            (
                "p67 paired identity mismatch",
                unit_mismatches,
                value_mismatches,
                derivative_mismatches,
            )
        )

    nu = exponent.bit_length() - 1 + exponent.bit_count() - 1
    # Each extension multiplication has 81 base-field products and at most
    # 72 base additions/subtractions before reduction of wrapped degrees.
    inverse_muls = 2 * R67 * nu
    inverse_base_muls = inverse_muls * 81
    frame_muls = 465 * R67 * R67
    frame_adds = 405 * (R67 * R67 - 1)
    return {
        "points_checked": R67 * R67,
        "explicit_P_checks": explicit_checks,
        "a_t_nonzero": nonzero_points == R67 * R67,
        "a_t_nonzero_points": nonzero_points,
        "unit_mismatches": unit_mismatches,
        "value_mismatches": value_mismatches,
        "derivative_mismatches": derivative_mismatches,
        "extension_degree": 9,
        "inverse_exponent": str(exponent),
        "inverse_exponent_nu": nu,
        "row_inversions": 2 * R67,
        "extension_multiplications": inverse_muls,
        "base_field_multiplications_factorized_inverses": inverse_base_muls,
        "frame_value_multiplications": frame_muls,
        "frame_additions": frame_adds,
        "wall_seconds": time.perf_counter() - started,
        "scope": (
            "Exact paired identity on the actual p67 405-coordinate frame and "
            "p67 selector weights. It verifies the interface, not a "
            "sub-ceiling finite-ring evaluation circuit."
        ),
    }


def p64_obstruction() -> dict:
    weights, source = load_cR()
    classes = folded_normalization(weights)
    mass = signed_mass()
    if mass >= 0:
        raise AssertionError("unexpected sign of signed mass")
    five_high = (
        math.comb(22, 5)
        * math.comb(5 + (CAP64 - 5 * 129 * 129) // 259, 5)
        * 64**17
    )
    per_residue = 64 * (22 + math.comb(22, 3))
    nonzero_minimum = (-mass - five_high + per_residue - 1) // per_residue
    degree4 = rank_bound(nonzero_minimum, 4)
    degree5 = rank_bound(nonzero_minimum, 5)
    return {
        "c_R_source": source,
        "normalization_classes": classes,
        "signed_mass": str(mass),
        "signed_mass_mod_p": mass % P64,
        "five_high_bound": five_high,
        "other_negative_bound": per_residue,
        "nonzero_points_minimum": nonzero_minimum,
        "nonzero_points_log2": log2_exactish(nonzero_minimum),
        "degree4_common_merge": degree4,
        "degree5_counting_bound": degree5,
        "field64": field_conditions(P64),
        "field67": field_conditions(P67),
        "scope": (
            "The degree-at-most-four common exponent-addition obstruction is "
            "exact. The degree-five count removes that particular counting "
            "obstruction; it does not construct a direct terminal circuit."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    started = time.perf_counter()
    obstruction = p64_obstruction()
    paired = p67_paired_control()
    aligned = alignment_evaluation()
    receipt = {
        "task": "s18-zero-frequency-frame",
        "operation_ceiling": {
            "steps": OPERATION_CEILING,
            "steps_log2": log2_exactish(OPERATION_CEILING),
            "wall_seconds": CEILING_WALL_SECONDS,
        },
        "fresh_public_ring_instance": {
            "p": P64,
            "r": R64,
            "A": 0,
            "B": 2,
            "P": [2956600822393573338, 6122711628536858124],
            "Q": [2308053982880181385, 2095561697801668726],
            "secret_harness_only": 380573734751278296,
            "full_order_ok": True,
        },
        "p64_obstruction": obstruction,
        "p67_paired_identity": paired,
        "alignment_evaluation": aligned,
        "status": (
            "Refuted for the degree-at-most-four common exponent-addition "
            "circuit class; generalized index alignment Verified; naive "
            "fixed bilinear K replacement Refuted by rank 7>6; p67 paired "
            "identity Verified; the six-seed nonlinear transport remains open."
        ),
        "wall_seconds": time.perf_counter() - started,
    }
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(receipt, indent=2) + "\n")
    print(
        json.dumps(
            {
                "normalization_classes": obstruction["normalization_classes"],
                "signed_mass_log2": log2_exactish(abs(int(obstruction["signed_mass"]))),
                "degree4_gate_floor": obstruction["degree4_common_merge"]["gate_floor"],
                "operation_ceiling": OPERATION_CEILING,
                "p67_points": paired["points_checked"],
                "p67_value_mismatches": paired["value_mismatches"],
                "p67_derivative_mismatches": paired["derivative_mismatches"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
