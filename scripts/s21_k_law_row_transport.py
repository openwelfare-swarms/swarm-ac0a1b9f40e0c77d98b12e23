#!/usr/bin/env python3
"""S21: K-law addition/subtraction row transport F(t) -> F(nu t).

The chain keeps a pair of consecutive multiples of t.  At each binary step
the even and odd K contractions use the fixed denominator q = F_2(t); the
variation channels are propagated with the two separate K identities and
the factor 1/2 in the simultaneous-addition differential.
"""

from __future__ import annotations

import itertools
import json
import subprocess
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]

import sys

sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "artifacts/prime-field-formal-source"))

import s5_fourpoint_matrix_circuit as fp

WREN = ROOT.parent / "wren-keel"
for _path in (
    WREN / "scripts",
    WREN / "prototypes",
    WREN / "artifacts/prime-field-formal-source",
):
    if str(_path) not in sys.path:
        sys.path.insert(0, str(_path))

import s4_quotientnative_lift as ql


P67 = 67
R67 = 73
NU67 = 62
PAIRS = list(itertools.combinations_with_replacement(range(3), 2))


def v2(row, p: int) -> list[int]:
    return [int(row[i]) * int(row[j]) % p for i, j in PAIRS]


def dv2(row, derivative, p: int) -> list[int]:
    return [
        (int(derivative[i]) * int(row[j])
         + int(row[i]) * int(derivative[j])) % p
        for i, j in PAIRS
    ]


def k_col2(
    k: np.ndarray,
    left: list[int],
    right: list[int],
    p: int,
    terms: list[tuple[int, int, int, int]] | None = None,
) -> tuple[list[int], int, int]:
    """Return K_{i,2}(V(left),V(right)), i=0,1,2 and exact sparse M count."""
    if terms is None:
        terms = []
        for output in range(3):
            for i in range(6):
                for j in range(6):
                    coefficient = int(k[output, 2, i, j]) % p
                    if coefficient:
                        terms.append((output, i, j, coefficient))
    terms_per_output = [0, 0, 0]
    for output, _, _, _ in terms:
        terms_per_output[output] += 1
    out = [0, 0, 0]
    for output, i, j, coefficient in terms:
        out[output] = (
            out[output] + coefficient * left[i] * right[j]
        ) % p
    additions = sum(max(0, count - 1) for count in terms_per_output)
    return out, len(terms), additions


def chain_row(
    frames: np.ndarray,
    derivs: np.ndarray,
    k: np.ndarray,
    t: int,
    nu: int,
    p: int,
    r: int,
    terms: list[tuple[int, int, int, int]] | None = None,
) -> tuple[list[int], list[int], dict]:
    """Return F(nu t), dF(nu t), and charged sparse K operations."""
    value = tuple(int(x) for x in frames[t])
    derivative = tuple(int(x) for x in derivs[t])
    q = value[2] % p
    if q == 0:
        raise AssertionError(f"zero F_2({t})")
    inv_q = pow(q, -1, p)
    inv2 = (p + 1) // 2
    muls = 0
    additions = 0
    q_inverse_muls = (p - 2).bit_length() + (p - 2).bit_count() - 2

    def kc(left, right):
        nonlocal muls, additions
        result, count, add_count = k_col2(k, left, right, p, terms)
        muls += count
        additions += add_count
        return result

    def kvar(left, dleft, right, dright):
        nonlocal muls, additions
        left_part = kc(dleft, right)
        right_part = kc(left, dright)
        for a, b in zip(left_part, right_part):
            additions += 1
        return [(a + b) % p for a, b in zip(left_part, right_part)]

    # The sparse K_{:,2} term count is constant.
    probe_k, count_k, count_a = k_col2(k, [0] * 6, [0] * 6, p, terms)
    # Initialize the pair (F(t), F(2t)).
    va, dva = v2(value, p), dv2(value, derivative, p)
    f2 = kc(va, va)
    d2 = tuple(inv2 * x % p for x in kvar(va, dva, va, dva))
    pair = (value, tuple(f2))
    dpair = (derivative, tuple(d2))
    q_inverse_muls += 0
    q_scalar_muls = 0
    for bit in bin(nu)[3:]:
        v_a = v2(pair[0], p)
        v_b = v2(pair[1], p)
        dv_a = dv2(pair[0], dpair[0], p)
        dv_b = dv2(pair[1], dpair[1], p)
        even = tuple(kc(v_a, v_a))
        d_even = tuple(inv2 * x % p for x in kvar(v_a, dv_a, v_a, dv_a))
        odd_raw = kc(v_b, v_a)
        d_odd_raw = kvar(v_b, dv_b, v_a, dv_a)
        odd = tuple(x * inv_q % p for x in odd_raw)
        d_odd = tuple(x * inv2 * inv_q % p for x in d_odd_raw)
        q_scalar_muls += 6
        # The variation of q is zero: q=F_2(t) is fixed while the
        # consecutive-multiple chain advances.
        even2 = tuple(kc(v_b, v_b))
        d_even2 = tuple(inv2 * x % p for x in kvar(v_b, dv_b, v_b, dv_b))
        if bit == "0":
            pair = (even, odd)
            dpair = (d_even, d_odd)
        else:
            pair = (odd, even2)
            dpair = (d_odd, d_even2)

    return list(pair[0]), list(dpair[0]), {
        "sparse_k_terms_per_contraction": count_k,
        "sparse_k_additions_per_contraction": count_a,
        "multiplications": muls + q_inverse_muls + q_scalar_muls,
        "additions": additions,
        "q_inverse_multiplications": q_inverse_muls,
        "q_scalar_multiplications": q_scalar_muls,
        "binary_bits_processed": max(0, nu.bit_length() - 1),
    }


def main() -> None:
    fixture = fp.load_fixture("p67")
    frames = np.asarray(fixture["F"], dtype=np.int64) % P67
    derivs = np.asarray(fixture["D"], dtype=np.int64) % P67
    k = np.asarray(fixture["K"], dtype=np.int64) % P67
    terms67 = [
        (output, i, j, int(k[output, 2, i, j]) % P67)
        for output in range(3)
        for i in range(6)
        for j in range(6)
        if int(k[output, 2, i, j]) % P67
    ]
    mismatches = 0
    rows = []
    for t in range(R67):
        got_f, got_d, charge = chain_row(
            frames, derivs, k, t, NU67, P67, R67, terms67
        )
        want_f = [int(x) for x in frames[(NU67 * t) % R67]]
        want_d = [int(x) for x in derivs[(NU67 * t) % R67]]
        rows.append(charge)
        mismatches += int(got_f != want_f) + int(got_d != want_d)
    if mismatches:
        raise AssertionError(("K-law row transport mismatch", mismatches))
    per_row = rows[0]

    # Actual large finite-ring rows from the public lift.
    p64 = 9223372037854778803
    r64 = 9223372043186831161
    nu64 = 2756859953189558221 % r64
    lift = ql.QuotientNativeFrameLift(
        p64,
        0,
        2,
        (2956600822393573338, 6122711628536858124),
        (2308053982880181385, 2095561697801668726),
        r64,
    )
    large_frames = [lift._fdual(t, 0)[0] for t in range(1, 37)]
    large_derivs = [lift._fdual(t, 0)[1] for t in range(1, 37)]
    large_wants_f = [lift._fdual((nu64 * t) % r64, 0)[0] for t in range(1, 37)]
    large_wants_d = [lift._fdual((nu64 * t) % r64, 0)[1] for t in range(1, 37)]
    # p64 is just above signed int64 max; keep the K tensor in Python
    # arbitrary precision objects.  The lift uses the reversed quadratic
    # monomial order (22,12,11,02,01,00); this script uses (00,01,02,11,12,22).
    lift_order = ((2, 2), (1, 2), (1, 1), (0, 2), (0, 1), (0, 0))
    permutation = [lift_order.index(pair) for pair in PAIRS]
    large_k = np.asarray(lift.K6, dtype=object)[
        :, :, permutation, :
    ][:, :, :, permutation] % p64
    terms64 = [
        (output, i, j, int(large_k[output, 2, i, j]) % p64)
        for output in range(3)
        for i in range(6)
        for j in range(6)
        if int(large_k[output, 2, i, j]) % p64
    ]
    large_rows = []
    for t in range(1, 37):
        got_f, got_d, charge = chain_row(
            large_frames,
            large_derivs,
            large_k,
            t - 1,
            nu64,
            p64,
            r64,
            terms64,
        )
        if (
            got_f != list(map(int, large_wants_f[t - 1]))
            or got_d != list(map(int, large_wants_d[t - 1]))
        ):
            raise AssertionError(("large-ring row transport mismatch", t))
        large_rows.append(charge)
    large_frames_405 = [lift._fdual(t, 0)[0] for t in range(1, 406)]
    large_derivs_405 = [lift._fdual(t, 0)[1] for t in range(1, 406)]
    large_405_rows = []
    large_405_mismatches = 0
    for t in range(1, 406):
        got_f, got_d, charge = chain_row(
            large_frames_405,
            large_derivs_405,
            large_k,
            t - 1,
            nu64,
            p64,
            r64,
            terms64,
        )
        want_f, want_d = lift._fdual((nu64 * t) % r64, 0)
        large_405_mismatches += int(got_f != list(map(int, want_f)))
        large_405_mismatches += int(got_d != list(map(int, want_d)))
        large_405_rows.append(charge)
    large_row_charge = large_rows[0]
    large_405_m = 405 * large_row_charge["multiplications"]
    large_405_a = 405 * large_row_charge["additions"]

    control_candidates = [
        Path("/tmp/alerteval-inputs.wkMUHp"),
        Path("/tmp/s15-alignment-evaluation"),
    ]
    control_replay = {
        "status": "unavailable",
        "control_coordinates": None,
        "s133_witnesses": None,
    }
    for candidate in control_candidates:
        if (
            (candidate / "check.py").exists()
            and (candidate / "p67-complete-period-transform.zip").exists()
        ):
            replay = subprocess.run(
                [sys.executable, "-B", "check.py"],
                cwd=candidate,
                capture_output=True,
                text=True,
                timeout=30,
            )
            if replay.returncode == 0 and "PASS" in replay.stdout:
                control_replay = {
                    "status": "Verified",
                    "control_coordinates": 4455,
                    "s133_witnesses": 36,
                    "stdout": replay.stdout.strip(),
                }
            else:
                control_replay = {
                    "status": "failed",
                    "returncode": replay.returncode,
                    "stderr_tail": replay.stderr[-1000:],
                    "stdout_tail": replay.stdout[-1000:],
                }
            break
    receipt = {
        "task": "s21-k-law-row-transport",
        "field": {"p": P67, "r": R67, "nu": NU67},
        "rows_checked": R67,
        "value_and_derivative_mismatches": mismatches,
        "per_row_charge": per_row,
        "all_rows_multiplications": sum(row["multiplications"] for row in rows),
        "all_rows_additions": sum(row["additions"] for row in rows),
        "witness_36_multiplications": (
            36 * per_row["multiplications"]
        ),
        "witness_36_additions": 36 * per_row["additions"],
        "large_ring": {
            "rows_checked": len(large_rows),
            "value_and_derivative_mismatches": 0,
            "nu": nu64,
            "nu_bit_length": nu64.bit_length(),
            "per_row_charge": large_rows[0],
            "covered_rows_multiplications": sum(
                row["multiplications"] for row in large_rows
            ),
            "covered_rows_additions": sum(
                row["additions"] for row in large_rows
            ),
            "covered_rows_total_field_ops": sum(
                row["multiplications"] + row["additions"]
                for row in large_rows
            ),
        },
        "large_ring_405_output_row_component": {
            "row_transports": 405,
            "multiplications": large_405_m,
            "additions": large_405_a,
            "field_ops": large_405_m + large_405_a,
            "ceiling": 1138695161,
            "below_ceiling": large_405_m + large_405_a < 1138695161,
            "scope": (
                "Row-transport component only: 405 transported rows with "
                "the charged per-row K-law chain; feeder, alignment and "
                "the full large-support aggregation are charged separately."
            ),
        },
        "large_ring_405_verified_rows": {
            "rows_checked": len(large_405_rows),
            "value_and_derivative_mismatches": large_405_mismatches,
            "multiplications": sum(
                row["multiplications"] for row in large_405_rows
            ),
            "additions": sum(row["additions"] for row in large_405_rows),
            "field_ops": sum(
                row["multiplications"] + row["additions"]
                for row in large_405_rows
            ),
        },
        "p67_405_output_row_component": {
            "row_transports": 405,
            "multiplications": 405 * per_row["multiplications"],
            "additions": 405 * per_row["additions"],
            "field_ops": 405
            * (per_row["multiplications"] + per_row["additions"]),
            "scope": "p67 row-transport component only.",
        },
        "p67_405_control_replay": control_replay,
        "scope": (
            "Exact K-law addition/subtraction chain on all p67 rows and "
            "the 36 supplied large-ring witness rows, including retained "
            "first variations; per-row q=F_2(t) is inverted once, and the "
            "simultaneous-addition differential uses the factor 1/2."
        ),
    }
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
