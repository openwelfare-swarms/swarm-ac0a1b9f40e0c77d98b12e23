#!/usr/bin/env python3
"""S23: exact actual p67 S133 signed weight and fused degree-five obstruction.

The p67 weight is the 22-digit signed box

    [||x||^2 <= 90112] * prod_i ([0<=x_i<=63] - [129<=x_i<=192])

reduced by the two 11-digit base-64 maps modulo 73.  The exact construction
uses the 2D residue/norm transform, truncates only at the nonnegative norm
cutoff, and matches an independent one-dimensional distribution calculation.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "artifacts/prime-field-formal-source"))

import s22_degree_five_single_terminal as s22  # noqa: E402


P = 67
R = 73
CAP = 90112
NX = 262144
WEIGHTS = (1, 64, 8)
COUNTS = (4, 4, 3)
FORMS = np.array([[37, 38], [35, 37], [23, 4], [4, 50]], dtype=np.int64) % R


def _fft2(array: np.ndarray) -> np.ndarray:
    return np.fft.fft(np.fft.rfft(array, axis=1, n=NX), axis=0)


def _conv_fft(fa: np.ndarray, fb: np.ndarray) -> np.ndarray:
    result = np.fft.irfft(np.fft.ifft(fa * fb, axis=0), axis=1, n=NX)
    return np.rint(result).astype(np.int64) % P


def _single_digit(weight: int) -> np.ndarray:
    array = np.zeros((R, NX), dtype=np.int64)
    for digit in range(64):
        array[(weight * digit) % R, digit * digit] += 1
        high = 129 + digit
        array[(weight * high) % R, high * high] -= 1
    return array % P


def exact_weight() -> dict:
    started = time.perf_counter()
    groups = []
    for weight, count in zip(WEIGHTS, COUNTS):
        single = _single_digit(weight)
        single_fft = _fft2(single)
        current = single
        for _ in range(1, count):
            current = _conv_fft(_fft2(current), single_fft)[:, : CAP + 1]
        groups.append(current)
    half = groups[0]
    for group in groups[1:]:
        half = _conv_fft(_fft2(half), _fft2(group))[:, : CAP + 1]

    # Independent one-dimensional parity: sum over residues must equal D(X)^11.
    one_dim = np.zeros(NX, dtype=np.int64)
    for digit in range(64):
        one_dim[digit * digit] += 1
        one_dim[(129 + digit) ** 2] -= 1
    one_dim %= P
    total = one_dim.copy()
    for _ in range(10):
        fft = np.fft.rfft(total, n=NX)
        fft_d = np.fft.rfft(one_dim, n=NX)
        total = np.rint(np.fft.irfft(fft * fft_d, n=NX)).astype(np.int64) % P
        total = total[: CAP + 1]
    parity_mismatches = int(
        np.count_nonzero((half.sum(axis=0) % P) != total)
    )
    if parity_mismatches:
        raise AssertionError(("one-dimensional distribution parity", parity_mismatches))

    # Prefix cross-correlation G[s,h] = sum_{n1+n2<=CAP} half[s,n1] half[h,n2].
    half_fft = np.fft.fft(half, axis=1, n=NX)
    weight = np.empty((R, R), dtype=np.int64)
    for s in range(R):
        conv = np.fft.irfft(half_fft[s][None, :] * half_fft, axis=1, n=NX)
        weight[s] = (
            np.rint(conv[:, : CAP + 1]).sum(axis=1).astype(np.int64) % P
        )
    direct_checks = {}
    for s, h in ((0, 0), (1, 0), (R - 1, 0), (13, 17), (55, 18)):
        direct = int(np.convolve(half[s], half[h])[: CAP + 1].sum() % P)
        direct_checks[f"{s},{h}"] = {
            "fft": int(weight[s, h]),
            "direct": direct,
            "ok": int(weight[s, h]) == direct,
        }
        if int(weight[s, h]) != direct:
            raise AssertionError(("prefix convolution", s, h, weight[s, h], direct))

    from flint import fmpz_mod_ctx, fmpz_mod_mat

    context = fmpz_mod_ctx(P)
    rank = int(fmpz_mod_mat(weight.tolist(), context).rank())
    proxy = np.array([2 if i < 55 else 1 for i in range(R)], dtype=np.int64)
    proxy_weight = np.outer(proxy, proxy) % P
    return {
        "p": P,
        "r": R,
        "cap": CAP,
        "half_shape": list(half.shape),
        "one_dimensional_parity_mismatches": parity_mismatches,
        "direct_prefix_checks": direct_checks,
        "weight": weight.tolist(),
        "weight_nonzero": int(np.count_nonzero(weight)),
        "weight_unique_values": int(len(np.unique(weight))),
        "weight_symmetric": bool(np.array_equal(weight, weight.T)),
        "weight_rank": rank,
        "proxy_nonzero_differences": int(np.count_nonzero(weight != proxy_weight)),
        "proxy_rank": int(fmpz_mod_mat(proxy_weight.tolist(), context).rank()),
        "wall_seconds": time.perf_counter() - started,
        "scope": (
            "Exact p67/r73 actual S133 signed residue weight; the weight "
            "matrix is certificate data, not a proposed 64-bit circuit."
        ),
    }


def _load_weight(path: Path) -> np.ndarray:
    data = json.loads(path.read_text())
    if "weight" in data:
        return np.asarray(data["weight"], dtype=np.int64) % P
    return np.asarray(data["s23_actual_s133_weight"]["weight"], dtype=np.int64) % P


def degree_five_obstruction(weight_path: Path) -> dict:
    started = time.perf_counter()
    weight = _load_weight(weight_path)
    fixture = s22.fp.load_fixture("p67")
    k = np.asarray(fixture["K"], dtype=np.int64) % P
    seeds, frames, _ = s22._p67_value_seeds(k)
    n = len(seeds)
    monomials = s22._degree_five_monomials()
    volume = s22._v2(seeds, P)
    features = np.empty((n, len(monomials)), dtype=np.int64)
    for column, exponents in enumerate(monomials):
        value = np.ones(n, dtype=np.int64)
        for i, exponent in enumerate(exponents):
            if exponent:
                value = (
                    value * np.power(volume[:, i], exponent, dtype=np.int64)
                ) % P
        features[:, column] = value

    from flint import fmpz_mod_ctx, fmpz_mod_mat

    context = fmpz_mod_ctx(P)
    rank_x = int(fmpz_mod_mat(features.tolist(), context).rank())

    targets = np.zeros((n, 81), dtype=np.int64)
    for s in range(R):
        for h in range(R):
            coefficient = int(weight[s, h])
            if not coefficient:
                continue
            addresses = [
                (int(a) * s + int(b) * h) % R for a, b in FORMS
            ]
            rows = np.stack([frames[address] for address in addresses], axis=1)
            tensor = np.einsum(
                "ni,nj,nk,nl->nijkl",
                rows[:, 0],
                rows[:, 1],
                rows[:, 2],
                rows[:, 3],
                dtype=np.int64,
            )[:, ::-1, ::-1, ::-1, ::-1].reshape(n, 81) % P
            targets = (targets + coefficient * tensor) % P

    ranks_xy = []
    for output in range(81):
        augmented = np.c_[features, targets[:, output]]
        ranks_xy.append(int(fmpz_mod_mat(augmented.tolist(), context).rank()))
    inconsistent = [i for i, rank in enumerate(ranks_xy) if rank > rank_x]
    if inconsistent != list(range(81)):
        raise AssertionError(("unexpected fused output span", inconsistent))

    # Explicit one-dimensional row and diagonal projections of the actual weight.
    projections = {
        "row_sum": weight.sum(axis=1) % P,
        "diagonal": np.diag(weight) % P,
    }
    projected = {}
    frame_volume = s22._v2(frames, P)
    for name, projection in projections.items():
        target = np.zeros((n, 9), dtype=np.int64)
        feature = np.zeros((n, len(monomials)), dtype=np.int64)
        for t in range(R):
            left = frames[t]
            right = frames[(s22.NU67 * t) % R]
            target = (
                target
                + int(projection[t])
                * (left[:, :, None] * right[:, None, :]).reshape(n, 9)
            ) % P
        for column, exponents in enumerate(monomials):
            value = np.ones((R, n), dtype=np.int64)
            for i, exponent in enumerate(exponents):
                if exponent:
                    value = (
                        value
                        * np.power(frame_volume[:, :, i], exponent, dtype=np.int64)
                    ) % P
            feature[:, column] = (
                value * projection[:, None]
            ).sum(axis=0) % P
        rank_f = int(fmpz_mod_mat(feature.tolist(), context).rank())
        rank_aug = []
        for output in range(9):
            rank_aug.append(
                int(fmpz_mod_mat(np.c_[feature, target[:, output]].tolist(), context).rank())
            )
        projected[name] = {
            "rank_X": rank_f,
            "rank_XY": rank_aug,
            "inconsistent_output_columns": sum(
                rank > rank_f for rank in rank_aug
            ),
        }
    return {
        "p": P,
        "r": R,
        "admissible_seeds": n,
        "degree_five_monomials": len(monomials),
        "rank_X": rank_x,
        "rank_XY_min": min(ranks_xy),
        "rank_XY_max": max(ranks_xy),
        "consistent_value_outputs": 81 - len(inconsistent),
        "inconsistent_value_outputs": len(inconsistent),
        "one_dimensional_projections": projected,
        "wall_seconds": time.perf_counter() - started,
        "scope": (
            "Exact obstruction for a fused linear readout through the 462 "
            "degree-five monomials of V(F(1)); not an unrestricted circuit bound."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--mode", choices=("weight", "degree-five", "all"), default="weight"
    )
    parser.add_argument(
        "--weight-json",
        type=Path,
        default=ROOT / "reports/s23-actual-s133-weight.json",
    )
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    result: dict = {"task": "s23-actual-s133-weight"}
    if args.mode in ("weight", "all"):
        result["s23_actual_s133_weight"] = exact_weight()
        args.weight_json.write_text(json.dumps(result, indent=2) + "\n")
    if args.mode in ("degree-five", "all"):
        result["s23_degree_five_obstruction"] = degree_five_obstruction(
            args.weight_json
        )
    if args.json_out:
        args.json_out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
