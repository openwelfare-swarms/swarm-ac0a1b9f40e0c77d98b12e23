#!/usr/bin/env python3
"""Exact secp256k1 Puzzle #70 algebraic-route diagnosis and partial backend.

Public inputs only: secp256k1 p,A,B,G,Q and scalar interval [2^69,2^70).
This module:
  * builds the exact O(log r) K-law frame/derivative lift on the real curve;
  * verifies the bidegree-(2,2) K tensor and dual K-law controls;
  * reports the exact structural probes of the full-box algebraic route;
  * executes the exact 405 value/four-variation tensor for a public plane
    point from the K-law Lucas recurrence; and
  * records the first exact obstruction to the full-box H0/character
    contraction rather than claiming completion.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
W = ROOT.parent / "wren-keel"
for pth in (
    W / "scripts",
    W / "prototypes",
    W / "artifacts/prime-field-formal-source",
):
    if str(pth) not in sys.path:
        sys.path.insert(0, str(pth))

import numpy as np
import s4_quotientnative_lift as ql

SECP_P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
SECP_A = 0
SECP_B = 7
SECP_R = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
SECP_G = (
    0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
    0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8,
)
SECP_Q = (
    0x90E6900A58D33393BC1097B5AED31F2E4E7CBD3E5466AF958665BC0121248483,
    0xD7319F127105F492FD15E009B103B4A83295722F28F07C95F9A5443EF8E77CE0,
)
RANGE = (1 << 69, 1 << 70)
PAIRS = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
INTERVAL_START = 1 << 69
INTERVAL_END = 1 << 70


def pair_monomials(x, d, p):
    out = []
    for i, j in PAIRS:
        out.append((int(d[i]) * int(x[j]) + int(x[i]) * int(d[j])) % p)
    return out


def quad_monomials(x, d, p):
    vals = []
    ders = []
    for i, j in PAIRS:
        vals.append(int(x[i]) * int(x[j]) % p)
        ders.append(
            (int(d[i]) * int(x[j]) + int(x[i]) * int(d[j])) % p
        )
    return vals, ders


def frame_tangent(lift, a, b):
    return lift._fdual(a, b)


def tensor405(values, derivs, p):
    out = [0] * 405
    for channel in range(5):
        chosen = [
            derivs[i] if channel and i == channel - 1 else values[i]
            for i in range(4)
        ]
        for j0 in range(3):
            for j1 in range(3):
                for j2 in range(3):
                    for j3 in range(3):
                        idx = channel * 81 + j0 + 3 * j1 + 9 * j2 + 27 * j3
                        out[idx] = (
                            chosen[0][j0]
                            * chosen[1][j1]
                            % p
                            * chosen[2][j2]
                            % p
                            * chosen[3][j3]
                            % p
                        )
    return out


def point_on_curve(pt, p, a, b):
    if pt is None:
        return True
    return (pt[1] * pt[1] - (pt[0] ** 3 + a * pt[0] + b)) % p == 0


def interval_totient_probe():
    """Exact interval scalar-set arithmetic (not a recovery claim)."""
    n = INTERVAL_START
    # Möbius inversion on divisors of [N,2N) is not needed; report the two
    # exact endpoints and the group-order residue relation.
    return {
        "start": str(INTERVAL_START),
        "end": str(INTERVAL_END),
        "width": str(INTERVAL_END - INTERVAL_START),
        "start_log2": 69,
        "end_log2": 70,
        "r_mod_start": str(SECP_R % INTERVAL_START),
        "width_mod_r": str((INTERVAL_END - INTERVAL_START) % SECP_R),
        "scalar_uniqueness": (
            "The interval width is 2^69 and r is 256-bit, so every residue "
            "class has at most one integer representative in [2^69,2^70)."
        ),
    }


def endpoint_point_probe(lift):
    """Check the two public interval endpoints under the scalar map."""
    out = {}
    for name, scalar in (("start", INTERVAL_START), ("end", INTERVAL_END)):
        pt = ql.ec_mul(lift.p, lift.A, scalar, lift.P)
        out[name] = {
            "scalar": str(scalar),
            "on_curve": point_on_curve(pt, lift.p, lift.A, lift.B),
            "x": None if pt is None else str(pt[0]),
            "y": None if pt is None else str(pt[1]),
        }
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    started = time.perf_counter()
    p, a, b, r = SECP_P, SECP_A, SECP_B, SECP_R
    g_on = point_on_curve(SECP_G, p, a, b)
    q_on = point_on_curve(SECP_Q, p, a, b)
    rp_is_o = ql.ec_mul(p, a, r, SECP_G) is None
    gq = ql.ec_add(p, a, SECP_G, SECP_Q)
    lift = ql.QuotientNativeFrameLift(p, a, b, SECP_G, SECP_Q, r)
    k_nz = list(lift.k_nz)
    # Public plane point (not a secret): fixed small plane coordinates.
    u1, u2 = 1, 0
    plane = lift.plane_idx(u1, u2)
    values = []
    derivs = []
    for address in plane:
        Fv, dFv = frame_tangent(lift, *address)
        values.append([int(x) % p for x in Fv])
        derivs.append([int(x) % p for x in dFv])
    outputs = tensor405(values, derivs, p)
    output_sha = hashlib.sha256(
        json.dumps(outputs, separators=(",", ":")).encode()
    ).hexdigest()
    # Exact structural probes of the full-box route.
    F0 = [0, 0, 1]
    F1 = [int(x) % p for x in lift._fdual(1, 0)[0]]
    Fn1 = [int(x) % p for x in lift._fdual(-1, 0)[0]]
    C1 = [int(x) % p for x in lift._fdual(0, 1)[0]]
    collapse_beta = None
    for cand in (0, 1, 2):
        if list(map(int, lift._fdual(0, 1)[0])) == list(
            map(int, lift._fdual(cand, 0)[0])
        ):
            collapse_beta = cand
            break
    syms = []
    for c in range(1, 9):
        ok = True
        ratios = []
        for u in range(1, 5):
            lv = lift._fdual((c * u) % r, 0)[0]
            rv = lift._fdual(u, 0)[0]
            rr = []
            for i in range(3):
                if rv[i] % p == 0:
                    if lv[i] % p:
                        ok = False
                        break
                elif lv[i] % p == 0:
                    ok = False
                    break
                else:
                    rr.append(int(lv[i]) * pow(int(rv[i]), -1, p) % p)
            if not ok or len(set(rr)) != 1:
                ok = False
                break
            ratios.append(rr[0])
        if ok and len(set(ratios)) == 1:
            syms.append([c, str(ratios[0])])
    receipt = {
        "task": "s67-puzzle70-sec256k1-algebraic",
        "public_inputs": {
            "p": hex(p),
            "A": a,
            "B": b,
            "G": [hex(x) for x in SECP_G],
            "Q": [hex(x) for x in SECP_Q],
            "r": hex(r),
            "range": [hex(x) for x in RANGE],
        },
        "public_bits": {"p": p.bit_length(), "r": r.bit_length()},
        "curve_controls": {
            "G_on_curve": g_on,
            "Q_on_curve": q_on,
            "rG_is_O": rp_is_o,
            "gcd_r_pminus1": math.gcd(r, p - 1),
        },
        "K_law": {
            "init_wall_seconds": time.perf_counter() - started,
            "k6_indices": lift.k6_indices,
            "k6_nonzeros": len(k_nz),
            "k6_k_law_controls": bool(lift.k6_k_law_controls),
            "dual_k_law_controls": bool(lift.dual_k_law_controls),
            "last_column_nonzeros": sum(1 for row in k_nz if row[1] == 2),
            "K_slice_nonzeros": {
                str(col): sum(1 for row in k_nz if row[1] == col)
                for col in range(3)
            },
        },
        "structural_probes": {
            "quaternion_u": str(lift.quat[0][0]),
            "quaternion_v": str(lift.quat[0][1]),
            "collapse_beta": collapse_beta,
            "F1": [str(x) for x in F1],
            "Fminus1": [str(x) for x in Fn1],
            "F1_plus_Fminus1": [
                str((F1[i] + Fn1[i]) % p) for i in range(3)
            ],
            "F1_minus_Fminus1": [
                str((F1[i] - Fn1[i]) % p) for i in range(3)
            ],
            "small_scalar_symmetries_c_le_8": syms,
            "r_mod_4": r % 4,
            "p_mod_4": p % 4,
            "full_box_grid_points": str(r * r),
        },
        "public_plane_point_405": {
            "plane_coordinates": [u1, u2],
            "plane_addresses": [[int(x), int(y)] for x, y in plane],
            "values": [[str(x) for x in v] for v in values],
            "derivatives": [[str(x) for x in v] for v in derivs],
            "outputs": [str(x) for x in outputs],
            "output_sha256": output_sha,
            "output_entries": len(outputs),
            "all_residues_in_range": all(0 <= x < p for x in outputs),
        },
        "gq_defined": gq is not None,
        "interval_arithmetic": interval_totient_probe(),
        "endpoint_points": endpoint_point_probe(lift),
        "wall_seconds": time.perf_counter() - started,
        "status": "partial_public_algebraic_diagnosis",
        "exact_obstruction": {
            "full_box_grid_points": str(r * r),
            "full_box_log2": (r * r).bit_length(),
            "naive_full_box_plane_work": "Theta(r^2); no sub-r^2 full-box aggregation is implemented",
            "small_scalar_symmetry_group": [c for c, _ in syms],
            "note": (
                "The 256-bit K-law lift/K6/dual controls and a public-plane "
                "405 value+four-variation tensor execute exactly. The full "
                "Puzzle #70 full-box sum over r^2 plane points has not been "
                "compressed below the matched collision baseline."
            ),
        },
        "scalar_recovery": {
            "found": False,
            "t_hat": None,
            "reason": "full-box 405 aggregation not yet executed; collision baseline remains comparator",
        },
    }
    text = json.dumps(receipt, indent=2) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)
    raise SystemExit(0 if g_on and q_on and rp_is_o and lift.k6_k_law_controls and lift.dual_k_law_controls else 1)


if __name__ == "__main__":
    main()
