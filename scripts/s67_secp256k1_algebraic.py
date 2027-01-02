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
PLAIN_AFFINE_BASELINE = {
    "updates": 20_958_540_544,
    "wall_seconds": 735.098,
    "peak_rss_kib": 281_324,
    "backend": "plain-affine DP16 interval walk",
    "source": "reports/s66-plain-affine-recovery.json",
}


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


def tensor405_from_frames(values, derivs, p):
    return tensor405(values, derivs, p)


def primitive_cube_root(r):
    exponent = (r - 1) // 3
    g = 2
    while True:
        lam = pow(g, exponent, r)
        if pow(lam, 3, r) == 1 and lam != 1:
            return lam
        g += 1


def diagonal_symmetries(lift, sample_size=64):
    """Exact order-6 diagonal scaling group H on the public plane."""
    p, r = lift.p, lift.r
    lam = primitive_cube_root(r)
    base = [int(x) % p for x in lift._fdual(1, 0)[0]]
    candidates = [
        1,
        r - 1,
        lam,
        (r - lam) % r,
        (lam * lam) % r,
        (r - lam * lam) % r,
    ]
    rng = random.Random(0x569)
    samples = list(range(1, sample_size + 1))
    samples += [rng.randrange(1, r) for _ in range(sample_size)]
    samples += [r - 1, r - 2, r - 3]
    syms = []
    for c in candidates:
        transformed = [int(x) % p for x in lift._fdual(c % r, 0)[0]]
        if any(x == 0 for x in base):
            raise ValueError("unexpected zero base frame coordinate")
        D = [
            transformed[i] * pow(base[i], -1, p) % p
            for i in range(3)
        ]
        for u in samples:
            Fu = lift._fdual(u, 0)[0]
            Fc = lift._fdual((c * u) % r, 0)[0]
            if any(
                int(Fc[i]) % p != D[i] * int(Fu[i]) % p
                for i in range(3)
            ):
                raise AssertionError("diagonal symmetry sample failed")
        syms.append((c, tuple(D)))
    assert len(syms) == 6 and len({c for c, _ in syms}) == 6
    return lam, syms


def direct_orbit_405(lift, syms, u1, u2, p):
    r = lift.r
    out = [0] * 405
    for c, _ in syms:
        pairs = lift.plane_idx((c * u1) % r, (c * u2) % r)
        vals, ders = [], []
        for address in pairs:
            F, dF = lift._fdual(*address)
            vals.append([int(x) % p for x in F])
            ders.append([int(x) % p for x in dF])
        term = tensor405(vals, ders, p)
        out = [(x + y) % p for x, y in zip(out, term)]
    return out


def symmetry_orbit_405(lift, syms, u1, u2, p):
    """One representative plus the exact cocycle/log transform."""
    r, a_coeff, P, Q = lift.r, lift.A, lift.P, lift.Q
    pairs = lift.plane_idx(u1 % r, u2 % r)
    frames, tangents, logs, points = [], [], [], []
    for address in pairs:
        F, dF = lift._fdual(*address)
        F = [int(x) % p for x in F]
        dF = [int(x) % p for x in dF]
        frames.append(F)
        tangents.append(dF)
        T = ql.ec_add(
            p,
            a_coeff,
            ql.ec_mul(p, a_coeff, int(address[0]), P),
            ql.ec_mul(p, a_coeff, int(address[1]), Q),
        )
        points.append(T)
        if T is None:
            logs.append(None)
        else:
            c0 = F[0]
            logs.append(dF[0] * pow((3 * c0) % p, -1, p) % p)
    out = [0] * 405
    for c, D in syms:
        rotated_frames, rotated_tangents = [], []
        for f in range(4):
            if points[f] is None:
                rotated_frames.append([0, 0, 1])
                rotated_tangents.append([0, 1, 0])
                continue
            _, L0 = ql.zeta_cocycle_mul(p, a_coeff, points[f], c)
            log_c = (c * logs[f] + L0) % p
            Cc = [D[i] * frames[f][i] % p for i in range(3)]
            c0 = Cc[0]
            x = Cc[1] * pow(c0, -1, p) % p
            y = Cc[2] * pow(c0, -1, p) % p
            vec = [0, (-2 * y) % p, (-3 * x * x - a_coeff) % p]
            dCc = [
                (3 * log_c * Cc[i] + c0 * vec[i]) % p
                for i in range(3)
            ]
            rotated_frames.append(Cc)
            rotated_tangents.append(dCc)
        term = tensor405(rotated_frames, rotated_tangents, p)
        out = [(x + y) % p for x, y in zip(out, term)]
    return out


def sha_canonical_int_list(values, p):
    width = (int(p).bit_length() + 7) // 8
    h = hashlib.sha256()
    for value in values:
        h.update(int(value % p).to_bytes(width, "little"))
    return h.hexdigest()


def full_symmetry_group_order(lift, syms):
    """Compute |G| for the four public forms and check the Burnside count."""
    r = lift.r
    _, av, bv, aw, bw = lift.quat
    forms = [
        [[int(av[f]) % r, int(aw[f]) % r],
         [int(bv[f]) % r, int(bw[f]) % r]]
        for f in range(4)
    ]
    H = [int(c) for c, _ in syms]

    def det(m):
        return (m[0][0] * m[1][1] - m[0][1] * m[1][0]) % r

    def inverse(m):
        d = det(m)
        di = pow(d, -1, r)
        return [
            [m[1][1] * di % r, (-m[0][1]) * di % r],
            [(-m[1][0]) * di % r, m[0][0] * di % r],
        ]

    def mul(A, B):
        return [
            [
                (A[i][0] * B[0][j] + A[i][1] * B[1][j]) % r
                for j in range(2)
            ]
            for i in range(2)
        ]

    def scale(A, c):
        return [[A[i][j] * c % r for j in range(2)] for i in range(2)]

    pivot = next(f for f in range(4) if det(forms[f]) % r)
    inv_pivot = inverse(forms[pivot])
    group = {}
    for q in range(4):
        for c in H:
            g = mul(inv_pivot, scale(forms[q], c))
            action = []
            for f in range(4):
                image = mul(forms[f], g)
                found = None
                for qq in range(4):
                    for cc in H:
                        if image == scale(forms[qq], cc):
                            found = (qq, cc)
                            break
                    if found is not None:
                        break
                if found is None:
                    break
                action.append(found)
            if len(action) == 4:
                key = (g[0][0], g[0][1], g[1][0], g[1][1])
                group[key] = action
    fixed = 0
    lines = 0
    for a, b, c, d in group:
        if (a, b, c, d) == (1, 0, 0, 1):
            fixed += r * r
        elif ((a - 1) * (d - 1) - b * c) % r == 0:
            fixed += r
            lines += 1
        else:
            fixed += 1
    assert fixed % len(group) == 0
    return {
        "group_order": len(group),
        "line_elements": lines,
        "burnside_orbit_count": fixed // len(group),
        "burnside_identity": "(r^2 + |G|-1)/|G| when line_elements=0",
    }


def monomial_exponents(degree):
    return [
        (a, b, degree - a - b)
        for a in range(degree + 1)
        for b in range(degree - a + 1)
    ]


def degree_edge_charge(degree):
    m = (degree + 2) * (degree + 1) // 2
    exponents = monomial_exponents(degree)
    value_mul = 3 * max(0, degree - 1)
    derivative_mul = 6 * max(0, degree - 1)
    derivative_add = 3 * max(0, degree - 1)
    for exponent in exponents:
        nonzero = sum(x > 0 for x in exponent)
        if nonzero == 2:
            value_mul += 1
            derivative_mul += 2
            derivative_add += 1
        elif nonzero == 3:
            value_mul += 2
            derivative_mul += 4
            derivative_add += 2
    veronese = value_mul + derivative_mul + derivative_add
    scale_gates = 2 * m
    per_form = 42 + 3 * 40 + 3 + veronese + scale_gates
    return 4 * per_form


def post_h0_character_cost(root_lengths):
    charges = {
        degree: degree_edge_charge(degree)
        for degree in (1, 2, 4, 8, 16, 32, 64)
    }
    axis = []
    for depth in range(7):
        count = 0
        for length in root_lengths:
            valuation = 0
            value = length
            while value % 2 == 0:
                value //= 2
                valuation += 1
            count += 2 ** max(0, depth - valuation)
        axis.append(count)
    nodes = [count * count for count in axis]
    upper_degrees = {depth: 2 ** (7 - depth) for depth in range(1, 7)}
    edges = sum(
        nodes[depth] * charges[upper_degrees[depth]]
        for depth in range(1, 7)
    )
    leaves = nodes[-1]
    boxes = nodes[0]
    stages = {
        "degree_weighted_edges": edges,
        "leaf_405_tensor": leaves * 459,
        "leaf_selector_weight": leaves * 405,
        "leaf_accumulation": (leaves - 1) * 405,
        "root_frames": boxes * 16 * 15_872,
        "addressing": sum(nodes) * 32,
        "final_postprocessing": 20_000,
        "shared_constants": 1_000_000,
    }
    return {
        "root_lengths": root_lengths,
        "axis_labels": axis,
        "ordered_nodes": nodes,
        "leaves": leaves,
        "stages": stages,
        "total": sum(stages.values()),
    }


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
    lam, syms = diagonal_symmetries(lift)
    orbit_direct = direct_orbit_405(lift, syms, u1, u2, p)
    orbit_sym = symmetry_orbit_405(lift, syms, u1, u2, p)
    orbit_mismatches = sum(x != y for x, y in zip(orbit_direct, orbit_sym))
    orbit_differences = [int(x) != int(y) for x, y in zip(orbit_direct, orbit_sym)]
    group = full_symmetry_group_order(lift, syms)
    tree = post_h0_character_cost([8])
    h0_pairs = (INTERVAL_END - INTERVAL_START) ** 2
    budget = PLAIN_AFFINE_BASELINE["updates"]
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
    small_syms = []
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
            small_syms.append([c, str(ratios[0])])
    receipt = {
        "task": "s67-puzzle70-secp256k1-algebraic",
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
        "diagonal_orbit": {
            "lambda": hex(lam),
            "symmetry_multipliers": [hex(c) for c, _ in syms],
            "symmetry_order": len(syms),
            "direct_member_mismatches": orbit_mismatches,
            "direct_member_exact": bool(orbit_mismatches == 0),
            "direct_405_sha256": sha_canonical_int_list(orbit_direct, p),
            "symmetry_405_sha256": sha_canonical_int_list(orbit_sym, p),
            "orbit_member_count": len(syms),
            "direct_mismatch_mask_nonzero": sum(orbit_differences),
        },
        "full_symmetry_group": group,
        "selector_route": {
            "selector": "[2^69,2^70)=[8*64^11,16*64^11) single base-64 digit range",
            "root_lengths": [8],
            "post_h0_character_tree": tree,
            "post_h0_below_plain_baseline": tree["total"] < budget,
            "h0_input_sum": {
                "interval_width": str(INTERVAL_END - INTERVAL_START),
                "ordered_pairs": str(h0_pairs),
                "ordered_pairs_log2": math.log2(h0_pairs),
                "baseline_updates": budget,
                "baseline_updates_log2": math.log2(budget),
                "explicit_lower_bound_gap_log2": (
                    math.log2(h0_pairs) - math.log2(budget)
                ),
            },
            "selector_identity_checks": {
                "2^69_eq_8_times_64^11": (1 << 69) == 8 * (64 ** 11),
                "2^70_eq_16_times_64^11": (1 << 70) == 16 * (64 ** 11),
                "interval_pairs_eq_2^138": h0_pairs == 1 << 138,
            },
        },
        "baseline": PLAIN_AFFINE_BASELINE,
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
            "small_scalar_symmetries_c_le_8": small_syms,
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
            "h0_pairs_required": str(h0_pairs),
            "h0_pairs_log2": math.log2(h0_pairs),
            "baseline_updates": budget,
            "baseline_updates_log2": math.log2(budget),
            "h0_explicit_gap_log2": math.log2(h0_pairs) - math.log2(budget),
            "post_h0_tree_total": tree["total"],
            "post_h0_tree_log2": math.log2(tree["total"]),
            "small_scalar_symmetry_group": [x[0] for x in small_syms],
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
