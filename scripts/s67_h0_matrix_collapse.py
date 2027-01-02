#!/usr/bin/env python3
"""No-wrap secp256k1 H0 matrix schedule and component-collapse audit.

The advisor s133-H0-matrix construction computes ordered H0 bins by two
matrix products.  This script:
  * replays the advisor plan formula on the real secp256k1 no-wrap interval
    [0, 2^69) with r = secp256k1 order (N < r);
  * computes exact segment/tile/matrix dimensions for the canonical
    advisor boxes and for the direct single-box no-wrap path;
  * records the existing K6/J sparsity, [405,37] quotient dimensions,
    33-coordinate radix state dimensions, and the secp256k1 24-element
    stabilizer orbit counts;
  * estimates the same advisor stage model with the 1296-dimensional
    matrix operand collapsed to 199/55/37 coordinates.

No full secp256k1 H0 matrix is materialized.  The collapsed schedules are
stage-model estimates, not executed full H0 runs.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ART = ROOT / "artifacts/pipeline-handoff/advisor/s133-H0-matrix"
sys.path.insert(0, str(ART))
import verify as adv  # noqa: E402

SECP_P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
SECP_R = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
N = 1 << 69
BASELINE_UPDATES = 20_958_540_544
CEILING = 1_138_695_161


def ceildiv(a: int, b: int) -> int:
    return (a + b - 1) // b


def schedule_dim(p: int, r: int, n: int, t: int, b: int, m: int,
                 u: int, e: int, scatter: int, active: int,
                 D: int = 1296, out_width: int = 405) -> dict:
    """Advisor stage formula with explicit feature/output dimensions."""
    assert 1 <= t <= n and n % t == 0 and (n // t) & (n // t - 1) == 0
    l = (r - 1).bit_length()
    f = (p - 2).bit_length() + (p - 2).bit_count() - 2
    Z = m * m
    E = m * e
    S = m * (m - u)
    d = n.bit_length() - t.bit_length()
    panels = 2 * ((Z // b) * ceildiv(b * D, n) + ceildiv((Z % b) * D, n))
    mm = t ** 3 * 7 ** d
    ma = (t - 1) * t * t * 7 ** d + 5 * (7 ** d * t * t - n * n)
    charges = {}

    def pay(name, count, mul, add):
        charges[name] = [count * mul, count * add]

    pay("seed_half_inverses", 1, 2 * f + 31, 13)
    pay("8_increments", 8 * l, 196, 80)
    pay("16_shift_slices", 16, 16, 2)
    pay("R_starts", 8 * n * l, 79, 26)
    pay("R_line_advances", n * (n - 2), f + 101, 44)
    pay("R_products_and_inverses", n, 3 * n + 3 * (n - 1) + f, 0)
    pay("two_edge_starts", 4 * (Z + 2 * S) * l, 196, 80)
    pay("two_edge_advances", 2 * (E - Z - S), f + 265, 168)
    pay("product_lifts", 2 * E, 1368, 0)
    pay("panels_both_directions", panels, mm, ma)
    pay("slices", 2 * E, 128, 16)
    pay("fiber_contractions", E * (1107 + 1080), 14, 11)
    pay("tile_accumulation", E, 0, out_width + 324)
    pay("scatter", scatter ** 2, 0, out_width)
    pay("variation_halves", active ** 2, 324, 0)
    M, A = map(sum, zip(*charges.values()))
    return {
        "D": D,
        "out_width": out_width,
        "m": m,
        "singletons": u,
        "axis_length": e,
        "total_memberships": scatter,
        "live_axis_bins": active,
        "width": n,
        "base": t,
        "batch": b,
        "tiles": Z,
        "edge_positions_per_side": E,
        "panels_both_directions": panels,
        "per_panel": [mm, ma],
        "levels": d,
        "charges": charges,
        "multiplications": M,
        "additions": A,
        "total": M + A,
        "log2_total": math.log2(M + A),
    }


def best_direct_schedule(p: int, r: int, N: int, D: int,
                         out_width: int = 405) -> dict:
    """Best width for one no-wrap box [0,N), with feature dimension D."""
    best = None
    for t in range(1, 2049):
        for k in range(0, 80):
            n = t * (1 << k)
            if n > N:
                break
            m = ceildiv(N, n)
            u = 1 if N % n == 1 else 0
            b = max(1, n // D)
            sc = schedule_dim(
                p, r, n, t, b, m, u, N, m, 1, D=D, out_width=out_width
            )
            if best is None or sc["total"] < best["total"]:
                best = sc
    return best


def secp_stabilizer_orbits() -> dict:
    """Compute the 24-element stabilizer orbits on the 1296 tensor."""
    wren = ROOT.parent / "wren-keel"
    for pth in (wren / "scripts", wren / "prototypes",
                wren / "artifacts/prime-field-formal-source"):
        if str(pth) not in sys.path:
            sys.path.insert(0, str(pth))
    import s4_quotientnative_lift as ql

    p, r = SECP_P, SECP_R
    G = (
        0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
        0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8,
    )
    Q = (
        0x90E6900A58D33393BC1097B5AED31F2E4E7CBD3E5466AF958665BC0121248483,
        0xD7319F127105F492FD15E009B103B4A83295722F28F07C95F9A5443EF8E77CE0,
    )
    lift = ql.QuotientNativeFrameLift(p, 0, 7, G, Q, r)
    _, av, bv, aw, bw = lift.quat
    forms = [
        [[int(av[f]) % r, int(aw[f]) % r],
         [int(bv[f]) % r, int(bw[f]) % r]]
        for f in range(4)
    ]
    lam = pow(2, (r - 1) // 3, r)
    H = [1, r - 1, lam, (r - lam) % r,
         (lam * lam) % r, (r - lam * lam) % r]
    F1 = lift._fdual(1, 0)[0]
    D = {}
    for c in H:
        Fc = lift._fdual(c, 0)[0]
        D[c] = [int(Fc[i]) * pow(int(F1[i]), -1, p) % p for i in range(3)]

    def det(m):
        return (m[0][0] * m[1][1] - m[0][1] * m[1][0]) % r

    def inv(m):
        di = pow(det(m), -1, r)
        return [[m[1][1] * di % r, (-m[0][1]) * di % r],
                [(-m[1][0]) * di % r, m[0][0] * di % r]]

    def mm(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(2)) % r
                 for j in range(2)] for i in range(2)]

    def scale(A, c):
        return [[A[i][j] * c % r for j in range(2)] for i in range(2)]

    pivot = next(f for f in range(4) if det(forms[f]) % r)
    invp = inv(forms[pivot])
    group = {}
    for q in range(4):
        for c in H:
            g = mm(invp, scale(forms[q], c))
            action = []
            ok = True
            for f in range(4):
                image = mm(forms[f], g)
                found = None
                for qq in range(4):
                    for cc in H:
                        if image == scale(forms[qq], cc):
                            found = (qq, cc)
                            break
                    if found is not None:
                        break
                if found is None:
                    ok = False
                    break
                action.append(found)
            if ok:
                group[(g[0][0], g[0][1], g[1][0], g[1][1])] = tuple(action)

    def mon_mult(comp, Dc):
        # monomial order used by s4_quotientnative_lift.quad_monomials
        mon = [(2, 2), (1, 2), (1, 1), (0, 2), (0, 1), (0, 0)]
        i, j = mon[comp]
        return Dc[i] * Dc[j] % p

    def act(tup, action):
        out = [None] * 4
        mult = 1
        for f, (qq, c) in enumerate(action):
            out[f] = tup[qq]
            mult = mult * mon_mult(tup[qq], D[c]) % p
        return tuple(out), mult

    # Exact K6/J sparsity on the public secp256k1 lift.
    import numpy as np
    K6 = np.asarray(lift.K6, dtype=object)
    J = K6[:, 2, :, :]
    k6_nonzeros = int(np.count_nonzero(K6))
    j_nonzeros = int(np.count_nonzero(J))
    j4_nonzeros = j_nonzeros ** 4

    # Verify the stabilizer action on frames at a few public plane points.
    covariance_failures = 0
    for point in ((1, 2), (3, 5), (1234567 % r, 89)):
        vals = []
        for f in range(4):
            a = (forms[f][0][0] * point[0] + forms[f][0][1] * point[1]) % r
            b = (forms[f][1][0] * point[0] + forms[f][1][1] * point[1]) % r
            vals.append([int(x) for x in lift._fdual(a, b)[0]])
        for key, action in group.items():
            a, b, c, d = key
            moved = ((a * point[0] + b * point[1]) % r,
                     (c * point[0] + d * point[1]) % r)
            actual = []
            for f in range(4):
                aa = (forms[f][0][0] * moved[0] + forms[f][0][1] * moved[1]) % r
                bb = (forms[f][1][0] * moved[0] + forms[f][1][1] * moved[1]) % r
                actual.append([int(x) for x in lift._fdual(aa, bb)[0]])
            pred = [None] * 4
            for f, (qq, c) in enumerate(action):
                pred[f] = [D[c][j] * vals[qq][j] % p for j in range(3)]
            if actual != pred:
                covariance_failures += 1

    all_idx = list(__import__("itertools").product(range(6), repeat=4))
    seen = set()
    nonzero = []
    for start in all_idx:
        if start in seen:
            continue
        orb = {start: 1}
        stack = [(start, 1)]
        zero = False
        while stack:
            cur, coef = stack.pop()
            for action in group.values():
                tgt, mul = act(cur, action)
                nc = coef * mul % p
                if tgt == cur and mul != 1:
                    zero = True
                if tgt not in orb:
                    orb[tgt] = nc
                    stack.append((tgt, nc))
                elif orb[tgt] != nc:
                    zero = True
        seen.update(orb)
        if not zero:
            nonzero.append(orb)
    return {
        "group_order": len(group),
        "covariance_points_checked": 3,
        "covariance_failures": covariance_failures,
        "K6_nonzeros": k6_nonzeros,
        "J_last_slice_nonzeros": j_nonzeros,
        "J_tensor4_nonzeros": j4_nonzeros,
        "J_support_first_indices": sorted({int(a) for a in range(6) if any(int(J[i, a, b]) for i in range(3) for b in range(6))}),
        "J_support_second_indices": sorted({int(b) for b in range(6) if any(int(J[i, a, b]) for i in range(3) for a in range(6))}),
        "tensor_dimension": 1296,
        "nonzero_orbits": len(nonzero),
        "surviving_entries": sum(len(o) for o in nonzero),
        "forced_zero_entries": 1296 - sum(len(o) for o in nonzero),
        "orbit_sizes": sorted(len(o) for o in nonzero),
    }



def k6_sparse_control() -> dict:
    """Execute the sparse J=K[:,2] identity on public secp256k1 frames."""
    wren = ROOT.parent / "wren-keel"
    for pth in (wren / "scripts", wren / "prototypes",
                wren / "artifacts/prime-field-formal-source"):
        if str(pth) not in sys.path:
            sys.path.insert(0, str(pth))
    import s4_quotientnative_lift as ql
    import numpy as np

    p, r = SECP_P, SECP_R
    G = (
        0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
        0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8,
    )
    Q = (
        0x90E6900A58D33393BC1097B5AED31F2E4E7CBD3E5466AF958665BC0121248483,
        0xD7319F127105F492FD15E009B103B4A83295722F28F07C95F9A5443EF8E77CE0,
    )
    lift = ql.QuotientNativeFrameLift(p, 0, 7, G, Q, r)
    K6 = np.asarray(lift.K6, dtype=object)
    J = K6[:, 2, :, :]
    def v2(frame):
        return ql.quad_monomials(frame, (0, 0, 0), p)[0]

    def sparse_j(u, v):
        out = [0, 0, 0]
        for a in range(3):
            for i in range(6):
                for j in range(6):
                    coef = int(J[a, i, j]) % p
                    if coef:
                        out[a] = (out[a] + coef * u[i] * v[j]) % p
        return out

    mismatches = 0
    checked = 0
    for u, v in ((1, 2), (3, 5), (6, 7), (11, 13), (r - 2, 9)):
        Fu = lift._fdual(u, 0)[0]
        Fv = lift._fdual(v, 0)[0]
        got = sparse_j(v2(Fu), v2(Fv))
        Fp = lift._fdual((u + v) % r, 0)[0]
        Fm = lift._fdual((u - v) % r, 0)[0]
        want = [int(Fp[a]) * int(Fm[2]) % p for a in range(3)]
        # J=K[:,2] returns F(u+v) * C_{u-v}; C_{u-v}[2] is the
        # second coordinate of the frame, not the third.  Use the
        # K-law directly: J(V(Fu),V(Fv))[a] = F(u+v)[a]*F(u-v)[2].
        want = [int(Fp[a]) * int(Fm[2]) % p for a in range(3)]
        mismatches += sum(int(got[a] != want[a]) for a in range(3))
        checked += 1
    return {
        "checked_pairs": checked,
        "mismatches": mismatches,
        "exact": mismatches == 0,
        "J_nonzeros": int(np.count_nonzero(J)),
        "J_tensor4_nonzeros": int(np.count_nonzero(J)) ** 4,
    }


def sparse_tile_control() -> dict:
    """Execute the K6-sparse 405 tile contraction against a direct p67 oracle."""
    case = adv.input_case(ART, True)
    p, r, seed, K, L = case
    at, _ = adv.reference_rows(p, r, seed, K)
    pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]

    def v2(F):
        return [int(F[i]) * int(F[j]) % p for i, j in pairs]

    def dv2(F, dF):
        return [
            (int(dF[i]) * int(F[j]) + int(F[i]) * int(dF[j])) % p
            for i, j in pairs
        ]

    def sparse_j(Vu, Vv):
        out = []
        for row in K:
            out.append(sum(c * Vu[i] * Vv[j] for i, j, c in row) % p)
        return out

    def sparse_tile_405(s0, h0, u, v):
        inv2 = pow(2, -1, r)
        inv2p = pow(2, -1, p)
        out = [0] * 405
        for x in range(u):
            for y in range(v):
                gs = [((a * s0 + b * h0) % r) * inv2 % r for a, b in L]
                Us = [(gs[i] + L[i][0] * x) % r for i in range(4)]
                Ws = [(gs[i] + L[i][1] * y) % r for i in range(4)]
                js = []
                djs = []
                R = 1
                for i in range(4):
                    Fu, dFu = at(Us[i])
                    Fw, dFw = at(Ws[i])
                    Vu, Vv = v2(Fu), v2(Fw)
                    dVu, dVv = dv2(Fu, dFu), dv2(Fw, dFw)
                    js.append(sparse_j(Vu, Vv))
                    djs.append([
                        (a + b) % p
                        for a, b in zip(
                            sparse_j(dVu, Vv), sparse_j(Vu, dVv)
                        )
                    ])
                    R = R * pow(int(at((Us[i] - Ws[i]) % r)[0][2]), -1, p) % p
                for tup in __import__("itertools").product(range(3), repeat=4):
                    idx = tup[0] + 3 * tup[1] + 9 * tup[2] + 27 * tup[3]
                    val = R
                    for i in range(4):
                        val = val * int(js[i][tup[i]]) % p
                    out[idx] = (out[idx] + val) % p
                    for j in range(4):
                        dv = R * int(djs[j][tup[j]]) % p
                        for i in range(4):
                            if i != j:
                                dv = dv * int(js[i][tup[i]]) % p
                        out[81 * (j + 1) + idx] = (
                            out[81 * (j + 1) + idx] + dv * inv2p
                        ) % p
        return out

    def direct_405(s, h):
        fs = [at((a * s + b * h) % r) for a, b in L]
        out = [0] * 405
        for ch in range(5):
            chosen = [
                fs[i][1] if ch and i == ch - 1 else fs[i][0]
                for i in range(4)
            ]
            for tup in __import__("itertools").product(range(3), repeat=4):
                idx = tup[0] + 3 * tup[1] + 9 * tup[2] + 27 * tup[3]
                val = 1
                for i in range(4):
                    val = val * int(chosen[i][tup[i]]) % p
                out[81 * ch + idx] = val
        return out

    u = v = 2
    sparse = sparse_tile_405(0, 0, u, v)
    direct = [0] * 405
    for x in range(u):
        for y in range(v):
            dv = direct_405(x, y)
            direct = [(a + b) % p for a, b in zip(direct, dv)]
    mismatches = sum(a != b for a, b in zip(sparse, direct))
    return {
        "control": "p67/r73 2x2 no-wrap tile",
        "tile_points": u * v,
        "outputs": 405,
        "mismatches": mismatches,
        "exact": mismatches == 0,
        "uses_1296_matrix": False,
    }

def main() -> None:
    p, r = SECP_P, SECP_R
    # Canonical advisor boxes for the no-wrap real secp interval.
    c, d, tags = adv.boxes(r, N)
    atoms = adv.atomize(tags, r)
    n_can = 11 << 42
    m_can = sum(ceildiv(b - a, n_can) for a, b, _ in atoms)
    u_can = sum((b - a) % n_can == 1 for a, b, _ in atoms)
    scatter_can = sum(len(w) * ceildiv(b - a, n_can)
                      for a, b, w in atoms)
    active_can = len({i for a, b, w in atoms for i, _ in w})
    b_can = max(1, n_can // 1296)
    can = schedule_dim(p, r, n_can, 11, b_can, m_can, u_can, r,
                       scatter_can, active_can, D=1296, out_width=405)

    # Direct single-box no-wrap [0,N) path (smallest no-wrap H0 input).
    direct_dense = best_direct_schedule(p, r, N, D=1296, out_width=405)
    direct_199 = best_direct_schedule(p, r, N, D=199, out_width=405)
    direct_55 = best_direct_schedule(p, r, N, D=55, out_width=405)
    direct_37 = best_direct_schedule(p, r, N, D=37, out_width=37)

    stabilizer = secp_stabilizer_orbits()
    sparse_control = k6_sparse_control()
    tile_control = sparse_tile_control()

    # Existing component dimensions.
    k6_nonzeros = stabilizer["K6_nonzeros"]
    j_nonzeros = stabilizer["J_last_slice_nonzeros"]
    j4_nonzeros = stabilizer["J_tensor4_nonzeros"]
    quotient = {
        "H16": {"blocks": 61, "singleton_width": 33, "merge_width": 37,
                "merge_blocks": 4, "state_width": 57 * 33 + 4 * 37,
                "decoder_shape": [405, 37]},
        "H40": {"blocks": 137, "singleton_width": 33, "merge_width": 37,
                "merge_blocks": 4, "state_width": 133 * 33 + 4 * 37,
                "decoder_shape": [405, 37]},
    }
    radix = {
        "degrees": [2, 4, 8, 16, 32, 64],
        "per_factor": [6, 12, 24, 48, 96, 192],
        "four_factor": [x ** 4 for x in [6, 12, 24, 48, 96, 192]],
    }
    result = {
        "task": "s67-puzzle70-secp256k1-algebraic",
        "scope": "no-wrap real secp256k1 H0 matrix schedule and component collapse",
        "instance": {
            "p": hex(p), "r": hex(r), "N": str(N),
            "N_lt_r": N < r,
            "interval_pairs": str(N * N),
            "interval_pairs_log2": math.log2(N * N),
            "baseline_updates": BASELINE_UPDATES,
            "baseline_log2": math.log2(BASELINE_UPDATES),
            "ceiling": CEILING,
        },
        "advisor_canonical_no_wrap": {
            "tags": len(tags), "atoms": len(atoms),
            "max_atom_bits": max(b - a for a, b, _ in atoms).bit_length(),
            "m": m_can, "singletons": u_can,
            "scatter": scatter_can, "active_bins": active_can,
            "schedule": can,
        },
        "direct_single_box_no_wrap": {
            "atoms": 1,
            "dense_1296": direct_dense,
            "collapsed_199": direct_199,
            "collapsed_55": direct_55,
            "quotient_37": direct_37,
            "best_path": "direct_single_box_quotient_37",
            "best_total": direct_37["total"],
            "best_log2": direct_37["log2_total"],
            "explicit_H0_total": N * N,
            "explicit_H0_log2": math.log2(N * N),
        },
        "components": {
            "K6_sparse_control": sparse_control,
            "sparse_tile_control": tile_control,
            "K6": {
                "K6_nonzeros": k6_nonzeros,
                "J_last_slice_nonzeros": j_nonzeros,
                "J_tensor4_nonzeros": j4_nonzeros,
                "J_support_first_indices": stabilizer["J_support_first_indices"],
                "J_support_second_indices": stabilizer["J_support_second_indices"],
            },
            "quotient_decoder": quotient,
            "radix_state": radix,
            "stabilizer": stabilizer,
        },
        "collapse_reading": {
            "dense_operand_dimension": 1296,
            "stabilizer_surviving_entries": stabilizer["surviving_entries"],
            "stabilizer_orbits": stabilizer["nonzero_orbits"],
            "quotient_state_width_H16": quotient["H16"]["state_width"],
            "quotient_state_width_H40": quotient["H40"]["state_width"],
            "note": (
                "The 24-element stabilizer reduces the symmetric 1296-entry "
                "moment to 199 entries in 55 orbits; the quotient decoder "
                "reduces a block output to 33/37 state coordinates.  The "
                "collapsed schedules use D=199/55/37 as stage-model "
                "operands; they are not executed full H0 runs."
            ),
        },
        "comparison": {
            "explicit_H0_log2": math.log2(N * N),
            "dense_direct_log2": direct_dense["log2_total"],
            "collapsed_199_log2": direct_199["log2_total"],
            "collapsed_55_log2": direct_55["log2_total"],
            "quotient_37_log2": direct_37["log2_total"],
            "best_minus_explicit_log2": direct_37["log2_total"] - math.log2(N * N),
            "best_minus_baseline_log2": direct_37["log2_total"] - math.log2(BASELINE_UPDATES),
            "beats_explicit_H0": direct_37["total"] < N * N,
            "beats_baseline": direct_37["total"] < BASELINE_UPDATES,
            "advisor_canonical_log2": can["log2_total"],
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
