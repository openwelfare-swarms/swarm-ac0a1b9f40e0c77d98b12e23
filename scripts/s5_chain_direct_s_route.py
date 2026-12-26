#!/usr/bin/env python3
"""Composed actual-frame route: direct 33-state Psi, O(r) labels, Q(Z) quotient.

This is the #7723 priority route.  It:
  1. generates the actual public frames and the 33-coordinate direct Psi state;
  2. executes the phase-free O(r) factorized three-label route on those actual
     frames and recovers D/dD/t_hat;
  3. replays the exact quadratic quotient recurrence Z(mu*x)=Q(Z(x)) and
     decomposes Psi into its Gamma-orbit block contributions;
  4. tests the first constant affine block recurrences on those contributions
     and records the first missing transition;
  5. keeps the #7705 pair-interface and #7715 moment-closure checks as
     diagnostic seam tests, not as the primary route.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CHAIR = ROOT.parent / "majorplayer-chair"
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "artifacts/prime-field-formal-source"))

import check_formal as cf  # noqa: E402
import s5_label_factorization as lf  # noqa: E402
import s5_fourpoint_matrix_circuit as fp  # noqa: E402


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

COORDS = json.loads(
    (CHAIR / "artifacts/finite-ring-tables-67-313-16693/coordinates33.json").read_text()
)
LABEL_ROWS = json.loads(
    (CHAIR / "artifacts/finite-ring-tables-67-313-16693/label_rows.json").read_text()
)["pairs"]


class CountF2(lf.base.F2):
    """F2 field with exact call counters for the label-circuit ledger."""

    def __init__(self, p: int, nr: int):
        super().__init__(p, nr)
        self.mul_calls = 0
        self.add_calls = 0
        self.scale_calls = 0
        self.inv_calls = 0

    def add(self, a, b):
        self.add_calls += 1
        return super().add(a, b)

    def sub(self, a, b):
        self.add_calls += 1
        return super().sub(a, b)

    def mul(self, a, b):
        self.mul_calls += 1
        return super().mul(a, b)

    def scale(self, a, b):
        self.scale_calls += 1
        return super().scale(a, b)

    def inv(self, a):
        self.inv_calls += 1
        return super().inv(a)


def log2_exactish(x: int) -> float:
    if x <= 0:
        return float("-inf")
    bits = x.bit_length()
    if bits <= 1023:
        return math.log2(x)
    return bits - 60 + math.log2(x >> (bits - 60))


def frame_and_K(case: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray, json.RawMessage]:
    p, A, B, P, r = case["p"], case["A"], case["B"], case["P"], case["r"]
    C, dC = cf.frames(p, A, B, P, r)
    F = np.array(C, dtype=np.int64) % p
    dF = np.array(dC, dtype=np.int64) % p
    fixture = fp.load_fixture(
        "p67" if case["stem"] == "67_73" else "p313" if case["stem"] == "313_349" else "p15"
    )
    K = fixture["K"]
    # Actual fixture frames and public check_formal frames must coincide.
    if not np.array_equal(F, fixture["F"]) or not np.array_equal(dF, fixture["D"]):
        raise AssertionError(f"actual-frame mismatch for {case['stem']}")
    raw = json.loads(
        (CHAIR / "artifacts/finite-ring-tables-67-313-16693"
         / f"table_{case['stem']}.json").read_text()
    )
    return F, dF, K, raw


def build_actual_context(case: dict, F: np.ndarray, dF: np.ndarray) -> dict:
    """Build the public label context directly on the actual frames."""
    p, A, B, P, r = case["p"], case["A"], case["B"], case["P"], case["r"]
    lf.base.norm_W = lf.route.fast_norm_w
    Ff = lf.base.make_F2(p)
    e3 = lf.route._algebraic_e3_points_fast(p, A, B)
    U, V = next((U, V) for U in e3 for V in e3 if U[0] != V[0])
    WV = lf.route.fast_norm_w(Ff, A, B, V)
    h0 = [Ff.sub(Ff.zero(), U[0]), Ff.one(), Ff.zero()]
    hs = [
        h0,
        lf.base.matvec(Ff, WV, h0),
        lf.base.matvec(Ff, WV, lf.base.matvec(Ff, WV, h0)),
    ]
    _, av, bv, aw, bw = lf.base.quat_basis(r)
    v = [(av[i] + bv[i]) % r for i in range(4)]
    w = [(aw[i] + bw[i]) % r for i in range(4)]
    groups = lf.pair_partition(v, w, r)
    group_data = lf.group_data(v, w, r, groups)
    basis, lll_steps = lf.sb.plane_lattice_basis(v, w, r)
    candidates = lf.sb.norm_r_vectors(basis, r)
    q = candidates[0]
    cols, cols_ok = lf.sb.B_from_q(q)
    specs, aux = lf.labels_for(cols, p)
    return {
        "p": p,
        "r": r,
        "F": Ff,
        "C": [tuple(map(int, row)) for row in F],
        "dC": [tuple(map(int, row)) for row in dF],
        "hs": hs,
        "groups": groups,
        "group_data": group_data,
        "q": q,
        "cols": cols,
        "cols_ok": cols_ok,
        "specs": specs,
        "aux": aux,
        "lll_steps": lll_steps,
        "norm_candidates": len(candidates),
    }


def phase_free_labels(ctx: dict) -> tuple[tuple, dict[str, int]]:
    """Exact label factorization on actual frames; phase table is identically 1."""
    counted = CountF2(ctx["p"], ctx["F"].nr)
    ctx = dict(ctx)
    ctx["F"] = counted
    phases = [[1] * ctx["r"] for _ in ctx["group_data"]]
    results = [lf.factor_one(ctx, spec, phases) for spec in ctx["specs"]]
    values = [row[0] for row in results]
    F = counted
    p = ctx["p"]
    c = values[0]
    dd0, prod1, svec, idx_s = ctx["aux"]
    alpha = F.mul(values[1], F.inv((ctx["cols"][0][dd0] % p, 0)))
    beta = F.mul(values[2], F.inv((prod1 * svec[idx_s] % p, 0)))
    counts = {
        "label_terms": 6 * ctx["r"],
        "f2_mul_calls": counted.mul_calls,
        "f2_add_sub_calls": counted.add_calls,
        "f2_scale_calls": counted.scale_calls,
        "f2_inv_calls": counted.inv_calls,
        "f2_field_ops": counted.mul_calls + counted.add_calls + counted.scale_calls,
        "base_mul_upper": 5 * counted.mul_calls,
        "base_add_upper": 2 * counted.add_calls + 2 * counted.scale_calls,
    }
    return (c, alpha, beta), counts


def direct_psi33(
    F: np.ndarray,
    dF: np.ndarray,
    p: int,
    r: int,
    lam: int,
    omega: int,
) -> tuple[list[int], dict[str, int]]:
    """Direct 33-coordinate Psi state from the actual frames."""
    W = [[int(F[x, c]) for x in range(r)] for c in range(3)] + [
        [int(dF[x, c]) for x in range(r)] for c in range(3)
    ]
    half = (r - 1) // 2
    state: list[int] = []
    muls = adds = 0
    for entry in COORDS["inner_specs"]:
        total = 0
        for scale, (i, j, k) in entry:
            value = 0
            for x in range(1, half + 1):
                value = (
                    value
                    + W[i][x] * W[j][(omega * x) % r] * W[k][(omega * omega * x) % r]
                ) % p
                muls += 2
                adds += 1
            if scale != 1:
                value = scale * value % p
                muls += 1
            total = (total + value) % p
            adds += 1
        total = 2 * total % p
        muls += 1
        if len(state) == 3:
            total = (total + 1) % p
            adds += 1
        state.append(total)
    for entry in COORDS["outer_specs"]:
        i, (j, k, l) = entry
        value = 0
        for x in range(1, half + 1):
            value = (
                value
                + W[i][(lam * x) % r] * W[j][x] * W[k][x] * W[l][x]
            ) % p
            muls += 3
            adds += 1
        total = 2 * value % p
        muls += 1
        if entry in ([2, [2, 2, 2]], [4, [2, 2, 2]]):
            total = (total + 1) % p
            adds += 1
        state.append(total)
    return state, {
        "half_index_terms": half,
        "state_words": 33,
        "field_mul": muls,
        "field_add_sub": adds,
        "field_ops": muls + adds,
        "peak_words": 6 * r + 33,
    }


def k_terms(K: np.ndarray, p: int) -> list[tuple[int, int, int, int, int]]:
    terms = []
    for j in range(3):
        for k in range(3):
            for mi in range(6):
                for ni in range(6):
                    value = int(K[j, k, mi, ni]) % p
                    if value:
                        terms.append((j, k, mi, ni, value))
    return terms


def q_step(Z: np.ndarray, terms: list[tuple[int, int, int, int, int]], p: int) -> np.ndarray:
    J = np.array([-1, -1, 1], dtype=np.int64)
    out = np.zeros((3, 3), dtype=np.int64)
    for j, k, mi, ni, coeff in terms:
        a, b = fp.PAIR[mi]
        c, e = fp.PAIR[ni]
        out[j, k] = (out[j, k] + coeff * Z[a, c] % p * Z[b, e]) % p
    out = out * J[None, :] % p
    return out


def verify_q_recurrence(
    F: np.ndarray,
    K: np.ndarray,
    p: int,
    r: int,
    lam: int,
    sample_all: bool = True,
) -> dict:
    mu = (1 + lam) % r
    terms = k_terms(K, p)
    xs = range(r) if sample_all else [pow(mu, j, r) for j in range((r - 1) // 12)]
    mismatches = 0
    checked = 0
    mul = add = 0
    for x in xs:
        Z = np.outer(F[x], F[(lam * x) % r]) % p
        got = q_step(Z, terms, p)
        want = np.outer(F[(mu * x) % r], F[(lam * mu * x) % r]) % p
        mismatches += int(np.count_nonzero(got != want))
        checked += 1
        mul += 2 * len(terms)
        add += len(terms)
    return {
        "x_checked": checked,
        "all_x": bool(sample_all),
        "q_mismatches": mismatches,
        "full_step_mul": 42,
        "full_step_add_sub": 27,
        "replay_mul_terms": mul,
        "replay_add_terms": add,
    }


def gamma_blocks(
    F: np.ndarray,
    dF: np.ndarray,
    p: int,
    r: int,
    lam_state: int,
    lam_q: int,
    omega: int,
) -> tuple[np.ndarray, int, dict[str, int]]:
    """Gamma-orbit contributions to the 33-state, ordered by mu."""
    group = sorted(
        {pow(lam_q, a, r) * pow(omega, b, r) % r for a in range(4) for b in range(3)}
    )
    W = [[int(F[x, c]) for x in range(r)] for c in range(3)] + [
        [int(dF[x, c]) for x in range(r)] for c in range(3)
    ]
    m = (r - 1) // 12
    mu = (1 + lam_q) % r
    rows = []
    x0 = 1
    muterm = 0
    addterm = 0
    for _ in range(m):
        vec = []
        for entry in COORDS["inner_specs"]:
            s = 0
            for g in group:
                xx = g * x0 % r
                v = 0
                for scale, (i, j, k) in entry:
                    v += scale * W[i][xx] * W[j][(omega * xx) % r] * W[k][(omega * omega * xx) % r]
                    muterm += 3
                    addterm += 1
                s += v
                addterm += 1
            vec.append(s % p)
        for entry in COORDS["outer_specs"]:
            i, (j, k, l) = entry
            s = 0
            for g in group:
                xx = g * x0 % r
                s += W[i][(lam_state * xx) % r] * W[j][xx] * W[k][xx] * W[l][xx]
                muterm += 3
                addterm += 1
            vec.append(s % p)
        rows.append(vec)
        x0 = x0 * mu % r
    return np.array(rows, dtype=np.int64) % p, m, {
        "gamma_size": len(group),
        "quotient_m": m,
        "contribution_mul_terms": muterm,
        "contribution_add_terms": addterm,
        "contribution_words": m * 33,
    }


def affine_block_fit(C: np.ndarray, order: int, p: int) -> dict:
    m, width = C.shape
    if m <= order:
        return {"order": order, "defined": False, "rows": 0, "residuals": 0}
    A = []
    B = []
    for j in range(m - order):
        row = []
        for k in range(order):
            row.extend(int(v) for v in C[j + k])
        row.append(1)
        A.append(row)
        B.append(C[j + order])
    A = np.array(A, dtype=np.int64) % p
    B = np.array(B, dtype=np.int64) % p
    # Exact least-squares over F_p through normal equations; this is a
    # coefficient-discovery charge, not part of the runtime transition.
    n = A.shape[1]
    M = np.concatenate([(A.T @ A) % p, (A.T @ B) % p], axis=1)
    rank = 0
    pivots = []
    for col in range(n):
        nz = np.flatnonzero(M[rank:, col])
        if not len(nz):
            continue
        piv = rank + int(nz[0])
        M[[rank, piv]] = M[[piv, rank]]
        inv = pow(int(M[rank, col]), p - 2, p)
        M[rank] = M[rank] * inv % p
        factors = M[:, col].copy()
        factors[rank] = 0
        nz2 = np.flatnonzero(factors)
        if len(nz2):
            M[nz2] = (M[nz2] - factors[nz2, None] * M[rank]) % p
        pivots.append(col)
        rank += 1
    sol = np.zeros((n, B.shape[1]), dtype=np.int64)
    sol[pivots] = M[:rank, n:]
    residuals = np.count_nonzero((A @ sol - B) % p)
    return {
        "order": order,
        "defined": True,
        "rows": int(A.shape[0]),
        "features": int(n),
        "rank": rank,
        "residuals": int(residuals),
        "fit_memory_words": int(n * B.shape[1] + m * width),
    }


def pair_interface_diagnostic(
    case: dict,
    F: np.ndarray,
    dF: np.ndarray,
    K: np.ndarray,
    raw: dict,
) -> dict:
    p, r = case["p"], case["r"]
    L = [tuple(x) for x in raw["L_normalized"]]
    lam = next(v for v in range(1, r) if v * v % r == r - 1)
    # Q_L = sum_i L_i^2.
    c_s2 = sum(a * a for a, b in L) % r
    c_st = 2 * sum(a * b for a, b in L) % r
    c_t2 = sum(b * b for a, b in L) % r
    # Pair-interface aligned forms (x+y, x-y, x+lam*y, x-lam*y).
    aligned = [(1, 1), (1, r - 1), (1, lam), (1, (-lam) % r)]
    from itertools import permutations

    def cr_orbit(forms):
        out = set()
        for a, b, c, d in permutations(range(4)):
            det = lambda i, j: (forms[i][0] * forms[j][1] - forms[i][1] * forms[j][0]) % r
            num = det(a, c) * det(b, d) % r
            den = det(a, d) * det(b, c) % r
            if den:
                out.add(num * pow(den, -1, r) % r)
        return sorted(out)

    actual_cr = cr_orbit(L)
    aligned_cr = cr_orbit(aligned)
    seam: dict[str, object] = {
        "Q_L_coefficients": [c_s2, c_st, c_t2],
        "Q_L_is_zero": c_s2 == c_st == c_t2 == 0,
        "actual_cross_ratio_orbit": actual_cr,
        "aligned_cross_ratio_orbit": aligned_cr,
        "alignment_intersection": sorted(set(actual_cr) & set(aligned_cr)),
        "aligned_forms_equivalent": bool(set(actual_cr) & set(aligned_cr)),
    }
    if r <= 349:
        # Exact collision witness: C(M,N) with the pair-interface moments is
        # not the actual L-target unless the forms are aligned.
        a, b = map(int, raw["L_normalized"][2])
        c, d = map(int, raw["L_normalized"][3])
        v = np.stack([F[:, i] * F[:, j] % p for i, j in fp.PAIR], axis=1) % p
        M = v.T @ v % p
        N = v.T @ v[(lam * np.arange(r)) % r] % p
        flat = K.reshape(9, 36)
        moment = ((flat @ (np.kron(M, N) % p) % p) @ flat.T % p).reshape(3, 3, 3, 3)
        s = np.arange(r)[:, None]
        t = np.arange(r)[None, :]
        grid = np.broadcast_arrays(s, t, (a * s + b * t) % r, (c * s + d * t) % r)
        direct = np.einsum(
            "sti,stj,stk,stl->ijkl", *[F[g] for g in grid], optimize=True
        ) % p
        seam["C_M_N_mismatches"] = int(np.count_nonzero(moment != direct))
        seam["direct_S_nonzero"] = int(np.count_nonzero(direct))
    else:
        seam["C_M_N_mismatches"] = None
        seam["note"] = "p15 alignment/Q_L are exact; direct 405 S is the e41f8a0 retained oracle."
    # Aligned linear fallback ledger from the advisor's Section 7.
    mu = (1 + lam) % r
    order_mu = 1
    z = mu % r
    while z != 1:
        z = z * mu % r
        order_mu += 1
    c_cycles = 1 + (r - 1) // order_mu
    mul = 270 * r + 27 * c_cycles + 990 * (r - c_cycles) + 79704
    add = 258 * r + 981 * (r - c_cycles) + 71199
    seam["aligned_linear_fallback"] = {
        "cycles": c_cycles,
        "field_mul": mul,
        "field_add_sub": add,
        "field_ops": mul + add,
        "state_words": 6 * r + 2720,
        "inversions": 0,
    }
    return seam


def moment_closure_diagnostic(case: dict, F: np.ndarray, dF: np.ndarray, K: np.ndarray) -> dict:
    """#7715 diagnostic only, on the small fixtures; p15 values are the executed gcd trace."""
    p, r = case["p"], case["r"]
    key = case["stem"]
    if r > 349:
        return {
            "dimension": 16693,
            "g_degree": 0,
            "source": "executed closure.py data+invariant_generator; full 16693-square matrices not allocated",
            "field_mul_data_plus_gcd": 419801563,
            "field_add_data_plus_gcd": 279746355,
            "zero_tests": 16693,
            "gcd_wall_seconds": 50.19,
            "scope": "diagnostic only",
        }
    sys.path.insert(
        0,
        str(CHAIR / "artifacts/advisor-bundles/k-law-moment-closure"),
    )
    import closure

    K4 = [
        [
            [[int(K[i, j, m, n]) % p for n in range(6)] for m in range(6)]
            for j in range(3)
        ]
        for i in range(3)
    ]
    sysm = closure.system(
        p, r, K4, [int(x) for x in F[1]], [int(x) for x in dF[1]], full=False
    )
    return {
        "dimension": sysm["dimension"],
        "g_degree": r - sysm["dimension"],
        "field_mul": sysm["gates"][0],
        "field_add_sub": sysm["gates"][1],
        "zero_tests": sysm["gates"][2],
        "source": "closure.py system(full=False)",
        "scope": "diagnostic only",
    }


def run_case(key: str) -> dict:
    case = CASES[key]
    p, A, B, P, r = case["p"], case["A"], case["B"], case["P"], case["r"]
    F, dF, K, raw = frame_and_K(case)
    # Public target Q; the solver receives Q, while the fixture scalar is only
    # used by this verification harness to construct the test point.
    Q = lf.full._ec_mul(p, A, case["t"], P)
    t0 = time.perf_counter()
    ctx = build_actual_context(case, F, dF)
    labels, label_cost = phase_free_labels(ctx)
    ex = lf.sb.extract_B(p, A, P, Q, r)
    D, dD = lf.deep.analytic_dl(p, ex["cols"], labels[0], labels[1], labels[2])
    t_hat = lf.sb.recover_t_from_B(p, A, P, Q, r, ex["q"], ex["cols"])
    t_hat_ok = t_hat == case["t"] and lf.full._ec_mul(p, A, t_hat, P) == tuple(Q)
    wall = time.perf_counter() - t0
    lam_q = next(v for v in range(1, r) if v * v % r == r - 1)
    lam_state = int(raw["lambda"])
    omega = int(raw["omega_roots"][0])
    psi, psi_cost = direct_psi33(F, dF, p, r, lam_state, omega)
    stored = LABEL_ROWS[key]["state"]
    psi_mismatches = sum(int(a != int(b)) for a, b in zip(psi, stored))
    qcheck = verify_q_recurrence(F, K, p, r, lam_q, sample_all=True)
    blocks, m, block_cost = gamma_blocks(F, dF, p, r, lam_state, lam_q, omega)
    correction = np.zeros(33, dtype=np.int64)
    correction[3] = 1
    for idx, entry in enumerate(COORDS["outer_specs"]):
        if entry in ([2, [2, 2, 2]], [4, [2, 2, 2]]):
            correction[6 + idx] = 1
    block_sum_mismatches = int(np.count_nonzero((blocks.sum(axis=0) + correction) % p != np.array(psi) % p))
    recurrence_fits = [
        affine_block_fit(blocks, order, p) for order in (1, 2, 3)
    ] if m > 100 else []
    pair = pair_interface_diagnostic(case, F, dF, K, raw)
    moment = moment_closure_diagnostic(case, F, dF, K)
    D_zeros = sum(int(x == (0, 0)) for x in D)
    result = {
        "fixture": key,
        "p": p,
        "r": r,
        "A": A,
        "B": B,
        "P": list(P),
        "Q": list(Q),
        "target_t_verified_in_harness": case["t"],
        "status": "Verified" if (
            t_hat_ok and psi_mismatches == 0 and qcheck["q_mismatches"] == 0
            and block_sum_mismatches == 0
        ) else "Blocked",
        "mismatches": int(
            (0 if t_hat_ok else 1)
            + psi_mismatches
            + qcheck["q_mismatches"]
            + block_sum_mismatches
        ),
        "wall_seconds_route": wall,
        "direct_psi33": {
            "state_sha256": hashlib.sha256(
                json.dumps([int(x) for x in psi]).encode()
            ).hexdigest(),
            "stored_state_mismatches": psi_mismatches,
            "cost": psi_cost,
        },
        "labels": {
            "c": list(labels[0]),
            "alpha": list(labels[1]),
            "beta": list(labels[2]),
            "cost": label_cost,
        },
        "recovered_output": {
            "D_entries": len(D),
            "D_zero_entries": D_zeros,
            "dD_slots": sum(len(row) for row in dD),
            "t_hat": t_hat,
            "t_hat_ok": t_hat_ok,
            "extract_B_ec_adds": int(ex["ec_adds"]),
            "extract_B_ec_add_calls": int(ex["ec_add_calls"]),
            "extract_B_lll_steps": int(ex["lll_steps"]),
            "q": [int(x) for x in ex["q"]],
            "cols_ok": bool(ex["orth_ok"] and ex["q_in_plane"]),
        },
        "q_recurrence": qcheck,
        "gamma_block_decomposition": {
            "quotient_m": m,
            "sum_plus_corrections_mismatches": block_sum_mismatches,
            "cost": block_cost,
            "small_block_linear_fits": recurrence_fits,
            "first_missing_transition": (
                "The exact block transition is the nonlinear Q(Z) map; "
                "constant affine fits on the 33-vector Gamma contributions do not close at orders 1-3 on p15."
            ),
        },
        "pair_interface_diagnostic": pair,
        "moment_closure_diagnostic": moment,
    }
    # Total charged field work for the direct route (excluding independent
    # verification callbacks and the diagnostic moment closure).
    q_cycle_mul = m * 42
    q_cycle_add = m * 27
    total_field_upper = (
        label_cost["base_mul_upper"]
        + label_cost["base_add_upper"]
        + psi_cost["field_ops"]
        + q_cycle_mul
        + q_cycle_add
    )
    ops_per_r = total_field_upper / r
    log2_256_projection = 256.0 + math.log2(ops_per_r)
    result["total_direct_route_ledger"] = {
        "label_f2_ops": label_cost["f2_field_ops"],
        "label_base_upper_ops": label_cost["base_mul_upper"] + label_cost["base_add_upper"],
        "psi_field_ops": psi_cost["field_ops"],
        "q_replay_field_ops": qcheck["replay_mul_terms"] + qcheck["replay_add_terms"],
        "q_cycle_field_mul": q_cycle_mul,
        "q_cycle_field_add_sub": q_cycle_add,
        "q_cycle_field_ops": q_cycle_mul + q_cycle_add,
        "total_field_ops_upper": total_field_upper,
        "ops_per_r_upper": ops_per_r,
        "log2_256bit_field_ops_projection": log2_256_projection,
        "extract_B_ec_adds": int(ex["ec_adds"]),
        "extract_B_ec_add_calls": int(ex["ec_add_calls"]),
        "lll_steps": int(ex["lll_steps"]),
        "state_words": {"psi": 33, "q": 9, "labels": 3, "D_DdD": 81 + 324},
        "frame_words": 6 * r,
        "inversions": int(label_cost["f2_inv_calls"]),
    }
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fixture", choices=("p67", "p313", "p15"))
    parser.add_argument("--assert-zero", action="store_true")
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    keys = [args.fixture] if args.fixture else ["p67", "p313", "p15"]
    result = {
        "task": "s5-chain-direct-s-route",
        "priority": "direct actual-frame Psi/S + O(r) labels + Q(Z) Gamma quotient; moment/mask diagnostics only",
        "fixtures": {key: run_case(key) for key in keys},
    }
    mismatches = sum(v["mismatches"] for v in result["fixtures"].values())
    result["mismatches"] = mismatches
    if args.assert_zero and mismatches:
        raise SystemExit(json.dumps(result, sort_keys=True))
    text = json.dumps(result, sort_keys=True)
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(text)


if __name__ == "__main__":
    main()
