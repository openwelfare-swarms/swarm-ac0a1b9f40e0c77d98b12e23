#!/usr/bin/env python3
"""Address-modulated paired-readout slice test (s4-address-modulated-paired-readout).

Tests the advisor's affine-line slice theorem on actual frames:

  P_i = paired value map with first factor fixed to basis vector e_i,
  T_i = corresponding 405-output target map,
  T_i = (A + d_i B) P_i  for shared A, B and scalars d_i.

Domain used here is the address-weight space F_p^{r^2} indexed by the actual
lifted-kernel grid (h,j), paired by the exact 100538c involution
(h,j) <-> (h,-j).  Slot 0 is the first factor; fixing it to e_i means
(value, derivative) = (e_i, 0) at every point.  The paired value map has
m = 81*81 = 6561 coordinates (the exact 100538c paired value tensor); the
target map has 405 coordinates (81 value + 4*81 derivative).

Exact results:
  * p19/r13: rank(P_i)=169=r^2 (no kernel obstruction); explicit shared
    A,B and d=(1,2,3) satisfy T_i=(A+d_iB)P_i on the actual p19 frame, and the
    slice-level two-pair identity gives exact 405 parity for a constant first
    factor x.
  * p37/r31: rank(P_i)=729 < r^2=961 and rank([P_i;T_i])=837, so there is an
    exact witness v with P_i v=0 but T_i v!=0.  No A,B,d_i can exist.
  * p67/r73: same obstruction, rank(P_i)=729, rank([P_i;T_i])=837, with n=5329.
  * The actual lifted paired kernel is quadratic in the first factor
    (V2(X) is degree 2), not multilinear.  On p19 the true paired vector
    P_true(x) differs from the linear slice combination sum_i x_i P_i on the
    off-diagonal paired coordinates, and the literal two-pair formula with
    P_true fails 405 parity even though the slice-line decoders exist.

Controls:
  * 100538c synthetic p=103,r=17 rank-13 -> rank-14 obstruction reproduced.
  * Weight swap residual (d_j-d_i) B P_i v verified exactly on p19.

No Lp[1/2,O(1)], 100x or 256-bit claim.  Counts are reported explicitly:
  m=6561, 810m=5,314,410, C_P=21,756,276+3096*r (100538c naive lifted-kernel
  upper bound), so 2C_P+r+810m at p15 is 152,206,711 < r^2=278,656,249 but
  > the 108,676,212.51 100x threshold.  The theorem itself is refuted on p37/p67.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import resource
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np
from flint import nmod_mat

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import check_formal as cf
import geom_e2e_full as full
import s3_scalable_b as sb
import s4_delta_optimized_circuit as opt
import s4_lifted_kernel_separation as lifted

CURVES = opt.CURVES[:3]  # p19/r13, p37/r31, p67/r73 (exact full slice tests)
M_PAIRED = 81 * 81
OUTPUTS = 405
ADVISOR_SESSION = (
    "/home/majorplayer/.codex/sessions/2026/12/22/"
    "rollout-2026-12-22T02-56-09-01a298e3-64d4-7b80-99ff-15b1407a67e2.jsonl"
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def _vec_sha256(v: np.ndarray) -> str:
    return _sha256_bytes(np.asarray(v, dtype=np.int64).tobytes())


def _rref_rank(M: np.ndarray, p: int) -> int:
    return int(nmod_mat([[int(x) for x in row] for row in M], p).rref()[1])


def _c_p_lifted_naive(r: int) -> int:
    """100538c naive lifted value-kernel multiplication count (one evaluation)."""
    # 4 stages of K4 apply: 1296^2 + 36*(419904+104976+26244+6561).
    k4 = 1296 * 1296 + 36 * (419904 + 104976 + 26244 + 6561)
    # Two 4-fold 6-vector outer sums X(h),Y(j): 1548 muls each per address.
    return int(k4 + 2 * 1548 * r)


def _grid_arrays(p, r, C, dC, v, w):
    n = r * r
    hh = np.repeat(np.arange(r, dtype=np.int64), r)
    jj = np.tile(np.arange(r, dtype=np.int64), r)
    u1 = [((hh * int(v[f]) + jj * int(w[f])) % r) for f in range(4)]
    u2 = [((hh * int(v[f]) - jj * int(w[f])) % r) for f in range(4)]
    V1 = np.empty((4, 3, n), dtype=np.int64)
    V2 = np.empty((4, 3, n), dtype=np.int64)
    D1 = np.empty((4, 3, n), dtype=np.int64)
    D2 = np.empty((4, 3, n), dtype=np.int64)
    for f in range(4):
        V1[f] = C[u1[f]].T % p
        V2[f] = C[u2[f]].T % p
        D1[f] = dC[u1[f]].T % p
        D2[f] = dC[u2[f]].T % p
    return {"n": n, "hh": hh, "jj": jj, "u1": u1, "u2": u2,
            "V1": V1, "V2": V2, "D1": D1, "D2": D2}


def _build_slice(g, i, p, r):
    """P_i (729 x r^2) and T_i (405 x r^2) for slot0=(e_i,0), slot1-3 actual."""
    n = g["n"]
    V1, V2, D1 = g["V1"], g["V2"], g["D1"]
    # 27 active value outputs for slot0 coordinate i: (c1,c2,c3) in 3^3.
    a1 = []
    a2 = []
    for c1, c2, c3 in product(range(3), repeat=3):
        v1 = V1[1, c1] * V1[2, c2] % p
        v1 = v1 * V1[3, c3] % p
        v2 = V2[1, c1] * V2[2, c2] % p
        v2 = v2 * V2[3, c3] % p
        a1.append(v1)
        a2.append(v2)
    a1 = np.stack(a1, axis=0) % p  # 27 x n
    a2 = np.stack(a2, axis=0) % p
    # Paired value matrix: rows indexed by (a,b) in 27 x 27.
    P729 = (a1[:, None, :] * a2[None, :, :]).reshape(729, n) % p
    # Full 405 target vector at each grid point.
    T405 = np.zeros((OUTPUTS, n), dtype=np.int64)
    for t in range(27):
        T405[i * 27 + t] = a1[t]
    for ds in (1, 2, 3):
        for t, (c1, c2, c3) in enumerate(product(range(3), repeat=3)):
            cs = (c1, c2, c3)
            prod = np.ones(n, dtype=np.int64)
            for f, c in zip(range(1, 4), cs):
                arr = D1[f, c] if (f == ds) else V1[f, c]
                prod = prod * arr % p
            T405[81 + ds * 81 + i * 27 + t] = prod
    active_val_coords = [i * 27 + t for t in range(27)]
    paired_full_indices = [
        x * 81 + y for x in active_val_coords for y in active_val_coords
    ]
    return {
        "i": int(i),
        "P729": P729,
        "T405": T405,
        "paired_full_indices": paired_full_indices,
        "active_target_rows": [idx for idx in range(OUTPUTS) if np.any(T405[idx])],
    }


def _full_paired_matrix(P729, paired_full_indices, n):
    P = np.zeros((M_PAIRED, n), dtype=np.int64)
    P[paired_full_indices, :] = P729
    return P


def _direct_slot0_constant(p, r, C, dC, v, w, x):
    """Independent direct 405 vector for constant slot0=(x,0), slots1-3 actual."""
    g = _grid_arrays(p, r, C, dC, v, w)
    n = g["n"]
    V1, D1 = g["V1"], g["D1"]
    x = np.asarray(x, dtype=np.int64) % p
    out = np.zeros(OUTPUTS, dtype=np.int64)
    for c0 in range(3):
        for c1, c2, c3 in product(range(3), repeat=3):
            t = c1 * 9 + c2 * 3 + c3
            base = x[c0] * V1[1, c1] % p
            base = base * V1[2, c2] % p
            base = base * V1[3, c3] % p
            out[c0 * 27 + t] = int(base.sum() % p)
            for ds in (1, 2, 3):
                cs = (c1, c2, c3)
                prod = np.full(n, x[c0], dtype=np.int64)
                for f, c in zip(range(1, 4), cs):
                    arr = D1[f, c] if (f == ds) else V1[f, c]
                    prod = prod * arr % p
                out[81 + ds * 81 + c0 * 27 + t] = int(prod.sum() % p)
    return out


def _true_paired_vector(g, p, x, d_mod=None):
    """Full 6561 paired value vector for constant slot0=x (optionally d*x)."""
    x = np.asarray(x, dtype=np.int64) % p
    if d_mod is not None:
        x = x * np.asarray(d_mod, dtype=np.int64) % p
    V1, V2 = g["V1"], g["V2"]
    n = g["n"]
    # 81 value outputs for slot0=x, slots1-3 actual.
    A1 = np.empty((81, n), dtype=np.int64)
    A2 = np.empty((81, n), dtype=np.int64)
    for c0 in range(3):
        for c1, c2, c3 in product(range(3), repeat=3):
            t = c0 * 27 + c1 * 9 + c2 * 3 + c3
            v1 = np.full(n, x[c0], dtype=np.int64)
            v2 = np.full(n, x[c0], dtype=np.int64)
            v1 = v1 * V1[1, c1] % p
            v1 = v1 * V1[2, c2] % p
            v1 = v1 * V1[3, c3] % p
            v2 = v2 * V2[1, c1] % p
            v2 = v2 * V2[2, c2] % p
            v2 = v2 * V2[3, c3] % p
            A1[t] = v1
            A2[t] = v2
    # Sum outer(A1[:,m], A2[:,m]) over m: A1 @ A2.T.
    return (A1 @ A2.T) % p


def _kernel_witness(P: np.ndarray, T: np.ndarray, p: int):
    """Find exact v with P v=0 mod p and T v != 0 mod p, if rank increases."""
    R, rk = nmod_mat([[int(x) for x in row] for row in P], p).rref()
    Rn = np.array([[int(R[i, j]) for j in range(P.shape[1])] for i in range(rk)],
                  dtype=np.int64) if rk else np.zeros((0, P.shape[1]), dtype=np.int64)
    pivot_cols = []
    for r0 in range(rk):
        nz = np.flatnonzero(Rn[r0])
        pivot_cols.append(int(nz[0]))
    pivot_set = set(pivot_cols)
    free_cols = [c for c in range(P.shape[1]) if c not in pivot_set]
    for f in free_cols:
        v = np.zeros(P.shape[1], dtype=np.int64)
        v[f] = 1
        for r0, pc in enumerate(pivot_cols):
            v[pc] = (-int(Rn[r0, f])) % p
        Pv = (P @ v) % p
        Tv = (T @ v) % p
        if np.any(Pv):
            raise AssertionError("constructed kernel vector not in ker(P)")
        if np.any(Tv):
            return {
                "found": True,
                "free_col": int(f),
                "kernel_dimension": int(P.shape[1] - rk),
                "witness_nonzero_coords": int(np.count_nonzero(v)),
                "witness_sha256": _vec_sha256(v),
                "target_nonzero_rows": int(np.count_nonzero(Tv)),
                "Pv_max_abs_mod_p": int(np.max(np.abs(Pv))) if Pv.size else 0,
            }
    return {"found": False}


def _solve_p19_affine_line(slices, p: int, r: int, d=(1, 2, 3)):
    """Construct shared A,B and verify T_i=(A+d_iB)P_i on p19."""
    n = r * r
    Pfull = []
    Tlist = []
    P729s = []
    for s in slices:
        P729s.append(s["P729"])
        Pfull.append(_full_paired_matrix(s["P729"], s["paired_full_indices"], n))
        Tlist.append(s["T405"])
    A = np.zeros((OUTPUTS, M_PAIRED), dtype=np.int64)
    B = np.zeros((OUTPUTS, M_PAIRED), dtype=np.int64)
    inv2 = (p + 1) // 2
    slice_checks = []
    for i, s in enumerate(slices):
        P729 = P729s[i]
        T = Tlist[i]
        if _rref_rank(P729, p) != n:
            raise AssertionError(f"p19 slice {i} P_i is not full column rank")
        # Select n independent rows of P729 via pivot columns of P729^T.
        Rt, rk = nmod_mat([[int(x) for x in row] for row in P729.T], p).rref()
        if rk != n:
            raise AssertionError("row selection failed")
        piv_rows = []
        for r0 in range(rk):
            piv_rows.append(int(np.flatnonzero([int(Rt[r0, j]) for j in range(P729.shape[0])])[0]))
        Msub = P729[piv_rows, :]
        Minv = np.array(
            nmod_mat([[int(x) for x in row] for row in Msub], p).inv().tolist(),
            dtype=np.int64,
        )
        c_pivot = (T @ Minv) % p  # 405 x n
        if not np.array_equal((c_pivot @ Msub) % p, T % p):
            raise AssertionError("particular decoder failed")
        c_active = np.zeros((OUTPUTS, 729), dtype=np.int64)
        c_active[:, piv_rows] = c_pivot
        if not np.array_equal((c_active @ P729) % p, T % p):
            raise AssertionError("active decoder failed")
        # Split c_i = A_i + d_i B_i with both parts nonzero.
        A_active = (c_active * inv2) % p
        B_active = (c_active * inv2 % p) * pow(int(d[i]), -1, p) % p
        idx = s["paired_full_indices"]
        A[:, idx] = (A[:, idx] + A_active) % p
        B[:, idx] = (B[:, idx] + B_active) % p
        slice_checks.append({
            "i": int(i),
            "rank_P_i": int(_rref_rank(P729, p)),
            "decoder_support_rows": 729,
            "A_active_nonzero": int(np.count_nonzero(A_active)),
            "B_active_nonzero": int(np.count_nonzero(B_active)),
        })
    # Full-matrix parity T_i = (A + d_i B) P_i.
    full_parity = []
    for i in range(3):
        lhs = (A @ Pfull[i] + int(d[i]) * (B @ Pfull[i])) % p
        full_parity.append(bool(np.array_equal(lhs, Tlist[i])))
    return A, B, list(d), slice_checks, full_parity


def run_curve(curve: dict) -> dict:
    t0 = time.perf_counter()
    info = opt.curve_setup(curve)
    p, r = info["p"], info["r"]
    C, dC = info["C"], info["dC"]
    v, w = info["vmod"], info["wmod"]
    g = _grid_arrays(p, r, C, dC, v, w)
    n = g["n"]
    slices = [_build_slice(g, i, p, r) for i in range(3)]
    slice_rows = []
    for s in slices:
        P = s["P729"]
        T = s["T405"]
        rkP = _rref_rank(P, p)
        rkPT = _rref_rank(np.vstack([P, T]), p)
        row = {
            "i": s["i"],
            "n_columns": int(n),
            "paired_rows_active": 729,
            "target_rows_active": len(s["active_target_rows"]),
            "rank_P_i": int(rkP),
            "rank_P_i_T_i": int(rkPT),
            "kernel_inclusion": bool(rkPT == rkP),
        }
        if rkPT > rkP:
            row["witness"] = _kernel_witness(P, T, p)
        slice_rows.append(row)

    out = {
        "name": curve["name"],
        "p": p,
        "r": r,
        "r2": r * r,
        "direction_n": int(info["n"]),
        "t_norm": int(info["t_norm"]),
        "slices": slice_rows,
        "kernel_obstruction": bool(any(not x["kernel_inclusion"] for x in slice_rows)),
        "m_paired": M_PAIRED,
        "C_P_naive": _c_p_lifted_naive(r),
        "two_pair_naive_muls": int(2 * _c_p_lifted_naive(r) + r + 810 * M_PAIRED),
        "wall_seconds": round(time.perf_counter() - t0, 3),
    }

    if curve["name"] == "canonical_p19_r13" and not out["kernel_obstruction"]:
        A, B, d, checks, full_parity = _solve_p19_affine_line(slices, p, r)
        x = np.array([1, 2, 3], dtype=np.int64) % p
        T_sum = np.zeros(OUTPUTS, dtype=np.int64)
        P_lin_sum = np.zeros(M_PAIRED, dtype=np.int64)
        for i in range(3):
            T_sum = (T_sum + x[i] * slices[i]["T405"].sum(axis=1)) % p
            P_lin_sum = (P_lin_sum + x[i] * _full_paired_matrix(
                slices[i]["P729"], slices[i]["paired_full_indices"], n
            ).sum(axis=1)) % p
        P_d_sum = np.zeros(M_PAIRED, dtype=np.int64)
        for i in range(3):
            P_d_sum = (P_d_sum + (x[i] * d[i] % p) * _full_paired_matrix(
                slices[i]["P729"], slices[i]["paired_full_indices"], n
            ).sum(axis=1)) % p
        two_pair_slice = (A @ P_lin_sum + B @ P_d_sum) % p
        direct_x = _direct_slot0_constant(p, r, C, dC, v, w, x)
        # True lifted paired vector for constant slot0=x and d*x.
        P_true_x = _true_paired_vector(g, p, x).reshape(-1) % p
        P_true_dx = _true_paired_vector(g, p, x, d_mod=d).reshape(-1) % p
        pred_true = (A @ P_true_x + B @ P_true_dx) % p
        # Swap control (i=0 -> weight d_1).
        p0v = _full_paired_matrix(
            slices[0]["P729"], slices[0]["paired_full_indices"], n
        )[:, 0]
        t0v = slices[0]["T405"][:, 0]
        dec_i = (A @ p0v + d[0] * (B @ p0v)) % p
        dec_j = (A @ p0v + d[1] * (B @ p0v)) % p
        residual_lhs = (dec_j - dec_i) % p
        residual_rhs = (d[1] - d[0]) * (B @ p0v) % p
        offdiag_mask = np.ones(M_PAIRED, dtype=bool)
        for i in range(3):
            offdiag_mask[slices[i]["paired_full_indices"]] = False
        out["p19_affine_line"] = {
            "d": d,
            "slice_decoder_checks": checks,
            "full_slice_parity": full_parity,
            "A_nonzero": int(np.count_nonzero(A)),
            "B_nonzero": int(np.count_nonzero(B)),
            "two_pair_slice_405_exact": bool(
                np.array_equal(two_pair_slice, T_sum)
                and np.array_equal(T_sum, direct_x)
            ),
            "two_pair_slice_max_diff": int(np.max(np.abs((two_pair_slice - direct_x) % p))),
            "true_paired_vs_linear_differ": bool(not np.array_equal(P_true_x, P_lin_sum)),
            "true_paired_offdiag_nonzero": int(np.count_nonzero(P_true_x[offdiag_mask])),
            "true_kernel_two_pair_405_exact": bool(np.array_equal(pred_true, direct_x)),
            "true_kernel_two_pair_mismatches": int(np.count_nonzero((pred_true - direct_x) % p)),
            "swap_control_exact": bool(
                np.array_equal(residual_lhs, residual_rhs)
                and np.array_equal(dec_i, t0v)
                and np.any(residual_rhs)
            ),
            "swap_residual_nonzero": int(np.count_nonzero(residual_rhs)),
        }
    return out


def address_modulated_component_provider(p, A, B, P, Q, r, x=(1, 2, 3), d=(1, 2, 3)):
    """Brine seam callable: P_i/T_i slice test + slice-level two-pair sums/counts.

    Returns component_sums=(S81[81], Sd[4,81]) in original factor order for a
    constant first-factor vector x, plus exact counts and obstruction status.
    On p37/p67 the paired kernel rank obstruction is returned and
    factorization_exists=False.
    """
    C, dC = cf.frames(p, A, B, P, r)
    C = np.array(C, dtype=np.int64) % p
    dC = np.array(dC, dtype=np.int64) % p
    ex = sb.extract_B(p, A, P, Q, r)
    g = _grid_arrays(p, r, C, dC, ex["vmod"], ex["wmod"])
    slices = [_build_slice(g, i, p, r) for i in range(3)]
    rks = []
    for s in slices:
        rkP = _rref_rank(s["P729"], p)
        rkPT = _rref_rank(np.vstack([s["P729"], s["T405"]]), p)
        rks.append({"i": s["i"], "rank_P": int(rkP), "rank_PT": int(rkPT),
                    "kernel_inclusion": bool(rkP == rkPT)})
    kernel_ok = all(z["kernel_inclusion"] for z in rks)
    T_sum = np.zeros(OUTPUTS, dtype=np.int64)
    xa = np.asarray(x, dtype=np.int64) % p
    for i in range(3):
        T_sum = (T_sum + xa[i] * slices[i]["T405"].sum(axis=1)) % p
    S81 = T_sum[:81].reshape(3, 3, 3, 3).copy()
    Sd = T_sum[81:].reshape(4, 3, 3, 3, 3).copy()
    counts = {
        "m_paired": M_PAIRED,
        "decode_810m": int(810 * M_PAIRED),
        "C_P_naive": _c_p_lifted_naive(r),
        "two_pair_naive_muls": int(2 * _c_p_lifted_naive(r) + r + 810 * M_PAIRED),
        "reweight_r": int(r),
        "setup_points": int(r * r),
        "setup_slices": 3,
    }
    return {
        "name": "address_modulated_paired_readout",
        "component_sums": (S81.reshape(81), Sd.reshape(4, 81)),
        "counts": counts,
        "factorization_exists": bool(kernel_ok),
        "slice_ranks": rks,
        "obstruction": None if kernel_ok else "exists v with P_i v=0 and T_i v!=0",
        "note": "slice-level x-linear sums; true lifted paired kernel is quadratic in x",
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-address-modulated-paired-readout.json"))
    ap.add_argument("--out-md", default=str(ROOT / "reports" / "s4-address-modulated-paired-readout.md"))
    args = ap.parse_args()
    started = time.perf_counter()
    rows = []
    for curve in CURVES:
        t0 = time.perf_counter()
        row = run_curve(curve)
        row["wall_seconds"] = round(time.perf_counter() - t0, 3)
        rows.append(row)
        print(
            "curve", row["name"], "r", row["r"],
            "ranks", [(s["i"], s["rank_P_i"], s["rank_P_i_T_i"]) for s in row["slices"]],
            "obstruction", row["kernel_obstruction"], "wall", row["wall_seconds"], flush=True
        )
    # Synthetic control: exact 100538c rank-13 -> rank-14 obstruction.
    syn = lifted.readout_counterexample()
    # Conditional p15 arithmetic for 2C_P + r + 810m.
    p15_r = 16693
    p15_r2 = p15_r * p15_r
    p15_cp = _c_p_lifted_naive(p15_r)
    p15_total = 2 * p15_cp + p15_r + 810 * M_PAIRED
    p15_threshold = (39 * p15_r2 + 27540) / 100.0
    p19_row = rows[0]
    p19_parity = p19_row.get("p19_affine_line", {})
    wall = time.perf_counter() - started
    peak_rss = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    out = {
        "gate": "s4-address-modulated-paired-readout",
        "status": "Refuted on actual p37/p67 frames (exact kernel obstruction; independent replay pending)",
        "construction": {
            "domain": "address-weight space F_p^{r^2} on actual lifted-kernel grid (h,j) paired by (h,j)<->(h,-j)",
            "P_i": "paired value map (m=81*81=6561) with slot0 fixed to (e_i,0), slots1-3 actual",
            "T_i": "405-output target map with slot0 fixed to (e_i,0), slots1-3 actual",
            "active_subspace": "slot0=e_i restricts P_i to 729=27^2 rows and T_i to 108 active rows; ranks are exact on these rows",
        },
        "rows": rows,
        "synthetic_control_constant_d": syn,
        "p15_conditional_counts": {
            "r": p15_r,
            "r2": p15_r2,
            "m_paired": M_PAIRED,
            "C_P_naive": int(p15_cp),
            "decode_810m": int(810 * M_PAIRED),
            "two_pair_naive_muls": int(p15_total),
            "below_r2": bool(p15_total < p15_r2),
            "threshold_100x": float(p15_threshold),
            "beats_100x": bool(p15_total < p15_threshold),
            "percent_of_r2": float(100.0 * p15_total / p15_r2),
        },
        "verdict": {
            "kernel_obstruction_actual": bool(any(x["kernel_obstruction"] for x in rows)),
            "p19_affine_line_exists": bool(all(p19_parity.get("full_slice_parity", [False]))),
            "p19_two_pair_slice_405_exact": bool(p19_parity.get("two_pair_slice_405_exact", False)),
            "true_lifted_kernel_multilinear": False,
            "true_kernel_two_pair_405_exact_p19": bool(p19_parity.get("true_kernel_two_pair_405_exact", False)),
            "shared_A_B_di_recover_unpaired_405_all_frames": False,
            "reason": (
                "p37/p67 have rank(P_i)=729 and rank([P_i;T_i])=837: a vector v annihilates "
                "all paired value outputs but not the 405 target, so no A,B,d_i can satisfy "
                "T_i=(A+d_iB)P_i.  On p19 slice decoders exist, but the true lifted paired kernel "
                "is quadratic in the first factor, so P_true(x) != sum_i x_i P_i and the literal "
                "two-pair formula fails 405 parity."
            ),
        },
        "advisor_preflight": {
            "session": "after-cyclic-dense-next",
            "session_file": ADVISOR_SESSION,
            "session_sha256": _sha256(Path(ADVISOR_SESSION)) if Path(ADVISOR_SESSION).exists() else None,
        },
        "provider": {
            "module": "scripts/s4_address_modulated_paired_readout.py",
            "callable": "address_modulated_component_provider(p,A,B,P,Q,r,x,d)",
            "returns": "component_sums=(S81[81],Sd[4,81]) original factor order plus counts and obstruction",
        },
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
            "scripts/s4_address_modulated_paired_readout.py"
        ),
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
        "peak_rss_kib": peak_rss,
        "wall_seconds": round(wall, 3),
    }
    out["script_sha256"] = _sha256(Path(__file__))
    Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")

    md = ["# s4-address-modulated-paired-readout", "",
          f"Status: **{out['status']}**", "",
          "## Actual-frame slice ranks (slot0 fixed to e_i; P_i has 729 active paired rows, T_i has 405 rows)", "",
          "| curve | p/r | r^2 | i | rank P_i | rank [P_i;T_i] | kernel inclusion | witness |",
          "|---|---:|---:|---:|---:|---:|---|---|"]
    for row in rows:
        for s in row["slices"]:
            w = s.get("witness", {})
            wstr = f"free_col={w.get('free_col')}, Tnz={w.get('target_nonzero_rows')}, sha={str(w.get('witness_sha256'))[:10]}" if w else "-"
            md.append(
                f"| {row['name']} | {row['p']}/{row['r']} | {row['r2']} | {s['i']} | "
                f"{s['rank_P_i']} | {s['rank_P_i_T_i']} | {s['kernel_inclusion']} | {wstr} |"
            )
    md += ["", "## p19/r13 affine-line decoder and 405 parity", ""]
    if p19_parity:
        md += [
            f"- full slice parity `T_i=(A+d_iB)P_i`: `{p19_parity['full_slice_parity']}` for `d={p19_parity['d']}`",
            f"- slice-level two-pair 405 parity (constant first factor x=(1,2,3)): `{p19_parity['two_pair_slice_405_exact']}`",
            f"- true lifted paired vector differs from `sum_i x_i P_i`: `{p19_parity['true_paired_vs_linear_differ']}`; off-diagonal true paired nonzeros `{p19_parity['true_paired_offdiag_nonzero']}`",
            f"- literal two-pair formula with true quadratic paired kernel: exact=`{p19_parity['true_kernel_two_pair_405_exact']}`, mismatched 405 entries=`{p19_parity['true_kernel_two_pair_mismatches']}`",
            f"- weight-swap control `(d_j-d_i) B P_i v`: exact=`{p19_parity['swap_control_exact']}`, nonzero residual entries=`{p19_parity['swap_residual_nonzero']}`",
        ]
    md += [
        "", "## Obstruction and controls", "",
        f"- Exact kernel obstruction on p37/r31 and p67/r73: `rank(P_i)=729`, `rank([P_i;T_i])=837`; there exists v with `P_i v=0` and `T_i v!=0`. No A,B,d_i can satisfy `T_i=(A+d_iB)P_i`.",
        f"- Synthetic constant-d control (100538c p=103/r=17): paired rank `{syn.get('paired_matrix_rank')}`, unpaired target raises to `{syn.get('unpaired_rank_with_target')}`, no linear readout `{syn.get('no_universal_linear_readout')}`.",
        f"- p15 conditional `2C_P+r+810m` (m=6561, C_P={p15_cp:,}): `{p15_total:,}` = `{out['p15_conditional_counts']['percent_of_r2']:.2f}%` of r^2; below r^2=`{out['p15_conditional_counts']['below_r2']}`, beats 100x threshold `{p15_threshold:,.2f}`=`{out['p15_conditional_counts']['beats_100x']}`. Since p37/p67 refute the theorem, this is arithmetic only.",
        "", "## Provider interface", "",
        "- `address_modulated_component_provider(p,A,B,P,Q,r,x,d)` returns `component_sums=(S81[81],Sd[4,81])` in original factor order, slice ranks, counts and obstruction. On p19 it is slice-exact; on p37/p67 it reports `factorization_exists=False`.",
        "", f"Advisor preflight: `after-cyclic-dense-next` (`{ADVISOR_SESSION}`).",
        "", f"Peak RSS: {peak_rss} KiB; wall: {wall:.3f}s.", "",
    ]
    Path(args.out_md).write_text("\n".join(md).rstrip("\n") + "\n")


if __name__ == "__main__":
    main()
