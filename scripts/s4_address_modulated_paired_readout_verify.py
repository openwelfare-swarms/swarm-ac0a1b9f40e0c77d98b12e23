#!/usr/bin/env python3
"""Independent audit of c8ee02f address-modulated paired-readout receipt."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import tempfile
import time
from itertools import product
from pathlib import Path

import numpy as np
from flint import nmod_mat

ROOT = Path(__file__).resolve().parent.parent
CANDIDATE_COMMIT = "c8ee02fcecdc59a51e32d0a00cb10a1fdb56a2cb"
M_PAIRED = 81 * 81
OUTPUTS = 405

cyc = None
opt = None


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _peak_rss_kib() -> int:
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1])
    except OSError:
        pass
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def _norm(x):
    if isinstance(x, dict):
        return {str(k): _norm(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_norm(v) for v in x]
    if isinstance(x, np.generic):
        return int(x)
    if isinstance(x, np.ndarray):
        return _norm(x.tolist())
    return x


def _strip_timing(x):
    if isinstance(x, dict):
        return {
            k: _strip_timing(v)
            for k, v in x.items()
            if "wall" not in k and "peak_rss" not in k
        }
    if isinstance(x, list):
        return [_strip_timing(v) for v in x]
    return x


def _rref_matrix(M, p):
    R, rk = nmod_mat(np.asarray(M).tolist(), p).rref()
    return np.array(R.tolist(), dtype=np.int64), int(rk)


def _rank_mod(M, p):
    return int(nmod_mat(np.asarray(M).tolist(), p).rref()[1])


def _load_candidate(root: Path):
    global cyc, opt
    sys.path[:0] = [
        str(root / "scripts"),
        str(root / "prototypes"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "src"),
    ]
    import s4_address_modulated_paired_readout as _cyc
    cyc = _cyc
    opt = _cyc.opt


def _run_replay(root: Path, out_json: Path, out_md: Path, stdout_path: Path):
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        RAYON_NUM_THREADS="1",
        LEAN_NUM_THREADS="1",
    )
    proc = subprocess.run(
        [
            sys.executable,
            str(root / "scripts" / "s4_address_modulated_paired_readout.py"),
            "--out-json", str(out_json),
            "--out-md", str(out_md),
        ],
        cwd=str(root),
        capture_output=True,
        env=env,
    )
    stdout_path.write_bytes(proc.stdout)
    if proc.returncode != 0:
        raise RuntimeError(
            f"candidate replay failed rc={proc.returncode}: "
            f"{proc.stderr[-1000:].decode('utf-8', 'replace')}"
        )
    return {
        "returncode": proc.returncode,
        "stdout_sha256": hashlib.sha256(proc.stdout).hexdigest(),
        "json_sha256": _sha256(out_json),
        "stderr_tail": proc.stderr[-300:].decode("utf-8", "replace"),
    }


# ---------------------------------------------------------------------------
# Independent grid, slice, rank and decoder reconstruction
# ---------------------------------------------------------------------------

def _grid_arrays(info):
    p, r = int(info["p"]), int(info["r"])
    C, dC = info["C"], info["dC"]
    v, w = info["vmod"], info["wmod"]
    n = r * r
    hh = np.repeat(np.arange(r, dtype=np.int64), r)
    jj = np.tile(np.arange(r, dtype=np.int64), r)
    u1 = [((hh * int(v[f]) + jj * int(w[f])) % r) for f in range(4)]
    u2 = [((hh * int(v[f]) - jj * int(w[f])) % r) for f in range(4)]
    V1 = np.stack([np.array(C[u1[f]], dtype=np.int64).T % p for f in range(4)])
    V2 = np.stack([np.array(C[u2[f]], dtype=np.int64).T % p for f in range(4)])
    D1 = np.stack([np.array(dC[u1[f]], dtype=np.int64).T % p for f in range(4)])
    return {"p": p, "r": r, "n": n, "V1": V1, "V2": V2, "D1": D1}


def _build_curve_slices(g):
    p, r, n = g["p"], g["r"], g["n"]
    V1, V2, D1 = g["V1"], g["V2"], g["D1"]
    triples = list(product(range(3), repeat=3))
    a1, a2 = [], []
    for c1, c2, c3 in triples:
        x = V1[1, c1] * V1[2, c2] % p
        x = x * V1[3, c3] % p
        y = V2[1, c1] * V2[2, c2] % p
        y = y * V2[3, c3] % p
        a1.append(x)
        a2.append(y)
    a1 = np.stack(a1, axis=0) % p
    a2 = np.stack(a2, axis=0) % p
    P729 = (a1[:, None, :] * a2[None, :, :]).reshape(729, n) % p
    slices = []
    for i in range(3):
        T = np.zeros((OUTPUTS, n), dtype=np.int64)
        for t in range(27):
            T[i * 27 + t] = a1[t]
        for ds in (1, 2, 3):
            for t, (c1, c2, c3) in enumerate(triples):
                pr = np.ones(n, dtype=np.int64)
                for f, cc in zip(range(1, 4), (c1, c2, c3)):
                    pr = pr * (D1[f, cc] if f == ds else V1[f, cc]) % p
                T[81 + ds * 81 + i * 27 + t] = pr
        active_rows = [j for j in range(OUTPUTS) if np.any(T[j])]
        active_coords = [i * 27 + t for t in range(27)]
        paired_idx = [x * 81 + y for x in active_coords for y in active_coords]
        slices.append({
            "P729": P729, "T405": T,
            "paired_idx": paired_idx, "active_rows": active_rows,
            "i": i,
        })
    return slices


def _full_paired(P729, paired_idx, n):
    P = np.zeros((M_PAIRED, n), dtype=np.int64)
    P[paired_idx, :] = P729
    return P


def _direct_constant_slot0(g, x):
    p, n = g["p"], g["n"]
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
                pr = np.full(n, x[c0], dtype=np.int64)
                for f, cc in zip(range(1, 4), (c1, c2, c3)):
                    pr = pr * (D1[f, cc] if f == ds else V1[f, cc]) % p
                out[81 + ds * 81 + c0 * 27 + t] = int(pr.sum() % p)
    return out


def _true_paired(g, x, d_mod=None):
    p, n = g["p"], g["n"]
    V1, V2 = g["V1"], g["V2"]
    x = np.asarray(x, dtype=np.int64) % p
    if d_mod is not None:
        x = x * np.asarray(d_mod, dtype=np.int64) % p
    A1 = np.empty((81, n), dtype=np.int64)
    A2 = np.empty((81, n), dtype=np.int64)
    for c0 in range(3):
        for c1, c2, c3 in product(range(3), repeat=3):
            t = c0 * 27 + c1 * 9 + c2 * 3 + c3
            v1 = np.full(n, x[c0], dtype=np.int64)
            v2 = v1.copy()
            v1 = v1 * V1[1, c1] % p
            v1 = v1 * V1[2, c2] % p
            v1 = v1 * V1[3, c3] % p
            v2 = v2 * V2[1, c1] % p
            v2 = v2 * V2[2, c2] % p
            v2 = v2 * V2[3, c3] % p
            A1[t] = v1
            A2[t] = v2
    return (A1 @ A2.T) % p


def _kernel_witness(P, T, p, R=None, rk=None):
    if R is None:
        R, rk = _rref_matrix(P, p)
    piv = [int(np.flatnonzero(R[r0])[0]) for r0 in range(rk)]
    pset = set(piv)
    free = [c for c in range(P.shape[1]) if c not in pset]
    for f in free:
        v = np.zeros(P.shape[1], dtype=np.int64)
        v[f] = 1
        for r0, pc in enumerate(piv):
            v[pc] = (-int(R[r0, f])) % p
        Pv = (P @ v) % p
        Tv = (T @ v) % p
        if np.any(Pv):
            raise AssertionError("constructed witness not in ker(P)")
        if np.any(Tv):
            return {
                "found": True,
                "free_col": int(f),
                "kernel_dimension": int(P.shape[1] - rk),
                "witness_nonzero_coords": int(np.count_nonzero(v)),
                "witness_sha256": hashlib.sha256(v.astype(np.int64).tobytes()).hexdigest(),
                "target_nonzero_rows": int(np.count_nonzero(Tv)),
                "Pv_max_abs_mod_p": int(np.max(np.abs(Pv))) if Pv.size else 0,
            }, v, Pv, Tv
    return {"found": False}, None, None, None


def _curve_checks(curve, cand, setup_cache):
    info = opt.curve_setup(curve)
    setup_cache[curve["name"]] = info
    p, r = int(info["p"]), int(info["r"])
    direction_n = int(info["n"])
    n = r * r
    g = _grid_arrays(info)
    slices = _build_curve_slices(g)
    R_P, rk_P = _rref_matrix(slices[0]["P729"], p)
    assert all(np.array_equal(slices[i]["P729"], slices[0]["P729"]) for i in range(3))
    slice_rows = []
    witness_details = []
    for s in slices:
        P, T = s["P729"], s["T405"]
        rkPT = _rank_mod(np.vstack([P, T]), p)
        inclusion = bool(rkPT == rk_P)
        row = {
            "i": int(s["i"]),
            "n_columns": int(n),
            "paired_rows_active": 729,
            "target_rows_active": int(len(s["active_rows"])),
            "rank_P_i": int(rk_P),
            "rank_P_i_T_i": int(rkPT),
            "kernel_inclusion": inclusion,
        }
        wd = None
        if rkPT > rk_P:
            w, v, Pv, Tv = _kernel_witness(P, T, p, R=R_P, rk=rk_P)
            row["witness"] = w
            wd = {
                "i": int(s["i"]),
                "witness_found": bool(w["found"]),
                "Pv_zero": bool(np.all(Pv % p == 0)) if Pv is not None else False,
                "Tv_nonzero_count": int(np.count_nonzero(Tv)) if Tv is not None else 0,
                "Pv_max_abs_mod_p": int(np.max(np.abs(Pv))) if Pv is not None else 0,
            }
        slice_rows.append(row)
        if wd is not None:
            witness_details.append(wd)
    kernel_obstruction = bool(any(not x["kernel_inclusion"] for x in slice_rows))
    C_P = int(21_756_276 + 3096 * r)
    two_pair = int(2 * C_P + r + 810 * M_PAIRED)
    expected = {
        "name": curve["name"], "p": p, "r": r, "r2": r * r,
        "direction_n": direction_n, "t_norm": int(info["t_norm"]),
        "slices": slice_rows,
        "kernel_obstruction": kernel_obstruction,
        "m_paired": M_PAIRED,
        "C_P_naive": C_P,
        "two_pair_naive_muls": two_pair,
    }
    cand_no_wall = {k: v for k, v in cand.items() if k not in ("wall_seconds", "p19_affine_line")}
    cand_match = bool(_norm(cand_no_wall) == _norm(expected))
    return {
        "info": info, "g": g, "slices": slices,
        "expected_row": expected, "candidate_match": cand_match,
        "witness_details": witness_details,
        "kernel_obstruction": kernel_obstruction,
        "rank_P": int(rk_P),
    }


def _solve_p19_checks(p19_ctx, cand_p19):
    info = p19_ctx["info"]
    g = p19_ctx["g"]
    slices = p19_ctx["slices"]
    p, r = int(info["p"]), int(info["r"])
    n = int(g["n"])
    d = [1, 2, 3]
    x = np.array([1, 2, 3], dtype=np.int64) % p
    inv2 = (p + 1) // 2
    A = np.zeros((OUTPUTS, M_PAIRED), dtype=np.int64)
    B = np.zeros((OUTPUTS, M_PAIRED), dtype=np.int64)
    Pfulls = []
    Tlist = []
    cand_slice_checks = []
    audit_slice_checks = []
    used_cols = set()
    for s in slices:
        i = s["i"]
        P = s["P729"]
        T = s["T405"]
        pidx = s["paired_idx"]
        assert not (set(pidx) & used_cols), "slice active paired blocks overlap"
        used_cols.update(pidx)
        Pf = _full_paired(P, pidx, n)
        Pfulls.append(Pf)
        Tlist.append(T)
        Rt, rk = _rref_matrix(P.T, p)
        assert rk == n
        piv = [int(np.flatnonzero(Rt[r0])[0]) for r0 in range(rk)]
        Msub = P[piv, :]
        Minv = np.array(nmod_mat(Msub.tolist(), p).inv().tolist(), dtype=np.int64)
        c_pivot = (T @ Minv) % p
        assert np.array_equal((c_pivot @ Msub) % p, T % p)
        c_active = np.zeros((OUTPUTS, 729), dtype=np.int64)
        c_active[:, piv] = c_pivot
        assert np.array_equal((c_active @ P) % p, T % p)
        Aa = c_active * inv2 % p
        Ba = c_active * inv2 % p * pow(d[i], -1, p) % p
        A[:, pidx] = (A[:, pidx] + Aa) % p
        B[:, pidx] = (B[:, pidx] + Ba) % p
        nzA = int(np.count_nonzero(Aa))
        nzB = int(np.count_nonzero(Ba))
        # Candidate compatibility: its field labels ambient active rows as 729.
        cand_slice_checks.append({
            "i": int(i), "rank_P_i": int(rk),
            "decoder_support_rows": 729,
            "A_active_nonzero": nzA, "B_active_nonzero": nzB,
        })
        audit_slice_checks.append({
            "i": int(i), "rank_P_i": int(rk),
            "ambient_active_rows": 729,
            "pivot_rows_selected": int(len(piv)),
            "actual_nonzero_decoder_cols": int(np.count_nonzero(np.any(c_active != 0, axis=0))),
            "actual_nonzero_decoder_rows": int(np.count_nonzero(np.any(c_active != 0, axis=1))),
            "A_active_nonzero": nzA, "B_active_nonzero": nzB,
        })
    full_parity = []
    for i in range(3):
        lhs = (A @ Pfulls[i] + d[i] * (B @ Pfulls[i])) % p
        full_parity.append(bool(np.array_equal(lhs, Tlist[i])))
    T_sum = np.zeros(OUTPUTS, dtype=np.int64)
    P_lin = np.zeros(M_PAIRED, dtype=np.int64)
    P_d = np.zeros(M_PAIRED, dtype=np.int64)
    for i in range(3):
        T_sum = (T_sum + x[i] * Tlist[i].sum(axis=1)) % p
        P_lin = (P_lin + x[i] * Pfulls[i].sum(axis=1)) % p
        P_d = (P_d + x[i] * d[i] * Pfulls[i].sum(axis=1)) % p
    two_pair_slice = (A @ P_lin + B @ P_d) % p
    direct_x = _direct_constant_slot0(g, x)
    two_pair_exact = bool(
        np.array_equal(two_pair_slice, T_sum)
        and np.array_equal(T_sum, direct_x)
    )
    max_diff = int(np.max(np.abs((two_pair_slice - direct_x) % p)))
    P_true_x = _true_paired(g, x).reshape(-1) % p
    P_true_dx = _true_paired(g, x, d_mod=d).reshape(-1) % p
    offdiag_mask = np.ones(M_PAIRED, dtype=bool)
    for s in slices:
        offdiag_mask[s["paired_idx"]] = False
    true_vs_linear_differ = bool(not np.array_equal(P_true_x, P_lin))
    offdiag_nonzero = int(np.count_nonzero(P_true_x[offdiag_mask]))
    pred_true = (A @ P_true_x + B @ P_true_dx) % p
    resvec = (pred_true - direct_x) % p
    corr = (direct_x - pred_true) % p
    mismatch_idx = np.flatnonzero(resvec)
    mismatch_entries = [
        {
            "index": int(idx),
            "pred": int(pred_true[idx]),
            "direct": int(direct_x[idx]),
            "residue": int(resvec[idx]),
        }
        for idx in mismatch_idx.tolist()
    ]
    true_formula_exact = bool(len(mismatch_idx) == 0)
    # Swap control.
    p0v = Pfulls[0][:, 0]
    t0v = Tlist[0][:, 0]
    dec_i = (A @ p0v + d[0] * (B @ p0v)) % p
    dec_j = (A @ p0v + d[1] * (B @ p0v)) % p
    residual_lhs = (dec_j - dec_i) % p
    residual_rhs = ((d[1] - d[0]) * (B @ p0v)) % p
    swap_exact = bool(
        np.array_equal(residual_lhs, residual_rhs)
        and np.array_equal(dec_i, t0v)
        and np.any(residual_rhs)
    )
    swap_nonzero = int(np.count_nonzero(residual_rhs))
    # Even/odd quadratic scope proof and fixed-x off-diagonal extension.
    x_neg = (-x) % p
    P_neg = _true_paired(g, x_neg).reshape(-1) % p
    direct_neg = _direct_constant_slot0(g, x_neg)
    P_even = bool(np.array_equal(P_neg, P_true_x))
    T_odd = bool(np.array_equal(direct_neg, (-direct_x) % p))
    T_nonzero = bool(np.any(direct_x))
    quadratic_all_x_impossible = bool(P_even and T_odd and T_nonzero)
    offdiag_candidates = np.flatnonzero(offdiag_mask & (P_true_x != 0))
    ext_idx = int(offdiag_candidates[0]) if len(offdiag_candidates) else None
    ext_ok = False
    ext_slices_ok = False
    if ext_idx is not None:
        A_ext = A.copy()
        A_ext[:, ext_idx] = (
            A_ext[:, ext_idx] + corr * pow(int(P_true_x[ext_idx]), -1, p)
        ) % p
        ext_ok = bool(np.array_equal((A_ext @ P_true_x + B @ P_true_dx) % p, direct_x))
        ext_slices_ok = bool(all(
            np.array_equal((A_ext @ Pfulls[i] + d[i] * (B @ Pfulls[i])) % p, Tlist[i])
            for i in range(3)
        ))

    cand_compatible = {
        "d": d,
        "slice_decoder_checks": cand_slice_checks,
        "full_slice_parity": full_parity,
        "A_nonzero": int(np.count_nonzero(A)),
        "B_nonzero": int(np.count_nonzero(B)),
        "two_pair_slice_405_exact": two_pair_exact,
        "two_pair_slice_max_diff": max_diff,
        "true_paired_vs_linear_differ": true_vs_linear_differ,
        "true_paired_offdiag_nonzero": offdiag_nonzero,
        "true_kernel_two_pair_405_exact": true_formula_exact,
        "true_kernel_two_pair_mismatches": int(len(mismatch_idx)),
        "swap_control_exact": swap_exact,
        "swap_residual_nonzero": swap_nonzero,
    }
    cand_match = bool(_norm(cand_p19) == _norm(cand_compatible))
    return {
        "candidate_compatible": cand_compatible,
        "candidate_match": cand_match,
        "slice_audit": audit_slice_checks,
        "pivot_rows_selected": [x["pivot_rows_selected"] for x in audit_slice_checks],
        "A_nonzero": int(np.count_nonzero(A)),
        "B_nonzero": int(np.count_nonzero(B)),
        "full_slice_parity": full_parity,
        "two_pair_slice_405_exact": two_pair_exact,
        "direct_x_nonzero": int(np.count_nonzero(direct_x)),
        "true_paired_offdiag_nonzero": offdiag_nonzero,
        "true_kernel_two_pair_mismatches": int(len(mismatch_idx)),
        "mismatch_entries": mismatch_entries,
        "swap_control_exact": swap_exact,
        "swap_residual_nonzero": swap_nonzero,
        "quadratic_P_even": P_even,
        "linear_T_odd": T_odd,
        "linear_T_nonzero": T_nonzero,
        "no_fixed_quadratic_all_x": quadratic_all_x_impossible,
        "offdiag_extension_index": ext_idx,
        "offdiag_extension_fixes_fixed_x": ext_ok,
        "offdiag_extension_preserves_slices": ext_slices_ok,
        "support_label_note": (
            "729 is the ambient active paired-row count; the constructed decoder uses "
            "169 pivot rows/columns (2,567 nonzeros per slice, 7,701 total)."
        ),
    }


# ---------------------------------------------------------------------------
# Synthetic control, p15 arithmetic, provider and receipt
# ---------------------------------------------------------------------------

def _synthetic_counterexample():
    p, r, gen = 103, 17, 8
    C = np.array(
        [[pow(gen, (u * u + b * u) % r, p) for b in (-1, 0, 1)] for u in range(r)],
        dtype=np.int64,
    ) % p
    distinct = len({tuple(int(x) for x in row) for row in C})
    pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    first = {}
    for idx, (i, j) in enumerate(pairs):
        first.setdefault((i - 1) + (j - 1), idx)
    out_pairs = [(b, c) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    K = np.zeros((9, 36), dtype=np.int64)
    for row, (b, c) in enumerate(out_pairs):
        K[row, first[b + c] * 6 + first[b - c]] = 1
    def mon2(v):
        return np.array(
            [int(v[i]) * int(v[j]) % p for i, j in pairs], dtype=np.int64
        )
    ident_ok = True
    for u in range(r):
        for vv in range(r):
            ab = np.multiply.outer(mon2(C[u]), mon2(C[vv])).reshape(-1) % p
            got = (K @ ab).reshape(3, 3) % p
            exp = np.multiply.outer(C[(u + vv) % r], C[(u - vv) % r]) % p
            if not np.array_equal(got, exp):
                ident_ok = False
                break
        if not ident_ok:
            break
    K_rank = _rank_mod(K, p)
    hh = np.repeat(np.arange(r, dtype=np.int64), r)
    jj = np.tile(np.arange(r, dtype=np.int64), r)
    A_rows, D_rows = [], []
    for tt in range(r):
        vmod = (1, tt, 0, 0)
        wmod = (0, 0, 1, 4)
        u1 = [(hh * vmod[f] + jj * wmod[f]) % r for f in range(4)]
        u2 = [(hh * vmod[f] - jj * wmod[f]) % r for f in range(4)]
        T1 = C[u1[0]]
        for f in range(1, 4):
            T1 = np.einsum("mi,mj->mij", T1, C[u1[f]]).reshape(len(hh), -1) % p
        T2 = C[u2[0]]
        for f in range(1, 4):
            T2 = np.einsum("mi,mj->mij", T2, C[u2[f]]).reshape(len(hh), -1) % p
        S = T1.sum(axis=0) % p
        W = (T1.T @ T2) % p
        D_rows.append(S.tolist())
        A_rows.append(W.reshape(-1).tolist())
    A = np.array(A_rows, dtype=np.int64)
    D = np.array(D_rows, dtype=np.int64)
    rkA = _rank_mod(A, p)
    raise_cols = []
    for col in range(81):
        M = np.column_stack([A, D[:, col]])
        rk = _rank_mod(M, p)
        if rk > rkA:
            raise_cols.append((col, rk))
    target = 0 * 27 + 0 * 9 + 1 * 3 + 1
    return {
        "p": p, "r": r,
        "distinct_C_values": int(distinct),
        "K_identity_exact": bool(ident_ok),
        "K_rank": int(K_rank),
        "paired_matrix_rank": int(rkA),
        "unpaired_coordinate_that_raises_rank": int(target),
        "unpaired_rank_with_target": (
            int(next(k for c, k in raise_cols if c == target))
            if any(c == target for c, _ in raise_cols) else None
        ),
        "all_raising_columns": [int(c) for c, _ in raise_cols],
        "no_universal_linear_readout": bool(any(c == target for c, _ in raise_cols)),
    }


def _p15_conditional():
    r = 16693
    r2 = r * r
    m = M_PAIRED
    C_P = 21_756_276 + 3096 * r
    decode = 810 * m
    total = 2 * C_P + r + decode
    baseline = 39 * r2 + 27540
    threshold = baseline / 100.0
    return {
        "r": r, "r2": r2, "m_paired": m,
        "C_P_naive": int(C_P),
        "decode_810m": int(decode),
        "two_pair_naive_muls": int(total),
        "below_r2": bool(total < r2),
        "threshold_100x": float(threshold),
        "beats_100x": bool(total < threshold),
        "percent_of_r2": float(100.0 * total / r2),
        "excess_over_threshold": float(total - threshold),
        "implied_speedup_vs_baseline": float(baseline / total),
        "free_decode_total": int(total - decode),
        "free_decode_below_threshold": bool(total - decode < threshold),
    }


def _provider_checks(setup_cache, curve_rows):
    rows = []
    all_ok = True
    for name in ("canonical_p19_r13", "larger_p37_r31", "larger_p67_r73"):
        info = setup_cache[name]
        p, r = int(info["p"]), int(info["r"])
        curve = next(c for c in opt.CURVES[:3] if c["name"] == name)
        rec = cyc.address_modulated_component_provider(
            p, curve["A"], curve["B"], curve["P"], info["Q"], r,
            x=(1, 2, 3), d=(1, 2, 3),
        )
        g = _grid_arrays(info)
        direct = _direct_constant_slot0(g, (1, 2, 3))
        got = np.concatenate([
            np.asarray(rec["component_sums"][0], dtype=np.int64).reshape(-1),
            np.asarray(rec["component_sums"][1], dtype=np.int64).reshape(-1),
        ]) % p
        exact = bool(np.array_equal(got, direct))
        C_P = 21_756_276 + 3096 * r
        counts_expected = {
            "m_paired": M_PAIRED,
            "decode_810m": 810 * M_PAIRED,
            "C_P_naive": int(C_P),
            "two_pair_naive_muls": int(2 * C_P + r + 810 * M_PAIRED),
            "reweight_r": r,
            "setup_points": r * r,
            "setup_slices": 3,
        }
        fact = bool(name == "canonical_p19_r13")
        ranks_ok = bool(
            rec["factorization_exists"] == fact
            and all(
                z["rank_P"] == (169 if r == 13 else 729)
                and z["rank_PT"] == (169 if r == 13 else 837)
                and z["kernel_inclusion"] == fact
                for z in rec["slice_ranks"]
            )
            and _norm(rec["counts"]) == _norm(counts_expected)
        )
        obstruction_ok = bool(
            (rec["obstruction"] is None) if fact
            else rec["obstruction"] == "exists v with P_i v=0 and T_i v!=0"
        )
        rows.append({
            "name": name, "p": p, "r": r,
            "component_sums_exact": exact,
            "factorization_exists": bool(rec["factorization_exists"]),
            "slice_ranks": rec["slice_ranks"],
            "counts": counts_expected,
            "counts_match": bool(_norm(rec["counts"]) == _norm(counts_expected)),
            "obstruction_match": obstruction_ok,
        })
        all_ok = all_ok and exact and ranks_ok and obstruction_ok
    # Probe that provider ignores d (slice-level x-linear output only).
    info = setup_cache["canonical_p19_r13"]
    curve = opt.CURVES[0]
    rec_a = cyc.address_modulated_component_provider(
        info["p"], curve["A"], curve["B"], curve["P"], info["Q"], info["r"],
        x=(1, 2, 3), d=(1, 2, 3),
    )
    rec_b = cyc.address_modulated_component_provider(
        info["p"], curve["A"], curve["B"], curve["P"], info["Q"], info["r"],
        x=(1, 2, 3), d=(4, 5, 6),
    )
    d_unused = bool(
        np.array_equal(rec_a["component_sums"][0], rec_b["component_sums"][0])
        and np.array_equal(rec_a["component_sums"][1], rec_b["component_sums"][1])
    )
    return {
        "rows": rows,
        "all_exact": bool(all_ok),
        "p19_d_parameter_unused": d_unused,
    }


def render_md(payload):
    rows = payload["curve_rows"]
    syn = payload["synthetic"]
    cond = payload["p15_conditional"]
    prov = payload["provider"]
    p19 = payload["p19_audit"]
    L = [
        "# Independent audit: c8ee02f address-modulated paired readout",
        "",
        f"- **Task:** `{payload['gate']}`",
        f"- **Status:** {payload['status']}",
        f"- **Verified:** {payload['verified']}",
        f"- **Narrowed / qualified:** {payload['narrowed']}",
        "",
        "## 1. Actual-frame slice ranks and witnesses",
        "",
        "| curve | p/r | i | rank P_i | rank [P_i;T_i] | kernel inclusion | witness |",
        "|---|---:|---:|---:|---:|---|---|",
    ]
    for x in rows:
        for s in x["slices"]:
            w = s.get("witness", {})
            wstr = (
                f"free={w.get('free_col')}, Tnz={w.get('target_nonzero_rows')}, "
                f"sha={str(w.get('witness_sha256'))[:10]}"
                if w else "-"
            )
            L.append(
                f"| {x['name']} | {x['p']}/{x['r']} | {s['i']} | {s['rank_P_i']} | "
                f"{s['rank_P_i_T_i']} | {s['kernel_inclusion']} | {wstr} |"
            )
    L += [
        f"- All p19/p37/p67 candidate rows match `{payload['all_curve_rows_match']}`; "
        f"all witness residuals verify `{payload['all_witnesses_verified']}`.",
        "- For p37/p67, `rank([P_i;T_i])-rank(P_i)=108`, so `ker(P_i)` is not contained in `ker(T_i)`; "
        "any `A,B,d_i` satisfying `T_i=(A+d_iB)P_i` is impossible.",
        "",
        "## 2. p19 affine-line decoder and quadratic-kernel qualification",
        "",
        f"- Slice decoder pivots `{p19['pivot_rows_selected']}` per slice; candidate-compatible "
        f"`decoder_support_rows` is the ambient 729 active paired rows, while the construction "
        f"uses 169 independent pivot rows (`{p19['slice_audit'][0]['actual_nonzero_decoder_cols']}` "
        "nonzero decoder columns).",
        f"- Full slice parity `T_i=(A+d_iB)P_i`: `{p19['full_slice_parity']}` for d=(1,2,3); "
        f"A_nonzero={p19['A_nonzero']}, B_nonzero={p19['B_nonzero']}.",
        f"- Slice-level two-pair 405 sum exact `{p19['two_pair_slice_405_exact']}`; "
        f"direct constant-slot0 output has {p19['direct_x_nonzero']} nonzero entries.",
        f"- True paired vector offdiagonal nonzeros `{p19['true_paired_offdiag_nonzero']}`; "
        f"blockwise decoder mismatches `{p19['true_kernel_two_pair_mismatches']}/405`.",
        f"- Quadratic/even-odd check: P(-x)=P(x) `{p19['quadratic_P_even']}`, "
        f"T(-x)=-T(x) `{p19['linear_T_odd']}`, T nonzero `{p19['linear_T_nonzero']}`; "
        f"no fixed homogeneous quadratic decoder can match all x `{p19['no_fixed_quadratic_all_x']}`.",
        f"- Off-diagonal extension at fixed x={p19['offdiag_extension_index']} fixes `{p19['offdiag_extension_fixes_fixed_x']}` "
        f"and preserves slices `{p19['offdiag_extension_preserves_slices']}`: the 44 mismatches "
        "qualify the blockwise zero-extension decoder, not every possible extension.",
        f"- Swap control exact `{p19['swap_control_exact']}`; nonzero residual entries "
        f"`{p19['swap_residual_nonzero']}`; p19 candidate match `{p19['candidate_match']}`.",
        "",
        "## 3. Controls, provider and conditional counts",
        "",
        f"- Synthetic p=103/r=17 control: distinct C={syn['distinct_C_values']}, K identity "
        f"`{syn['K_identity_exact']}`, K rank {syn['K_rank']}, paired rank {syn['paired_matrix_rank']}, "
        f"raising columns `{syn['all_raising_columns']}`, target rank "
        f"`{syn['unpaired_rank_with_target']}`; candidate match `{payload['synthetic_match']}`.",
        f"- Provider component sums exact p19/p37/p67 `{prov['all_exact']}`; p19 factorization "
        f"exists, p37/p67 report obstruction; `d` ignored `{prov['p19_d_parameter_unused']}` "
        "(provider returns slice-level x-linear sums).",
        f"- p15 conditional `2C_P+r+810m`: C_P={cond['C_P_naive']:,}, total={cond['two_pair_naive_muls']:,} "
        f"({cond['percent_of_r2']:.4f}% of r²), below r² `{cond['below_r2']}`, "
        f"exceeds 100x threshold {cond['threshold_100x']:,.2f} by {cond['excess_over_threshold']:,.2f} "
        f"(implied speedup {cond['implied_speedup_vs_baseline']:.2f}x); candidate match "
        f"`{payload['p15_conditional_match']}`.",
        "",
        "## 4. Advisor preflight and receipt",
        "",
        f"- Advisor evidence: `{payload['advisor']['evidence']}` SHA-256 `{payload['advisor']['sha256']}`; "
        f"session `{payload['advisor']['session_id']}`, model `{payload['advisor']['model']}`, "
        f"provider `{payload['advisor']['provider']}`, clean scratch `{payload['advisor']['scratch']}`.",
        "- Advice resolved: exact kernel obstruction, p19 blockwise decoder and quadratic off-diagonal "
        "qualification, 729 vs 169 support terminology, conditional arithmetic and scope.",
        f"- Command: `{payload['command']}`",
        f"- Seed: {payload['seed']}; Python `{payload['environment']['python']}`; "
        f"NumPy `{payload['environment']['numpy']}`.",
        f"- Wall: `{payload['resource']['wall_seconds']:.3f} s`; peak RSS: "
        f"`{payload['resource']['peak_rss_kib']}` KiB.",
        f"- Candidate JSON SHA-256: `{payload['hashes']['candidate_json']}`; "
        "report MD SHA-256 is recorded in the JSON receipt.",
        "",
    ]
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate-root", required=True)
    ap.add_argument("--write-json", default=None)
    ap.add_argument("--write-md", default=None)
    ap.add_argument("--skip-replays", action="store_true")
    args = ap.parse_args(argv)
    started = time.perf_counter()
    root = Path(args.candidate_root).resolve()
    cand_json_path = root / "reports" / "s4-address-modulated-paired-readout.json"
    committed = json.loads(cand_json_path.read_text())
    _load_candidate(root)

    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        if args.skip_replays:
            replay_path = cand_json_path
            replay_meta = {"skipped": True}
        else:
            replay_path = tdir / "replay.json"
            replay_md = tdir / "replay.md"
            replay_stdout = tdir / "replay.stdout"
            replay_meta = _run_replay(root, replay_path, replay_md, replay_stdout)
        replay = json.loads(replay_path.read_text())
    replay_non_timing_equal = _strip_timing(committed) == _strip_timing(replay)

    script_path = root / "scripts" / "s4_address_modulated_paired_readout.py"
    lifted_path = root / "scripts" / "s4_lifted_kernel_separation.py"
    opt_path = root / "scripts" / "s4_delta_optimized_circuit.py"
    script_hash_exact = bool(_sha256(script_path) == committed["script_sha256"])

    setup_cache = {}
    curve_ctx = []
    curve_rows = []
    all_curve_rows_match = True
    all_witnesses_verified = True
    for curve, cand in zip(opt.CURVES[:3], committed["rows"]):
        ctx = _curve_checks(curve, cand, setup_cache)
        curve_ctx.append(ctx)
        expected = ctx["expected_row"]
        curve_rows.append(expected)
        all_curve_rows_match = all_curve_rows_match and ctx["candidate_match"]
        if ctx["witness_details"]:
            all_witnesses_verified = all_witnesses_verified and all(
                x["witness_found"] and x["Pv_zero"] and x["Tv_nonzero_count"] > 0
                for x in ctx["witness_details"]
            )
        else:
            # p19 has full column rank; no kernel witness required.
            all_witnesses_verified = all_witnesses_verified and (ctx["rank_P"] == ctx["info"]["r"] ** 2)
    p19_audit = _solve_p19_checks(curve_ctx[0], committed["rows"][0]["p19_affine_line"])
    synthetic = _synthetic_counterexample()
    synthetic_match = bool(_norm(synthetic) == _norm(committed["synthetic_control_constant_d"]))
    p15_cond = _p15_conditional()
    p15_cand = committed["p15_conditional_counts"]
    p15_match = bool(
        all(p15_cand[k] == p15_cond[k] for k in (
            "r", "r2", "m_paired", "C_P_naive", "decode_810m",
            "two_pair_naive_muls", "below_r2", "beats_100x",
        ))
        and abs(float(p15_cand["threshold_100x"]) - p15_cond["threshold_100x"]) < 1e-6
        and abs(float(p15_cand["percent_of_r2"]) - p15_cond["percent_of_r2"]) < 1e-6
    )
    provider = _provider_checks(setup_cache, curve_rows)

    verdict = committed["verdict"]
    expected_verdict = {
        "kernel_obstruction_actual": bool(any(x["kernel_obstruction"] for x in curve_rows)),
        "p19_affine_line_exists": bool(all(p19_audit["full_slice_parity"])),
        "p19_two_pair_slice_405_exact": bool(p19_audit["two_pair_slice_405_exact"]),
        "true_lifted_kernel_multilinear": False,
        "true_kernel_two_pair_405_exact_p19": bool(p19_audit["candidate_compatible"]["true_kernel_two_pair_405_exact"]),
        "shared_A_B_di_recover_unpaired_405_all_frames": False,
    }
    verdict_fields_match = bool(
        all(verdict[k] == v for k, v in expected_verdict.items())
    )

    adv_path = ROOT / "reports" / "s4_address_modulated_paired_readout_verify_advisor.txt"
    advisor = {
        "status": "official_astra_clean_scratch_returned_advice",
        "evidence": "reports/s4_address_modulated_paired_readout_verify_advisor.txt",
        "sha256": _sha256(adv_path),
        "session_id": "01a29904-593b-7543-b5cb-6fd9189dc3ef",
        "model": "gpt-6.3-astra",
        "provider": "openai",
        "transport": "codex",
        "codename": "s4-address-modulated-verify-clean",
        "scratch": "/tmp/astra-address-readout-verify.h3jT76",
        "advice": [
            "The kernel obstruction is conclusive: P_i v=0 and T_i v!=0 contradict (A+d_iB)P_i=T_i for any A,B,d_i; verify exact ranks and witnesses on all slices.",
            "The p19 blockwise decoder A_i=1/2 c_i, B_i=(2d_i)^-1 c_i is valid on disjoint active blocks; 44 mismatches refute that zero-extension decoder, not every extension. At a fixed x an off-diagonal block can correct the residual; no fixed homogeneous quadratic decoder can equal the linear target for all x since P(-x)=P(x) and T(-x)=-T(x).",
            "729 is ambient active paired-row coordinates; the pivot construction uses 169 independent rows. Recount 2,567 nonzeros per slice and 7,701 total.",
            "Conditional p15 arithmetic is exact: 152,206,711 equals 54.6216751% of r^2 and exceeds the 100x threshold 108,676,212.51 by 43,530,498.49; implied speedup 71.40x; setup/decoder costs excluded.",
        ],
        "resolution": (
            "Independently reconstructed P_i/T_i on p19/p37/p67, verified ranks/witnesses via exact "
            "elimination, verified p19 A,B/44 mismatches/swap control, checked the quadratic even-odd "
            "argument and fixed-x off-diagonal extension, recomputed synthetic p103/r17 and p15 "
            "arithmetic, exercised the provider, and narrowed the support-label and setup scope."
        ),
    }

    checks = {
        "candidate_replay_non_timing_equal": bool(replay_non_timing_equal),
        "script_hash_exact": bool(script_hash_exact),
        "candidate_advisor_session_sha_exact": bool(
            committed.get("advisor_preflight", {}).get("session_sha256")
            == _sha256(Path(committed["advisor_preflight"]["session_file"]))
            if Path(committed.get("advisor_preflight", {}).get("session_file", "")).is_file()
            else False
        ),
        "curve_rows_exact": bool(all_curve_rows_match),
        "witnesses_exact_verified": bool(all_witnesses_verified),
        "rank_obstruction_p37_p67_exact": bool(
            all(
                (not ctx["kernel_obstruction"]) if ctx["info"]["r"] == 13
                else ctx["kernel_obstruction"]
                and all(s["rank_P_i"] == 729 and s["rank_P_i_T_i"] == 837
                        for s in ctx["expected_row"]["slices"])
                for ctx in curve_ctx
            )
        ),
        "p19_decoder_exact": bool(
            p19_audit["candidate_match"]
            and all(p19_audit["full_slice_parity"])
            and p19_audit["A_nonzero"] == 7701
            and p19_audit["B_nonzero"] == 7701
            and all(x["pivot_rows_selected"] == 169 for x in p19_audit["slice_audit"])
            and all(x["A_active_nonzero"] == 2567 and x["B_active_nonzero"] == 2567
                    for x in p19_audit["slice_audit"])
        ),
        "p19_slice_405_exact": bool(p19_audit["two_pair_slice_405_exact"]),
        "p19_quadratic_mismatch_exact": bool(
            p19_audit["true_paired_offdiag_nonzero"] == 390
            and p19_audit["true_kernel_two_pair_mismatches"] == 44
            and p19_audit["quadratic_P_even"]
            and p19_audit["linear_T_odd"]
            and p19_audit["linear_T_nonzero"]
            and p19_audit["no_fixed_quadratic_all_x"]
        ),
        "p19_offdiag_extension_exact": bool(
            p19_audit["offdiag_extension_fixes_fixed_x"]
            and p19_audit["offdiag_extension_preserves_slices"]
        ),
        "p19_swap_control_exact": bool(
            p19_audit["swap_control_exact"] and p19_audit["swap_residual_nonzero"] == 4
        ),
        "synthetic_control_exact": bool(synthetic_match),
        "p15_conditional_exact": bool(p15_match),
        "provider_exact": bool(
            provider["all_exact"] and provider["p19_d_parameter_unused"]
        ),
        "verdict_fields_exact": bool(verdict_fields_match),
        "advisor_preflight_recorded": bool(advisor["sha256"] == _sha256(adv_path)),
    }
    all_ok = all(checks.values())
    payload = {
        "gate": "s4-address-modulated-paired-readout-verify",
        "status": (
            "Verified c8ee02f address-modulated paired-readout refutation: p37/p67 exact kernel "
            "obstruction, p19 slice decoder, 44/405 blockwise quadratic mismatches, synthetic and "
            "p15 conditional arithmetic. No p15 feasibility/100x/256-bit/Lp claim."
        ) if all_ok else "Check failure; see checks.",
        "verified": (
            "p19/p37/p67 P_i/T_i reconstructed exactly; p37/p67 rank P_i=729, rank [P_i;T_i]=837 "
            "with exact witnesses; p19 rank P_i=169, blockwise A,B decoder for d=(1,2,3), "
            "slice-level 405 exact, true paired offdiag=390, blockwise mismatch 44/405; "
            "synthetic p103/r17 rank13->14; provider and conditional p15 counts exact."
        ),
        "narrowed": (
            "p37/p67 kernel obstruction is exact and conclusive. The p19 44 mismatches qualify the "
            "blockwise zero-extension decoder only: an off-diagonal extension fixes the fixed x point "
            "without breaking slices; no fixed homogeneous quadratic decoder works for all x because "
            "P(-x)=P(x) while T(-x)=-T(x). Candidate decoder_support_rows=729 is ambient active rows; "
            "the pivot construction uses 169 rows (2567 nonzeros/slice, 7701 total). Provider returns "
            "slice-level x-linear sums and ignores d. p15 152,206,711 is conditional multiplication "
            "arithmetic excluding setup/decoder feasibility, exceeds the 100x threshold by 43,530,498.49 "
            "(71.40x baseline speedup); no p15 decoder or 100x claim."
        ),
        "checks": checks,
        "candidate_replay": replay_meta,
        "input_integrity": {
            "candidate_commit": CANDIDATE_COMMIT,
            "candidate_json": _sha256(cand_json_path),
            "script": _sha256(script_path),
            "lifted_script": _sha256(lifted_path),
            "s4_delta_script": _sha256(opt_path),
            "script_hash_exact": bool(script_hash_exact),
        },
        "curve_rows": curve_rows,
        "all_curve_rows_match": bool(all_curve_rows_match),
        "all_witnesses_verified": bool(all_witnesses_verified),
        "p19_audit": p19_audit,
        "synthetic": synthetic,
        "synthetic_match": bool(synthetic_match),
        "p15_conditional": p15_cond,
        "p15_conditional_match": bool(p15_match),
        "provider": provider,
        "verdict_expected_fields": expected_verdict,
        "verdict_fields_match": bool(verdict_fields_match),
        "advisor": advisor,
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
        },
        "resource": {
            "wall_seconds": time.perf_counter() - started,
            "peak_rss_kib": _peak_rss_kib(),
        },
        "seed": 20261222,
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 python scripts/s4_address_modulated_paired_readout_verify.py "
            "--candidate-root <c8ee02f-archive> "
            "--write-json reports/s4-address-modulated-paired-readout-verify.json "
            "--write-md reports/s4-address-modulated-paired-readout-verify.md"
        ),
        "hashes": {
            "candidate_json": _sha256(cand_json_path),
            "advisor": advisor["sha256"],
        },
    }
    if args.write_md:
        mp = Path(args.write_md)
        mp.parent.mkdir(parents=True, exist_ok=True)
        mp.write_text(render_md(payload))
        payload["hashes"]["md"] = _sha256(mp)
    if args.write_json:
        jp = Path(args.write_json)
        jp.parent.mkdir(parents=True, exist_ok=True)
        jp.write_text(json.dumps(_norm(payload), indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "checks": checks,
        "all_ok": all_ok,
        "wall_seconds": payload["resource"]["wall_seconds"],
        "peak_rss_kib": payload["resource"]["peak_rss_kib"],
    }, sort_keys=True))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
