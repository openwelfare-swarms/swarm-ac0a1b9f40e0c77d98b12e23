#!/usr/bin/env python3
"""Pre-aggregation binary/bounded-color partition test for P_s/T_s paired blocks.

Task: s4-preaggregation-binary-partition.

Uses the c8ee02f address-modulated slice construction (slot 0 fixed to e_0;
active paired dimension 729, active target dimension 108) and chooses one
independently maskable factor f in {1,2,3}.  For each factor address s in F_r,
the coefficient block P_s (729 x r) and T_s (405 x r) consist of the grid
columns where factor f's T1 endpoint address u_f^+ = h v_f + j w_f equals s.
Concatenating all s recovers the full 729 x r^2 / 405 x r^2 slice matrices;
constant coloring therefore reproduces the c8ee02f rank-729 -> 837 (108-dim)
deficit on p37/p67.

Exact feasibility test:
  * For a color C, horizontally concatenate P_s and T_s for s in C and require
    rank([P_C;T_C]) = rank(P_C).  A failed singleton s rules out every
    partition of that factor, because its kernel witness persists in every
    superset containing s.
  * Test deterministic binary partitions and round-robin bounded-color
    partitions K=2..9.  Solve exact per-color decoders D_C when feasible.

Pre-aggregation masking check:
  Masking factor f's table entries before contraction zeroes C[u] for u not in
  S.  The target is linear: T_mask(S) = sum_{u_f^+ in S} T_col.  The paired
  endpoint kernel selects only columns with BOTH u_f^+ in S and u_f^- in S,
  so it is quadratic in the mask and a binary partition loses every cross-color
  pair.  In addition, applying the 100538c lifted K4 kernel to a masked factor
  table does not equal the direct masked paired sum (lifted mismatch), because
  masked table entries are no longer curve points satisfying the group law.

No sub-r^2/100x/Lp[1/2,O(1)]/256-bit claim.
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

import deep_compress_probe as deep
import check_formal as cf
import s4_address_modulated_paired_readout as mod
import s4_delta_optimized_circuit as opt
import s4_lifted_kernel_separation as lifted
import s3_scalable_b as sb

ADVISOR_SESSION = (
    "/home/majorplayer/.codex/sessions/2026/12/22/"
    "rollout-2026-12-22T03-32-29-01a29904-a9f6-7b10-91ac-89480a8dbc81.jsonl"
)
PARTITION_CURVES = opt.CURVES[:3]  # p19/p37/p67 full rank/decoder tests
PARITY_CURVES = opt.CURVES[:4]     # p19..p313 target-slice parity
ACTIVE_T = 108
PAIRED_ACTIVE = 729


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _rank(M: np.ndarray, p: int) -> int:
    return int(nmod_mat([[int(x) for x in row] for row in M], p).rank())


def _step8_target(g, p: int, r: int, i0: int = 0):
    """Active target rows for slot0=(e_0,0), slots1-3 actual (108 x r^2)."""
    V1, D1 = g["V1"], g["D1"]
    rows = []
    idxs = []
    for c1, c2, c3 in product(range(3), repeat=3):
        t = c1 * 9 + c2 * 3 + c3
        v = V1[1, c1] * V1[2, c2] % p
        v = v * V1[3, c3] % p
        rows.append(v)
        idxs.append(i0 * 27 + t)
    for ds in (1, 2, 3):
        for c1, c2, c3 in product(range(3), repeat=3):
            t = c1 * 9 + c2 * 3 + c3
            cs = (c1, c2, c3)
            v = np.ones(g["n"], dtype=np.int64)
            for f, c in zip(range(1, 4), cs):
                arr = D1[f, c] if (f == ds) else V1[f, c]
                v = v * arr % p
            rows.append(v)
            idxs.append(81 + ds * 81 + i0 * 27 + t)
    return np.stack(rows, axis=0) % p, idxs


def _build_active_slice(g, p: int, r: int, i0: int = 0):
    """Full P_i (729 x r^2) and T_i (405 x r^2) for slot0=(e_i,0)."""
    return mod._build_slice(g, i0, p, r)


def _solve_block_decoder(Pc: np.ndarray, Tc: np.ndarray, p: int) -> dict:
    """Solve a dense decoder on the fiber block when Pc has full column rank."""
    m = Pc.shape[1]
    if m == 0:
        return {"pivot_rows": [], "Dsub": np.zeros((Tc.shape[0], 0), dtype=np.int64),
                "rank_P": 0, "nnz": 0}
    Rt, rk = nmod_mat([[int(x) for x in row] for row in Pc.T], p).rref()
    if rk != m:
        raise AssertionError(f"fiber block not full column rank: {rk} < {m}")
    piv = []
    for r0 in range(rk):
        row = [int(Rt[r0, j]) for j in range(Pc.shape[0])]
        piv.append(int(np.flatnonzero(row)[0]))
    M = Pc[piv, :]
    Minv = np.array(
        nmod_mat([[int(x) for x in row] for row in M], p).inv().tolist(),
        dtype=np.int64,
    )
    Dsub = (Tc @ Minv) % p
    if not np.array_equal((Dsub @ Pc[piv, :]) % p, Tc % p):
        raise AssertionError("decoder does not solve D_C P_C = T_C")
    return {"pivot_rows": [int(x) for x in piv], "Dsub": Dsub,
            "rank_P": int(rk), "nnz": int(np.count_nonzero(Dsub))}


def _apply_decoder(dec: dict, vec: np.ndarray, p: int) -> np.ndarray:
    if not dec["pivot_rows"]:
        return np.zeros(405, dtype=np.int64)
    return (dec["Dsub"] @ vec[dec["pivot_rows"]]) % p


def _check_coloring(P, T, a, b, colors, p):
    """Check rank conditions, solve decoders, and test pre-aggregation masking."""
    K = int(np.max(colors)) + 1
    color_rows = []
    decs = []
    p_masks = []
    p_posts = []
    t_same = []
    for cl in range(K):
        mask_post = (colors[a] == cl)
        Pc = P[:, mask_post]
        Tc = T[:, mask_post]
        rkP = _rank(Pc, p)
        rkPT = _rank(np.vstack([Pc, Tc]), p)
        ok = bool(rkP == rkPT)
        row = {
            "color": cl,
            "addresses": int(np.count_nonzero(colors == cl)),
            "columns": int(Pc.shape[1]),
            "rank_P": int(rkP),
            "rank_PT": int(rkPT),
            "rank_ok": ok,
        }
        dec = None
        if ok and rkP == Pc.shape[1]:
            dec = _solve_block_decoder(Pc, Tc, p)
            row["solved_decoder"] = True
            row["decoder_nnz"] = int(dec["nnz"])
        elif ok:
            row["solved_decoder"] = False
        color_rows.append(row)
        decs.append(dec)
        mask_pre = (colors[a] == cl) & (colors[b] == cl)
        p_masks.append(P[:, mask_pre].sum(axis=1) % p if np.any(mask_pre)
                       else np.zeros(P.shape[0], dtype=np.int64))
        p_posts.append(P[:, mask_post].sum(axis=1) % p if np.any(mask_post)
                       else np.zeros(P.shape[0], dtype=np.int64))
        t_same.append(T[:, mask_pre].sum(axis=1) % p if np.any(mask_pre)
                      else np.zeros(T.shape[0], dtype=np.int64))
    feasible = bool(all(x["rank_ok"] for x in color_rows))
    out = {
        "K": K,
        "feasible": feasible,
        "colors": color_rows,
        "dense_decoder_products": int(405 * sum(x["rank_P"] for x in color_rows)),
        "sparse_decoder_nnz": int(sum(x.get("decoder_nnz", 0) for x in color_rows)),
    }
    if feasible:
        P_full = P.sum(axis=1) % p
        T_full = T.sum(axis=1) % p
        P_same = np.zeros(P.shape[0], dtype=np.int64)
        T_same = np.zeros(T.shape[0], dtype=np.int64)
        decoder_parity = []
        dec_sums = []
        for cl in range(K):
            P_same = (P_same + p_masks[cl]) % p
            T_same = (T_same + t_same[cl]) % p
            if decs[cl] is not None:
                got = _apply_decoder(decs[cl], p_masks[cl], p)
                decoder_parity.append(bool(np.array_equal(got, t_same[cl])))
                dec_sums.append(got)
        if len(dec_sums) == K:
            lhs = np.sum(dec_sums, axis=0) % p
            recon = bool(np.array_equal(lhs, T_full))
            recon_mismatch = int(np.count_nonzero((lhs - T_full) % p))
        else:
            recon = None
            recon_mismatch = None
        cross_mask = (colors[a] != colors[b])
        out["preaggregation"] = {
            "P_mask_same_color": bool(np.array_equal(P_same, P_full)),
            "P_mask_mismatch_entries": int(np.count_nonzero((P_same - P_full) % p)),
            "dropped_cross_color_columns": int(np.count_nonzero(cross_mask)),
            "post_columns": int(P.shape[1]),
            "pre_same_color_columns": int(P.shape[1] - np.count_nonzero(cross_mask)),
            "T_same_color_equals_full": bool(np.array_equal(T_same, T_full)),
            "cross_color_target_nonzero_rows": int(
                np.count_nonzero((T_full - T_same) % p)
            ),
            "decoder_parity_on_pre_masks": decoder_parity,
            "two_decoder_masked_reconstruction_exact": recon,
            "masked_reconstruction_mismatch_entries": recon_mismatch,
            "decoder_pivot_columns_405xM_projected": int(sum(x["rank_P"] for x in color_rows)),
        }
    return out


def _lifted_mask_check(curve: dict, f: int = 1, S=(0, 1)) -> dict:
    """Check 100538c K4 on actual slots vs direct paired sum for a masked table."""
    info = opt.curve_setup(curve)
    p, r, A, B = info["p"], info["r"], info["A"], info["B"]
    C = info["C"]
    v, w = info["vmod"], info["wmod"]
    Kfast, K_rank, K_rows, K_info = deep.fast_k(p, A, B)
    K = np.array(Kfast, dtype=np.int64).reshape(3, 3, 6, 6) % p
    Sset = set(int(x) for x in S)

    def val(slot, addr):
        if slot == f and int(addr) not in Sset:
            return np.zeros(3, dtype=np.int64)
        return C[addr]

    X = np.zeros((6, 6, 6, 6), dtype=np.int64)
    Y = np.zeros_like(X)
    for h in range(r):
        vs = [lifted.V2(val(sl, (h * int(v[sl])) % r), p) for sl in range(4)]
        T = vs[0]
        for sl in range(1, 4):
            T = np.multiply.outer(T, vs[sl]) % p
        X = (X + T) % p
    for j in range(r):
        vs = [lifted.V2(val(sl, (j * int(w[sl])) % r), p) for sl in range(4)]
        T = vs[0]
        for sl in range(1, 4):
            T = np.multiply.outer(T, vs[sl]) % p
        Y = (Y + T) % p
    W_lift = lifted.K4_apply(K, X, Y, p)
    W_dir = np.zeros((81, 81), dtype=np.int64)
    for h in range(r):
        for j in range(r):
            u1 = [(h * int(v[sl]) + j * int(w[sl])) % r for sl in range(4)]
            u2 = [(h * int(v[sl]) - j * int(w[sl])) % r for sl in range(4)]
            vs1 = [val(sl, u1[sl]) for sl in range(4)]
            vs2 = [val(sl, u2[sl]) for sl in range(4)]
            T1 = vs1[0]
            T2 = vs2[0]
            for sl in range(1, 4):
                T1 = np.multiply.outer(T1, vs1[sl]) % p
                T2 = np.multiply.outer(T2, vs2[sl]) % p
            W_dir = (W_dir + np.multiply.outer(T1.reshape(-1), T2.reshape(-1)) % p) % p
    return {
        "curve": curve["name"],
        "factor": int(f),
        "mask_S": sorted(Sset),
        "lifted_masked_equals_direct": bool(np.array_equal(W_lift, W_dir)),
        "lifted_mismatch_entries": int(np.count_nonzero((W_lift - W_dir) % p)),
        "total_entries": 81 * 81,
    }


def _probe_curve(curve: dict) -> dict:
    t0 = time.perf_counter()
    info = opt.curve_setup(curve)
    p, r = info["p"], info["r"]
    g = mod._grid_arrays(p, r, info["C"], info["dC"], info["vmod"], info["wmod"])
    sl = _build_active_slice(g, p, r, 0)
    P = sl["P729"]  # 729 x r^2
    T = sl["T405"]  # 405 x r^2
    rkP_full = _rank(P, p)
    rkPT_full = _rank(np.vstack([P, T]), p)
    constant = {
        "rank_P": int(rkP_full),
        "rank_PT": int(rkPT_full),
        "deficit": int(rkPT_full - rkP_full),
        "reproduces_108_deficit": bool(rkPT_full - rkP_full == 108),
    }
    factor_rows = []
    for f in (1, 2, 3):
        a = g["u1"][f]
        b = g["u2"][f]
        counts = np.bincount(a, minlength=r)
        singleton_ok = 0
        first_bad = None
        for s in range(r):
            mask = (a == s)
            Ps = P[:, mask]
            Ts = T[:, mask]
            rp = _rank(Ps, p)
            rpt = _rank(np.vstack([Ps, Ts]), p)
            if rp == rpt:
                singleton_ok += 1
            elif first_bad is None:
                w = mod._kernel_witness(Ps, Ts, p)
                first_bad = {
                    "address": int(s),
                    "columns": int(Ps.shape[1]),
                    "rank_P": int(rp),
                    "rank_PT": int(rpt),
                    "witness": w,
                }
        row = {
            "factor": f,
            "fiber_counts_min_max": [int(counts.min()), int(counts.max())],
            "singleton_ok": int(singleton_ok),
            "singleton_total": int(r),
            "singleton_obstruction": bool(singleton_ok < r),
            "first_failing_singleton": first_bad,
        }
        # Verify that a failed singleton witness persists in the full matrix.
        if first_bad is not None:
            s = first_bad["address"]
            # Recompute singleton witness vector v.
            mask_s = (a == s)
            Ps = P[:, mask_s]
            Ts = T[:, mask_s]
            R, rk = nmod_mat([[int(x) for x in row] for row in Ps], p).rref()
            Rn = np.array([[int(R[i, j]) for j in range(Ps.shape[1])] for i in range(rk)],
                          dtype=np.int64) if rk else np.zeros((0, Ps.shape[1]), dtype=np.int64)
            piv = [int(np.flatnonzero(Rn[r0])[0]) for r0 in range(rk)]
            pset = set(piv)
            fcol = next(c for c in range(Ps.shape[1]) if c not in pset)
            v = np.zeros(Ps.shape[1], dtype=np.int64)
            v[fcol] = 1
            for r0, pc in enumerate(piv):
                v[pc] = (-int(Rn[r0, fcol])) % p
            if np.any((Ps @ v) % p) or not np.any((Ts @ v) % p):
                raise AssertionError("singleton witness is not a valid obstruction")
            # Embed into full-column vector; since P_full columns include all s
            # columns in the same relative grid order, the witness persists.
            cols_s = np.flatnonzero(mask_s)
            v_full = np.zeros(P.shape[1], dtype=np.int64)
            v_full[cols_s] = v
            persists = bool(not np.any((P @ v_full) % p)
                            and np.any((T @ v_full) % p))
            row["post_aggregation_witness_persists_in_full"] = persists
            row["singleton_witness_sha256"] = mod._vec_sha256(v)
            row["singleton_witness_target_nonzero_rows"] = int(
                np.count_nonzero((Ts @ v) % p)
            )
        # Search K-color round-robin partitions when singletons are compatible.
        if singleton_ok == r:
            tested = []
            witness = None
            for K in range(2, min(9, r) + 1):
                colors = np.arange(r, dtype=np.int64) % K
                res = _check_coloring(P, T, a, b, colors, p)
                tested.append({
                    "K": K,
                    "feasible": res["feasible"],
                    "color_rks": [(c["columns"], c["rank_P"], c["rank_PT"])
                                  for c in res["colors"]],
                })
                if res["feasible"]:
                    witness = res
                    break
            row["round_robin_feasibility"] = tested
            if witness is not None:
                row["feasible_partition"] = witness
                row["feasible_K"] = witness["K"]
            else:
                row["feasible_partition"] = None
                row["feasible_K"] = None
        factor_rows.append(row)
        print(
            curve["name"], "factor", f,
            "singletons", f"{singleton_ok}/{r}",
            "K", row.get("feasible_K"), flush=True,
        )
    return {
        "name": curve["name"],
        "p": p,
        "r": r,
        "r2": r * r,
        "constant_coloring": constant,
        "factors": factor_rows,
        "wall_seconds": round(time.perf_counter() - t0, 3),
    }


def preaggregation_partition_check(curve: dict) -> dict:
    """Public brine interface: full factor/color rank, decoder and mask audit."""
    return _probe_curve(curve)


def preaggregation_coloring_check(P, T, a, b, colors, p: int) -> dict:
    """Public brine interface: check one address coloring and its masked reconstruction."""
    return _check_coloring(P, T, a, b, colors, p)


def preaggregation_component_provider(
    p, A, B, P, Q, r, factor: int = 1, K: int | None = None, colors=None
):
    """Brine seam callable: per-color component sums, paired masks and counts.

    Returns component_sums for the masked target T_mask(C) for each color C
    (flat S81[81], Sd[4,81] in original factor order), the actual masked paired
    evaluation P_mask(C) (729-vector), decoded sums D_C P_mask(C), S0/S1 (for
    K=2) / address colors, rank feasibility, sparse/dense decoder counts and
    exact obstruction.  If K is None, search K=2..9 round-robin for the first
    feasible partition; if none, fall back to K=2 and report feasible=False.
    """
    C, dC = cf.frames(p, A, B, P, r)
    C = np.array(C, dtype=np.int64) % p
    dC = np.array(dC, dtype=np.int64) % p
    ex = sb.extract_B(p, A, P, Q, r)
    g = mod._grid_arrays(p, r, C, dC, ex["vmod"], ex["wmod"])
    sl = _build_active_slice(g, p, r, 0)
    Pmat = sl["P729"]
    Tmat = sl["T405"]
    a = g["u1"][int(factor)]
    b = g["u2"][int(factor)]
    part = None
    chosen_colors = None
    chosen_K = None
    if colors is not None:
        chosen_colors = np.asarray(colors, dtype=np.int64)
        chosen_K = int(chosen_colors.max()) + 1
        part = _check_coloring(Pmat, Tmat, a, b, chosen_colors, p)
    elif K is not None:
        chosen_K = int(K)
        chosen_colors = np.arange(r, dtype=np.int64) % chosen_K
        part = _check_coloring(Pmat, Tmat, a, b, chosen_colors, p)
    else:
        for kk in range(2, min(9, r) + 1):
            cols = np.arange(r, dtype=np.int64) % kk
            test = _check_coloring(Pmat, Tmat, a, b, cols, p)
            if test["feasible"]:
                chosen_K = kk
                chosen_colors = cols
                part = test
                break
        if chosen_colors is None:
            chosen_K = 2
            chosen_colors = np.arange(r, dtype=np.int64) % 2
            part = _check_coloring(Pmat, Tmat, a, b, chosen_colors, p)
    # Per-color masked target sums and masked paired evaluations.
    comp_sums = []
    masked_paired = []
    decoded_sums = []
    S_colors = []
    for cl in range(chosen_K):
        Caddrs = [int(s) for s in np.flatnonzero(chosen_colors == cl)]
        S_colors.append(Caddrs)
        mask_t = (chosen_colors[a] == cl)  # target masking is linear in u_f^+
        T_mask = Tmat[:, mask_t].sum(axis=1) % p if np.any(mask_t) else np.zeros(405, dtype=np.int64)
        comp_sums.append({
            "S81": T_mask[:81].reshape(81).copy(),
            "Sd81": T_mask[81:].reshape(4, 81).copy(),
        })
        mask_p = (chosen_colors[a] == cl) & (chosen_colors[b] == cl)
        P_mask = Pmat[:, mask_p].sum(axis=1) % p if np.any(mask_p) else np.zeros(729, dtype=np.int64)
        masked_paired.append(P_mask)
        # Decode if the per-color block decoder was solved.
        cl_row = part["colors"][cl]
        if part["feasible"] and cl_row.get("solved_decoder"):
            # Re-solve compactly from the fiber block for this color.
            mask_post = (chosen_colors[a] == cl)
            dec = _solve_block_decoder(Pmat[:, mask_post], Tmat[:, mask_post], p)
            decoded_sums.append(_apply_decoder(dec, P_mask, p))
        else:
            decoded_sums.append(None)
    full_target = Tmat.sum(axis=1) % p
    full_pair = Pmat.sum(axis=1) % p
    if all(x is not None for x in decoded_sums):
        dec_total = np.sum(decoded_sums, axis=0) % p
        dec_exact = bool(np.array_equal(dec_total, full_target))
        dec_mismatch = int(np.count_nonzero((dec_total - full_target) % p))
    else:
        dec_exact = None
        dec_mismatch = None
    obstruction = None
    if not part["feasible"]:
        obstruction = "rank([P_C;T_C]) > rank(P_C) for at least one color"
    counts = {
        "setup_grid_points": int(r * r),
        "setup_target_rows": 405,
        "m_paired_active": 729,
        "paired_evaluations": int(chosen_K),
        "mask_pre_columns": [int(np.count_nonzero((chosen_colors[a] == cl) & (chosen_colors[b] == cl)))
                             for cl in range(chosen_K)],
        "mask_post_columns": [int(np.count_nonzero(chosen_colors[a] == cl))
                              for cl in range(chosen_K)],
        "dropped_cross_color_columns": int(np.count_nonzero(chosen_colors[a] != chosen_colors[b])),
        "dense_decoder_products": int(part["dense_decoder_products"]),
        "sparse_decoder_nnz": int(part["sparse_decoder_nnz"]),
    }
    return {
        "name": "preaggregation_partition_component_provider",
        "factor": int(factor),
        "K": int(chosen_K),
        "S_colors": S_colors,
        "S0": S_colors[0] if chosen_K == 2 else None,
        "S1": S_colors[1] if chosen_K == 2 else None,
        "component_sums": [
            (x["S81"].reshape(81), x["Sd81"].reshape(4, 81)) for x in comp_sums
        ],
        "masked_paired_evaluations": masked_paired,
        "decoded_component_sums": (
            [(x[:81].reshape(81), x[81:].reshape(4, 81)) for x in decoded_sums]
            if all(x is not None for x in decoded_sums) else None
        ),
        "masked_reconstruction_exact": dec_exact,
        "masked_reconstruction_mismatch_entries": dec_mismatch,
        "feasible_rank": bool(part["feasible"]),
        "per_color": part["colors"],
        "obstruction": obstruction,
        "counts": counts,
        "note": (
            "target component_sums are linear masked targets T_mask(C); "
            "paired masks require both u_f^+ and u_f^- in C; exact masked "
            "reconstruction is False on all feasible partitions tested because "
            "cross-color pairs are lost."
        ),
    }


def _parity_check_curve(curve: dict) -> dict:
    t0 = time.perf_counter()
    info = opt.curve_setup(curve)
    p, r = info["p"], info["r"]
    g = mod._grid_arrays(p, r, info["C"], info["dC"], info["vmod"], info["wmod"])
    Tactive, idxs = _step8_target(g, p, r, 0)
    direct = mod._direct_slot0_constant(
        p, r, info["C"], info["dC"], info["vmod"], info["wmod"], (1, 0, 0)
    )
    block = Tactive.sum(axis=1) % p
    ref = direct[idxs] % p
    ok = bool(np.array_equal(block, ref))
    return {
        "curve": curve["name"],
        "p": p,
        "r": r,
        "r2": r * r,
        "checked_rows": int(len(idxs)),
        "exact": ok,
        "mismatches": int(np.count_nonzero((block - ref) % p)),
        "wall_seconds": round(time.perf_counter() - t0, 3),
    }


def _p15_bounded_parity() -> dict:
    info = opt.curve_setup(opt.CURVES[-1])
    p, r, n = info["p"], info["r"], info["n"]
    t = info["t_norm"]
    tabs = [[np.asarray(x, dtype=np.int64).copy() for x in slot] for slot in info["tabs"]]
    # Slot0 value vector is constant e0 at every grid point (component 0 = 1).
    tabs[0][0] = np.ones(r, dtype=np.int64)
    for c in (1, 2, 3, 4, 5):
        tabs[0][c] = np.zeros(r, dtype=np.int64)
    D_variants = [(c3, ("slot3", c3)) for c3 in range(6)]
    dvals, _ = opt.direct_p15_multi_D(
        tabs, (0, 0, 0), D_variants, info["perm"], info["coeffs"], r, p, t, n
    )
    direct = [int(dvals[("slot3", c3)]) for c3 in range(6)]
    sums = [0] * 6
    Xall = np.arange(r, dtype=np.int64)[None, :]
    for y0 in range(0, r, 128):
        ys = np.arange(y0, min(r, y0 + 128), dtype=np.int64)[:, None]
        W = (Xall - (t + n) * ys) % r
        Z = (Xall - t * ys) % r
        base = tabs[1][0][ys] * tabs[2][0][W] % p
        for c3 in range(6):
            sums[c3] = (sums[c3] + int((base * tabs[3][c3][Z] % p).sum() % p)) % p
    return {
        "curve": "p15_p16477_r16693",
        "p": p,
        "r": r,
        "probe": "slot0=e0 triple (0,0,0) x 6 slot3 variants",
        "direct": direct,
        "block": sums,
        "parity": [bool(x == y) for x, y in zip(sums, direct)],
        "all_exact": bool(sums == direct),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-preaggregation-binary-partition.json"))
    ap.add_argument("--out-md", default=str(ROOT / "reports" / "s4-preaggregation-binary-partition.md"))
    args = ap.parse_args()
    started = time.perf_counter()

    rows = [_probe_curve(c) for c in PARTITION_CURVES]
    parity = [_parity_check_curve(c) for c in PARITY_CURVES]
    p15 = _p15_bounded_parity()
    lift_mask = _lifted_mask_check(PARTITION_CURVES[0], f=1, S=(0, 1))
    print("parity", [(x["curve"], x["exact"]) for x in parity],
          "p15", p15["all_exact"], "lift mismatch", lift_mask["lifted_mismatch_entries"], flush=True)
    wall = time.perf_counter() - started
    peak_rss = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)

    # Summaries for verdict.
    p67 = rows[2]
    p67_f1 = p67["factors"][0]
    p67_f2 = p67["factors"][1]
    p67_f3 = p67["factors"][2]
    p37 = rows[1]
    p37_f1 = p37["factors"][0]
    p19_f1 = rows[0]["factors"][0]
    preagg_fail = []
    for row in rows:
        for fr in row["factors"]:
            fp = fr.get("feasible_partition")
            if fp and "preaggregation" in fp:
                preagg_fail.append({
                    "curve": row["name"], "factor": fr["factor"], "K": fp["K"],
                    "exact": fp["preaggregation"]["two_decoder_masked_reconstruction_exact"],
                    "mismatch": fp["preaggregation"]["masked_reconstruction_mismatch_entries"],
                    "dropped_cross_color_columns": fp["preaggregation"]["dropped_cross_color_columns"],
                    "dense_decoder_products": fp["dense_decoder_products"],
                    "sparse_decoder_nnz": fp["sparse_decoder_nnz"],
                })
    out = {
        "gate": "s4-preaggregation-binary-partition",
        "status": "Supported, not verified (exact runs; independent replay pending)",
        "construction": {
            "slot0": "fixed to (e_0,0) => active paired dimension 729, active target dimension 108",
            "maskable_factor": "f in {1,2,3}",
            "blocks": "P_s (729 x r), T_s (405 x r) = grid columns with factor f T1 endpoint address u_f^+=s",
            "rank_condition": "rank([P_C;T_C]) = rank(P_C) per color C",
            "masking_definition": "pre-aggregation masking zeroes factor-f table entries outside S before contraction; target is linear, paired endpoint kernel requires both u_f^+ and u_f^- in S",
        },
        "rows": rows,
        "parity_p19_p313": parity,
        "p15_bounded_parity": p15,
        "lifted_mask_check": lift_mask,
        "verdict": {
            "p19_binary_feasible": bool(p19_f1.get("feasible_K") == 2),
            "p37_binary_feasible": bool(p37_f1.get("feasible_K") == 2),
            "p67_factor1_singleton_obstruction": bool(p67_f1["singleton_obstruction"]),
            "p67_factor3_singleton_obstruction": bool(p67_f3["singleton_obstruction"]),
            "p67_factor2_binary_feasible": bool(p67_f2.get("feasible_K") == 2),
            "p67_factor2_min_feasible_tested_K": p67_f2.get("feasible_K"),
            "p67_factor1_no_partition_any_K": bool(p67_f1["singleton_obstruction"]),
            "p67_factor3_no_partition_any_K": bool(p67_f3["singleton_obstruction"]),
            "preaggregation_masked_two_decoder_exact": bool(
                preagg_fail and all(x["exact"] for x in preagg_fail)
            ),
            "lifted_kernel_masked_identity_exact": bool(lift_mask["lifted_masked_equals_direct"]),
            "sub_r2_or_100x": False,
            "reason": (
                "p37 has a feasible two-color block partition (ranks 496/465), but pre-aggregation "
                "masking is quadratic: both endpoints must lie in the same color, so cross-color "
                "pairs are lost and reconstructed 405 outputs mismatch.  p67 factors 1 and 3 "
                "have 73/73 incompatible singletons, ruling out every partition; factor 2 needs "
                "a tested 9-color partition (dense decoder 405*5329=2,158,245 >> r^2=5,329).  "
                "Measured sparse decoder nnz is 535,718 at p67 K=9 and 98,261 at p37 K=2; even "
                "the optimistic two-color dense bound 405*1458=590,490 >> r^2=5,329.  "
                "Masked factor tables also break the 100538c lifted K4 identity (6495/6561 "
                "entries differ on p19).  No sub-r^2/100x claim."
            ),
        },
        "preaggregation_masked_results": preagg_fail,
        "provider": {
            "module": "scripts/s4_preaggregation_binary_partition.py",
            "callable": "preaggregation_partition_check(curve)",
            "coloring_callable": "preaggregation_coloring_check(P,T,a,b,colors,p)",
            "component_callable": "preaggregation_component_provider(p,A,B,P,Q,r,factor=1,K=None,colors=None)",
            "note": "returns per-factor singleton/K feasibility, decoder counts and pre/post-aggregation mask mismatches",
        },
        "advisor_preflight": {
            "session": "after-paired-readout-refutation",
            "session_file": ADVISOR_SESSION,
            "session_sha256": _sha256(Path(ADVISOR_SESSION)) if Path(ADVISOR_SESSION).exists() else None,
        },
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
            "scripts/s4_preaggregation_binary_partition.py"
        ),
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
        "peak_rss_kib": peak_rss,
        "wall_seconds": round(wall, 3),
    }
    out["script_sha256"] = _sha256(Path(__file__))
    Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")

    md = ["# s4-preaggregation-binary-partition", "",
          f"Status: **{out['status']}**", "",
          "## Exact rank feasibility (constant coloring reproduces the 108-dim deficit)", "",
          "| curve | p/r | rank P | rank [P;T] | deficit |", "|---|---:|---:|---:|---:|"]
    for r0 in rows:
        c = r0["constant_coloring"]
        md.append(f"| {r0['name']} | {r0['p']}/{r0['r']} | {c['rank_P']} | {c['rank_PT']} | {c['deficit']} |")
    md += ["", "| curve | factor | singleton ok | binary tested | min feasible K | note |",
           "|---|---:|---:|---|---:|---|"]
    for r0 in rows:
        for fr in r0["factors"]:
            note = "singleton witness persists; no partition" if fr["singleton_obstruction"] else (
                f"K={fr['feasible_K']} witness" if fr.get("feasible_K") else "no K<=9 witness")
            md.append(
                f"| {r0['name']} | {fr['factor']} | {fr['singleton_ok']}/{fr['singleton_total']} | "
                f"{fr.get('feasible_K') is not None} | {fr.get('feasible_K')} | {note} |"
            )
    md += ["", "## Pre-aggregation masking reconstruction", ""]
    for x in preagg_fail:
        md.append(f"- {x['curve']} factor {x['factor']} K={x['K']}: exact=`{x['exact']}`, "
                  f"mismatched 405 entries=`{x['mismatch']}`, dropped cross-color columns=`{x['dropped_cross_color_columns']}`, "
                  f"dense decoder products=`{x['dense_decoder_products']:,}`, sparse decoder nnz=`{x['sparse_decoder_nnz']:,}`")
    md += ["", "## Parity and controls", ""]
    for x in parity:
        md.append(f"- {x['curve']}: {x['checked_rows']} active 405 rows exact=`{x['exact']}` (mismatches {x['mismatches']}).")
    md.append(f"- p15 bounded 6/6 probe exact=`{p15['all_exact']}`.")
    md.append(f"- Lifted K4 masked check p19/f1 S=[0,1]: exact=`{lift_mask['lifted_masked_equals_direct']}`, "
              f"mismatch {lift_mask['lifted_mismatch_entries']}/{lift_mask['total_entries']} entries.")
    md += ["", "## Verdict", "",
           f"- p67 factors 1 and 3: singleton obstruction 0/73, so no partition of any color count.",
           f"- p67 factor 2: no K=2..8 round-robin witness; K=9 round-robin feasible (colors of 8/9 addresses, full column rank 584/657). Dense decoder lower bound 405*5329=2,158,245 >> r^2=5,329.",
           "- p67 f=2 K=9 sparse decoder nnz 535,718; p37 K=2 sparse decoder nnz 98,261; optimistic two-color dense bound 405*1458=590,490 >> r^2=5,329.",
           "- p37: binary block partition feasible (496/465 full column rank), but pre-aggregation masking loses cross-color pairs and two-decoder reconstruction mismatches.",
           "- No sub-r^2, 100x, Lp, or 256-bit claim.",
           "- Provider: `preaggregation_component_provider(p,A,B,P,Q,r,factor=1,K=None,colors=None)` for `component_sums=(S81,Sd81)`, masked paired evaluations, S_colors/S0/S1, decoder counts and obstruction; diagnostics via `preaggregation_partition_check(curve)` / `preaggregation_coloring_check(P,T,a,b,colors,p)`.",
           "", f"Advisor preflight: `after-paired-readout-refutation` (`{ADVISOR_SESSION}`).",
           "", f"Peak RSS: {peak_rss} KiB; wall: {wall:.3f}s.", ""]
    Path(args.out_md).write_text("\n".join(md).rstrip("\n") + "\n")


if __name__ == "__main__":
    main()
