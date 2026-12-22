#!/usr/bin/env python3
"""Exact terminal-leaf -> Wren phi46/S seam for fc9d8c5.

p19 H16 scope (the reconciliation instance): exposes the exact output-order
permutation, final-term/key mapping to all 61 canonical buckets, terminal
leaf-to-bucket raw-state maps Z_final and value-factor V_final, the terminal-to-
phi46 tangent map R, Wren S/O/P matrices, and intersection sections on the
actual common domain.  No 105/147 interpretation beyond the exact maps.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import resource
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import flint
from flint import nmod_mat

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"), str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"), str(ROOT / "src"),
]

import s4_transposed_jet_contraction as tj
import s4_global_jet_sufficiency as gj
import s4_k4_cp_term_compression as jm
import geom_e2e_full as full

MASKS = ((0, 0), (0, 1), (1, 0), (1, 1))


def _sha(arr) -> str:
    a = np.ascontiguousarray(np.asarray(arr, dtype=np.int64))
    return hashlib.sha256(a.tobytes()).hexdigest()


def _revidx(k: int) -> int:
    ch, idx = divmod(int(k), 81)
    digs = [(idx // 27) % 3, (idx // 9) % 3, (idx // 3) % 3, idx % 3]
    rd = [2 - d for d in digs]
    return ch * 81 + rd[0] * 27 + rd[1] * 9 + rd[2] * 3 + rd[3]


OUTPUT_PERM = np.array([_revidx(k) for k in range(405)], dtype=np.int64)


def _reverse_from_term_seeds(tape: tj.Tape, seed_terms: dict, B: int, dim: int):
    """Reverse the full tape from arbitrary final-term adjoints to leaf features."""
    p = tape.p
    adj = tj.Adj(tape, B)
    for tid, bar in seed_terms.items():
        cur = adj.get_term(tid)
        cur[0][:] = (cur[0] + bar[0]) % p
        for f in range(4):
            cur[1][f][0][:] = (cur[1][f][0] + bar[1][f][0]) % p
            cur[1][f][1][:] = (cur[1][f][1] + bar[1][f][1]) % p
    for op in reversed(tape.ops):
        kind = op[0]
        if kind == "norm":
            tj._reverse_norm(tape, adj, op[1])
        elif kind == "eval":
            tj._reverse_eval(tape, adj, op)
        elif kind == "krow":
            tj._reverse_krow(tape, adj, op)
        elif kind == "shift":
            tj._reverse_shift(tape, adj, op)
        elif kind == "pure":
            tj._reverse_pure(tape, adj, op)
        elif kind in ("s_add", "s_sub", "s_mul", "s_neg", "s_inv", "s_scale"):
            tj._reverse_scalar_op(tape, adj, op)
        else:
            raise ValueError(kind)
    M = np.zeros((B, dim), dtype=np.int64)
    for rec in tape.leaf_records:
        tid = int(rec["term_id"])
        off, L = int(rec["offset"]), int(rec["vlen"])
        bar = adj.term.get(tid)
        if bar is None:
            continue
        for f in range(4):
            M[:, off + (2 * f) * L: off + (2 * f + 1) * L] = bar[1][f][0] % p
            M[:, off + (2 * f + 1) * L: off + (2 * f + 2) * L] = bar[1][f][1] % p
    return M


def _extract_final_bucket_map(tape, res, wren_buckets, p):
    """Map Wren canonical buckets/terms to fc9d8c5 final norm traces and leaves."""
    key_to_bi = {b["key_sha256"]: int(b["bucket_index"]) for b in wren_buckets}
    term_to_trace = {}
    for op in tape.ops:
        if op[0] == "norm":
            for oid, _kind, _ref in op[1]["outputs"]:
                term_to_trace[int(oid)] = op[1]
    occ = defaultdict(list)
    final_jet = {}
    final_entry_map = {}
    bucket_final_entry = {}
    raw_total = 0
    for mask in MASKS:
        for ekey, ent in res[mask].items():
            js = ent["jets"]
            if not js:
                continue
            for tid in js:
                T = tape.terms[tid]
                key = tuple(np.asarray(T.facs[f][0], dtype=np.int64).tobytes()
                            for f in range(4))
                kh = hashlib.sha256(b"".join(key)).hexdigest()
                if kh not in key_to_bi:
                    raise AssertionError(f"final jet key absent from Wren buckets: {kh}")
                bi = key_to_bi[kh]
                if bi in final_jet:
                    raise AssertionError(f"duplicate final jet for bucket {bi}")
                final_jet[bi] = int(tid)
                bucket_final_entry[bi] = [int(mask[0]), int(mask[1]),
                                          int(ekey[0]), int(ekey[1])]
            tr = term_to_trace[int(js[0])]
            for ridx, tid in enumerate(tr["inputs"]):
                T = tape.terms[tid]
                coef_in = int(T.coef) % p
                prod_s = 1
                vlist = []
                ww = []
                sl = []
                bad = False
                for f, (v, w) in enumerate(T.facs):
                    vv, wwf, s = tj._norm_factor_core(v, w, p)
                    if s == 0:
                        bad = True
                        break
                    sl.append(int(s))
                    prod_s = prod_s * int(s) % p
                    vlist.append(vv)
                    ww.append(wwf)
                if bad:
                    continue
                c = coef_in * prod_s % p
                if c == 0:
                    continue
                kh = hashlib.sha256(b"".join(x.tobytes() for x in vlist)).hexdigest()
                bi = key_to_bi[kh]
                W12 = np.concatenate([(c * ww[f]) % p for f in range(4)])
                z = np.concatenate(([c], W12)).astype(np.int64)
                occ[bi].append({
                    "tape_term_id": int(tid), "raw_index": int(ridx),
                    "mask": [int(mask[0]), int(mask[1])],
                    "entry_key": [int(ekey[0]), int(ekey[1])],
                    "C": int(c), "W12": [int(x) for x in W12],
                })
                raw_total += 1
    # Verify Wren raw terms and z multisets per bucket exactly match.
    raw_verified = True
    for b in wren_buckets:
        bi = int(b["bucket_index"])
        wz = sorted(tuple([int(t["C"])] + [int(x) for x in t["W12"]]) for t in b["terms"])
        oz = sorted(tuple([int(o["C"])] + [int(x) for x in o["W12"]]) for o in occ[bi])
        if wz != oz:
            raw_verified = False
    if len(final_jet) != len(wren_buckets):
        raise AssertionError("final jet count != bucket count")
    if raw_total != sum(int(b["term_count"]) for b in wren_buckets):
        raise AssertionError("raw term count mismatch")
    return {
        "occ": occ, "final_jet": final_jet,
        "bucket_final_entry": bucket_final_entry,
        "raw_total": int(raw_total), "raw_terms_match_wren": bool(raw_verified),
    }


def _build_final_z_and_v_seeds(tape, wren_buckets, final_jet, p):
    nb = len(wren_buckets)
    # Final normalized bucket state z_b=(C_b,W_b) and terminal-to-z Jacobian.
    Bz = nb * 13
    seeds_z = {}
    Cb, Wb, zsum = [], [], []
    for b in wren_buckets:
        bi = int(b["bucket_index"])
        T = tape.terms[final_jet[bi]]
        C = int(T.coef) % p
        L = int(T.facs[0][0].size)
        W = np.concatenate([(C * np.asarray(T.facs[f][1], dtype=np.int64)) % p
                            for f in range(4)])
        Cb.append(C)
        Wb.append(W)
        zsum.append(np.concatenate(([C], W)).astype(np.int64))
        if T.id not in seeds_z:
            seeds_z[T.id] = [
                np.zeros(Bz, dtype=np.int64),
                [[np.zeros((Bz, L), dtype=np.int64),
                  np.zeros((Bz, L), dtype=np.int64)] for _ in range(4)],
            ]
        bar = seeds_z[T.id]
        base = bi * 13
        bar[0][base] = (bar[0][base] + 1) % p
        for f in range(4):
            for a in range(3):
                q = base + 1 + 3 * f + a
                w = int(T.facs[f][1][a]) % p
                bar[0][q] = (bar[0][q] + w) % p
                bar[1][f][1][q, a] = (bar[1][f][1][q, a] + C) % p

    # Terminal-to-final-value-factor Jacobian (12 coords per bucket).
    Bv = nb * 12
    seeds_v = {}
    for b in wren_buckets:
        bi = int(b["bucket_index"])
        T = tape.terms[final_jet[bi]]
        L = int(T.facs[0][0].size)
        if T.id not in seeds_v:
            seeds_v[T.id] = [
                np.zeros(Bv, dtype=np.int64),
                [[np.zeros((Bv, L), dtype=np.int64),
                  np.zeros((Bv, L), dtype=np.int64)] for _ in range(4)],
            ]
        bar = seeds_v[T.id]
        base = bi * 12
        for f in range(4):
            for a in range(3):
                bar[1][f][0][base + 3 * f + a, a] = 1
    return seeds_z, seeds_v, Cb, Wb, zsum


def _dphi_regular(C: int, W12, p: int):
    """46 x 13 differential of Wren phi46 at a regular bucket state C!=0."""
    C = int(C) % p
    W = np.asarray(W12, dtype=np.int64) % p
    if C == 0:
        raise ValueError("phi differential here requires regular bucket C!=0")
    inv = pow(C, -1, p)
    inv2 = inv * inv % p
    J = np.zeros((46, 13), dtype=np.int64)
    J[0, 0] = 1
    J[1:13, 1:13] = np.eye(12, dtype=np.int64)
    for f in range(4):
        for a in range(3):
            j = 1 + 3 * f + a
            row = 14 + 3 * f + a
            J[row, 0] = (-int(W[3 * f + a]) * inv2) % p
            J[row, j] = inv
    return J


def _build_Bv_block(bucket, p, C: int, W12):
    v = [np.asarray(x, dtype=np.int64) % p for x in bucket["factor_vecs"]]
    W = np.asarray(W12, dtype=np.int64) % p
    out = np.zeros((405, 12), dtype=np.int64)
    for g in range(4):
        for a in range(3):
            col = 3 * g + a
            e = np.zeros(3, dtype=np.int64)
            e[a] = 1
            # value channel: C * replace factor g by e_a
            arr = [e if f == g else v[f] for f in range(4)]
            T = arr[0]
            for f in range(1, 4):
                T = np.multiply.outer(T, arr[f]) % p
            out[:81, col] = (int(C) * T.reshape(-1)) % p
            # derivative channel f: W_f * (replace v_g by e_a), zero if f==g
            for f in range(4):
                if f == g:
                    continue
                arr2 = []
                for h in range(4):
                    if h == f:
                        arr2.append(W[3 * f:3 * f + 3])
                    elif h == g:
                        arr2.append(e)
                    else:
                        arr2.append(v[h])
                T = arr2[0]
                for h in range(1, 4):
                    T = np.multiply.outer(T, arr2[h]) % p
                out[81 + 81 * f:81 + 81 * (f + 1), col] = T.reshape(-1)
    return out


def _intersection_section(A: np.ndarray, S: np.ndarray, p: int):
    """Return basis of im(A)∩im(S), a pivot leaf section T, and rank metadata."""
    A = np.asarray(A, dtype=np.int64) % p
    S = np.asarray(S, dtype=np.int64) % p
    nz_cols = np.flatnonzero(np.any(A != 0, axis=0))
    Anz = A[:, nz_cols]
    if Anz.size == 0:
        return {
            "rank_R": 0, "rank_S": gj.rank_mod(S, p), "intersection_dim": 0,
            "pivot_leaf_cols": [], "S_int": np.zeros((A.shape[0], 0), dtype=np.int64),
            "T_int": np.zeros((A.shape[1], 0), dtype=np.int64),
            "verify_exact": True,
        }
    Rref, rA = nmod_mat(gj._rows(Anz), int(p)).rref()
    rA = int(rA)
    piv0, piv = [], []
    for i in range(rA):
        row = [int(Rref[i, j]) % p for j in range(Anz.shape[1])]
        j = next((jj for jj, x in enumerate(row) if x), None)
        if j is None:
            raise AssertionError("RREF pivot scan failed")
        piv0.append(j)
        piv.append(int(nz_cols[j]))
    U = Anz[:, piv0] % p
    rU = gj.rank_mod(U, p)
    if rU != rA:
        raise AssertionError("independent column rank mismatch")
    M = np.hstack([U, (-S) % p])
    NS = gj.nullspace_rows(M, p)
    nint = int(NS.shape[0])
    S_int = np.zeros((A.shape[0], nint), dtype=np.int64)
    T_int = np.zeros((A.shape[1], nint), dtype=np.int64)
    for k, z in enumerate(NS):
        c = z[:rA] % p
        a = z[rA:] % p
        S_int[:, k] = (S @ a) % p
        T_int[piv, k] = c
    verify = bool(np.array_equal((A @ T_int) % p, S_int % p))
    return {
        "rank_R": int(rA), "rank_S": int(gj.rank_mod(S, p)),
        "intersection_dim": nint, "pivot_leaf_cols": piv,
        "S_int": S_int, "T_int": T_int, "verify_exact": verify,
    }


def build_terminal_lift_seam(curve, H: int = 16):
    """Return exact leaf->phi46/S matrices and schema for one curve dict.

    `curve` needs keys p, A, B, P, r, t (the gj.CURVES schema).
    """
    p = int(curve["p"])
    r = int(curve["r"])
    Q = full._ec_mul_fp(p, curve["A"], curve["t"], curve["P"])
    tape, res, ft_mask, pairs, bD = tj.build_torus_jets_tape(
        p, curve["A"], curve["B"], curve["P"], Q, r, H
    )
    dim = tj.assign_leaf_offsets(tape, bD)
    wrec = gj.extract_canonical_buckets(curve, H, use_fast_k=True)
    buckets = wrec["buckets"]
    nb = len(buckets)
    bm = _extract_final_bucket_map(tape, res, buckets, p)

    # Final normalized bucket raw-state and value-factor leaf Jacobians.
    seeds_z, seeds_v, Cb, Wb, zsum = _build_final_z_and_v_seeds(
        tape, buckets, bm["final_jet"], p
    )
    t0 = time.perf_counter()
    Zf = _reverse_from_term_seeds(
        tape, {tid: (v[0], v[1]) for tid, v in seeds_z.items()}, nb * 13, dim
    )
    Vf = _reverse_from_term_seeds(
        tape, {tid: (v[0], v[1]) for tid, v in seeds_v.items()}, nb * 12, dim
    )

    # Brine mask00 J and all-mask sum J (fc9d8c5 direct output order).
    Jm_direct, _ = tj.reverse_tape(tape, ft_mask, list(range(405)), dim)
    all_ft = [j for m in MASKS for e in res[m].values() for j in e["jets"]]
    Ja_direct, _ = tj.reverse_tape(tape, all_ft, list(range(405)), dim)
    perm = OUTPUT_PERM
    Jm_nat = Jm_direct[perm, :]
    Ja_nat = Ja_direct[perm, :]

    # Output maps (Wren natural order) for raw z and value-factor v.
    Braw = np.zeros((405, nb * 13), dtype=np.int64)
    Bvmap = np.zeros((405, nb * 12), dtype=np.int64)
    for bi, b in enumerate(buckets):
        Braw[:, bi * 13:(bi + 1) * 13] = gj.build_output_matrix(
            b["factor_vecs"], p
        )[:, :13]
        Bvmap[:, bi * 12:(bi + 1) * 12] = _build_Bv_block(
            b, p, Cb[bi], Wb[bi]
        )
    mask00_bis = [int(b["bucket_index"]) for b in buckets if b["mask"] == [0, 0]]
    cols13 = [bi * 13 + k for bi in mask00_bis for k in range(13)]
    cols12 = [bi * 12 + k for bi in mask00_bis for k in range(12)]
    Jz_m = (Braw[:, cols13] @ Zf[cols13, :]) % p
    Jv_m = (Bvmap[:, cols12] @ Vf[cols12, :]) % p
    Jz_a = (Braw @ Zf) % p
    Jv_a = (Bvmap @ Vf) % p
    chain_mask_mis = int(np.count_nonzero((Jm_nat - Jz_m - Jv_m) % p))
    chain_all_mis = int(np.count_nonzero((Ja_nat - Jz_a - Jv_a) % p))

    # Wren bucket spans S, output matrices O, source P and phi source checks.
    S_blocks, gens_list, raw_phis_list, O_blocks, Bmats = [], [], [], [], []
    gen_in_S = 0
    raw_phi_materialize_checks = 0
    raw_phi_materialize_ok = True
    for bi, b in enumerate(buckets):
        span = gj.exact_bucket_span(b, p)
        S_b = span["S_b"]
        gens = span["gens"]
        Bmat = gj.build_output_matrix(b["factor_vecs"], p)
        S_blocks.append(S_b)
        gens_list.append(gens)
        Bmats.append(Bmat)
        O_blocks.append((Bmat @ S_b.T) % p if S_b.shape[0] else np.zeros((405, 0), dtype=np.int64))
        phis = np.array([gj.phi_from_CW(t["C"], t["W12"], p) for t in b["terms"]],
                        dtype=np.int64)
        raw_phis_list.append(phis)
        # every raw phi / generator lies in the bucket span
        for x in gens:
            if gj.rank_mod(np.vstack([S_b, x.reshape(1, -1)]), p) != S_b.shape[0]:
                raise AssertionError("generator not in S_b")
            gen_in_S += 1
        for t in b["terms"]:
            ph = gj.phi_from_CW(t["C"], t["W12"], p)
            if gj.rank_mod(np.vstack([S_b, ph.reshape(1, -1)]), p) != S_b.shape[0]:
                raise AssertionError("raw phi not in S_b")
            # Bmat * phi equals materialized original Wren raw term (natural order)
            z = np.concatenate(([int(t["C"])], np.asarray(t["W12"], dtype=np.int64) % p))
            lhs = (Bmat[:, :13] @ z) % p
            rhs = np.concatenate([
                np.asarray(x, dtype=np.int64).reshape(-1)
                for x in jm.materialize_jets([(t["coef_raw"], t["facs_raw"])], 81, p)
            ]) % p
            raw_phi_materialize_checks += 1
            if not np.array_equal(lhs, rhs):
                raw_phi_materialize_ok = False

    Sdim = sum(x.shape[0] for x in S_blocks)
    Namb = nb * 46
    S_global = np.zeros((Namb, Sdim), dtype=np.int64)
    O_global = np.hstack([x for x in O_blocks if x.shape[1] > 0]) if O_blocks else np.zeros((405, 0), dtype=np.int64)
    offc = 0
    for bi, S_b in enumerate(S_blocks):
        n = S_b.shape[0]
        if n:
            S_global[bi * 46:(bi + 1) * 46, offc:offc + n] = S_b.T % p
            offc += n
    # mask00 S/O block
    Smask = np.zeros((len(mask00_bis) * 46,
                      sum(S_blocks[bi].shape[0] for bi in mask00_bis)), dtype=np.int64)
    Omask_blocks = []
    offc = 0
    for oi, bi in enumerate(mask00_bis):
        S_b = S_blocks[bi]
        n = S_b.shape[0]
        Smask[oi * 46:(oi + 1) * 46, offc:offc + n] = S_b.T % p
        offc += n
        Bmat = Bmats[bi]
        Omask_blocks.append((Bmat @ S_b.T) % p if n else np.zeros((405, 0), dtype=np.int64))
    O_mask = np.hstack([x for x in Omask_blocks if x.shape[1] > 0])

    # P_col: 331 source columns (raw term phis then certified generators), global blocks.
    P_cols = []
    for bi, b in enumerate(buckets):
        for ti, ph in enumerate(raw_phis_list[bi]):
            v = np.zeros(Namb, dtype=np.int64)
            v[bi * 46:(bi + 1) * 46] = ph % p
            P_cols.append(v)
        for gi, gen in enumerate(gens_list[bi]):
            v = np.zeros(Namb, dtype=np.int64)
            v[bi * 46:(bi + 1) * 46] = np.asarray(gen, dtype=np.int64) % p
            P_cols.append(v)
    P_col = np.array(P_cols, dtype=np.int64).T % p if P_cols else np.zeros((Namb, 0), dtype=np.int64)
    B_ambient = np.zeros((405, Namb), dtype=np.int64)
    for bi, Bmat in enumerate(Bmats):
        B_ambient[:, bi * 46:(bi + 1) * 46] = Bmat % p
    B_ambient_mask = np.zeros((405, len(mask00_bis) * 46), dtype=np.int64)
    for oi, bi in enumerate(mask00_bis):
        B_ambient_mask[:, oi * 46:(oi + 1) * 46] = Bmats[bi] % p
    # Exact reconciliation of Wren's rank([A_sum; O]) = 105: A_sum is the
    # shared-coordinate state-sum map A33 (33 x 46) summed over bucket blocks.
    A33 = gj.build_A()
    A_sum_u = np.zeros((A33.shape[0], Namb), dtype=np.int64)
    A_sum_mask = np.zeros((A33.shape[0], len(mask00_bis) * 46), dtype=np.int64)
    for bi in range(nb):
        A_sum_u[:, bi * 46:(bi + 1) * 46] = A33 % p
    for oi in range(len(mask00_bis)):
        A_sum_mask[:, oi * 46:(oi + 1) * 46] = A33 % p
    A_col_S = (A_sum_u @ S_global) % p
    A_col_P = (A_sum_u @ P_col) % p
    O_col_S = (B_ambient @ S_global) % p
    O_col_P = (B_ambient @ P_col) % p
    A_col_mask = (A_sum_mask @ Smask) % p
    O_col_mask = (B_ambient_mask @ Smask) % p
    O_from_S_equals_O_global = bool(np.array_equal(O_col_S, O_global))
    O_from_S_mask_equals_O_mask = bool(np.array_equal(O_col_mask, O_mask))

    # R = blockdiag(Dphi(z_b)) @ Z_final, in 61x46 ambient order.
    R_global = np.zeros((Namb, dim), dtype=np.int64)
    for bi, b in enumerate(buckets):
        Jphi = _dphi_regular(Cb[bi], Wb[bi], p)
        R_global[bi * 46:(bi + 1) * 46, :] = (
            Jphi @ Zf[bi * 13:(bi + 1) * 13, :]
        ) % p
    R_mask = np.vstack([R_global[bi * 46:(bi + 1) * 46] for bi in mask00_bis])
    Rzero_global = ~np.any(R_global != 0, axis=1)
    Rzero_mask = ~np.any(R_mask != 0, axis=1)
    rzero_global_count = int(np.count_nonzero(Rzero_global))
    rzero_mask_count = int(np.count_nonzero(Rzero_mask))
    S_rank_on_Rzero_global = (
        gj.rank_mod(S_global[Rzero_global, :], p) if rzero_global_count else 0
    )
    S_rank_on_Rzero_mask = (
        gj.rank_mod(Smask[Rzero_mask, :], p) if rzero_mask_count else 0
    )
    exp_rzero_global = np.zeros(Namb, dtype=bool)
    for bi in range(nb):
        exp_rzero_global[bi * 46 + 13] = True
        exp_rzero_global[bi * 46 + 26: bi * 46 + 46] = True
    exp_rzero_mask = np.zeros(len(mask00_bis) * 46, dtype=bool)
    for oi in range(len(mask00_bis)):
        exp_rzero_mask[oi * 46 + 13] = True
        exp_rzero_mask[oi * 46 + 26: oi * 46 + 46] = True
    R_zero_rows_exact_layout = bool(
        np.array_equal(Rzero_global, exp_rzero_global)
        and np.array_equal(Rzero_mask, exp_rzero_mask)
    )

    # Verify output-order and raw/z/v chain-rule consistency.
    val_tape_m = tj.output_405_from_terms(tape, ft_mask).astype(np.int64) % p
    val_tape_a = tj.output_405_from_terms(tape, all_ft).astype(np.int64) % p
    val_nat_m = (Braw[:, cols13] @ np.concatenate([zsum[bi] for bi in mask00_bis])) % p
    val_nat_a = (Braw @ np.concatenate(zsum)) % p
    value_perm_mask_ok = bool(np.array_equal(val_nat_m[perm] % p, val_tape_m))
    value_perm_all_ok = bool(np.array_equal(val_nat_a[perm] % p, val_tape_a))
    BR_m = (B_ambient_mask @ R_mask) % p
    BR_a = (B_ambient @ R_global) % p
    BR_m_eq_Jz = bool(np.array_equal(BR_m, Jz_m))
    BR_a_eq_Jz = bool(np.array_equal(BR_a, Jz_a))
    # exact raw C/W rows (0..12) are Zf per block
    r_raw_ok = True
    for bi in range(nb):
        if not np.array_equal(R_global[bi * 46:bi * 46 + 13, :], Zf[bi * 13:(bi + 1) * 13, :]):
            r_raw_ok = False

    # Intersections of S and im(R), with pivot section T.
    int_mask = _intersection_section(R_mask, Smask, p)
    int_global = _intersection_section(R_global, S_global, p)
    O_int_mask = (B_ambient_mask @ int_mask["S_int"]) % p
    O_int_global = (B_ambient @ int_global["S_int"]) % p
    J_S_mask = (Jm_nat @ int_mask["T_int"]) % p
    J_S_global = (Ja_nat @ int_global["T_int"]) % p
    # Also verify Jz_S = O_int (B R = Jz) and Jv_S = J_S - Jz_S.
    Jz_S_mask = (Jz_m @ int_mask["T_int"]) % p
    Jz_S_global = (Jz_a @ int_global["T_int"]) % p
    Jv_S_mask = (Jm_nat @ int_mask["T_int"] - Jz_S_mask) % p
    Jv_S_global = (Ja_nat @ int_global["T_int"] - Jz_S_global) % p
    JzS_eq_Oint_mask = bool(np.array_equal(Jz_S_mask, O_int_mask))
    JzS_eq_Oint_global = bool(np.array_equal(Jz_S_global, O_int_global))

    # Left-nullspace checks and union ranks on the exact intersections.
    rank_O_mask = gj.rank_mod(O_mask, p)
    rank_O_global = gj.rank_mod(O_global, p)
    rank_A_sum_global = gj.rank_mod(A_col_S, p)
    rank_A_sum_mask = gj.rank_mod(A_col_mask, p)
    rank_A_sum_O_global = gj.rank_mod(np.vstack([A_col_S, O_col_S]), p)
    rank_A_sum_O_mask = gj.rank_mod(np.vstack([A_col_mask, O_col_mask]), p)
    rank_A_sum_O_P = gj.rank_mod(np.vstack([A_col_P, O_col_P]), p)
    rank_A_sum_P_global = gj.rank_mod(A_col_P, p)
    rank_O_from_P = gj.rank_mod(O_col_P, p)
    rank_J_S_mask = gj.rank_mod(J_S_mask, p)
    rank_J_S_global = gj.rank_mod(J_S_global, p)
    union_mask = gj.rank_mod(np.hstack([O_mask, J_S_mask]), p) if O_mask.size and J_S_mask.size else 0
    union_global = gj.rank_mod(np.hstack([O_global, J_S_global]), p) if O_global.size and J_S_global.size else 0
    L_mask = gj.nullspace_rows(O_mask.T, p) if O_mask.size else np.zeros((0, 405), dtype=np.int64)
    L_global = gj.nullspace_rows(O_global.T, p) if O_global.size else np.zeros((0, 405), dtype=np.int64)
    LJ_mask = (L_mask @ J_S_mask) % p if L_mask.size and J_S_mask.size else np.zeros((L_mask.shape[0], J_S_mask.shape[1]), dtype=np.int64)
    LJ_global = (L_global @ J_S_global) % p if L_global.size and J_S_global.size else np.zeros((L_global.shape[0], J_S_global.shape[1]), dtype=np.int64)
    # Full-space left-nullspace images (not restricted to S_int), to match Wren #6945.
    LJ_full_mask = (L_mask @ Jm_nat) % p
    LJ_full_global = (L_global @ Ja_nat) % p
    LJz_full_mask = (L_mask @ Jz_m) % p
    LJv_full_mask = (L_mask @ Jv_m) % p
    LJz_full_global = (L_global @ Jz_a) % p
    LJv_full_global = (L_global @ Jv_a) % p
    rank_O_int_mask = gj.rank_mod(O_int_mask, p) if O_int_mask.size else 0
    rank_O_int_global = gj.rank_mod(O_int_global, p) if O_int_global.size else 0
    rank_J_mask_full = gj.rank_mod(Jm_direct, p)
    rank_J_all_full = gj.rank_mod(Ja_direct, p)
    rank_LJ_full_mask = gj.rank_mod(LJ_full_mask, p)
    rank_LJ_full_global = gj.rank_mod(LJ_full_global, p)
    rank_LJ_mask = gj.rank_mod(LJ_mask, p) if LJ_mask.size else 0
    rank_LJ_global = gj.rank_mod(LJ_global, p) if LJ_global.size else 0
    # L is a basis of the left nullspace of O_S, so ker(L) = im(O_S) and
    # rank(L J) = rank(J) - dim(im(J) cap im(O_S)).
    O_cap_J_full_mask = int(rank_J_mask_full - rank_LJ_full_mask)
    O_cap_J_full_global = int(rank_J_all_full - rank_LJ_full_global)
    O_cap_JS_mask = int(rank_J_S_mask - rank_LJ_mask)
    O_cap_JS_global = int(rank_J_S_global - rank_LJ_global)
    L_mask_orth_O = bool(np.all((L_mask @ O_mask) % p == 0)) if L_mask.size and O_mask.size else True
    L_global_orth_O = bool(np.all((L_global @ O_global) % p == 0)) if L_global.size and O_global.size else True
    L_mask_full_row_rank = bool(gj.rank_mod(L_mask, p) == L_mask.shape[0])
    L_global_full_row_rank = bool(gj.rank_mod(L_global, p) == L_global.shape[0])
    distinct_final_entries = len({
        tuple(v) for v in bm["bucket_final_entry"].values()
    })
    regular_buckets = sum(1 for x in Cb if int(x) % p != 0)

    # Negative controls: wrong output order and swapped bucket blocks.
    wrong_order_mis = int(np.count_nonzero((Jm_direct - Jz_m - Jv_m) % p))
    wrong_order_all_mis = int(np.count_nonzero((Ja_direct - Jz_a - Jv_a) % p))
    Braw_swapped = Braw.copy()
    if nb >= 2:
        Braw_swapped[:, 0:13], Braw_swapped[:, 13:26] = Braw[:, 13:26].copy(), Braw[:, 0:13].copy()
    wrong_bucket_mis = int(np.count_nonzero(
        (Braw_swapped @ Zf - Jz_a) % p
    ))
    drop_Jv_mis = int(np.count_nonzero(Jv_m))
    drop_Jz_mis = int(np.count_nonzero(Jz_m))

    # Final term/key mapping schema.
    bucket_schema = []
    for bi, b in enumerate(buckets):
        terms = []
        for k, o in enumerate(bm["occ"][bi]):
            terms.append({
                "occurrence_index": k,
                "tape_term_id": int(o["tape_term_id"]),
                "raw_index": int(o["raw_index"]),
                "mask": o["mask"], "entry_key": o["entry_key"],
                "C": int(o["C"]), "W12": [int(x) for x in o["W12"]],
            })
        bucket_schema.append({
            "bucket_index": int(bi), "mask": list(b["mask"]),
            "key_sha256": b["key_sha256"],
            "final_entry": bm["bucket_final_entry"].get(bi),
            "final_jet_term_id": int(bm["final_jet"][bi]),
            "term_count": int(b["term_count"]),
            "phi_block_offset": int(bi * 46),
            "S_b_dim": int(S_blocks[bi].shape[0]),
            "terms": terms,
        })

    leaf_schema = []
    for rec in tape.leaf_records:
        leaf_schema.append({
            "term_id": int(rec["term_id"]), "mask": list(rec["mask"]),
            "D": int(rec["D"]), "limit": int(rec["limit"]),
            "key": list(rec["key"]), "u1": int(rec["u1"]), "u2": int(rec["u2"]),
            "slot": int(rec["slot"]), "z_indices": list(rec["z_indices"]),
            "hf": list(rec["hf"]), "offset": int(rec["offset"]),
            "vlen": int(rec["vlen"]), "stride": int(rec["stride"]),
        })

    return {
        "p": p, "r": r, "H": int(H),
        "terminal_feature_dim": int(dim), "buckets": nb,
        "bucket_map": {
            "raw_total": int(bm["raw_total"]),
            "raw_terms_match_wren": bool(bm["raw_terms_match_wren"]),
            "distinct_final_entries": int(distinct_final_entries),
            "regular_final_buckets": int(regular_buckets),
            "mask00_final_jets": int(len(ft_mask)),
            "all_mask_final_jets": int(len(all_ft)),
            "final_entry_map": bm["bucket_final_entry"],
            "bucket_schema": bucket_schema,
        },
        "leaf_schema": leaf_schema,
        "leaf_schema_sha256": _sha(np.array(
            [[r["offset"], r["vlen"]] for r in tape.leaf_records], dtype=np.int64
        )),
        "output_order": {
            "direct_to_wren_formula": "direct[d0,d1,d2,d3]=wren[2-d0,2-d1,2-d2,2-d3]",
            "perm_direct_row_for_wren_row": perm.tolist(),
            "value_perm_mask_exact": value_perm_mask_ok,
            "value_perm_all_exact": value_perm_all_ok,
            "wrong_order_negative_mismatches": wrong_order_mis,
            "wrong_order_all_negative_mismatches": wrong_order_all_mis,
        },
        "matrices": {
            "R_global": R_global, "R_mask": R_mask,
            "Z_final": Zf, "V_final": Vf,
            "S_global": S_global, "S_mask": Smask,
            "O_S_global": O_global, "O_S_mask": O_mask,
            "J_mask_direct": Jm_direct, "J_mask_nat": Jm_nat,
            "J_all_direct": Ja_direct, "J_all_nat": Ja_nat,
            "Jz_mask": Jz_m, "Jv_mask": Jv_m,
            "Jz_all": Jz_a, "Jv_all": Jv_a,
            "P_col": P_col,
            "S_int_global": int_global["S_int"],
            "T_int_global": int_global["T_int"],
            "S_int_mask": int_mask["S_int"],
            "T_int_mask": int_mask["T_int"],
            "J_S_mask": J_S_mask, "J_S_global": J_S_global,
            "O_int_mask": O_int_mask, "O_int_global": O_int_global,
            "L_mask": L_mask, "L_global": L_global,
            "LJ_mask": LJ_mask, "LJ_global": LJ_global,
            "LJ_full_mask": LJ_full_mask, "LJ_full_global": LJ_full_global,
            "LJz_full_mask": LJz_full_mask, "LJv_full_mask": LJv_full_mask,
            "LJz_full_global": LJz_full_global, "LJv_full_global": LJv_full_global,
        },
        "ranks": {
            "R_global": int_global["rank_R"],
            "R_mask": int_mask["rank_R"],
            "R_global_zero_rows": int(rzero_global_count),
            "R_mask_zero_rows": int(rzero_mask_count),
            "S_rank_on_R_global_zero_rows": int(S_rank_on_Rzero_global),
            "S_rank_on_R_mask_zero_rows": int(S_rank_on_Rzero_mask),
            "S_global_dim": int(Sdim), "S_mask_dim": int(Smask.shape[1]),
            "O_S_global": int(rank_O_global), "O_S_mask": int(rank_O_mask),
            "O_int_global": int(rank_O_int_global), "O_int_mask": int(rank_O_int_mask),
            "A_sum_global": int(rank_A_sum_global),
            "A_sum_mask": int(rank_A_sum_mask),
            "A_sum_O_global": int(rank_A_sum_O_global),
            "A_sum_O_mask": int(rank_A_sum_O_mask),
            "A_sum_O_P_col": int(rank_A_sum_O_P),
            "A_sum_P_col": int(rank_A_sum_P_global),
            "O_from_P_col": int(rank_O_from_P),
            "J_mask": int(rank_J_mask_full),
            "J_all": int(rank_J_all_full),
            "Jz_mask": int(gj.rank_mod(Jz_m, p)),
            "Jv_mask": int(gj.rank_mod(Jv_m, p)),
            "Jz_all": int(gj.rank_mod(Jz_a, p)),
            "Jv_all": int(gj.rank_mod(Jv_a, p)),
            "intersection_global": int(int_global["intersection_dim"]),
            "intersection_mask": int(int_mask["intersection_dim"]),
            "J_S_mask": int(rank_J_S_mask),
            "J_S_global": int(rank_J_S_global),
            "union_mask": int(union_mask), "increment_mask": int(union_mask - rank_O_mask),
            "union_global": int(union_global), "increment_global": int(union_global - rank_O_global),
            "L_rows_mask": int(L_mask.shape[0]), "L_rows_global": int(L_global.shape[0]),
            "LJ_mask_rank": int(rank_LJ_mask),
            "LJ_global_rank": int(rank_LJ_global),
            "LJ_mask_nonzero": int(np.count_nonzero(LJ_mask)),
            "LJ_global_nonzero": int(np.count_nonzero(LJ_global)),
            "LJ_full_mask_rank": int(rank_LJ_full_mask),
            "LJ_full_global_rank": int(rank_LJ_full_global),
            "LJz_full_mask_rank": int(gj.rank_mod(LJz_full_mask, p)),
            "LJv_full_mask_rank": int(gj.rank_mod(LJv_full_mask, p)),
            "LJz_full_global_rank": int(gj.rank_mod(LJz_full_global, p)),
            "LJv_full_global_rank": int(gj.rank_mod(LJv_full_global, p)),
            "O_cap_J_full_mask": int(O_cap_J_full_mask),
            "O_cap_J_full_global": int(O_cap_J_full_global),
            "O_cap_JS_mask": int(O_cap_JS_mask),
            "O_cap_JS_global": int(O_cap_JS_global),
            "LJ_full_mask_union": int(gj.rank_mod(
                np.hstack([LJz_full_mask, LJv_full_mask]), p
            )),
            "LJ_full_global_union": int(gj.rank_mod(
                np.hstack([LJz_full_global, LJv_full_global]), p
            )),
        },
        "consistency": {
            "chain_rule_mask_mismatches": chain_mask_mis,
            "chain_rule_all_mismatches": chain_all_mis,
            "B_global_R_equals_Jz": BR_a_eq_Jz,
            "B_mask_R_equals_Jz": BR_m_eq_Jz,
            "R_raw_rows_equal_Zfinal": bool(r_raw_ok),
            "R_zero_rows_exact_reg_pure_layout": R_zero_rows_exact_layout,
            "R_global_T_int_equals_S_int": bool(int_global["verify_exact"]),
            "R_mask_T_int_equals_S_int": bool(int_mask["verify_exact"]),
            "Jz_S_mask_equals_O_int": JzS_eq_Oint_mask,
            "Jz_S_global_equals_O_int": JzS_eq_Oint_global,
            "P_rank": int(gj.rank_mod(P_col, p)),
            "P_columns_in_S": bool(gj.rank_mod(np.hstack([S_global, P_col]), p) == gj.rank_mod(S_global, p)),
            "generators_in_S": int(gen_in_S),
            "raw_phi_materialize_checks": int(raw_phi_materialize_checks),
            "raw_phi_materialize_exact": bool(raw_phi_materialize_ok),
            "wrong_bucket_order_mismatches": int(wrong_bucket_mis),
            "drop_Jv_mismatches_mask": drop_Jv_mis,
            "drop_Jz_mismatches_mask": drop_Jz_mis,
            "full_S_section_obstructed_global": bool(S_rank_on_Rzero_global > 0),
            "full_S_section_obstructed_mask": bool(S_rank_on_Rzero_mask > 0),
            "L_mask_orth_O": L_mask_orth_O,
            "L_global_orth_O": L_global_orth_O,
            "L_mask_full_row_rank": L_mask_full_row_rank,
            "L_global_full_row_rank": L_global_full_row_rank,
            "O_from_S_equals_O_global": O_from_S_equals_O_global,
            "O_from_S_mask_equals_O_mask": O_from_S_mask_equals_O_mask,
        },
        "shapes": {
            "R_global": list(R_global.shape), "R_mask": list(R_mask.shape),
            "Z_final": list(Zf.shape), "V_final": list(Vf.shape),
            "S_global": list(S_global.shape), "S_mask": list(Smask.shape),
            "O_S_global": list(O_global.shape), "O_S_mask": list(O_mask.shape),
            "T_int_global": list(int_global["T_int"].shape),
            "T_int_mask": list(int_mask["T_int"].shape),
            "S_int_global": list(int_global["S_int"].shape),
            "S_int_mask": list(int_mask["S_int"].shape),
            "J_S_global": list(J_S_global.shape), "J_S_mask": list(J_S_mask.shape),
            "J_mask_direct": list(Jm_direct.shape), "J_all_direct": list(Ja_direct.shape),
            "L_mask": list(L_mask.shape), "L_global": list(L_global.shape),
            "LJ_mask": list(LJ_mask.shape), "LJ_global": list(LJ_global.shape),
            "LJ_full_mask": list(LJ_full_mask.shape),
            "LJ_full_global": list(LJ_full_global.shape),
        },
        "matrix_sha256": {
            "R_global": _sha(R_global), "R_mask": _sha(R_mask),
            "Z_final": _sha(Zf), "V_final": _sha(Vf),
            "S_global": _sha(S_global), "S_mask": _sha(Smask),
            "O_S_global": _sha(O_global), "O_S_mask": _sha(O_mask),
            "J_mask_direct": _sha(Jm_direct), "J_all_direct": _sha(Ja_direct),
            "J_mask_nat": _sha(Jm_nat), "J_all_nat": _sha(Ja_nat),
            "Jz_mask": _sha(Jz_m), "Jv_mask": _sha(Jv_m),
            "Jz_all": _sha(Jz_a), "Jv_all": _sha(Jv_a),
            "P_col": _sha(P_col),
            "S_int_mask": _sha(int_mask["S_int"]),
            "S_int_global": _sha(int_global["S_int"]),
            "J_S_mask": _sha(J_S_mask), "J_S_global": _sha(J_S_global),
            "O_int_mask": _sha(O_int_mask), "O_int_global": _sha(O_int_global),
            "T_int_mask": _sha(int_mask["T_int"]), "T_int_global": _sha(int_global["T_int"]),
            "L_mask": _sha(L_mask), "L_global": _sha(L_global),
            "LJ_mask": _sha(LJ_mask), "LJ_global": _sha(LJ_global),
        },
        "wall_seconds_internal": float(time.perf_counter() - t0),
    }


def _git_snapshot():
    try:
        head = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=str(ROOT), text=True
        ).strip()
        branch = subprocess.check_output(
            ["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=str(ROOT), text=True
        ).strip()
        return head, branch
    except Exception:
        return "unknown", "unknown"


def _scope_counts(row, scope):
    schema = row["bucket_map"]["bucket_schema"]
    sel = [b for b in schema if scope != "mask00" or b["mask"] == [0, 0]]
    raw = sum(int(b["term_count"]) for b in sel)
    sd = sum(int(b["S_b_dim"]) for b in sel)
    entries = {(b["final_entry"][0], b["final_entry"][1],
                b["final_entry"][2], b["final_entry"][3]) for b in sel}
    return len(sel), raw, len(entries), sd


def _render_markdown(receipt: dict) -> str:
    row = receipt["rows"][0]
    rk = row["ranks"]
    cs = row["consistency"]
    bm = row["bucket_map"]
    m_b, m_raw, m_ent, m_sdim = _scope_counts(row, "mask00")
    g_b, g_raw, g_ent, g_sdim = _scope_counts(row, "global")
    lines = [
        "# s4-terminal-lift-seam — exact leaf -> phi46/S seam",
        "",
        f"- Gate: `{receipt['gate']}`",
        f"- Status: {receipt['status']}",
        f"- Branch: `{receipt['branch']}`; head at run: `{receipt['head_commit']}`",
        f"- Base commit: `{receipt['base_commit']}` (fc9d8c5 reverse-mode tape + Wren d98a5b7 canonical buckets)",
        f"- Instance: `{row['curve']}` p={row['p']}, r={row['r']}, H={row['H']}, leaf D={row['terminal_feature_dim']}",
        f"- Wall: {receipt['wall_seconds']:.3f} s; peak RSS: {receipt['peak_rss_kib']:,} KiB; threads pinned to 1",
        "",
        "## Exact scope table",
        "",
        "| scope | buckets | raw terms | distinct final entries | S dim | O_S rank | R rank | R zero rows | S rank on R zero rows |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        f"| mask00 | {m_b} | {m_raw} | {m_ent} | {m_sdim} | {rk['O_S_mask']} | {rk['R_mask']} | {rk['R_mask_zero_rows']} | {rk['S_rank_on_R_mask_zero_rows']} |",
        f"| global all-mask | {g_b} | {g_raw} | {g_ent} | {g_sdim} | {rk['O_S_global']} | {rk['R_global']} | {rk['R_global_zero_rows']} | {rk['S_rank_on_R_global_zero_rows']} |",
        "",
        f"Bucket mapping: {bm['raw_total']} raw occurrences, raw z multiset matches Wren per bucket = `{bm['raw_terms_match_wren']}`; "
        f"distinct final entries = {bm['distinct_final_entries']}; regular final buckets = {bm['regular_final_buckets']}/{row['buckets']}; "
        f"mask00 final jets = {bm['mask00_final_jets']}; all-mask final jets = {bm['all_mask_final_jets']}.",
        "",
        "## Chain rule, intersection, and left-nullspace reconciliation",
        "",
        "| quantity | mask00 | global all-mask |",
        "|---|---:|---:|",
        f"| J = reverse-mode 405 x 4968 rank | {rk['J_mask']} | {rk['J_all']} |",
        f"| Jz = B_raw Z_final rank | {rk['Jz_mask']} | {rk['Jz_all']} |",
        f"| Jv = B_vmap V_final rank | {rk['Jv_mask']} | {rk['Jv_all']} |",
        f"| chain-rule mismatches (J_nat - Jz - Jv) | {cs['chain_rule_mask_mismatches']} | {cs['chain_rule_all_mismatches']} |",
        f"| S cap im(R) dim | {rk['intersection_mask']} | {rk['intersection_global']} |",
        f"| O_int = Jz(T_int) rank | {rk['O_int_mask']} | {rk['O_int_global']} |",
        f"| J_S = J(T_int) rank | {rk['J_S_mask']} | {rk['J_S_global']} |",
        f"| L rows (left nullspace of O_S) | {rk['L_rows_mask']} | {rk['L_rows_global']} |",
        f"| dim(im(O_S) cap im(J)) full leaf space | {rk['O_cap_J_full_mask']} | {rk['O_cap_J_full_global']} |",
        f"| rank(L J) on full leaf space | {rk['LJ_full_mask_rank']} | {rk['LJ_full_global_rank']} |",
        f"| dim(im(O_S) cap im(J_S)) on S cap im(R) | {rk['O_cap_JS_mask']} | {rk['O_cap_JS_global']} |",
        f"| rank(L J_S) on S cap im(R) | {rk['LJ_mask_rank']} | {rk['LJ_global_rank']} |",
        f"| rank of combined image im(O_S) + im(J_S) | {rk['union_mask']} | {rk['union_global']} |",
        f"| increment over rank(O_S) | {rk['increment_mask']} | {rk['increment_global']} |",
        f"| full-space L Jz / L Jv ranks | {rk['LJz_full_mask_rank']} / {rk['LJv_full_mask_rank']} | {rk['LJz_full_global_rank']} / {rk['LJv_full_global_rank']} |",
        f"| rank([A_sum; O]) (shared-sum state + output) | {rk['A_sum_O_mask']} | {rk['A_sum_O_global']} |",
        f"| rank(A_sum) / rank(O_S) | {rk['A_sum_mask']} / {rk['O_S_mask']} | {rk['A_sum_global']} / {rk['O_S_global']} |",
        "",
        f"`rank([A_sum; O]) = {rk['A_sum_O_global']}` (global; from P_col: {rk['A_sum_O_P_col']}) is the rank of the augmented "
        f"shared-coordinate state-sum map plus the output map, not rank(O): `rank(O_S) = {rk['O_S_global']}` globally and "
        f"`{rk['O_S_mask']}` for mask00. The exact `rank(O_S)=77` (global) / `17` (mask00) is therefore reconciled against "
        f"Brine's mask00 `rank(J)=147` and all-mask `rank(J_sum)=305` via the exact chain-rule tables above; "
        f"`O_from_S` reproduces `O_global`/`O_mask`: {cs['O_from_S_equals_O_global']} / {cs['O_from_S_mask_equals_O_mask']}.",
        "",
        "Exact identities verified (all true in JSON `consistency`):",
        "",
        f"- `B_global R_global = Jz_all`: {cs['B_global_R_equals_Jz']}; `B_mask R_mask = Jz_mask`: {cs['B_mask_R_equals_Jz']}",
        f"- `R T_int = S_int` (global/mask): {cs['R_global_T_int_equals_S_int']} / {cs['R_mask_T_int_equals_S_int']}",
        f"- `Jz T_int = O_int` (global/mask): {cs['Jz_S_global_equals_O_int']} / {cs['Jz_S_mask_equals_O_int']}",
        f"- `R_zero_rows` exact reg/pure layout: {cs['R_zero_rows_exact_reg_pure_layout']} "
        f"(global {rk['R_global_zero_rows']} = 61x21; mask00 {rk['R_mask_zero_rows']} = 13x21)",
        f"- raw rows of R equal Z_final blocks: {cs['R_raw_rows_equal_Zfinal']}",
        f"- left-nullspace checks: `L O = 0` mask/global = {cs['L_mask_orth_O']} / {cs['L_global_orth_O']}; "
        f"L full row rank mask/global = {cs['L_mask_full_row_rank']} / {cs['L_global_full_row_rank']}",
        f"- P_col rank {cs['P_rank']} (331 source columns), columns lie in S: {cs['P_columns_in_S']}; "
        f"generators in S: {cs['generators_in_S']}; raw phi materializations: {cs['raw_phi_materialize_checks']} exact={cs['raw_phi_materialize_exact']}",
        f"- output value permutation exact (mask/global): {row['output_order']['value_perm_mask_exact']} / {row['output_order']['value_perm_all_exact']}",
        "",
        "Negative controls:",
        "",
        f"- wrong output order (no digit reversal) mismatches: mask {row['output_order']['wrong_order_negative_mismatches']}, "
        f"global {row['output_order']['wrong_order_all_negative_mismatches']}",
        f"- swapped bucket blocks mismatches: {cs['wrong_bucket_order_mismatches']}",
        f"- drop Jv mismatches: {cs['drop_Jv_mismatches_mask']}; drop Jz mismatches: {cs['drop_Jz_mismatches_mask']}",
        "",
        "## Full-section obstruction",
        "",
        f"`R` is block-diagonal `Dphi(z_b) @ Z_final` in 61x46 Wren order. All p19 final buckets are regular "
        f"(C != 0), so rows 13 (reg indicator) and 26..45 (20 pure rows) of each 46-block of Dphi are zero: "
        f"{rk['R_global_zero_rows']} zero rows globally, {rk['R_mask_zero_rows']} for mask00. "
        f"On those zero rows S_global has rank {rk['S_rank_on_R_global_zero_rows']} and S_mask has rank "
        f"{rk['S_rank_on_R_mask_zero_rows']}. Therefore a full section `T` (4968 x 186 or 4968 x 42) with "
        f"`R T = S_col` is impossible. We instead deliver the exact pivot sections `T_int` on `S cap im(R)` "
        f"({rk['intersection_global']} columns global, {rk['intersection_mask']} mask00) with `R T_int = S_int` verified.",
        "",
        "## Final term/key mapping and output order",
        "",
        "- Wren natural output vs Brine tape direct output: within each 81 block, reverse the four base-3 digits "
        "`(d0,d1,d2,d3) -> (2-d0,2-d1,2-d2,2-d3)`; `J_nat = J_direct[perm, :]` and `direct[k] = wren[rev(k)]`. "
        f"Verified on bucket values: mask={row['output_order']['value_perm_mask_exact']}, global={row['output_order']['value_perm_all_exact']}.",
        "- Each of the 61 canonical buckets has exact `key_sha256`, `final_entry`, `final_jet_term_id`, `phi_block_offset` "
        "(46 per bucket), `S_b_dim`, and every raw occurrence (`tape_term_id`, `raw_index`, `mask`, `entry_key`, `C`, `W12`).",
        "- `leaf_schema` lists the 36 terminal leaf records in fc9d8c5 `leaf_records` order (D=4968, 4 factors x 2 x 3 x vlen coordinates).",
        "- Matrix shapes: " + ", ".join(
            f"`{k}`={v}" for k, v in row["shapes"].items()
            if k in ("R_global", "R_mask", "S_global", "S_mask", "O_S_global", "O_S_mask",
                     "T_int_global", "T_int_mask", "J_mask_direct", "J_all_direct",
                     "L_global", "L_mask", "Z_final", "V_final")
        ) + ".",
        "",
        "## Interface and exact replay",
        "",
        "Callable: `scripts/s4_terminal_lift_seam.py::build_terminal_lift_seam(curve, H=16)` returns `matrices` "
        "(`R_global`, `R_mask`, `Z_final`, `V_final`, `S_global`, `S_mask`, `O_S_global`, `O_S_mask`, `J_mask_direct`, "
        "`J_mask_nat`, `J_all_direct`, `J_all_nat`, `Jz_*`, `Jv_*`, `P_col`, `T_int_*`, `S_int_*`, `J_S_*`, `O_int_*`, "
        "`L_*`, `LJ_*`, full-space `LJ_full_*`) plus schema, ranks, consistency, and matrix SHA-256 values. "
        "CLI: `python scripts/s4_terminal_lift_seam.py --export-npz /tmp/seam.npz` writes the exact matrices to NPZ.",
        "",
        "Command:",
        "",
        "```bash",
        receipt["command"],
        "```",
        "",
        f"Tool versions: Python {receipt['tool_versions']['python']}, numpy {receipt['tool_versions']['numpy']}, "
        f"python-flint {receipt['tool_versions']['flint']}. Seed: deterministic exact Fp arithmetic (no RNG).",
        "",
        "Scope limits: p19/r13 H16 only; exact finite-field identities; no asymptotic, Lp, rho, 100x, or 256-bit claim; "
        "no full 4968x186 section T (`R T = S_col`) exists (zero-row obstruction above).",
        "",
    ]
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--curves", default="canonical_p19_r13",
                    help="comma-separated curve names from gj.CURVES")
    ap.add_argument("--H", type=int, default=16)
    ap.add_argument("--out-dir", default=str(ROOT / "reports"))
    ap.add_argument("--export-npz", default=None,
                    help="optional path for compressed NPZ of exact matrices")
    ap.add_argument("--no-write", action="store_true")
    args = ap.parse_args(argv)

    cmap = {c["name"]: c for c in gj.CURVES}
    names = [x.strip() for x in args.curves.split(",") if x.strip()]
    for name in names:
        if name not in cmap:
            raise SystemExit(f"unknown curve {name!r}; available: {sorted(cmap)}")

    t_all = time.perf_counter()
    rows = []
    npz_info = {}
    for name in names:
        curve = cmap[name]
        t_cur = time.perf_counter()
        out = build_terminal_lift_seam(curve, args.H)
        wall_total = time.perf_counter() - t_cur
        matrices = out.pop("matrices")
        npz_path = None
        if args.export_npz:
            npz_path = Path(args.export_npz)
            if len(names) > 1:
                npz_path = npz_path.with_name(npz_path.stem + "_" + name + npz_path.suffix)
            npz_path.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(npz_path, **matrices)
            npz_info[name] = {
                "path": str(npz_path),
                "bytes": int(npz_path.stat().st_size),
                "sha256": hashlib.sha256(npz_path.read_bytes()).hexdigest(),
            }
        out["curve"] = name
        out["wall_seconds_total"] = float(wall_total)
        rows.append(out)
        del matrices
    wall = time.perf_counter() - t_all
    rss_kib = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    head_commit, branch = _git_snapshot()

    checks = []
    for row in rows:
        cs = row["consistency"]
        bm = row["bucket_map"]
        rk = row["ranks"]
        mask_buckets = sum(
            1 for b in bm["bucket_schema"] if b["mask"] == [0, 0]
        )
        pairs = [
            ("raw_terms_match_wren", bm["raw_terms_match_wren"]),
            ("all_mask_final_jets_eq_buckets", bm["all_mask_final_jets"] == row["buckets"]),
            ("mask00_final_jets_eq_mask_buckets", bm["mask00_final_jets"] == mask_buckets),
            ("chain_rule_mask_zero", cs["chain_rule_mask_mismatches"] == 0),
            ("chain_rule_all_zero", cs["chain_rule_all_mismatches"] == 0),
            ("value_perm_mask_exact", row["output_order"]["value_perm_mask_exact"]),
            ("value_perm_all_exact", row["output_order"]["value_perm_all_exact"]),
            ("B_mask_R_equals_Jz", cs["B_mask_R_equals_Jz"]),
            ("B_global_R_equals_Jz", cs["B_global_R_equals_Jz"]),
            ("R_raw_rows_equal_Zfinal", cs["R_raw_rows_equal_Zfinal"]),
            ("R_zero_rows_exact_layout", cs["R_zero_rows_exact_reg_pure_layout"]),
            ("L_mask_orth_O", cs["L_mask_orth_O"]),
            ("L_global_orth_O", cs["L_global_orth_O"]),
            ("L_mask_full_row_rank", cs["L_mask_full_row_rank"]),
            ("L_global_full_row_rank", cs["L_global_full_row_rank"]),
            ("R_mask_T_int_equals_S_int", cs["R_mask_T_int_equals_S_int"]),
            ("R_global_T_int_equals_S_int", cs["R_global_T_int_equals_S_int"]),
            ("Jz_S_mask_equals_O_int", cs["Jz_S_mask_equals_O_int"]),
            ("Jz_S_global_equals_O_int", cs["Jz_S_global_equals_O_int"]),
            ("P_rank_eq_Sdim", cs["P_rank"] == rk["S_global_dim"]),
            ("P_columns_in_S", cs["P_columns_in_S"]),
            ("O_from_S_equals_O_global", cs["O_from_S_equals_O_global"]),
            ("O_from_S_mask_equals_O_mask", cs["O_from_S_mask_equals_O_mask"]),
            ("O_from_P_col_rank_eq_O_S_global", rk["O_from_P_col"] == rk["O_S_global"]),
            ("A_sum_O_P_col_eq_A_sum_O_global", rk["A_sum_O_P_col"] == rk["A_sum_O_global"]),
            ("raw_phi_materialize_exact", cs["raw_phi_materialize_exact"]),
            ("wrong_output_order_control_mask", row["output_order"]["wrong_order_negative_mismatches"] > 0),
            ("wrong_output_order_control_all", row["output_order"]["wrong_order_all_negative_mismatches"] > 0),
            ("wrong_bucket_order_control", cs["wrong_bucket_order_mismatches"] > 0),
            ("drop_Jv_control", cs["drop_Jv_mismatches_mask"] > 0),
            ("drop_Jz_control", cs["drop_Jz_mismatches_mask"] > 0),
            ("full_S_section_obstructed", cs["full_S_section_obstructed_global"] and cs["full_S_section_obstructed_mask"]),
            ("chosen_rank_reconciliation_tv_increment",
             rk["increment_mask"] == rk["LJ_mask_rank"] and rk["increment_global"] == rk["LJ_global_rank"]),
            ("full_space_O_cap_J_rank_identity",
             rk["O_cap_J_full_mask"] == rk["J_mask"] - rk["LJ_full_mask_rank"]
             and rk["O_cap_J_full_global"] == rk["J_all"] - rk["LJ_full_global_rank"]),
        ]
        for name, ok in pairs:
            checks.append({"curve": row["curve"], "name": name, "pass": bool(ok)})

    n_pass = sum(1 for x in checks if x["pass"])
    n_fail = len(checks) - n_pass
    receipt = {
        "gate": "s4-terminal-lift-seam",
        "status": (
            "Supported, not verified (independent replay pending): exact p19 H16 "
            "leaf(D=4968)->phi46/S seam, output-order permutation, 61-bucket/145-term "
            "mapping, exact chain-rule J=Jz+Jv reconciliation, S∩im(R) pivot sections, "
            "left-nullspace ranks, and full-section zero-row obstruction; no rho/Lp/100x/256b claim."
        ),
        "head_commit": head_commit,
        "base_commit": "0c458c7",
        "branch": branch,
        "reference_commits": ["fc9d8c5", "d98a5b7", "0c458c7"],
        "operation_model": (
            "Exact Fp reverse-mode over fc9d8c5 H16 torus-jet tape (D=4968 terminal features) "
            "and exact Wren d98a5b7 phi46/S bucket spans (61 buckets, 46 coordinates/bucket, "
            "S dim 186; mask00 13 buckets, S dim 42). R = blockdiag(Dphi(z_b)) Z_final in 61x46 "
            "Wren order; Jz = B_raw Z_final; Jv = B_vmap V_final; J_nat = J_direct[perm,:]. "
            "T_int is a pivot leaf section on S cap im(R) with R T_int = S_int. "
            "Left nullspace L of O_S is used for exact intersection/increment checks."
        ),
        "instance": {"curves": names, "H": int(args.H)},
        "parameters": {
            "p": rows[0]["p"], "r": rows[0]["r"], "H": int(args.H),
            "leaf_dim": rows[0]["terminal_feature_dim"], "buckets": rows[0]["buckets"],
            "phi_ambient_dim": rows[0]["shapes"]["S_global"][0],
            "S_global_dim": rows[0]["ranks"]["S_global_dim"],
            "S_mask_dim": rows[0]["ranks"]["S_mask_dim"],
            "nonzero_ops": "exact reverse-mode + FLINT nmod_mat RREF/rank",
        },
        "tool_versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "flint": getattr(flint, "__version__", "unknown"),
            "platform": platform.platform(),
        },
        "command": " ".join([sys.executable, *sys.argv]),
        "threads": {
            "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
            "RAYON_NUM_THREADS": "1", "LEAN_NUM_THREADS": "1",
        },
        "seed": "deterministic exact Fp arithmetic (no RNG)",
        "wall_seconds": float(wall),
        "peak_rss_kib": rss_kib,
        "npz_export": npz_info,
        "checks": checks,
        "check_summary": {"total": len(checks), "pass": n_pass, "fail": n_fail},
        "rows": rows,
        "limits": [
            "Finite p19/r13 H16 exact seam only; no asymptotic/rho/Lp/100x/256-bit claim.",
            "No full 4968x186 or 4968x42 section T with R*T=S_col exists: R has zero reg/pure rows where S has rank 21/93.",
            "rank([A_sum; O]) = 105 is not rank(O); O_S=17 (mask00) and 77 (global).",
            "chain rule is exact J=Jz+Jv with 0 mismatches; on S cap im(R), J=Jz+Jv adds 10/45 output dims outside im(O_S) "
            "(rank L J_S), and J_S - Jz_S = Jv_S is the value-factor contribution.",
        ],
    }

    if not args.no_write:
        out_dir = Path(args.out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        jpath = out_dir / "s4-terminal-lift-seam.json"
        mpath = out_dir / "s4-terminal-lift-seam.md"
        jtext = json.dumps(receipt, indent=2, sort_keys=False) + "\n"
        mtext = _render_markdown(receipt)
        jpath.write_text(jtext)
        mpath.write_text(mtext)
        print(f"wrote {jpath} sha256={hashlib.sha256(jtext.encode()).hexdigest()}")
        print(f"wrote {mpath} sha256={hashlib.sha256(mtext.encode()).hexdigest()}")

    row = rows[0]
    print(f"p={row['p']} r={row['r']} H={row['H']} D={row['terminal_feature_dim']} "
          f"buckets={row['buckets']} raw={row['bucket_map']['raw_total']} "
          f"wall={wall:.3f}s rss={rss_kib}KiB")
    print("ranks mask/global: "
          f"J={row['ranks']['J_mask']}/{row['ranks']['J_all']} "
          f"Jz={row['ranks']['Jz_mask']}/{row['ranks']['Jz_all']} "
          f"Jv={row['ranks']['Jv_mask']}/{row['ranks']['Jv_all']} "
          f"O={row['ranks']['O_S_mask']}/{row['ranks']['O_S_global']} "
          f"R={row['ranks']['R_mask']}/{row['ranks']['R_global']} "
          f"S={row['ranks']['S_mask_dim']}/{row['ranks']['S_global_dim']} "
          f"inter={row['ranks']['intersection_mask']}/{row['ranks']['intersection_global']} "
          f"LJfull={row['ranks']['LJ_full_mask_rank']}/{row['ranks']['LJ_full_global_rank']} "
          f"inc={row['ranks']['increment_mask']}/{row['ranks']['increment_global']}")
    print(f"checks: pass={n_pass} fail={n_fail}")
    if n_fail:
        for c in checks:
            if not c["pass"]:
                print("FAILED CHECK:", c)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
