#!/usr/bin/env python3
"""QuotientNative public-input-to-scalar vertical prototype.

Production CLI accepts only public inputs (p,A,B,P,Q,r,H[,public range]); no
secret t, q_index, oracle/reference flag.  Two domains are supported:
  * domain=ball: H-ball canonical quotient states (61/137 blocks, 16 W) with
    exact per-block 405x33 / 405x37 linear decoders.
  * domain=full_box: full [0,r)^2 diagonal-orbit aggregation (zero ordered
    pair evaluations; r^2 representative-discovery/expanded-member accounting)
    to the exact 405 outputs.
The downstream D/dD/K/B/plane/t_hat path is exact; t is recovered from the
zeros/ratios of D/dD (no q_index/point-table/rho/BSGS).
"""
from __future__ import annotations

import argparse
import hashlib
import importlib
import inspect
import json
import math
import platform
import resource
import sys
import time
from collections import defaultdict
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"), str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"), str(ROOT / "src"),
]

import check_formal as cf
import geom_e2e_full as full
import geom_e2e_prototype as base
import s3_b_full_route as route
import s3_scalable_b as sb
import s4_global_jet_sufficiency as wg
import s4_k4_cp_term_compression as jm
import s4_k4_jet_contraction_fusion as fusion
import s4_k4_stream_noquadratic as stream
import s4_quotientnative_lift as qlift
import s4_quotientnative_fullbox_contract as fbc
import s4_quotientnative_state_provider as sprov
import deep_compress_probe as deep

MASKS = ((0, 0), (0, 1), (1, 0), (1, 1))
SCHEMA_VERSION = 1


def _sha_array(a) -> str:
    arr = np.ascontiguousarray(np.asarray(a, dtype=np.int64))
    return hashlib.sha256(arr.tobytes()).hexdigest()


def _sha_canonical(a, p) -> str:
    arr = np.asarray(a)
    if (int(p) - 1) * (int(p) - 1) < (1 << 63):
        return _sha_array(np.asarray(arr, dtype=np.int64) % int(p))
    nb = (int(p).bit_length() + 7) // 8
    h = hashlib.sha256()
    for x in arr.reshape(-1):
        h.update(int(int(x) % int(p)).to_bytes(nb, "little"))
    return h.hexdigest()


def _norm_raw(coef_raw, facs, p):
    coef = int(coef_raw) % p
    if coef == 0:
        return None
    prod_s = 1
    vlist, wlist, zpos = [], [], []
    for f, (v, w) in enumerate(facs):
        vv, ww, s = jm._norm_factor(v, w, p)
        if int(s) % p == 0:
            return None
        prod_s = (prod_s * int(s)) % p
        vv = np.asarray(vv, dtype=np.int64) % p
        ww = np.asarray(ww, dtype=np.int64) % p
        vlist.append(vv)
        wlist.append(ww)
        if not np.any(vv):
            zpos.append(f)
    c = (coef * prod_s) % p
    if c == 0 or len(zpos) >= 2:
        return None
    return c, vlist, wlist, zpos


def _key_of(vlist, zpos, wlist):
    if not zpos:
        return ("reg", tuple(v.tobytes() for v in vlist))
    c0 = zpos[0]
    return ("pure", c0, tuple(v.tobytes() for v in vlist), wlist[c0].tobytes())


def _group_contributors(res, calls, p):
    groups = {}
    raw_total = 0
    canonicalizations = 0
    for mask in MASKS:
        for ekey, ent in res[mask].items():
            jets = ent["jets"]
            if id(jets) not in calls:
                raise RuntimeError("final jets not captured from normalize_jets")
            raw, _ = calls[id(jets)]
            for coef_raw, facs in raw:
                raw_total += 1
                canonicalizations += 4
                nr = _norm_raw(coef_raw, facs, p)
                if nr is None:
                    continue
                c, vlist, wlist, zpos = nr
                W12 = np.concatenate([(c * wlist[f]) % p for f in range(4)])
                key = _key_of(vlist, zpos, wlist)
                st = groups.setdefault(key, {
                    "count": 0, "C": 0, "W": np.zeros(12, dtype=np.int64),
                    "zlist": [], "vlist": vlist,
                })
                st["count"] += 1
                st["C"] = (st["C"] + c) % p
                st["W"] = (st["W"] + W12) % p
                st["zlist"].append((int(c), W12.copy()))
    derived_pure = {}
    for key, st in list(groups.items()):
        if key[0] == "reg" and int(st["C"]) % p == 0:
            vlist = [np.frombuffer(vb, dtype=np.int64) % p for vb in key[1]]
            W = st["W"].reshape(4, 3)
            for c0 in range(4):
                wc = W[c0] % p
                nz = np.flatnonzero(wc)
                if nz.size == 0:
                    continue
                s = int(wc[nz[0]]) % p
                u = (wc * pow(s, -1, p)) % p
                vpure = [v.copy() for v in vlist]
                vpure[c0] = np.zeros(3, dtype=np.int64)
                zW = np.concatenate([np.zeros(3, dtype=np.int64) if f != c0 else wc for f in range(4)])
                pkey = ("pure", c0, tuple(v.tobytes() for v in vpure), u.tobytes())
                derived_pure[pkey] = {
                    "count": int(st["count"]), "C": 0, "W": st["W"].copy(),
                    "zlist": [(0, zW.copy())], "vlist": vpure,
                }
    return groups, derived_pure, raw_total, canonicalizations


def _frame_table(p, A, B, P, r):
    """Public frame table and normalized per-point factors (s, v, w)."""
    C, dC = cf.frames(p, A, B, P, r)
    C = np.asarray(C, dtype=np.int64) % p
    dC = np.asarray(dC, dtype=np.int64) % p
    s = np.zeros(r, dtype=np.int64)
    V = np.zeros((r, 3), dtype=np.int64)
    W = np.zeros((r, 3), dtype=np.int64)
    for u in range(r):
        vv, ww, su = jm._norm_factor(C[u], dC[u], p)
        s[u] = int(su) % p
        V[u] = np.asarray(vv, dtype=np.int64) % p
        W[u] = np.asarray(ww, dtype=np.int64) % p
    return C, dC, s, V, W


def _vmod_wmod_from_frames(p, A, B, P, Q, r, C):
    """Plane mods from public points via frame (x,y)->u lookup, no P-table."""
    idx = {}
    for u in range(1, r):
        c0 = int(C[u][0]) % p
        if c0 == 0:
            continue
        inv = pow(c0, -1, p)
        x = int(C[u][1]) * inv % p
        y = int(C[u][2]) * inv % p
        idx[(x, y)] = u
    idx_none = 0

    def lookup(pt):
        if pt is None:
            return idx_none
        pt = (int(pt[0]) % p, int(pt[1]) % p)
        if pt not in idx:
            raise RuntimeError("public plane point not in frame table")
        return idx[pt]

    _, av, bv, aw, bw = qlift.fast_quat_basis(r)
    vmod, wmod = [], []
    for f in range(4):
        Vf = full._ec_add_fp(
            p, A,
            full._ec_mul_fp(p, A, int(av[f]) % r, tuple(P)),
            full._ec_mul_fp(p, A, int(bv[f]) % r, tuple(Q)),
        )
        Wf = full._ec_add_fp(
            p, A,
            full._ec_mul_fp(p, A, int(aw[f]) % r, tuple(P)),
            full._ec_mul_fp(p, A, int(bw[f]) % r, tuple(Q)),
        )
        vmod.append(lookup(Vf))
        wmod.append(lookup(Wf))
    return vmod, wmod


def compute_quotient_ball(p, A, B, P, Q, r, H):
    t0 = time.perf_counter()
    p, A, B, r, H = int(p), int(A), int(B), int(r), int(H)
    P = tuple(int(x) for x in P)
    Q = tuple(int(x) for x in Q)
    if (p - 1) * (p - 1) >= (1 << 63):
        # Object-safe path: reuse Wren 36e5d18's arbitrary-precision F_Q
        # provider and exact bucket-to-405 materialization.  The per-block
        # 61x46 decoders are not rebuilt here because their wg helpers are
        # int64-only; bucket materialization is the exact sum of those decoders.
        prov = sprov.quotient_native_F_Q(p, A, B, P, Q, r, H)
        out405 = sprov.materialize_405_from_blocks(prov["blocks"], p)
        lift = qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
        sc = prov["scaffold_counters"]
        pc = prov["counters"]
        ec = prov["extraction_counts"]
        counters = {
            "normalize_calls": int(pc.get("normalize_calls", 0)),
            "materialize_jets_calls": int(pc.get("materialize_jets_calls", 0)),
            "materialize_jets_elements": int(pc.get("materialize_jets_elements", 0)),
            "normalize_input_terms": int(pc.get("normalize_input_terms", 0)),
            "normalize_output_terms": int(pc.get("normalize_output_terms", 0)),
            "q_index_used": 0, "point_table_calls": 0, "direct81_calls": 0,
            "plane_pairs": 0, "r2_plane_scan": False,
            "forward_jet_pairs": int(prov["forward_jet_pairs"]),
            "canonicalizations": int(ec.get("extraction_canonicalizations", 0)),
            "cf_frames_calls": int(sc.get("cf_frames_calls", 0)),
            "plane_vmod_wmod_calls": int(sc.get("plane_vmod_wmod_calls", 0)),
            "cf_get_tensor_calls": int(sc.get("dense_cf_get_tensor_calls", 0)),
            "frame_table_calls": 0,
            "lift_base_calls": int(sc.get("frame_lift_base_evals", 0)),
            "lift_psi_calls": int(sc.get("frame_lift_psi_calls", 0)),
            "lift_psi_builds": int(sc.get("frame_lift_psi_builds", 0)),
            "lift_zeta_calls": int(sc.get("frame_lift_zeta_calls", 0)),
            "lift_recursive_evals": int(sc.get("frame_lift_recursive_evals", 0)),
            "lift_monomial_calls": int(sc.get("frame_lift_monomial_calls", 0)),
            "lift_fdual_cache_entries": int(sc.get("frame_lift_cache_entries", 0)),
            "lift_k6_k_law_controls": bool(sc.get("k6_k_law_controls", False)),
            "lift_dual_k_law_controls": bool(sc.get("dual_k_law_controls", False)),
            "object_dtype": True,
            "object_safe_provider": "sprov.quotient_native_F_Q",
            "output_materialization": "sprov.materialize_405_from_blocks",
        }
        ambient = {
            **prov.get("ambient_counters", {}),
            "ambient_coordinates_generated": 0,
            "phi46_vectors_generated": 0,
            "phi46_coords_generated": 0,
            "dense81_vectors_generated": 0,
            "dense405_vectors_generated": 0,
            "ambient_PAO_arrays_generated": 0,
            "projection_after_generation": 0,
            "adjoint_entries_generated": 0,
        }
        return {
            "domain": "ball", "p": p, "r": r, "H": H,
            "blocks": prov["blocks"], "lift": lift,
            "bucket_count": int(prov["bucket_count"]),
            "merge_count": int(prov["merge_count"]),
            "W_count": int(prov["W_count"]),
            "payload": prov["payload"],
            "payload_sha256": prov["payload_sha256"],
            "outputs_405": out405,
            "decoder_mode": "object_safe_bucket_materialization",
            "raw_final_contributors": int(ec.get("raw_final_contributors", 0)),
            "derived_pure_groups": int(ec.get("derived_pure_groups", 0)),
            "final_pure_buckets": int(ec.get("final_pure_buckets", 0)),
            "counters": counters,
            "ambient_counters": ambient,
            "wall_seconds": time.perf_counter() - t0,
            "recurrence_wall_seconds": float(prov.get("recurrence_wall_seconds", 0.0)),
        }
    lift = qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
    calls = {}
    counters = {
        "normalize_calls": 0, "materialize_jets_calls": 0,
        "materialize_jets_elements": 0, "normalize_input_terms": 0,
        "normalize_output_terms": 0,
    }
    scaffold_counts = {
        "cf_frames_calls": 0, "plane_vmod_wmod_calls": 0,
        "cf_get_tensor_calls": 0, "frame_table_calls": 0,
    }
    orig_norm = jm.normalize_jets
    orig_mat = jm.materialize_jets
    orig_vmod = jm.plane_vmod_wmod
    orig_frames = cf.frames
    orig_get = cf.get_tensor

    def frames_wrap(*a, **k):
        scaffold_counts["cf_frames_calls"] += 1
        return orig_frames(*a, **k)

    def vmod_wrap(*a, **k):
        scaffold_counts["plane_vmod_wmod_calls"] += 1
        return orig_vmod(*a, **k)

    def get_wrap(*a, **k):
        scaffold_counts["cf_get_tensor_calls"] += 1
        return orig_get(*a, **k)

    def norm_wrap(terms, pp):
        out = orig_norm(terms, pp)
        calls[id(out)] = (terms, out)
        counters["normalize_calls"] += 1
        counters["normalize_input_terms"] += len(terms)
        counters["normalize_output_terms"] += len(out)
        return out

    def mat_wrap(terms, n_dim, pp):
        counters["materialize_jets_calls"] += 1
        counters["materialize_jets_elements"] += int(n_dim) * 5
        return orig_mat(terms, n_dim, pp)

    jm.normalize_jets = norm_wrap
    jm.materialize_jets = mat_wrap
    jm.plane_vmod_wmod = vmod_wrap
    cf.frames = frames_wrap
    cf.get_tensor = get_wrap
    try:
        res, pairs, wall = fusion.build_torus_jets(
            p, A, B, P, Q, r, H, route_derivs=False,
            plane_idx_fn=lift.plane_idx,
            frame_monomials_fn=lift.frame_monomials,
            k_lift_fn=lift.k_lift,
        )
    finally:
        jm.normalize_jets = orig_norm
        jm.materialize_jets = orig_mat
        jm.plane_vmod_wmod = orig_vmod
        cf.frames = orig_frames
        cf.get_tensor = orig_get
    if any(scaffold_counts.values()):
        raise AssertionError(f"O(r) scaffold used in direct-lift ball route: {scaffold_counts}")
    groups, derived_pure, raw_total, canonicalizations = _group_contributors(res, calls, p)
    blocks = []
    payload_blocks = []
    offset = 0
    pure_final = 0
    for mask in MASKS:
        for ekey, ent in res[mask].items():
            for coef, facs in ent["jets"]:
                vlist = [np.asarray(facs[f][0], dtype=np.int64) % p for f in range(4)]
                wlist = [np.asarray(facs[f][1], dtype=np.int64) % p for f in range(4)]
                zpos = [f for f in range(4) if not np.any(vlist[f])]
                if not zpos:
                    C = int(coef) % p
                    w = np.stack(wlist) % p
                    pure_stats = np.zeros((4, 5), dtype=np.int64)
                    key = ("reg", tuple(v.tobytes() for v in vlist))
                    st = groups.get(key)
                    if st is None:
                        Wsum = np.concatenate([(C * w[f]) % p for f in range(4)])
                        st = {"count": 1, "C": C, "W": Wsum,
                              "zlist": [(C, Wsum)], "vlist": vlist}
                    contrib = int(st["count"])
                    merge = contrib > 1
                    extra = st["W"].reshape(4, 3)[:, 0].copy() if merge else np.zeros(0, dtype=np.int64)
                    W_final = (C * w.reshape(-1)) % p
                    is_pure = False
                else:
                    if len(zpos) != 1:
                        raise RuntimeError(f"final jet with {len(zpos)} zero factors")
                    c0 = zpos[0]
                    pure_final += 1
                    C = 0
                    w = np.zeros((4, 3), dtype=np.int64)
                    pure_stats = np.zeros((4, 5), dtype=np.int64)
                    pure_stats[c0, 0] = 1
                    pure_stats[c0, 1] = int(coef) % p
                    pure_stats[c0, 2:5] = wlist[c0] % p
                    pkey = ("pure", c0, tuple(v.tobytes() for v in vlist), wlist[c0].tobytes())
                    st = groups.get(pkey) or derived_pure.get(pkey)
                    if st is None:
                        # pure final jet generated by C=0 coalescing has no direct raw contributor
                        Wsum = np.zeros(12, dtype=np.int64)
                        Wsum[3 * c0:3 * c0 + 3] = (int(coef) * wlist[c0]) % p
                        st = {"count": 1, "C": 0, "W": Wsum,
                              "zlist": [(0, Wsum)], "vlist": vlist}
                    contrib = int(st["count"])
                    merge = contrib > 1
                    extra = st["W"].reshape(4, 3)[:, 0].copy() if merge else np.zeros(0, dtype=np.int64)
                    W_final = st["W"].copy()
                    is_pure = True
                state33 = np.concatenate(([C], w.reshape(12), pure_stats.reshape(20))).astype(np.int64) % p
                payload = np.concatenate((state33, extra)) if merge else state33.copy()
                raw_z = [(int(z[0]), z[1]) for z in st["zlist"]]
                if not raw_z:
                    raw_z = [(int(C), W_final)]
                Bmat = wg.build_output_matrix(vlist, p)
                bidx = len(blocks)
                block = {
                    "bucket_index": bidx, "mask": [int(mask[0]), int(mask[1])],
                    "entry_key": [int(ekey[0]), int(ekey[1])],
                    "factor_vecs": vlist,
                    "canonical_key_sha256": hashlib.sha256(b"".join(v.tobytes() for v in vlist)).hexdigest(),
                    "contributor_count": contrib, "merge": bool(merge), "pure": bool(is_pure),
                    "width": int(payload.size), "payload_offset": int(offset),
                    "C": int(C), "w": w, "pure_stats": pure_stats, "extra_W": extra,
                    "state_33": state33, "payload": payload,
                    "raw_z": raw_z, "Bmat": Bmat, "W_final": W_final,
                }
                blocks.append(block)
                payload_blocks.append(payload)
                offset += int(payload.size)
    payload = np.concatenate(payload_blocks).astype(np.int64) % p
    payload_ws = sum(int(b["extra_W"].size) for b in blocks)
    return {
        "domain": "ball", "p": p, "r": r, "H": H, "blocks": blocks, "lift": lift,
        "bucket_count": len(blocks), "merge_count": sum(1 for b in blocks if b["merge"]),
        "W_count": payload_ws, "payload": payload,
        "payload_sha256": _sha_array(payload),
        "raw_final_contributors": int(raw_total),
        "derived_pure_groups": len(derived_pure), "final_pure_buckets": int(pure_final),
        "counters": {
            **counters, "q_index_used": 0, "point_table_calls": 0,
            "direct81_calls": 0, "plane_pairs": 0, "r2_plane_scan": False,
            "forward_jet_pairs": int(pairs), "canonicalizations": int(canonicalizations),
            **scaffold_counts,
            "lift_base_calls": int(lift.base_calls),
            "lift_psi_calls": int(lift.psi_calls),
            "lift_zeta_calls": int(lift.zeta_calls),
            "lift_psi_builds": int(lift.psi_builds),
            "lift_recursive_evals": int(lift.recursive_evals),
            "lift_monomial_calls": int(lift.monomial_calls),
            "lift_fdual_cache_entries": int(len(lift._fdual_cache)),
            "lift_mono_cache_entries": int(len(lift._mono_cache)),
            "lift_k6_k_law_controls": bool(lift.k6_k_law_controls),
            "lift_dual_k_law_controls": bool(lift.dual_k_law_controls),
        },
        "ambient_counters": {
            "ambient_coordinates_generated": 0, "phi46_vectors_generated": 0,
            "phi46_coords_generated": 0, "dense81_vectors_generated": 0,
            "dense405_vectors_generated": 0, "ambient_PAO_arrays_generated": 0,
            "projection_after_generation": 0, "adjoint_entries_generated": 0,
        },
        "wall_seconds": time.perf_counter() - t0,
        "recurrence_wall_seconds": float(wall),
    }


def build_decoders(blocks, p):
    """Exact per-block linear decoders D_b on S_b (465x33 / 465x37)."""
    t0 = time.perf_counter()
    A33 = wg.build_A()
    decoders = []
    deficits = []
    selected_rows = []
    dec_muls = 0
    dec_adds = 0
    phi46_vectors = 0
    for b in blocks:
        raw_phis = [wg.phi_from_CW(int(z[0]), z[1], p) for z in b["raw_z"]]
        phi46_vectors += len(raw_phis) + 1  # + final phi for verification
        S_b = wg.rref_basis(np.array(raw_phis, dtype=np.int64) % p, p, ncols=46)
        # ensure final phi(z_b) is in the span (for merge readout)
        phi_final = wg.phi_from_CW(int(b["C"]), b["W_final"], p)
        if wg.rank_mod(np.vstack([S_b, phi_final]), p) != S_b.shape[0]:
            S_b = wg.rref_basis(np.vstack([S_b, phi_final]), p, ncols=46)
        if b["merge"]:
            rows = [0, 3, 6, 9]  # raw W_f[0] flat indices -> phi rows 1,4,7,10
            E = np.vstack([A33] + [np.eye(46, dtype=np.int64)[1 + r0] for r0 in rows])
            sel = list(rows)
        else:
            E = A33.copy()
            sel = []
        D, info = wg.solve_decoder_from_span(S_b, E, b["Bmat"], list(S_b), p)
        # If not exact (pure/singular cases), greedily add raw-W rows.
        if D is None:
            avail = [j for j in range(12) if (j % 3) not in [s % 3 for s in sel] or True]
            for j in range(12):
                if j in sel:
                    continue
                sel.append(j)
                E2 = np.vstack([A33] + [np.eye(46, dtype=np.int64)[1 + x] for x in sel])
                D, info = wg.solve_decoder_from_span(S_b, E2, b["Bmat"], list(S_b), p)
                if D is not None:
                    E = E2
                    break
        if D is None:
            raise RuntimeError(f"no exact decoder for block {b['bucket_index']} deficit {info}")
        state = np.concatenate((np.asarray(b["state_33"], dtype=np.int64),
                                np.asarray(b["extra_W"], dtype=np.int64)))
        ref = (b["Bmat"] @ phi_final) % p
        got = (D @ state) % p
        if not np.array_equal(got, ref):
            raise RuntimeError(f"decoder state verification failed block {b['bucket_index']}")
        decoders.append(D)
        deficits.append(int(info.get("deficit", 0)))
        selected_rows.append([int(x) for x in sel])
        m, k = D.shape
        dec_muls += int(np.count_nonzero(D)) * 1  # sparse application count
        dec_adds += int(m * k - m)
    # Apply exact decoders to block states (streaming 405 accumulators).
    out = np.zeros(405, dtype=np.int64)
    for b, D in zip(blocks, decoders):
        state = np.concatenate((np.asarray(b["state_33"], dtype=np.int64),
                                np.asarray(b["extra_W"], dtype=np.int64)))
        out = (out + D @ state) % p
    # Dense arithmetic counts per advisor (405*width) for reporting.
    dense_muls = sum(405 * int(D.shape[1]) for D in decoders)
    dense_adds = sum(405 * (int(D.shape[1]) - 1) for D in decoders) + 405 * max(0, len(decoders) - 1)
    return {
        "decoders": decoders, "outputs_405": out,
        "deficits": deficits, "selected_rows": selected_rows,
        "decoder_count": len(decoders),
        "decoder_mul_ops_dense": int(dense_muls),
        "decoder_add_ops_dense": int(dense_adds),
        "decoder_construction_phi46_vectors": int(phi46_vectors),
        "wall_seconds": time.perf_counter() - t0,
    }


def _norm_frame_pair(C, dC, p):
    """Natural-order frame normalization for direct lift pairs."""
    c0 = int(C[0]) % p
    if c0:
        inv = pow(c0, -1, p)
        vv = (1, int(C[1]) * inv % p, int(C[2]) * inv % p)
        ww = (int(dC[0]) * inv % p, int(dC[1]) * inv % p, int(dC[2]) * inv % p)
        return vv, ww, c0
    vv, ww, s = jm._norm_factor(
        np.asarray(C, dtype=np.int64), np.asarray(dC, dtype=np.int64), p
    )
    return (int(vv[0]), int(vv[1]), int(vv[2])), (int(ww[0]), int(ww[1]), int(ww[2])), int(s)


def compute_quotient_full_box(p, A, B, P, Q, r, H):
    """Full [0,r)^2 quotient aggregation via exact diagonal-orbit contraction.

    The orbit identity is evaluated over one representative per nonzero
    diagonal-symmetry orbit plus the origin once.  The full ordered grid is
    still examined to discover representatives (r^2 indices), and every orbit
    member is expanded into a tensor contribution, so this is a zero-ordered-
    pair-evaluation gate, not a subquadratic-runtime claim.
    """
    t0 = time.perf_counter()
    p, A, B, r = int(p), int(A), int(B), int(r)
    P = tuple(int(x) for x in P)
    Q = tuple(int(x) for x in Q)
    lift = qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
    fdual_requests = 0
    orig_fdual = lift._fdual
    def fdual_wrap(a, b):
        nonlocal fdual_requests
        fdual_requests += 1
        return orig_fdual(a, b)
    lift._fdual = fdual_wrap
    scaffold = {"cf_frames_calls": 0, "plane_vmod_wmod_calls": 0, "cf_get_tensor_calls": 0}
    orig_frames, orig_vmod, orig_get = cf.frames, jm.plane_vmod_wmod, cf.get_tensor
    cf.frames = lambda *a, **k: (scaffold.__setitem__("cf_frames_calls", scaffold["cf_frames_calls"] + 1) or orig_frames(*a, **k))
    jm.plane_vmod_wmod = lambda *a, **k: (scaffold.__setitem__("plane_vmod_wmod_calls", scaffold["plane_vmod_wmod_calls"] + 1) or orig_vmod(*a, **k))
    cf.get_tensor = lambda *a, **k: (scaffold.__setitem__("cf_get_tensor_calls", scaffold["cf_get_tensor_calls"] + 1) or orig_get(*a, **k))
    try:
        syms = fbc.find_diagonal_symmetries(lift)
        # Use O(1) count when r^2 exceeds the declared materialization bound.
        materialize = (r * r) <= 200000
        reps, orbit_count = fbc.orbit_data(r, syms, materialize=materialize)
        if materialize:
            if reps is None or 1 + len(reps) * len(syms) != r * r:
                raise AssertionError("diagonal-orbit partition does not cover r^2")
            out = fbc.fullbox_orbits(lift, syms, reps, p)
        else:
            out = None
    finally:
        cf.frames, jm.plane_vmod_wmod, cf.get_tensor = orig_frames, orig_vmod, orig_get
    if any(scaffold.values()):
        raise AssertionError(f"O(r) scaffold used in orbit full_box: {scaffold}")
    blocks = int(r * r)
    syms_mults = [int(c) for c, _ in syms]
    syms_order = len(syms)
    if out is not None:
        orbit_payload_sha = _sha_canonical(out, p)
    else:
        h = hashlib.sha256()
        h.update(b"s4-quotientnative-orbit-v1")
        h.update(int(r).to_bytes(8, "little"))
        h.update(int(syms_order).to_bytes(8, "little"))
        for c in syms_mults:
            h.update(int(c).to_bytes(8, "little"))
        orbit_payload_sha = h.hexdigest()
    distinct_keys = blocks if (r <= 349 and out is not None) else None
    evaluated_members = (len(reps) * syms_order) if (reps is not None) else 0
    origin_contributions = 1 if out is not None else 0
    expanded_outer_products = evaluated_members + origin_contributions
    partition_ok = (1 + len(reps) * syms_order == r * r) if (reps is not None) else None
    return {
        "domain": "full_box", "p": p, "r": r, "H": int(H), "lift": lift,
        "blocks": None, "bucket_count": blocks,
        "distinct_canonical_keys": distinct_keys,
        "merge_count": 0 if distinct_keys is not None else None,
        "W_count": 0 if (distinct_keys is None or distinct_keys == blocks) else None,
        "payload_width": 33 * blocks,
        "payload_sha256": orbit_payload_sha,
        "payload_materialized": bool(out is not None),
        "orbit": {
            "symmetry_multipliers": syms_mults,
            "symmetry_order": syms_order,
            "orbit_count": int(orbit_count),
            "orbit_reps_evaluated": int(len(reps)) if reps is not None else None,
            "grid_indices_examined": int(r * r) if materialize else 0,
            "representative_scan_r2": bool(materialize),
            "origin_multiplicity_identity": 1,
            "fixed_origin_contributions_evaluated": int(origin_contributions),
            "symmetry_member_contributions": int(r * r - 1),
            "expanded_member_contributions_evaluated": int(evaluated_members),
            "expanded_outer_products": int(expanded_outer_products),
            "r2_expanded_members": bool(materialize),
            "partition_check": partition_ok,
            "identity": "sum_{h,j} T(h,j)=T(0)+sum_{u in R}sum_{c in G} T_c(u)",
        },
        "raw_final_contributors": blocks,
        "counters": {
            "q_index_used": 0, "point_table_calls": 0, "direct81_calls": 0,
            "plane_pairs": 0, "r2_plane_scan": bool(materialize),
            "orbit_symmetry_discovery_c_scanned": int(r - 1),
            **scaffold, "frame_table_calls": 0,
            "lift_base_calls": int(lift.base_calls),
            "lift_psi_calls": int(lift.psi_calls),
            "lift_zeta_calls": int(lift.zeta_calls),
            "lift_fdual_requests": int(fdual_requests),
            "lift_fdual_cache_entries": int(len(lift._fdual_cache)),
            "lift_recursive_evals": int(lift.recursive_evals),
            "lift_k6_k_law_controls": bool(lift.k6_k_law_controls),
            "lift_dual_k_law_controls": bool(lift.dual_k_law_controls),
            "ambient_coordinates_generated": 0, "phi46_vectors_generated": 0,
            "dense405_vectors_generated": 0, "direct_405_emitted": False,
            "decoder_mode": "singleton B_b_phi_state_map",
            **{f"orbit_{k}": v for k, v in {
                "symmetry_multipliers": syms_mults,
                "symmetry_order": syms_order,
                "orbit_count": int(orbit_count),
                "orbit_reps_evaluated": int(len(reps)) if reps is not None else None,
                "grid_indices_examined": int(r * r) if materialize else 0,
                "symmetry_member_contributions": int(r * r - 1),
                "expanded_outer_products": int(expanded_outer_products),
                "r2_expanded_members": bool(materialize),
            }.items()},
        },
        "ambient_counters": {
            "ambient_coordinates_generated": 0, "phi46_vectors_generated": 0,
            "phi46_coords_generated": 0, "dense81_vectors_generated": 0,
            "dense405_vectors_generated": 0, "ambient_PAO_arrays_generated": 0,
            "projection_after_generation": 0, "adjoint_entries_generated": 0,
        },
        "outputs_405": out,
        "wall_seconds": time.perf_counter() - t0,
    }


def _decode81(idx):
    return ((idx // 27) % 3, (idx // 9) % 3, (idx // 3) % 3, idx % 3)


def _load_provider(module_name, function_name):
    mod = importlib.import_module(module_name)
    return getattr(mod, function_name)


def _call_component_provider(fn, p, A, B, P, Q, r, H):
    """Call a provider with the 6- or 7-argument seam convention."""
    try:
        params = list(inspect.signature(fn).parameters.values())
    except (TypeError, ValueError):
        return fn(p, A, B, P, Q, r)
    pos = [x for x in params if x.kind in (
        inspect.Parameter.POSITIONAL_ONLY,
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
    )]
    has_var = any(x.kind == inspect.Parameter.VAR_POSITIONAL for x in params)
    if has_var or len(pos) >= 7 or any(x.name in ("H", "h") for x in pos):
        return fn(p, A, B, P, Q, r, H)
    return fn(p, A, B, P, Q, r)


def _normalize_fseries_result(res, p):
    """Accept component_sums, S81/Sd81, outputs_405, or label sums."""
    counters = {}
    support = None
    orbit = None
    out = None
    label_sums = None
    meta = {}
    if isinstance(res, dict):
        counters = dict(res.get("counters") or res.get("counts") or {})
        support = res.get("support")
        orbit = res.get("orbit")
        meta = res
        label_sums = res.get("label_sums")
        if label_sums is None and all(k in res for k in ("c", "alpha", "beta", "cols")):
            label_sums = {k: res[k] for k in ("c", "alpha", "beta", "cols")}
        if "component_sums" in res:
            S81, Sd81 = res["component_sums"]
        elif "S81" in res and "Sd81" in res:
            S81, Sd81 = res["S81"], res["Sd81"]
        elif "outputs_405" in res:
            out = [int(x) % int(p) for x in res["outputs_405"]]
            S81 = Sd81 = None
        elif label_sums is not None:
            S81 = Sd81 = None
        else:
            raise ValueError("provider result lacks component_sums/S81/Sd81/outputs_405/label_sums")
    elif isinstance(res, (tuple, list)) and len(res) >= 2:
        S81, Sd81 = res[0], res[1]
        if len(res) >= 3 and isinstance(res[2], dict):
            counters = dict(res[2])
    else:
        raise ValueError("unsupported provider result shape")
    if out is None and S81 is not None:
        s81 = [int(x) % int(p) for x in np.asarray(S81).reshape(-1)]
        sd = np.asarray(Sd81, dtype=object)
        if sd.shape == (4, 81):
            sdflat = [int(x) % int(p) for dd in range(4) for x in sd[dd]]
        elif sd.shape == (81, 4):
            sdflat = [int(sd[i, dd]) % int(p) for dd in range(4) for i in range(81)]
        elif sd.size == 324:
            sdflat = [int(x) % int(p) for x in sd.reshape(-1)]
        else:
            raise ValueError(f"unexpected Sd81 shape {sd.shape}")
        out = s81 + sdflat
    if out is not None and len(out) != 405:
        raise ValueError(f"provider 405 length {len(out)} != 405")
    zero_keys = {
        "r2_plane_scan": counters.get("r2_plane_scan", 0),
        "plane_pairs": counters.get("plane_pairs", 0),
        "direct81_calls": counters.get("direct81_calls", counters.get("direct81", 0)),
        "q_index_used": counters.get("q_index_used", counters.get("q_index", 0)),
    }
    for k, v in zero_keys.items():
        if isinstance(v, bool):
            if v:
                raise AssertionError(f"provider forbidden counter {k}={v}")
            counters[k] = 0
        else:
            if int(v) != 0:
                raise AssertionError(f"provider forbidden counter {k}={v}")
            counters[k] = int(v)
    return out, counters, support, orbit, meta, label_sums


def compute_quotient_full_box_fseries(p, A, B, P, Q, r, H,
                                      provider_fn=None):
    """Full [0,r)^2 405 output through a Fseries component provider."""
    t0 = time.perf_counter()
    p, A, B, r = int(p), int(A), int(B), int(r)
    P = tuple(int(x) for x in P)
    Q = tuple(int(x) for x in Q)
    if provider_fn is None:
        from s4_fseries_component_provider import fseries_component_provider
        provider_fn = fseries_component_provider
    res = _call_component_provider(provider_fn, p, A, B, P, Q, r, H)
    out_list, counters, support, orbit, meta, label_sums = _normalize_fseries_result(res, p)
    dt = object if (p - 1) * (p - 1) >= (1 << 63) else np.int64
    out405 = None if out_list is None else np.asarray(out_list, dtype=dt) % p
    lift = qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
    counters = {
        **counters,
        "r2_plane_scan": int(counters.get("r2_plane_scan", 0)),
        "plane_pairs": int(counters.get("plane_pairs", 0)),
        "direct81_calls": int(counters.get("direct81_calls", 0)),
        "q_index_used": int(counters.get("q_index_used", 0)),
    }
    ambient = {
        "ambient_coordinates_generated": 0,
        "phi46_vectors_generated": 0,
        "phi46_coords_generated": 0,
        "dense81_vectors_generated": 0,
        "dense405_vectors_generated": 0,
        "ambient_PAO_arrays_generated": 0,
        "projection_after_generation": 0,
        "adjoint_entries_generated": 0,
    }
    provider_name = meta.get("provider") or meta.get("name") or "fseries"
    return {
        "domain": "full_box",
        "producer": "fseries",
        "provider": provider_name,
        "p": p, "r": r, "H": int(H), "lift": lift,
        "blocks": None,
        "bucket_count": int(meta.get("state_count", counters.get("state_count", 0))),
        "distinct_canonical_keys": meta.get("distinct_canonical_keys"),
        "merge_count": int(meta.get("merge_count", counters.get("merge_count", 0))),
        "W_count": int(meta.get("W_count", counters.get("W_count", 0))),
        "payload_width": int(meta.get("payload_width", 405)),
        "payload_sha256": None if out405 is None else _sha_canonical(out405, p),
        "payload_materialized": bool(out405 is not None),
        "orbit": orbit,
        "support": support,
        "label_sums": label_sums,
        "precomputed_DdD": (
            (meta.get("D"), meta.get("dD"))
            if isinstance(meta, dict) and "D" in meta and "dD" in meta else None
        ),
        "counters": counters,
        "ambient_counters": {**ambient, **(meta.get("ambient_counters") or {})},
        "outputs_405": out405,
        "decoder_mode": "fseries_component_provider",
        "wall_seconds": time.perf_counter() - t0,
    }


def contract_405_to_DdD(out405, p, hs_arr):
    F = base.make_F2(p)
    dt = object if (int(p) - 1) * (int(p) - 1) >= (1 << 63) else np.int64
    S81 = np.asarray(out405[:81], dtype=dt) % p
    Sd81 = np.asarray(out405[81:], dtype=dt).reshape(4, 81) % p
    labels = list(product(range(3), repeat=4))

    def mul2(a, b):
        return F.mul(a, b)

    D_total = []
    for lab in labels:
        tot = (0, 0)
        for idx in range(81):
            sval = int(S81[idx]) % p
            if not sval:
                continue
            v = (sval, 0)
            for f, ii in enumerate(_decode81(idx)):
                v = mul2(v, (int(hs_arr[lab[f]][ii][0]), int(hs_arr[lab[f]][ii][1])))
            tot = F.add(tot, v)
        D_total.append(tot)
    dD_total = []
    for dd in range(4):
        row = []
        for lab in labels:
            tot = (0, 0)
            for idx in range(81):
                sval = int(Sd81[dd][idx]) % p
                if not sval:
                    continue
                v = (sval, 0)
                for f, ii in enumerate(_decode81(idx)):
                    v = mul2(v, (int(hs_arr[lab[f]][ii][0]), int(hs_arr[lab[f]][ii][1])))
                tot = F.add(tot, v)
            row.append(tot)
        dD_total.append(row)
    return F, labels, D_total, dD_total


def recover_from_DdD(F, labels, D_total, dD_total, p, A, P, Q, r):
    idx = {lab: i for i, lab in enumerate(labels)}
    neg_idx = [idx[tuple((-x) % 3 for x in lab)] for lab in labels]
    reps = [i for i in range(81) if i <= neg_idx[i]]
    zero_reps = {k for k in reps if D_total[k] == F.zero()}
    simple_reps = {k for k in zero_reps if any(dD_total[dd][k] != F.zero() for dd in range(4))}
    multi_reps = zero_reps - simple_reps

    def expand(rs):
        out = set(rs)
        for k in rs:
            out.add(neg_idx[k])
        return out

    zeros = expand(zero_reps)
    simple = expand(simple_reps)
    multi = expand(multi_reps)
    ratio_groups = {}
    for k in simple:
        g = [dD_total[dd][k] for dd in range(4)]
        nrm = F.zero()
        for x in g:
            nrm = F.add(nrm, F.mul(x, x))
        if nrm == F.zero():
            continue
        rr = tuple(F.mul(F.scale(r, F.mul(x, x)), F.inv(nrm)) for x in g)
        ratio_groups.setdefault(rr, []).append(k)
    recovered = set()
    best_q = None
    best_cols = None
    best_norm = False
    uu, vv = qlift.fast_quat_basis(r)[0]

    def matq(qq):
        q0, q1, q2, q3 = qq
        return [[(q0 + uu * q2 + vv * q3) % r, (q1 + vv * q2 - uu * q3) % r],
                [(-q1 + vv * q2 - uu * q3) % r, (q0 - uu * q2 - vv * q3) % r]]

    for rr in ratio_groups:
        vals = [int(x[0]) % p if x[1] == 0 else None for x in rr]
        if any(x is None for x in vals):
            continue
        choices = []
        for val in vals:
            opts = []
            for lift in (val, val + p):
                if 0 <= lift <= r:
                    rt = math.isqrt(lift)
                    if rt * rt == lift:
                        opts.extend((rt, -rt))
            choices.append(sorted(set(opts)))
        for q in product(*choices):
            if sum(x * x for x in q) != r:
                continue
            M = matq(q)
            tcs = set()
            for jc in range(2):
                if M[0][jc] % r:
                    tcs.add(M[1][jc] * full.inverse(int(M[0][jc]), r) % r)
            cols = full._basis_cols(q)
            dot = [[sum(cols[a][i] * cols[b][i] for i in range(4)) for b in range(4)] for a in range(4)]
            norm_q = all(dot[a][a] == r for a in range(4)) and all(
                dot[a][b] == 0 for a in range(4) for b in range(4) if a != b
            )
            pred_zero = {
                labels[k] for k in range(81)
                if any(sum(cols[j][i] * labels[k][i] for i in range(4)) % 3 == 0 for j in range(4))
            }
            if not norm_q or pred_zero != {labels[ki] for ki in zeros}:
                continue
            for tc in tcs:
                if all(M[1][jc] % r == (tc * M[0][jc]) % r for jc in range(2)) and (
                    full._ec_mul_fp(p, A, int(tc), tuple(P)) == tuple(Q)
                ):
                    recovered.add(int(tc))
                    best_q = q
                    best_cols = cols
                    best_norm = norm_q
    t_hat = next(iter(recovered)) if len(recovered) == 1 else None
    B_zero_ok = best_cols is not None and all(
        (D_total[k] == F.zero()) == any(
            sum(best_cols[j][i] * labels[k][i] for i in range(4)) % 3 == 0 for j in range(4)
        )
        for k in range(81)
    )
    return {
        "zeros": len(zeros), "simple": len(simple), "multi": len(multi),
        "ratio_groups": len(ratio_groups),
        "B_zero_ok": bool(B_zero_ok), "norm_ok": bool(best_norm),
        "ratio_cols": len(best_cols) if best_cols is not None else 0,
        "t_hat": t_hat, "eq_ok": bool(t_hat is not None and
            full._ec_mul_fp(p, A, int(t_hat), tuple(P)) == tuple(Q)),
        "q": list(best_q) if best_q is not None else None,
        "cols": best_cols,
    }


def _poly_trim(a, p):
    a = [int(x) % p for x in a]
    while a and a[-1] % p == 0:
        a.pop()
    return a


def _poly_mod(a, b, p):
    a, b = _poly_trim(a, p), _poly_trim(b, p)
    ib = pow(b[-1], -1, p)
    while len(a) >= len(b) and a:
        d = len(a) - len(b)
        c = a[-1] * ib % p
        for q in range(len(b)):
            a[d + q] = (a[d + q] - c * b[q]) % p
        a = _poly_trim(a, p)
    return a


def _poly_gcd(a, b, p):
    a, b = _poly_trim(a, p), _poly_trim(b, p)
    while b:
        a, b = b, _poly_mod(a, b, p)
    return a


def downstream_and_keys(out405, p, A, B, P, Q, r, vmod=None, wmod=None, lift=None,
                        lightweight=None, label_sums=None, precomputed_DdD=None):
    t0 = time.perf_counter()
    F = base.make_F2(p)
    E3 = route._algebraic_e3_points_fast(p, A, B)
    U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
    WV, norm_source = stream._norm_w_from_e3(F, A, B, V, E3)
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    hs_list = [h0, base.matvec(F, WV, h0),
               base.matvec(F, WV, base.matvec(F, WV, h0))]
    dt = object if (int(p) - 1) * (int(p) - 1) >= (1 << 63) else np.int64
    hs_arr = np.empty((3, 3, 3), dtype=dt)
    for l in range(3):
        for m in range(3):
            for c in range(2):
                hs_arr[l, m, c] = int(hs_list[l][m][c]) % p
    labels = list(product(range(3), repeat=4))
    F2 = F
    if precomputed_DdD is not None:
        D_in, dD_in = precomputed_DdD
        D_total = [(int(x[0]) % p, int(x[1]) % p) for x in D_in]
        if len(dD_in) == 4 and len(dD_in[0]) == 81:
            dD_total = [[(int(x[0]) % p, int(x[1]) % p) for x in dD_in[dd]]
                        for dd in range(4)]
        else:
            dD_total = [[(int(dD_in[k][dd][0]) % p, int(dD_in[k][dd][1]) % p)
                         for k in range(81)] for dd in range(4)]
    elif label_sums is not None:
        if isinstance(label_sums, dict):
            c_in, alpha_in, beta_in, cols_in = (
                label_sums["c"], label_sums["alpha"], label_sums["beta"],
                label_sums.get("cols"),
            )
        else:
            c_in, alpha_in, beta_in, cols_in = label_sums
        if cols_in is None:
            raise ValueError("label_sums provider must supply cols")
        D_an, dD_an = deep.analytic_dl(p, cols_in, tuple(c_in), tuple(alpha_in), tuple(beta_in))
        D_total = [(int(x[0]) % p, int(x[1]) % p) for x in D_an]
        dD_total = [[(int(dD_an[k][dd][0]) % p, int(dD_an[k][dd][1]) % p)
                     for k in range(81)] for dd in range(4)]
    else:
        if out405 is None:
            raise ValueError("downstream needs out405, label_sums, or precomputed_DdD")
        F2, labels, D_total, dD_total = contract_405_to_DdD(out405, p, hs_arr)
    rec = recover_from_DdD(F2, labels, D_total, dD_total, p, A, P, Q, r)
    cols = rec.pop("cols")
    qvec = rec["q"]
    cval = alpha = beta = None
    D_analytic_equal = False
    if label_sums is not None and cols is None:
        if isinstance(label_sums, dict):
            cval = tuple(int(x) % p for x in label_sums["c"])
            alpha = tuple(int(x) % p for x in label_sums["alpha"])
            beta = tuple(int(x) % p for x in label_sums["beta"])
    if cols is not None:
        spec0, spec1, spec2, prod1, SidxS, col0dd0 = fusion.specs_from_cols(p, cols)
        k0 = spec0[0]
        kz, dd0 = spec1
        k1, idxS = spec2
        cval = D_total[labels.index(k0)]
        gcomp = dD_total[dd0][labels.index(kz)]
        g1 = dD_total[idxS][labels.index(k1)]
        inv0 = pow(int(col0dd0) % p, -1, p)
        invS = pow(int(prod1 * SidxS) % p, -1, p)
        alpha = (gcomp[0] * inv0 % p, gcomp[1] * inv0 % p)
        beta = (g1[0] * invS % p, g1[1] * invS % p)
        D_an, dD_an = deep.analytic_dl(p, cols, cval, alpha, beta)
        dD_an_dir = [[dD_an[k][dd] for k in range(81)] for dd in range(4)]
        D_analytic_equal = (D_total == D_an and dD_total == dD_an_dir)
    psi3 = [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3 % p]
    dpsi3 = [(12 * B) % p, (12 * A) % p, 0, 12 % p]
    psi3_sqfree = len(_poly_gcd(psi3, dpsi3, p)) == 1
    etale_x_roots = len({pt[0] for pt in E3})
    etale_geometric_points = len(E3) + 1
    etale_rational_points = len([pt for pt in E3 if pt[0][1] == 0 and pt[1][1] == 0]) + 1
    shift_ok = []
    for j in range(3):
        img = base.matvec(F, WV, hs_list[j])
        target = hs_list[(j + 1) % 3]
        okp = False
        for k in range(3):
            if target[k] != F.zero():
                ratio = F.mul(img[k], F.inv(target[k]))
                okp = all(F.mul(target[l], ratio) == img[l] for l in range(3))
                break
        shift_ok.append(okp)
    if lightweight is None:
        lightweight = bool((int(p) - 1) * (int(p) - 1) >= (1 << 63))
    if lightweight:
        y = None
        K = None
        krank = krows = None
        bad_val = bad_der = der_pairs = None
        rank_To = None
        To_symmetric = None
    else:
        y, C_y, dC_y = full._frames_y(p, A, B, P, r)
        K, krank, krows, ktimes = deep.fast_k(p, A, B)
        if r <= 2500:
            bad_val, bad_der, der_pairs, _ = route._fast_k_assertions(
                p, A, B, P, r, C_y, dC_y, K
            )
        else:
            bad_val, bad_der, der_pairs, _ = route._k_certified_assertions(
                p, A, B, P, r, C_y, dC_y, K
            )
        idx_lab = {lab: i for i, lab in enumerate(labels)}
        neg_idx = [idx_lab[tuple((-x) % 3 for x in lab)] for lab in labels]
        reps = [i for i in range(81) if i <= neg_idx[i]]
        def ev(Cv, co):
            return F.add(F.add(F.mul(co[0], (int(Cv[0]) % p, 0)),
                                F.mul(co[1], (int(Cv[1]) % p, 0))),
                         F.mul(co[2], (int(Cv[2]) % p, 0)))
        o = [F.zero()] * 81
        if lift is not None:
            for h in range(r):
                pairs = lift.plane_idx(2 * h, 0)
                Cfs = []
                for f in range(4):
                    C_f, _ = lift._fdual(*pairs[f])
                    Cfs.append(C_f)
                sets = [[ev(Cfs[f], hs_list[ll]) for ll in range(3)] for f in range(4)]
                for kk, lab in enumerate(labels):
                    pr = F.one()
                    for f in range(4):
                        pr = F.mul(pr, sets[f][lab[f]])
                    o[kk] = F.add(o[kk], pr)
        else:
            for h in range(r):
                us = [(h * int(vmod[f])) % r for f in range(4)]
                sm = sum(x * x for x in us)
                fac = pow(int(y), 3 * (sm // r), p)
                sets = [[ev(C_y[us[f]], hs_list[ll]) for ll in range(3)] for f in range(4)]
                sets[0] = [F.scale(fac, x) for x in sets[0]]
                for kk, lab in enumerate(labels):
                    pr = F.one()
                    for f in range(4):
                        pr = F.mul(pr, sets[f][lab[f]])
                    o[kk] = F.add(o[kk], pr)
        def mul3(a, b):
            return tuple((x + y) % 3 for x, y in zip(a, b))
        def sub3(a, b):
            return tuple((x - y) % 3 for x, y in zip(a, b))
        To_symmetric = all(o[neg_idx[k]] == o[k] for k in range(81))
        To = [[F.mul(o[idx_lab[mul3(labels[k], labels[hh])]],
                     o[idx_lab[sub3(labels[k], labels[hh])]]) for hh in range(81)]
              for k in range(81)]
        Mx = [row[:] for row in To]
        rank_To = 0
        for col in range(81):
            piv = next((qq for qq in range(rank_To, 81) if Mx[qq][col] != F.zero()), None)
            if piv is None:
                continue
            Mx[rank_To], Mx[piv] = Mx[piv], Mx[rank_To]
            iv = F.inv(Mx[rank_To][col])
            Mx[rank_To] = [F.mul(iv, x) for x in Mx[rank_To]]
            for qq in range(81):
                if qq != rank_To and Mx[qq][col] != F.zero():
                    ff = Mx[qq][col]
                    Mx[qq] = [F.sub(Mx[qq][c], F.mul(ff, Mx[rank_To][c])) for c in range(81)]
            rank_To += 1
    keys_21 = {
        "zeros": rec["zeros"], "simple": rec["simple"], "multi": rec["multi"],
        "ratio_groups": rec["ratio_groups"],
        "B_zero_ok": rec["B_zero_ok"], "norm_ok": rec["norm_ok"],
        "shift_ok": shift_ok, "ratio_cols": rec["ratio_cols"],
        "t_hat": rec["t_hat"], "eq_ok": rec["eq_ok"],
        "ok": None if lightweight else False,
        "rank_To": rank_To, "To_symmetric": To_symmetric,
        "K_bad_pairs": bad_val, "derivative_bad_pairs": bad_der,
        "derivative_pairs_checked": der_pairs,
        "etale_psi3_squarefree": bool(psi3_sqfree),
        "etale_x_roots_Fp2": int(etale_x_roots),
        "etale_geometric_points": int(etale_geometric_points),
        "etale_rational_points": int(etale_rational_points),
        "frame_y": y,
    }
    if not lightweight:
        keys_21["ok"] = bool(
            keys_21["B_zero_ok"] and keys_21["norm_ok"] and keys_21["eq_ok"]
            and all(shift_ok) and rank_To == 16 and To_symmetric
            and bad_val == 0 and bad_der == 0 and der_pairs > 0
            and psi3_sqfree and etale_x_roots == 4 and etale_geometric_points == 9
        )
    plane_witness = None
    orth_ok = bool(rec["norm_ok"])
    if qvec is not None:
        if (vmod is None or wmod is None) and rec["t_hat"] is not None:
            _, av, bv, aw, bw = qlift.fast_quat_basis(r)
            th = int(rec["t_hat"])
            vmod = [(int(av[f]) + int(bv[f]) * th) % r for f in range(4)]
            wmod = [(int(aw[f]) + int(bw[f]) * th) % r for f in range(4)]
        if vmod is not None and wmod is not None:
            plane_witness = sb.plane_membership_witness(tuple(qvec), list(vmod), list(wmod), r)
    return {
        "F": F, "hs": hs_list, "hsv": hs_arr, "D_total": D_total, "dD_total": dD_total,
        "c": cval, "alpha": alpha, "beta": beta, "D_analytic_equal": bool(D_analytic_equal),
        "K": K, "K_rank": krank, "K_rows": krows,
        "q": qvec, "cols": cols, "B_plane": {
            "q": qvec, "orth_ok": orth_ok, "q_in_plane": plane_witness is not None,
            "plane_witness": plane_witness, "cols": cols,
        },
        "keys_21": keys_21, "keys_21_complete": not lightweight,
        "t_hat": rec["t_hat"],
        "verify": {"t_hat_P_equals_Q": bool(rec["eq_ok"])},
        "norm_source": norm_source, "wall_seconds": time.perf_counter() - t0,
    }


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, required=True)
    ap.add_argument("--A", type=int, required=True)
    ap.add_argument("--B", type=int, required=True)
    ap.add_argument("--P", type=int, nargs=2, required=True)
    ap.add_argument("--Q", type=int, nargs=2, required=True)
    ap.add_argument("--r", type=int, required=True)
    ap.add_argument("--H", type=int, default=16)
    ap.add_argument("--domain", choices=("ball", "full_box"), default="ball")
    ap.add_argument("--fullbox-provider", choices=("fseries", "orbit"), default="fseries")
    ap.add_argument("--provider-module", default=None)
    ap.add_argument("--provider-function", default=None)
    ap.add_argument("--range", type=int, nargs=2, default=None)
    ap.add_argument("--out", default=None)
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    p, A, B, P, Q, r, H = args.p, args.A, args.B, tuple(args.P), tuple(args.Q), args.r, args.H
    if args.domain == "ball":
        qrec = compute_quotient_ball(p, A, B, P, Q, r, H)
        if qrec.get("outputs_405") is not None:
            out405 = qrec["outputs_405"]
            decinfo = {
                "decoder_mode": qrec.get("decoder_mode", "object_safe_bucket_materialization"),
                "decoder_count": 0,
                "decoder_mul_ops_dense": None,
                "decoder_add_ops_dense": None,
                "deficits": None,
                "decoder_construction_phi46_vectors": 0,
                "wall_seconds": 0.0,
                "decoder_skipped_reason": "p^2 >= 2^63; exact object-safe bucket materialization used",
            }
        else:
            dec = build_decoders(qrec["blocks"], p)
            out405 = dec["outputs_405"]
            decinfo = {k: dec[k] for k in ("decoder_count", "decoder_mul_ops_dense",
                                            "decoder_add_ops_dense", "deficits",
                                            "decoder_construction_phi46_vectors",
                                            "wall_seconds")}
            decinfo["decoder_mode"] = "exact_linear_decoders_on_S_b"
        qsum = {
            "state_count": qrec["bucket_count"], "merge_count": qrec["merge_count"],
            "W_count": qrec["W_count"], "payload_width": int(qrec["payload"].size),
            "payload_sha256": qrec["payload_sha256"],
            "order": "verified d98a5b7 encounter order: masks 00,01,10,11; entry order",
        }
    else:
        if args.fullbox_provider == "fseries":
            provider_fn = None
            if args.provider_module or args.provider_function:
                if not (args.provider_module and args.provider_function):
                    raise SystemExit("both --provider-module and --provider-function are required")
                provider_fn = _load_provider(args.provider_module, args.provider_function)
            qrec = compute_quotient_full_box_fseries(
                p, A, B, P, Q, r, H, provider_fn=provider_fn
            )
        else:
            qrec = compute_quotient_full_box(p, A, B, P, Q, r, H)
        out405 = qrec.get("outputs_405")
        qsum = {
            "producer": qrec.get("producer", "orbit"),
            "state_count": qrec["bucket_count"],
            "distinct_canonical_keys": qrec["distinct_canonical_keys"],
            "merge_count": qrec["merge_count"], "W_count": qrec["W_count"],
            "payload_width": qrec["payload_width"],
            "payload_sha256": qrec["payload_sha256"],
            "payload_materialized": qrec.get("payload_materialized", True),
            "orbit": qrec.get("orbit"),
            "support": qrec.get("support"),
            "scalar_path": ("label_sums" if qrec.get("label_sums") is not None
                            or qrec.get("precomputed_DdD") is not None
                            else "405_contraction"),
            "order": ("full-box Fseries component provider; original factor order"
                      if args.fullbox_provider == "fseries"
                      else "full [0,r)^2 diagonal-orbit contraction; ordered payload schematic"),
        }
        if args.fullbox_provider == "fseries":
            decinfo = {
                "decoder_mode": "fseries_component_provider",
                "decoder_count": 0,
                "decoder_mul_ops_dense": None,
                "decoder_add_ops_dense": None,
                "deficits": None,
                "decoder_construction_phi46_vectors": 0,
                "wall_seconds": 0.0,
            }
        else:
            decinfo = {"decoder_mode": "singleton B_b_phi_state_map", "decoder_count": 0}
    lift = qrec["lift"]
    label_sums = qrec.get("label_sums") if args.domain == "full_box" else None
    pre_dd = qrec.get("precomputed_DdD") if args.domain == "full_box" else None
    if out405 is None and label_sums is None and pre_dd is None:
        down = {
            "F": None, "hs": None, "hsv": None, "D_total": None, "dD_total": None,
            "c": None, "alpha": None, "beta": None, "D_analytic_equal": None,
            "K": None, "K_rank": None, "K_rows": None, "q": None, "cols": None,
            "B_plane": {"q": None, "orth_ok": None, "q_in_plane": None,
                        "plane_witness": None, "cols": None},
            "keys_21": {"zeros": None, "simple": None, "multi": None,
                        "ratio_groups": None, "B_zero_ok": None, "norm_ok": None,
                        "shift_ok": None, "ratio_cols": None, "t_hat": None,
                        "eq_ok": False, "ok": None, "rank_To": None,
                        "To_symmetric": None, "K_bad_pairs": None,
                        "derivative_bad_pairs": None,
                        "derivative_pairs_checked": None,
                        "etale_psi3_squarefree": None, "etale_x_roots_Fp2": None,
                        "etale_geometric_points": None, "etale_rational_points": None,
                        "frame_y": None},
            "keys_21_complete": False, "t_hat": None,
            "verify": {"t_hat_P_equals_Q": False},
            "norm_source": None, "wall_seconds": 0.0,
        }
    else:
        down = downstream_and_keys(
            out405, p, A, B, P, Q, r, lift=lift,
            lightweight=bool((int(p) - 1) * (int(p) - 1) >= (1 << 63)),
            label_sums=label_sums, precomputed_DdD=pre_dd,
        )
    resource_kib = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    result = {
        "schema_version": SCHEMA_VERSION,
        "gate": "s4-quotientnative-vertical-route",
        "status": "Supported, not verified (independent replay pending)",
        "input": {"p": p, "A": A, "B": B, "P": list(P), "Q": list(Q), "r": r, "H": H,
                  "domain": args.domain, "public_range": args.range},
        "quotient": qsum,
        "producer": qrec.get("producer", "orbit"),
        "provider": qrec.get("provider"),
        "support": qrec.get("support"),
        "lift": {
            "class": "QuotientNativeFrameLift",
            "source": "Wren 870d694 s4_quotientnative_lift.py",
            "k6_indices": [int(x) for x in lift.k6_indices],
            "k6_k_law_controls": bool(lift.k6_k_law_controls),
            "dual_k_law_controls": bool(lift.dual_k_law_controls),
        },
        "outputs_405": None if out405 is None else [int(x) for x in out405],
        "outputs_405_sha256": None if out405 is None else _sha_canonical(out405, p),
        "keys_21": down["keys_21"],
        "D_dD": {
            "D": None if down["D_total"] is None else [
                [int(x[0]), int(x[1])] for x in down["D_total"]],
            "dD": None if down["dD_total"] is None else [
                [[int(y[0]), int(y[1])] for y in row] for row in down["dD_total"]],
            "c": None if down["c"] is None else [int(x) for x in down["c"]],
            "alpha": None if down["alpha"] is None else [int(x) for x in down["alpha"]],
            "beta": None if down["beta"] is None else [int(x) for x in down["beta"]],
            "D_analytic_equal": down["D_analytic_equal"],
        },
        "K": {"K": down["K"], "rank": down["K_rank"], "rows": down["K_rows"]},
        "B_plane": down["B_plane"],
        "t_hat": down["t_hat"],
        "verify": down["verify"],
        "counters": qrec["counters"],
        "ambient_counters": qrec["ambient_counters"],
        "decoder": decinfo,
        "stage_counters": {
            "generation": {k: qrec["counters"].get(k) for k in (
                "normalize_calls", "normalize_input_terms", "normalize_output_terms",
                "forward_jet_pairs", "canonicalizations")},
            "decoder_construction": {k: decinfo.get(k) for k in (
                "decoder_count", "decoder_mode",
                "decoder_construction_phi46_vectors", "wall_seconds")},
            "decoder_application": {
                "dense_mul_ops": decinfo.get("decoder_mul_ops_dense", 0),
                "within_block_add_ops": None if decinfo.get("decoder_add_ops_dense") is None else max(
                    0, decinfo.get("decoder_add_ops_dense", 0)
                    - 405 * max(0, qsum["state_count"] - 1)
                ),
                "assembly_add_ops": None if decinfo.get("decoder_add_ops_dense") is None
                else 405 * max(0, qsum["state_count"] - 1),
                "total_add_ops": decinfo.get("decoder_add_ops_dense", 0),
                "decoder_mode": decinfo.get("decoder_mode"),
                "full_box_schematic": bool(args.domain == "full_box"),
            },
            "downstream": {
                "K_rank": down["K_rank"], "K_rows": down["K_rows"],
                "derivative_pairs_checked": down["keys_21"]["derivative_pairs_checked"],
                "wall_seconds": down["wall_seconds"],
            },
            "forbidden": {
                "q_index_used": qrec["counters"].get("q_index_used"),
                "point_table_calls": qrec["counters"].get("point_table_calls"),
                "direct81_calls": qrec["counters"].get("direct81_calls"),
                "cf_frames_calls": qrec["counters"].get("cf_frames_calls"),
                "plane_vmod_wmod_calls": qrec["counters"].get("plane_vmod_wmod_calls"),
                "cf_get_tensor_calls": qrec["counters"].get("cf_get_tensor_calls"),
                "frame_table_calls": qrec["counters"].get("frame_table_calls", 0),
                "plane_pairs": qrec["counters"].get("plane_pairs"),
                "r2_plane_scan": qrec["counters"].get("r2_plane_scan"),
                "provider_r2_plane_scan": qrec["counters"].get("r2_plane_scan"),
                "ambient": qrec["ambient_counters"],
            },
        },
        "resources": {"wall_seconds": time.perf_counter() - t0, "peak_rss_kib": resource_kib,
                      "downstream_wall_seconds": down["wall_seconds"]},
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
    }
    text = json.dumps(result, indent=2)
    if args.out:
        Path(args.out).write_text(text + "\n")
    else:
        print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
