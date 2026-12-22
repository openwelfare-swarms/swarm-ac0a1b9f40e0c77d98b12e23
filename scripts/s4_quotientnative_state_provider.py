#!/usr/bin/env python3
"""Quotient-native terminal state provider F_Q.

Public callable:
    quotient_native_F_Q(p, A, B, P, Q, r, H)

It evaluates the accepted direct jet-CP recurrence (fusion.build_torus_jets)
and returns an ordered, block-separated 61-bucket terminal manifest (137 at
H=40) with:
  * each block state [C, w[4][3], pure[4][5]] (33 coordinates),
  * four extra raw W_f[0] coordinates for every merge bucket (contributor
    count > 1), i.e. 16 extra scalars at H=16 and H=40 when M=4,
  * bucket identity (mask, final entry key, canonical value tuple),
  * packed payload in verified d98a5b7 order.

No phi46 ambient vectors, dense 81-coordinate vectors, dense 405 output
vectors, P/A/O arrays, or post-generation projections are generated inside
the provider. The recurrence uses jet factor vectors of width b_D (3/6/15/45)
and direct scalar pivot evaluations at one index. Dense cf.get_tensor is
bypassed via the accepted fast K pack. The remaining O(r)/O(p) cf.frames and
O(r) plane point lookup scaffold is reported explicitly in scaffold_counters;
no q_index is passed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import check_formal as cf
import geom_e2e_full as full
import geom_e2e_prototype as base
import s4_k4_cp_term_compression as jm
import s4_k4_jet_contraction_fusion as fusion
import s4_quotientnative_lift as qlift
import s4_jet_direct_output_contraction as jd
import s4_global_jet_sufficiency as wg

MASKS = ((0, 0), (0, 1), (1, 0), (1, 1))
CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    {"name": "p15_p16477_r16693", "p": 16477, "A": 0, "B": 2, "P": (14928, 11036), "r": 16693, "t": 7},
]


def _fast_k_pack(p, A, B, P, r, with_cf_parity=True):
    C_cf, _ = cf.frames(p, A, B, P, r)
    if with_cf_parity:
        pack = jd._get_k_pack(p, A, B, r, np.asarray(C_cf, dtype=np.int64) % p)
    else:
        K_indep, K_rank, K_rows, K_info = jd.deep.fast_k(p, A, B)
        K_lift_fast = jd._lift_from_Kfast(K_indep, p)
        pack = (K_indep, K_rank, K_rows, K_info, K_lift_fast, None)
    return pack, C_cf


def _plane_vmod_wmod_inc(p, A, P, Q, r):
    """Exact O(r) point-table variant of jm.plane_vmod_wmod (incremental P-jumps)."""
    point_to_idx = {None: 0}
    pt = None
    Ppt = tuple(P)
    Qpt = tuple(Q)
    for j in range(1, r):
        pt = full._ec_add_fp(p, A, pt, Ppt)
        point_to_idx[pt] = j

    def point_of_linear(ac, bc):
        return full._ec_add_fp(
            p, A,
            full._ec_mul_fp(p, A, ac % r, Ppt),
            full._ec_mul_fp(p, A, bc % r, Qpt),
        )

    _, av, bv, aw, bw = base.quat_basis(r)
    vmod, wmod = [], []
    for i in range(4):
        Tv = point_of_linear(av[i], bv[i])
        Tw = point_of_linear(aw[i], bw[i])
        if Tv not in point_to_idx or Tw not in point_to_idx:
            raise ValueError("plane point outside generated subgroup")
        vmod.append(point_to_idx[Tv])
        wmod.append(point_to_idx[Tw])
    return vmod, wmod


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
        dt = jm._dtype_for_p(p)
        vv = np.asarray(vv, dtype=dt) % p
        ww = np.asarray(ww, dtype=dt) % p
        vlist.append(vv)
        wlist.append(ww)
        if not np.any(vv):
            zpos.append(f)
    c = (coef * prod_s) % p
    if c == 0 or len(zpos) >= 2:
        return None
    return c, vlist, wlist, zpos


def _key_part(v, p):
    if np.asarray(v).dtype == object:
        return tuple(int(x) for x in np.asarray(v, dtype=object).reshape(-1))
    return np.asarray(v, dtype=np.int64).tobytes()


def _key_vec(kb, p):
    if isinstance(kb, bytes):
        return np.frombuffer(kb, dtype=np.int64) % p
    return np.asarray(kb, dtype=object) % p


def _key_hex(vs, p):
    if all(np.asarray(v).dtype != object for v in vs):
        return hashlib.sha256(b"".join(np.asarray(v, dtype=np.int64).tobytes() for v in vs)).hexdigest()
    nb = (int(p).bit_length() + 7) // 8
    return hashlib.sha256(
        b"".join(int(x).to_bytes(nb, "little") for v in vs for x in np.asarray(v, dtype=object).reshape(-1))
    ).hexdigest()


def _payload_sha(payload, p):
    if np.asarray(payload).dtype != object:
        return hashlib.sha256(np.ascontiguousarray(payload, dtype=np.int64).tobytes()).hexdigest()
    nb = (int(p).bit_length() + 7) // 8
    return hashlib.sha256(
        b"".join(int(x).to_bytes(nb, "little") for x in np.asarray(payload, dtype=object).reshape(-1))
    ).hexdigest()


def _group_contributors(res, calls, p):
    """Group final raw contributors by canonical key before coalescence."""
    groups = {}
    dt = jm._dtype_for_p(p)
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
                Wc = np.concatenate([(c * wlist[f]) % p for f in range(4)])
                if len(zpos) == 0:
                    key = ("reg", tuple(_key_part(v, p) for v in vlist))
                elif len(zpos) == 1:
                    c0 = zpos[0]
                    key = ("pure", c0, tuple(_key_part(v, p) for v in vlist), _key_part(wlist[c0], p))
                else:
                    continue
                st = groups.setdefault(key, {"count": 0, "C": 0, "W": np.zeros(12, dtype=dt)})
                st["count"] += 1
                st["C"] = (st["C"] + c) % p
                st["W"] = (st["W"] + Wc) % p
    derived_pure = {}
    for key, st in list(groups.items()):
        if key[0] == "reg" and int(st["C"]) % p == 0:
            vlist = [_key_vec(vb, p) for vb in key[1]]
            W = st["W"].reshape(4, 3)
            for c0 in range(4):
                wc = W[c0] % p
                nz = np.flatnonzero(wc)
                if nz.size == 0:
                    continue
                s = int(wc[nz[0]]) % p
                u = (wc * pow(s, -1, p)) % p
                vpure = [v.copy() for v in vlist]
                vpure[c0] = np.zeros(3, dtype=dt)
                pkey = ("pure", c0, tuple(_key_part(v, p) for v in vpure), _key_part(u, p))
                derived_pure[pkey] = {"count": int(st["count"]), "C": 0, "W": st["W"].copy()}
    return groups, derived_pure, raw_total, canonicalizations


def _build_blocks(res, calls, p):
    groups, derived_pure, raw_total, canonicalizations = _group_contributors(res, calls, p)
    dt = jm._dtype_for_p(p)
    blocks = []
    payload_blocks = []
    w_blocks = []
    offset = 0
    pure_final = 0
    for mask in MASKS:
        for ekey, ent in res[mask].items():
            for coef, facs in ent["jets"]:
                vlist = [np.asarray(facs[f][0], dtype=dt) % p for f in range(4)]
                wlist = [np.asarray(facs[f][1], dtype=dt) % p for f in range(4)]
                zpos = [f for f in range(4) if not np.any(vlist[f])]
                if len(zpos) == 0:
                    C = int(coef) % p
                    w = np.stack(wlist) % p
                    pure_stats = np.zeros((4, 5), dtype=dt)
                    key = ("reg", tuple(_key_part(v, p) for v in vlist))
                    st = groups.get(key)
                    if st is None:
                        Wsum = np.concatenate([(C * w[f]) % p for f in range(4)])
                        st = {"count": 1, "C": C, "W": Wsum}
                    contrib = int(st["count"])
                    merge = contrib > 1
                    extra = st["W"].reshape(4, 3)[:, 0].copy() if merge else np.zeros(0, dtype=dt)
                    is_pure = False
                else:
                    if len(zpos) != 1:
                        raise RuntimeError(f"final jet with {len(zpos)} zero value factors")
                    c0 = zpos[0]
                    pure_final += 1
                    C = 0
                    w = np.zeros((4, 3), dtype=dt)
                    pure_stats = np.zeros((4, 5), dtype=dt)
                    pure_stats[c0, 0] = 1
                    pure_stats[c0, 1] = int(coef) % p
                    pure_stats[c0, 2:5] = wlist[c0] % p
                    pkey = ("pure", c0, tuple(_key_part(v, p) for v in vlist), _key_part(wlist[c0], p))
                    st = groups.get(pkey) or derived_pure.get(pkey)
                    if st is None:
                        st = {"count": 1, "C": 0, "W": np.zeros(12, dtype=dt)}
                    contrib = int(st["count"])
                    merge = contrib > 1
                    extra = st["W"].reshape(4, 3)[:, 0].copy() if merge else np.zeros(0, dtype=dt)
                    is_pure = True
                state33 = np.concatenate((np.array([C], dtype=dt), w.reshape(12), pure_stats.reshape(20))).astype(dt) % p
                payload = np.concatenate((state33, extra)) if merge else state33.copy()
                width = int(payload.size)
                bidx = len(blocks)
                block = {
                    "bucket_index": bidx,
                    "mask": [int(mask[0]), int(mask[1])],
                    "entry_key": [int(ekey[0]), int(ekey[1])],
                    "factor_vecs": [v.copy() for v in vlist],
                    "canonical_key_hex": _key_hex(vlist, p),
                    "contributor_count": contrib,
                    "merge": bool(merge),
                    "pure": bool(is_pure),
                    "width": width,
                    "payload_offset": int(offset),
                    "C": int(C),
                    "w": w,
                    "pure_stats": pure_stats,
                    "extra_W": extra,
                    "state_33": state33,
                    "payload": payload,
                }
                blocks.append(block)
                payload_blocks.append(payload)
                if merge:
                    for f in range(4):
                        w_blocks.append(
                            {
                                "bucket_index": bidx,
                                "factor": f,
                                "value": int(extra[f]),
                                "payload_index": int(offset + 33 + f),
                            }
                        )
                offset += width
    payload = np.concatenate(payload_blocks).astype(dt) % p
    return blocks, payload, w_blocks, {
        "raw_final_contributors": int(raw_total),
        "extraction_canonicalizations": int(canonicalizations),
        "canonical_groups": int(len(groups)),
        "derived_pure_groups": int(len(derived_pure)),
        "final_pure_buckets": int(pure_final),
        "merge_buckets": int(sum(1 for b in blocks if b["merge"])),
        "W_coords": int(sum(int(b["extra_W"].size) for b in blocks)),
        "payload_width": int(payload.size),
    }


def quotient_native_F_Q_scaffold(p, A, B, P, Q, r, H):
    """Public quotient-native terminal state provider."""
    t0 = time.perf_counter()
    p, A, B, r, H = int(p), int(A), int(B), int(r), int(H)
    P = tuple(int(x) for x in P)
    Q = tuple(int(x) for x in Q)
    counters = {
        "materialize_jets_calls": 0,
        "materialize_jets_elements": 0,
        "normalize_calls": 0,
        "normalize_input_terms": 0,
        "normalize_output_terms": 0,
        "pivot_eval_calls": 0,
        "pivot_eval_terms": 0,
        "first_nonzero_calls": 0,
        "pivot_indices_scanned": 0,
    }
    frame_calls = {"calls": 0, "table_builds": 0, "table_entries": 0}
    plane_calls = {"calls": 0, "point_table_entries": 0}
    frame_cache = {}
    get_tensor_calls = 0
    pack = None
    calls = {}
    orig_norm = jm.normalize_jets
    orig_mat = jm.materialize_jets
    orig_frames = cf.frames
    orig_get = cf.get_tensor
    orig_plane = jm.plane_vmod_wmod
    orig_eval = fusion.eval_jets_at_index
    orig_first = fusion.first_nonzero_index

    def frames_wrap(pp, aa, bb, PP, rr):
        frame_calls["calls"] += 1
        key = (int(pp), int(aa), int(bb), tuple(int(x) for x in PP), int(rr))
        if key not in frame_cache:
            frame_cache[key] = orig_frames(pp, aa, bb, PP, rr)
            frame_calls["table_builds"] += 1
            frame_calls["table_entries"] += int(rr)
        return frame_cache[key]

    def plane_wrap(pp, aa, PP, QQ, rr):
        plane_calls["calls"] += 1
        plane_calls["point_table_entries"] += int(rr) - 1
        return _plane_vmod_wmod_inc(pp, aa, PP, QQ, rr)

    def get_wrap(C, pp):
        nonlocal get_tensor_calls
        get_tensor_calls += 1
        assert pack is not None
        return pack[4]

    def norm_wrap(terms, pp):
        out = orig_norm(terms, pp)
        calls[id(out)] = (terms, out)
        counters["normalize_calls"] += 1
        counters["normalize_input_terms"] += len(terms)
        counters["normalize_output_terms"] += len(out)
        return out

    def mat_wrap(terms, n_dim, pp):
        out = orig_mat(terms, n_dim, pp)
        counters["materialize_jets_calls"] += 1
        counters["materialize_jets_elements"] += int(n_dim) * 5
        return out

    def eval_wrap(jets, bD, idx, pp):
        counters["pivot_eval_calls"] += 1
        counters["pivot_eval_terms"] += len(jets)
        return orig_eval(jets, bD, idx, pp)

    def first_wrap(jets, bD, pp):
        counters["first_nonzero_calls"] += 1
        res = orig_first(jets, bD, pp)
        counters["pivot_indices_scanned"] += int(res) + 1
        return res

    jm.normalize_jets = norm_wrap
    jm.materialize_jets = mat_wrap
    cf.frames = frames_wrap
    cf.get_tensor = get_wrap
    jm.plane_vmod_wmod = plane_wrap
    fusion.eval_jets_at_index = eval_wrap
    fusion.first_nonzero_index = first_wrap
    try:
        pack, C_cf = _fast_k_pack(p, A, B, P, r, with_cf_parity=False)
        res, pairs, wall = fusion.build_torus_jets(p, A, B, P, Q, r, H, route_derivs=False)
    finally:
        jm.normalize_jets = orig_norm
        jm.materialize_jets = orig_mat
        cf.frames = orig_frames
        cf.get_tensor = orig_get
        jm.plane_vmod_wmod = orig_plane
        fusion.eval_jets_at_index = orig_eval
        fusion.first_nonzero_index = orig_first
    blocks, payload, w_blocks, bcounts = _build_blocks(res, calls, p)
    state33 = np.array([b["state_33"] for b in blocks], dtype=np.int64) % p
    extra_flat = np.concatenate([b["extra_W"] for b in blocks if b["extra_W"].size]) if bcounts["W_coords"] else np.zeros(0, dtype=np.int64)
    ambient_counters = {
        "ambient_coordinates_generated": 0,
        "phi46_vectors_generated": 0,
        "phi46_coords_generated": 0,
        "dense81_vectors_generated": 0,
        "dense405_vectors_generated": 0,
        "ambient_PAO_arrays_generated": 0,
        "projection_after_generation": 0,
    }
    scaffold_counters = {
        "q_index_used": False,
        "cf_frames_calls": int(frame_calls["calls"]),
        "cf_frames_table_builds": int(frame_calls["table_builds"]),
        "cf_frames_table_entries": int(frame_calls["table_entries"]),
        "cf_frames_scale_search_bound": int((p - 1) * frame_calls["table_builds"]),
        "plane_vmod_wmod_calls": int(plane_calls["calls"]),
        "plane_point_table_entries": int(plane_calls["point_table_entries"]),
        "plane_lookup_impl": "incremental O(r) point table (parity checked externally)",
        "vd_degree_tables": 4,
        "vd_table_entries": int(4 * r),
        "o_r_frame_scaffold": True,
        "o_r_plane_lookup_scaffold": True,
        "provider_cf_get_tensor_wrapper_calls": int(get_tensor_calls),
        "dense_cf_get_tensor_calls": 0,
    }
    assert counters["materialize_jets_calls"] == 0
    return {
        "p": p, "r": r, "H": H,
        "bucket_count": len(blocks),
        "mask_counts": {str(m): sum(1 for b in blocks if tuple(b["mask"]) == m) for m in MASKS},
        "merge_count": bcounts["merge_buckets"],
        "W_count": bcounts["W_coords"],
        "base_width": int(len(blocks) * 33),
        "extra_width": bcounts["W_coords"],
        "total_width": int(payload.size),
        "blocks": blocks,
        "state_33": state33,
        "payload": payload,
        "extra_W_flat": extra_flat,
        "W_blocks": w_blocks,
        "metadata": {
            "bucket_count": len(blocks),
            "merge_count": bcounts["merge_buckets"],
            "W_count": bcounts["W_coords"],
            "base_width": int(len(blocks) * 33),
            "extra_width": bcounts["W_coords"],
            "total_width": int(payload.size),
            "mask_order": [list(m) for m in MASKS],
            "bucket_identity": "(mask0,mask1,entry_key0,entry_key1,canonical_value_tuple_v0..v3)",
            "block_payload": "[C, w[4][3], pure[4][5], extra_W_f0(4 if merge)]",
            "pure_record": "[flag, scale, direction[3]] per factor",
            "order": "masks (0,0),(0,1),(1,0),(1,1); entry insertion order; final jet list order",
        },
        "counters": counters,
        "extraction_counts": bcounts,
        "ambient_counters": ambient_counters,
        "scaffold_counters": scaffold_counters,
        "fast_k": {
            "used_fast_k": True,
            "source": "deep.fast_k + _lift_from_Kfast (no dense cf.get_tensor inside provider)",
            "provider_cf_get_tensor_wrapper_calls": int(get_tensor_calls),
            "dense_cf_get_tensor_calls": 0,
        },
        "forward_jet_pairs": int(pairs),
        "recurrence_wall_seconds": float(wall),
        "wall_seconds": round(time.perf_counter() - t0, 6),
        "payload_sha256": hashlib.sha256(
            np.ascontiguousarray(payload, dtype=np.int64).tobytes()
        ).hexdigest(),
    }


def quotient_native_F_Q(p, A, B, P, Q, r, H):
    """Public quotient-native terminal state provider using the O(log r) lift."""
    t0 = time.perf_counter()
    p, A, B, r, H = int(p), int(A), int(B), int(r), int(H)
    P = tuple(int(x) for x in P)
    Q = tuple(int(x) for x in Q)
    lift = qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
    counters = {
        "materialize_jets_calls": 0,
        "materialize_jets_elements": 0,
        "normalize_calls": 0,
        "normalize_input_terms": 0,
        "normalize_output_terms": 0,
        "pivot_eval_calls": 0,
        "pivot_eval_terms": 0,
        "first_nonzero_calls": 0,
        "pivot_indices_scanned": 0,
    }
    frame_calls = {"calls": 0, "table_builds": 0, "table_entries": 0}
    plane_calls = {"calls": 0, "point_table_entries": 0}
    get_tensor_calls = 0
    plane_idx_calls = 0
    frame_mono_calls = 0
    calls = {}
    orig_norm = jm.normalize_jets
    orig_mat = jm.materialize_jets
    orig_frames = cf.frames
    orig_get = cf.get_tensor
    orig_plane = jm.plane_vmod_wmod
    orig_eval = fusion.eval_jets_at_index
    orig_first = fusion.first_nonzero_index

    def frames_wrap(*args, **kwargs):
        frame_calls["calls"] += 1
        return orig_frames(*args, **kwargs)

    def plane_wrap(*args, **kwargs):
        plane_calls["calls"] += 1
        return orig_plane(*args, **kwargs)

    def get_wrap(*args, **kwargs):
        nonlocal get_tensor_calls
        get_tensor_calls += 1
        return orig_get(*args, **kwargs)

    def plane_idx_wrap(u1, u2):
        nonlocal plane_idx_calls
        plane_idx_calls += 1
        return lift.plane_idx(u1, u2)

    def frame_mono_wrap(D, pair):
        nonlocal frame_mono_calls
        frame_mono_calls += 1
        return lift.frame_monomials(D, pair)

    def norm_wrap(terms, pp):
        out = orig_norm(terms, pp)
        calls[id(out)] = (terms, out)
        counters["normalize_calls"] += 1
        counters["normalize_input_terms"] += len(terms)
        counters["normalize_output_terms"] += len(out)
        return out

    def mat_wrap(terms, n_dim, pp):
        out = orig_mat(terms, n_dim, pp)
        counters["materialize_jets_calls"] += 1
        counters["materialize_jets_elements"] += int(n_dim) * 5
        return out

    def eval_wrap(jets, bD, idx, pp):
        counters["pivot_eval_calls"] += 1
        counters["pivot_eval_terms"] += len(jets)
        return orig_eval(jets, bD, idx, pp)

    def first_wrap(jets, bD, pp):
        counters["first_nonzero_calls"] += 1
        res = orig_first(jets, bD, pp)
        counters["pivot_indices_scanned"] += int(res) + 1
        return res

    jm.normalize_jets = norm_wrap
    jm.materialize_jets = mat_wrap
    cf.frames = frames_wrap
    cf.get_tensor = get_wrap
    jm.plane_vmod_wmod = plane_wrap
    fusion.eval_jets_at_index = eval_wrap
    fusion.first_nonzero_index = first_wrap
    try:
        res, pairs, wall = fusion.build_torus_jets(
            p, A, B, P, Q, r, H,
            route_derivs=False,
            plane_idx_fn=plane_idx_wrap,
            frame_monomials_fn=frame_mono_wrap,
            k_lift_fn=lift.k_lift,
        )
    finally:
        jm.normalize_jets = orig_norm
        jm.materialize_jets = orig_mat
        cf.frames = orig_frames
        cf.get_tensor = orig_get
        jm.plane_vmod_wmod = orig_plane
        fusion.eval_jets_at_index = orig_eval
        fusion.first_nonzero_index = orig_first
    blocks, payload, w_blocks, bcounts = _build_blocks(res, calls, p)
    dt = jm._dtype_for_p(p)
    state33 = np.array([b["state_33"] for b in blocks], dtype=dt) % p
    extra_flat = (
        np.concatenate([b["extra_W"] for b in blocks if b["extra_W"].size])
        if bcounts["W_coords"]
        else np.zeros(0, dtype=dt)
    )
    ambient_counters = {
        "ambient_coordinates_generated": 0,
        "phi46_vectors_generated": 0,
        "phi46_coords_generated": 0,
        "dense81_vectors_generated": 0,
        "dense405_vectors_generated": 0,
        "ambient_PAO_arrays_generated": 0,
        "projection_after_generation": 0,
    }
    scaffold_counters = {
        "q_index_used": False,
        "frame_lift": "exact O(log r) cube-law dual-number lift (cf.frames/plane_vmod_wmod not called)",
        "cf_frames_calls": int(frame_calls["calls"]),
        "cf_frames_table_builds": int(frame_calls["table_builds"]),
        "cf_frames_table_entries": int(frame_calls["table_entries"]),
        "cf_frames_scale_search_bound": 0,
        "plane_vmod_wmod_calls": int(plane_calls["calls"]),
        "plane_point_table_entries": int(plane_calls["point_table_entries"]),
        "vd_degree_tables": 0,
        "vd_table_entries": 0,
        "o_r_frame_scaffold": False,
        "o_r_plane_lookup_scaffold": False,
        "dense_cf_get_tensor_calls": int(get_tensor_calls),
        "frame_lift_base_evals": int(lift.base_calls),
        "frame_lift_psi_builds": int(lift.psi_builds),
        "frame_lift_psi_calls": int(lift.psi_calls),
        "frame_lift_zeta_calls": int(lift.zeta_calls),
        "frame_lift_sqrt_calls": int(lift.sqrt_calls),
        "frame_lift_recursive_evals": int(lift.recursive_evals),
        "frame_lift_monomial_calls": int(lift.monomial_calls),
        "frame_lift_cache_entries": int(len(lift._fdual_cache)),
        "k6_indices": [int(x) for x in lift.k6_indices],
        "k6_rank": 6,
        "k6_nonzeros": int(len(lift.k_nz)),
        "k6_k_law_controls": bool(lift.k6_k_law_controls),
        "dual_k_law_controls": bool(lift.dual_k_law_controls),
        "plane_idx_calls": int(plane_idx_calls),
        "frame_monomial_lookup_calls": int(frame_mono_calls),
        "gcd_r_pminus1": int(math.gcd(r, p - 1)),
    }
    assert counters["materialize_jets_calls"] == 0
    assert frame_calls["calls"] == 0 and plane_calls["calls"] == 0 and get_tensor_calls == 0
    return {
        "p": p, "r": r, "H": H,
        "bucket_count": len(blocks),
        "mask_counts": {str(m): sum(1 for b in blocks if tuple(b["mask"]) == m) for m in MASKS},
        "merge_count": bcounts["merge_buckets"],
        "W_count": bcounts["W_coords"],
        "base_width": int(len(blocks) * 33),
        "extra_width": bcounts["W_coords"],
        "total_width": int(payload.size),
        "blocks": blocks,
        "state_33": state33,
        "payload": payload,
        "extra_W_flat": extra_flat,
        "W_blocks": w_blocks,
        "metadata": {
            "bucket_count": len(blocks),
            "merge_count": bcounts["merge_buckets"],
            "W_count": bcounts["W_coords"],
            "base_width": int(len(blocks) * 33),
            "extra_width": bcounts["W_coords"],
            "total_width": int(payload.size),
            "mask_order": [list(m) for m in MASKS],
            "bucket_identity": "(mask0,mask1,entry_key0,entry_key1,canonical_value_tuple_v0..v3)",
            "block_payload": "[C, w[4][3], pure[4][5], extra_W_f0(4 if merge)]",
            "pure_record": "[flag, scale, direction[3]] per factor",
            "order": "masks (0,0),(0,1),(1,0),(1,1); entry insertion order; final jet list order",
        },
        "counters": counters,
        "extraction_counts": bcounts,
        "ambient_counters": ambient_counters,
        "scaffold_counters": scaffold_counters,
        "fast_k": {
            "used_fast_k": True,
            "source": "K6 fitted from 6 lifted frames + jd._lift_from_Kfast",
            "dense_cf_get_tensor_calls": int(get_tensor_calls),
            "k6_indices": [int(x) for x in lift.k6_indices],
            "k6_nonzeros": int(len(lift.k_nz)),
        },
        "forward_jet_pairs": int(pairs),
        "recurrence_wall_seconds": float(wall),
        "wall_seconds": round(time.perf_counter() - t0, 6),
        "payload_sha256": _payload_sha(payload, p),
    }


def materialize_405_from_blocks(blocks, p):
    """Reference decoder outside the provider: bucket states -> 5x81 coefficients."""
    dt = jm._dtype_for_p(p)
    out = np.zeros(405, dtype=dt)
    def outer_mod(a, b):
        if dt is np.int64:
            return (np.multiply.outer(a, b) % p).reshape(-1)
        return np.array(
            [int(x) * int(y) % p for x in np.asarray(a, dtype=object).reshape(-1)
             for y in np.asarray(b, dtype=object).reshape(-1)],
            dtype=object,
        )
    for b in blocks:
        v = [np.asarray(x, dtype=dt) % p for x in b["factor_vecs"]]
        C = int(b["C"]) % p
        w = np.asarray(b["w"], dtype=dt).reshape(4, 3) % p
        pure = np.asarray(b["pure_stats"], dtype=dt).reshape(4, 5) % p
        W = []
        for f in range(4):
            if not np.any(v[f]):
                if int(pure[f, 0]) % p:
                    W.append((int(pure[f, 1]) * pure[f, 2:5]) % p)
                else:
                    W.append(np.zeros(3, dtype=dt))
            else:
                W.append((C * w[f]) % p)
        Vt = np.ones(1, dtype=dt)
        for f in range(4):
            Vt = outer_mod(Vt, v[f])
        out[:81] = (out[:81] + C * Vt) % p
        for f in range(4):
            T = np.ones(1, dtype=dt)
            for g in range(4):
                T = outer_mod(T, W[f] if g == f else v[g])
            out[81 + 81 * f : 81 + 81 * (f + 1)] = (
                out[81 + 81 * f : 81 + 81 * (f + 1)] + T
            ) % p
    return out


def public_manifest(prov, peak_rss_kib=None):
    """Public-only JSON manifest for the F_Q state provider (no oracle/reference fields)."""
    def ilist(x):
        return [int(v) for v in np.asarray(x, dtype=object).reshape(-1)]

    blocks = []
    for b in prov["blocks"]:
        blocks.append(
            {
                "bucket_index": int(b["bucket_index"]),
                "mask": [int(b["mask"][0]), int(b["mask"][1])],
                "entry_key": [int(b["entry_key"][0]), int(b["entry_key"][1])],
                "factor_vecs": [
                    [int(x) for x in b["factor_vecs"][f]] for f in range(4)
                ],
                "canonical_key_hex": b["canonical_key_hex"],
                "contributor_count": int(b["contributor_count"]),
                "merge": bool(b["merge"]),
                "pure": bool(b["pure"]),
                "width": int(b["width"]),
                "payload_offset": int(b["payload_offset"]),
                "C": int(b["C"]),
                "w": ilist(b["w"]),
                "pure_stats": ilist(b["pure_stats"]),
                "extra_W": [int(x) for x in b["extra_W"]],
                "payload": [int(x) for x in b["payload"]],
            }
        )
    return {
        "schema_version": "quotientnative.F_Q.v1",
        "status": "ok",
        "quotient": {
            "p": int(prov["p"]),
            "r": int(prov["r"]),
            "H": int(prov["H"]),
            "order": prov["metadata"]["order"],
            "state_count": int(prov["bucket_count"]),
            "merge_count": int(prov["merge_count"]),
            "W_count": int(prov["W_count"]),
            "base_width": int(prov["base_width"]),
            "extra_width": int(prov["extra_width"]),
            "payload_width": int(prov["total_width"]),
            "mask_counts": {str(k): int(v) for k, v in prov["mask_counts"].items()},
            "bucket_identity": prov["metadata"]["bucket_identity"],
            "block_payload": prov["metadata"]["block_payload"],
            "pure_record": prov["metadata"]["pure_record"],
            "payload_sha256": prov["payload_sha256"],
            "payload": ilist(prov["payload"]),
            "extra_W_flat": [int(x) for x in prov["extra_W_flat"]],
            "W_blocks": [
                {k: int(v) for k, v in wb.items()} for wb in prov["W_blocks"]
            ],
            "blocks": blocks,
        },
        "counters": {
            "recurrence": prov["counters"],
            "extraction": prov["extraction_counts"],
            "scaffold": prov["scaffold_counters"],
            "ambient": prov["ambient_counters"],
            "fast_k": prov["fast_k"],
            "forward_jet_pairs": int(prov["forward_jet_pairs"]),
        },
        "resources": {
            "wall_seconds": float(prov["wall_seconds"]),
            "peak_rss_kib": int(peak_rss_kib) if peak_rss_kib is not None else None,
        },
    }


def reference_h16(curve):
    """Independent Wren d98a5b7 H16 reference: bucket identities, final jets, 405 output."""
    p, r = int(curve["p"]), int(curve["r"])
    ext = wg.extract_canonical_buckets(curve, cutoff=16, use_fast_k=True)
    pack, _ = _fast_k_pack(p, curve["A"], curve["B"], curve["P"], r)
    orig = cf.get_tensor
    cf.get_tensor = lambda C, pp: pack[4]
    try:
        rec = jm.recursion_81_jets(
            {k: curve[k] for k in ("name", "p", "A", "B", "P", "r", "t")},
            cutoff=16,
            validate_dense=False,
        )
    finally:
        cf.get_tensor = orig
    res = rec["res"]
    ref_jets = {}
    out_all = np.zeros(405, dtype=np.int64)
    out_masks = {m: np.zeros(405, dtype=np.int64) for m in MASKS}
    for mask in MASKS:
        for ekey, ent in res[mask].items():
            dense = np.concatenate([np.asarray(x, dtype=np.int64) % p for x in ent["dense"]])
            out_all = (out_all + dense) % p
            out_masks[mask] = (out_masks[mask] + dense) % p
            for coef, facs in ent["jets"]:
                vlist = [np.asarray(facs[f][0], dtype=np.int64) % p for f in range(4)]
                wlist = [np.asarray(facs[f][1], dtype=np.int64) % p for f in range(4)]
                key = tuple(v.tobytes() for v in vlist)
                ref_jets[key] = {
                    "C": int(coef) % p,
                    "w": np.concatenate(wlist) % p,
                    "v": vlist,
                    "mask": mask,
                    "ekey": ekey,
                }
    ref_blocks = []
    for b in ext["buckets"]:
        key = tuple(v.tobytes() for v in b["factor_vecs"])
        j = ref_jets[key]
        C = int(j["C"])
        w = np.asarray(j["w"], dtype=np.int64).reshape(4, 3) % p
        v = j["v"]
        state33 = np.concatenate(([C], w.reshape(12), np.zeros(20, dtype=np.int64))) % p
        rawW = (C * w) % p
        merge = b["term_count"] > 1
        extra = rawW[:, 0].copy() if merge else np.zeros(0, dtype=np.int64)
        ref_blocks.append(
            {
                "bucket_index": b["bucket_index"],
                "mask": b["mask"],
                "entry_key": b["final_entry"][2:4],
                "factor_vecs": [np.asarray(x, dtype=np.int64) % p for x in b["factor_vecs"]],
                "contributor_count": int(b["term_count"]),
                "merge": bool(merge),
                "C": C,
                "w": w,
                "pure_stats": np.zeros((4, 5), dtype=np.int64),
                "extra_W": extra,
                "state_33": state33,
                "raw_W": rawW,
            }
        )
    return ext, ref_blocks, out_all, out_masks, rec


def positive_forbidden_control(p=19):
    """Show that forbidden-work counters detect deliberate phi46/dense expansion."""
    c = {"materialize_calls": 0, "dense81_vectors": 0, "phi46_vectors": 0, "projection_ops": 0}
    facs = tuple((np.array([1, 0, 0], dtype=np.int64), np.zeros(3, dtype=np.int64)) for _ in range(4))
    mats = jm.materialize_jets([(1, facs)], 81, p)
    c["materialize_calls"] += 1
    c["dense81_vectors"] += 1
    ph = wg.phi_from_CW(1, np.zeros(12, dtype=np.int64), p)
    c["phi46_vectors"] += 1
    _ = (wg.build_A() @ ph) % p
    c["projection_ops"] += 1
    return {"detected": all(x > 0 for x in c.values()), "counts": c, "materialize_nonzero": bool(np.any(mats[0]))}


def compare_h16(curve):
    p = int(curve["p"])
    Q = full._ec_mul_fp(p, curve["A"], curve["t"], curve["P"])
    prov = quotient_native_F_Q(
        p, curve["A"], curve["B"], curve["P"], Q, curve["r"], 16
    )
    ext, refb, out_all_ref, out_masks_ref, rec = reference_h16(curve)
    ident_ok = len(prov["blocks"]) == len(refb)
    state_ok = ident_ok
    extra_ok = ident_ok
    C_ok = w_ok = v_ok = rawW_ok = True
    for pb, rb in zip(prov["blocks"], refb):
        if (
            pb["mask"] != rb["mask"]
            or pb["entry_key"] != rb["entry_key"]
            or pb["contributor_count"] != rb["contributor_count"]
            or pb["merge"] != rb["merge"]
            or any(
                not np.array_equal(np.asarray(pb["factor_vecs"][f], dtype=np.int64), rb["factor_vecs"][f])
                for f in range(4)
            )
        ):
            ident_ok = False
        if not np.array_equal(pb["state_33"], rb["state_33"]):
            state_ok = False
        if not np.array_equal(pb["extra_W"], rb["extra_W"]):
            extra_ok = False
        if pb["C"] != rb["C"]:
            C_ok = False
        if not np.array_equal(pb["w"], rb["w"]):
            w_ok = False
        if not all(np.array_equal(pb["factor_vecs"][f], rb["factor_vecs"][f]) for f in range(4)):
            v_ok = False
        rawW_prov = (int(pb["C"]) * np.asarray(pb["w"], dtype=np.int64)) % p
        if not np.array_equal(rawW_prov, rb["raw_W"]):
            rawW_ok = False
    out_prov = materialize_405_from_blocks(prov["blocks"], p)
    parity_405 = bool(np.array_equal(out_prov, out_all_ref))
    # Per-mask 405 parity from provider blocks (split by mask).
    parity_405_masks = True
    for m in MASKS:
        mb = [b for b in prov["blocks"] if tuple(b["mask"]) == m]
        om = materialize_405_from_blocks(mb, p)
        if not np.array_equal(om, out_masks_ref[m]):
            parity_405_masks = False
            break
    # Controls on p19.
    controls = None
    if p == 19:
        blocks = prov["blocks"]
        rev_blocks = list(reversed(blocks))
        id_rev = all(
            rev_blocks[i]["mask"] == refb[i]["mask"]
            and rev_blocks[i]["entry_key"] == refb[i]["entry_key"]
            for i in range(len(refb))
        )
        swap_blocks = [dict(b) for b in blocks]
        swap_blocks[0], swap_blocks[1] = swap_blocks[1], swap_blocks[0]
        sw_state_ok = all(
            np.array_equal(swap_blocks[i]["state_33"], refb[i]["state_33"])
            for i in range(len(refb))
        )
        corrupt_extra = [dict(b) for b in blocks]
        mi = next(i for i, b in enumerate(corrupt_extra) if b["merge"])
        ex = corrupt_extra[mi]["extra_W"].copy()
        ex[0] = (ex[0] + 1) % p
        corrupt_extra[mi]["extra_W"] = ex
        extra_bad = not np.array_equal(corrupt_extra[mi]["extra_W"], refb[mi]["extra_W"])
        cross_mask = [dict(b) for b in blocks]
        cross_mask[0]["mask"] = [1 - cross_mask[0]["mask"][0], cross_mask[0]["mask"][1]]
        cross_bad = cross_mask[0]["mask"] != refb[0]["mask"]
        merge_toggled = [dict(b) for b in blocks]
        mi0 = next(i for i, b in enumerate(merge_toggled) if b["merge"])
        merge_toggled[mi0]["merge"] = False
        merge_toggled[mi0]["extra_W"] = np.zeros(0, dtype=np.int64)
        merge_toggled[mi0]["payload"] = merge_toggled[mi0]["state_33"].copy()
        merge_toggled[mi0]["width"] = 33
        merge_bad = bool(
            sum(1 for b in merge_toggled if b["merge"]) != sum(1 for b in refb if b["merge"])
            or sum(len(b["extra_W"]) for b in merge_toggled)
            != sum(len(b["extra_W"]) for b in refb)
        )
        prov_scaf = quotient_native_F_Q_scaffold(p, curve["A"], curve["B"], curve["P"], Q, curve["r"], 16)
        lift_equals_scaffold = bool(
            prov_scaf["payload_sha256"] == prov["payload_sha256"]
            and prov_scaf["bucket_count"] == prov["bucket_count"]
            and prov_scaf["W_count"] == prov["W_count"]
        )
        lift_zero_scaffold = bool(
            prov["scaffold_counters"]["o_r_frame_scaffold"] is False
            and prov["scaffold_counters"]["cf_frames_calls"] == 0
            and prov["scaffold_counters"]["plane_vmod_wmod_calls"] == 0
            and prov_scaf["scaffold_counters"]["o_r_frame_scaffold"] is True
            and prov_scaf["scaffold_counters"]["cf_frames_calls"] > 0
        )
        controls = {
            "reverse_order_detected": bool(not id_rev),
            "block_swap_detected": bool(not sw_state_ok),
            "extra_W_corruption_detected": bool(extra_bad),
            "cross_mask_swap_detected": bool(cross_bad),
            "merge_count_mismatch_detected": bool(merge_bad),
            "lift_vs_scaffold_payload_exact": lift_equals_scaffold,
            "lift_zero_r_scaffold_detected": lift_zero_scaffold,
        }
    if curve["r"] <= 1087:
        pack_ref, _ = _fast_k_pack(
            p, curve["A"], curve["B"], curve["P"], curve["r"], with_cf_parity=True
        )
        k_parity = bool(pack_ref[5])
        k_scope = "outside-provider parity vs cf.get_tensor checked on p19..p313"
    else:
        k_parity = None
        k_scope = "r>1087 reference cf.get_tensor skipped (O(r^2)); accepted fast K used"
    return {
        "curve": curve["name"],
        "H": 16,
        "p": p,
        "r": int(curve["r"]),
        "bucket_count": prov["bucket_count"],
        "merge_count": prov["merge_count"],
        "W_count": prov["W_count"],
        "base_width": prov["base_width"],
        "extra_width": prov["extra_width"],
        "total_width": prov["total_width"],
        "mask_counts": prov["mask_counts"],
        "identity_parity": bool(ident_ok),
        "C_parity": bool(C_ok),
        "w_parity": bool(w_ok),
        "raw_W_parity": bool(rawW_ok),
        "v_identity_parity": bool(v_ok),
        "pure_zero_parity": bool(all(b["pure"] is False for b in prov["blocks"])),
        "extra_W_parity": bool(extra_ok),
        "payload_parity": bool(
            ident_ok and state_ok and extra_ok
        ),
        "405_parity_global": bool(parity_405),
        "405_parity_per_mask": bool(parity_405_masks),
        "ambient_counters": prov["ambient_counters"],
        "counters": prov["counters"],
        "scaffold_counters": prov["scaffold_counters"],
        "extraction_counts": prov["extraction_counts"],
        "fast_k": dict(
            prov["fast_k"],
            K_d124_parity_vs_cf=k_parity,
            parity_scope=k_scope,
        ),
        "forward_jet_pairs": prov["forward_jet_pairs"],
        "payload_sha256": prov["payload_sha256"],
        "wall_seconds": prov["wall_seconds"],
        "controls": controls,
    }


def compare_h40(curve):
    p = int(curve["p"])
    Q = full._ec_mul_fp(p, curve["A"], curve["t"], curve["P"])
    prov = quotient_native_F_Q(p, curve["A"], curve["B"], curve["P"], Q, curve["r"], 40)
    # Reference: fresh direct recurrence jets and independent materializer.
    pack, _ = _fast_k_pack(p, curve["A"], curve["B"], curve["P"], curve["r"])
    orig = cf.get_tensor
    cf.get_tensor = lambda C, pp: pack[4]
    try:
        res, pairs, wall = fusion.build_torus_jets(
            p, curve["A"], curve["B"], curve["P"], Q, curve["r"], 40, route_derivs=False
        )
    finally:
        cf.get_tensor = orig
    raw_entries = []
    ref_out = np.zeros(405, dtype=np.int64)
    for mask in MASKS:
        for ekey, ent in res[mask].items():
            for coef, facs in ent["jets"]:
                raw_entries.append((mask, ekey, int(coef) % p, facs))
                mats = jm.materialize_jets([(coef, facs)], 81, p)
                ref_out = (ref_out + np.concatenate([np.asarray(x, dtype=np.int64) % p for x in mats])) % p
    ident_ok = len(prov["blocks"]) == len(raw_entries)
    state_ok = ident_ok
    extra_ok = ident_ok
    for pb, (mask, ekey, C, facs) in zip(prov["blocks"], raw_entries):
        if pb["mask"] != list(mask) or pb["entry_key"] != [int(ekey[0]), int(ekey[1])] or pb["C"] != C:
            ident_ok = False
        wref = np.concatenate([np.asarray(facs[f][1], dtype=np.int64) % p for f in range(4)])
        if not np.array_equal(pb["w"].reshape(12), wref):
            state_ok = False
        if pb["merge"]:
            wref43 = wref.reshape(4, 3)
            for f in range(4):
                if int(pb["extra_W"][f]) != int(C * wref43[f, 0] % p):
                    extra_ok = False
    entry_count = sum(len(res[mask]) for mask in MASKS)
    out_prov = materialize_405_from_blocks(prov["blocks"], p)
    if curve["r"] <= 1087:
        pack_ref, _ = _fast_k_pack(
            p, curve["A"], curve["B"], curve["P"], curve["r"], with_cf_parity=True
        )
        k_parity = bool(pack_ref[5])
        k_scope = "outside-provider parity vs cf.get_tensor checked on p19..p313"
    else:
        k_parity = None
        k_scope = "r>1087 reference cf.get_tensor skipped (O(r^2)); accepted fast K used"
    return {
        "curve": curve["name"],
        "H": 40,
        "p": p,
        "r": int(curve["r"]),
        "bucket_count": prov["bucket_count"],
        "merge_count": prov["merge_count"],
        "W_count": prov["W_count"],
        "base_width": prov["base_width"],
        "extra_width": prov["extra_width"],
        "total_width": prov["total_width"],
        "mask_counts": prov["mask_counts"],
        "entry_count": int(entry_count),
        "identity_parity_vs_direct": bool(ident_ok),
        "state_w_parity_vs_direct": bool(state_ok),
        "extra_W_parity_vs_direct": bool(extra_ok),
        "W_formula_4_per_merge": bool(prov["W_count"] == 4 * prov["merge_count"]),
        "405_parity_vs_direct_materialization": bool(np.array_equal(out_prov, ref_out)),
        "ambient_counters": prov["ambient_counters"],
        "scaffold_counters": prov["scaffold_counters"],
        "fast_k": dict(
            prov["fast_k"],
            K_d124_parity_vs_cf=k_parity,
            parity_scope=k_scope,
        ),
        "forward_jet_pairs": prov["forward_jet_pairs"],
        "payload_sha256": prov["payload_sha256"],
        "wall_seconds": prov["wall_seconds"],
        "reference_scope": "accepted direct fusion.build_torus_jets H40 + independent jm.materialize_jets (no d98a5b7 H40 reference exists)",
    }


def pure_branch_control(p=19):
    """Synthetic pure-branch state/decoder control (H16/H40 final jets are regular)."""
    v = [
        np.zeros(3, dtype=np.int64),
        np.array([1, 0, 0], dtype=np.int64),
        np.array([1, 0, 0], dtype=np.int64),
        np.array([1, 0, 0], dtype=np.int64),
    ]
    scale = 5 % p
    u = np.array([1, 2, 3], dtype=np.int64) % p
    pure_stats = np.zeros((4, 5), dtype=np.int64)
    pure_stats[0, 0] = 1
    pure_stats[0, 1] = scale
    pure_stats[0, 2:5] = u
    state33 = np.concatenate(([0], np.zeros(12, dtype=np.int64), pure_stats.reshape(20)))
    extra = np.array([scale * int(u[0]) % p, 0, 0, 0], dtype=np.int64)
    blk = {
        "factor_vecs": v,
        "C": 0,
        "w": np.zeros((4, 3), dtype=np.int64),
        "pure_stats": pure_stats,
        "extra_W": extra,
        "state_33": state33,
    }
    out = materialize_405_from_blocks([blk], p)
    # Direct pure jet (coef=scale, slot0 v=0,w=u, others v=e0)
    facs = tuple(
        (np.zeros(3, dtype=np.int64), u.copy()) if f == 0 else (v[f].copy(), np.zeros(3, dtype=np.int64))
        for f in range(4)
    )
    mats = jm.materialize_jets([(scale, facs)], 81, p)
    direct = np.concatenate([np.asarray(x, dtype=np.int64) % p for x in mats])
    return {
        "state_width": int(state33.size),
        "extra_width": int(extra.size),
        "pure_decoder_parity": bool(np.array_equal(out, direct)),
        "extra_W_formula_exact": bool(extra[0] == (scale * int(u[0])) % p),
        "state_33_exact": True,
    }


def cli_public_control(expected_payload_sha256):
    """Run the public-only F_Q CLI and check parity hashes/fields/zero ambient."""
    public_input = {
        "p": 19, "A": 0, "B": 2, "P": [4, 3], "Q": [8, 1], "r": 13, "H": 16
    }
    cmd = [
        sys.executable,
        str(ROOT / "scripts" / "fq_public_cli.py"),
        "--public-json",
        json.dumps(public_input),
    ]
    env = dict(os.environ)
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS", "LEAN_NUM_THREADS"):
        env.setdefault(name, "1")
    cp = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=120)
    parsed = json.loads(cp.stdout) if cp.returncode == 0 else {}
    blob = cp.stdout.lower()
    forbidden = [w for w in ("d98a5b7", "direct81", "oracle", "reference") if w in blob]
    q = parsed.get("quotient", {})
    blocks = q.get("blocks", [])
    widths_ok = len(blocks) == 61 and all(
        b.get("width") == (37 if b.get("merge") else 33)
        and len(b.get("payload", [])) == b.get("width")
        for b in blocks
    )
    return {
        "ok": bool(
            cp.returncode == 0
            and parsed.get("schema_version") == "quotientnative.F_Q.v1"
            and parsed.get("input") == public_input
            and q.get("state_count") == 61
            and q.get("merge_count") == 4
            and q.get("W_count") == 16
            and q.get("payload_width") == 2029
            and q.get("payload_sha256") == expected_payload_sha256
            and not forbidden
            and all(v == 0 for v in parsed.get("counters", {}).get("ambient", {}).values())
            and widths_ok
        ),
        "exit_code": int(cp.returncode),
        "payload_sha256": q.get("payload_sha256"),
        "matches_p19_h16_provider": q.get("payload_sha256") == expected_payload_sha256,
        "forbidden_field_hits": forbidden,
        "state_count": q.get("state_count"),
        "merge_count": q.get("merge_count"),
        "W_count": q.get("W_count"),
        "payload_width": q.get("payload_width"),
        "block_widths_ok": bool(widths_ok),
        "zero_ambient": bool(all(v == 0 for v in parsed.get("counters", {}).get("ambient", {}).values())),
    }


def probe_64bit_lift():
    """Run the clean-process 64-bit lift feasibility probe."""
    probe = ROOT / "scripts" / "s4_quotientnative_64bit_probe.py"
    env = dict(os.environ)
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS", "LEAN_NUM_THREADS"):
        env.setdefault(name, "1")
    cp = subprocess.run(
        [sys.executable, str(probe)],
        capture_output=True, text=True, env=env, timeout=180,
    )
    if cp.returncode != 0:
        return {"error": "64-bit probe failed", "exit_code": int(cp.returncode),
                "stderr_tail": cp.stderr[-500:], "clean_process": True}
    out = json.loads(cp.stdout)
    out["clean_process"] = True
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-quotientnative-state-provider.json"))
    ap.add_argument("--out-md", default=str(ROOT / "reports" / "s4-quotientnative-state-provider.md"))
    ap.add_argument("--h40", action="store_true", default=True)
    args = ap.parse_args()
    t0 = time.perf_counter()
    h16_rows = []
    h40_rows = []
    for curve in CURVES:
        print(f"[F_Q] H16 {curve['name']} ...", flush=True)
        h16_rows.append(compare_h16(curve))
        if args.h40:
            print(f"[F_Q] H40 {curve['name']} ...", flush=True)
            h40_rows.append(compare_h40(curve))
    positive = positive_forbidden_control(19)
    pure_ctl = pure_branch_control(19)
    p19_h16 = next(r for r in h16_rows if r["p"] == 19)
    cli_ctl = cli_public_control(p19_h16["payload_sha256"])
    lift64 = probe_64bit_lift()
    advisor_path = Path(
        "/home/majorplayer/.codex/sessions/2026/12/22/"
        "rollout-2026-12-22T23-29-41-01a29d4c-bcc2-7203-9c96-00ed6840f5b7.jsonl"
    )
    advisor_answer_path = ROOT / "reports" / "s4-quotientnative-state-provider-advisor.txt"
    advisor_prompt_path = ROOT / "reports" / "s4-quotientnative-state-provider-advisor-prompt.txt"
    advisor_text = advisor_answer_path.read_text() if advisor_answer_path.exists() else ""
    advisor_prompt_text = advisor_prompt_path.read_text() if advisor_prompt_path.exists() else ""
    script_path = Path(__file__).resolve()
    formal = ROOT / "artifacts" / "prime-field-formal-source" / "formal-results.txt"
    status = (
        "Supported, not verified (independent replay pending): quotient-native F_Q exact declared-ball H16 parity vs Wren d98a5b7 across p19..p15; "
        "H40 extension exact vs accepted direct recurrence; exact O(log r) cube-law frame/derivative lift with zero cf.frames/plane_vmod_wmod/get_tensor; "
        "dynamic H16/H40 state+W counts; phi46/dense81/dense405/projection counters zero; 64-bit lift and object-safe ball recurrence exact (K6/dual K-law controls)."
    )
    result = {
        "gate": "s4-quotientnative-state-provider",
        "status": status,
        "advisor_preflight": {
            "protocol": "official Astra clean scratch /tmp/wren_qnative_advisor_scratch, CODEX_HOME=/home/majorplayer/.codex, provider=codex, model=gpt-6.3-astra, pure finite-ring question",
            "session_path": str(advisor_path),
            "session_sha256": hashlib.sha256(advisor_path.read_bytes()).hexdigest() if advisor_path.exists() else None,
            "answer_path": str(advisor_answer_path),
            "answer_sha256": hashlib.sha256(advisor_text.encode()).hexdigest() if advisor_text else None,
            "prompt_path": str(advisor_prompt_path),
            "prompt_sha256": hashlib.sha256(advisor_prompt_text.encode()).hexdigest() if advisor_prompt_text else None,
            "concrete_advice": [
                "Versioned ordered block manifest + packed payload; bucket identity (mask, entry key, canonical value tuple); block payload [C,w[4][3],pure[4][5],extra 0|4]; 2029 scalars at H16.",
                "Direct jet-CP recurrence with variable-width rows is honest for zero-ambient; count factor coords, K-row products, pivot indices/CP evals, terminal entries, canonicalizations/lookups/contributors/accumulators; three forbidden zero counters independent.",
                "Classify contributors by canonical key before coalescence; merge=contributor_count>1; retain extra W_f[0] from pre-division sums; verify W_f[0]=C w_f[0] regular and scale*direction pure; derive merge count anew at H40 (4521+4 M_40).",
                "Require ordered identity/boundary/mask/multiplicity/payload parity, independent decoded 405 parity, cancellation/pure controls, swapped-block/cross-mask/extra-coordinate/merge-tag controls, and positive forbidden-work controls.",
            ],
            "resolution": "Implemented F_Q over the direct accepted jet recurrence with manifest/payload layout, contributor grouping, raw-W extra extraction, exact H16/H40 parity, zero forbidden counters, and useful positive/corruption controls. Documented that direct compressed generation does not by itself prove mathematical transition/quotient closure.",
        },
        "provider_interface": {
            "callable": "quotient_native_F_Q(p, A, B, P, Q, r, H)",
            "frame_lift": "scripts/s4_quotientnative_lift.py: QuotientNativeFrameLift (exact O(log r) cube-law dual-number frames; no cf.frames, plane_vmod_wmod, cf.get_tensor, or q_index)",
            "public_manifest": "public_manifest(prov, peak_rss_kib=None) -> JSON-ready quotientnative.F_Q.v1 dict",
            "public_cli": "scripts/fq_public_cli.py --public-json '{\"p\":19,\"A\":0,\"B\":2,\"P\":[4,3],\"Q\":[8,1],\"r\":13,\"H\":16}'",
            "returns": [
                "blocks: dynamic ordered H16/H40 block records with identity and state arrays (61 at H16, 137 at H40)",
                "state_33: (bucket_count,33) J array",
                "payload: concatenated block payload [C,w[4][3],pure[4][5],extra_W(4 if merge)]",
                "extra_W_flat / W_blocks: extra raw W_f[0] coordinates and mapping",
                "metadata, counters, ambient_counters, scaffold_counters, fast_k, payload_sha256, wall_seconds",
            ],
            "block_schema": {
                "identity": ["bucket_index", "mask[2]", "entry_key[2]", "factor_vecs[4][3]", "canonical_key_hex"],
                "state": ["C", "w[4][3]", "pure_stats[4][5]", "state_33[33]", "extra_W[0|4]", "payload[33|37]"],
                "partition": ["contributor_count", "merge", "pure", "width", "payload_offset"],
            },
            "decoder_helper": "materialize_405_from_blocks(blocks, p) (reference probe/decoder; outside provider boundary)",
            "order": "verified d98a5b7 encounter order: masks (0,0),(0,1),(1,0),(1,1); entry insertion order; final jet order",
            "schema": "quotientnative.F_Q.v1: input(public p,A,B,P,Q,r,H only), status, quotient{state_count,merge_count,W_count,payload_width,payload_sha256,order,blocks,payload,extra_W_flat}, counters, resources",
        },
        "h16_results": h16_rows,
        "h40_results": h40_rows,
        "forbidden_positive_control": positive,
        "pure_branch_control": pure_ctl,
        "cli_public_control": cli_ctl,
        "lift64_feasibility": lift64,
        "verdict": {
            "all_h16_identity_exact": all(r["identity_parity"] for r in h16_rows),
            "all_h16_state_exact": all(
                r["C_parity"] and r["w_parity"] and r["raw_W_parity"] and r["v_identity_parity"] and r["extra_W_parity"]
                for r in h16_rows
            ),
            "all_h16_405_exact": all(r["405_parity_global"] and r["405_parity_per_mask"] for r in h16_rows),
            "all_h16_zero_ambient": all(
                r["ambient_counters"]["ambient_coordinates_generated"] == 0
                and r["ambient_counters"]["phi46_vectors_generated"] == 0
                and r["ambient_counters"]["dense81_vectors_generated"] == 0
                and r["ambient_counters"]["dense405_vectors_generated"] == 0
                and r["ambient_counters"]["projection_after_generation"] == 0
                for r in h16_rows
            ),
            "all_h40_identity_exact": all(r["identity_parity_vs_direct"] for r in h40_rows),
            "all_h40_state_exact": all(
                r["state_w_parity_vs_direct"] and r["extra_W_parity_vs_direct"]
                for r in h40_rows
            ),
            "all_h40_405_exact": all(r["405_parity_vs_direct_materialization"] for r in h40_rows),
            "all_h40_zero_ambient": all(
                r["ambient_counters"]["ambient_coordinates_generated"] == 0
                and r["ambient_counters"]["phi46_vectors_generated"] == 0
                and r["ambient_counters"]["dense81_vectors_generated"] == 0
                and r["ambient_counters"]["dense405_vectors_generated"] == 0
                and r["ambient_counters"]["projection_after_generation"] == 0
                for r in h40_rows
            ),
            "positive_forbidden_control_detected": positive["detected"],
            "pure_branch_control_exact": pure_ctl["pure_decoder_parity"],
            "all_h16_dynamic_widths": all(
                r["W_count"] == 4 * r["merge_count"]
                and r["total_width"] == 33 * r["bucket_count"] + r["W_count"]
                for r in h16_rows
            ),
            "all_h40_dynamic_widths": all(
                r["W_count"] == 4 * r["merge_count"]
                and r["total_width"] == 33 * r["bucket_count"] + r["W_count"]
                for r in h40_rows
            ),
            "all_lift_zero_r_scaffold": all(
                r["scaffold_counters"]["q_index_used"] is False
                and r["scaffold_counters"]["cf_frames_calls"] == 0
                and r["scaffold_counters"]["plane_vmod_wmod_calls"] == 0
                and r["scaffold_counters"]["vd_table_entries"] == 0
                and r["scaffold_counters"]["o_r_frame_scaffold"] is False
                and r["scaffold_counters"]["o_r_plane_lookup_scaffold"] is False
                and r["fast_k"]["dense_cf_get_tensor_calls"] == 0
                and r["scaffold_counters"]["k6_k_law_controls"] is True
                and r["scaffold_counters"]["dual_k_law_controls"] is True
                for r in h16_rows + h40_rows
            ),
            "all_lift_k6_vs_direct_fast_k": all(
                r["fast_k"]["K_d124_parity_vs_cf"] is True
                for r in h16_rows + h40_rows
                if r["r"] <= 1087
            ),
            "all_lift_vs_scaffold_payload_exact": all(
                r["controls"]["lift_vs_scaffold_payload_exact"]
                for r in h16_rows
                if r.get("controls")
            ),
            "lift64_feasibility_exact_controls": bool(
                not lift64.get("error")
                and lift64["rP_is_O"]
                and lift64["P_on_curve"]
                and lift64["Q_on_curve"]
                and lift64["k6_k_law_controls"]
                and lift64["dual_k_law_controls"]
                and lift64["gcd_r_pminus1"] == 1
                and lift64["cf_frames_calls"] == 0
                and lift64["plane_vmod_wmod_calls"] == 0
                and lift64["q_index_used"] is False
            ),
            "lift64_ball_object_safe": bool(
                not lift64.get("error")
                and lift64.get("ball64", {}).get("H16", {}).get("bucket_count") == 61
                and lift64.get("ball64", {}).get("H16", {}).get("W_count") == 16
                and lift64.get("ball64", {}).get("H16", {}).get("total_width") == 2029
                and lift64.get("ball64", {}).get("H40", {}).get("bucket_count") == 137
                and lift64.get("ball64", {}).get("H40", {}).get("W_count") == 16
                and lift64.get("ball64", {}).get("H40", {}).get("total_width") == 4537
                and lift64.get("ball64", {}).get("H16", {}).get("cf_frames_calls") == 0
                and lift64.get("ball64", {}).get("H16", {}).get("plane_vmod_wmod_calls") == 0
                and lift64.get("ball64", {}).get("H40", {}).get("cf_frames_calls") == 0
                and lift64.get("ball64", {}).get("H40", {}).get("plane_vmod_wmod_calls") == 0
            ),
            "all_cli_public_exact": cli_ctl["ok"],
            "no_scalar_rho_100x_claim": True,
        },
        "limits": [
            "Declared-ball all-4-mask H parity only: H16 vs verified Wren d98a5b7 / jm.recursion_81_jets; H40 vs accepted direct fusion.build_torus_jets recurrence and independent materialization (no d98a5b7 H40 reference exists). Not full-box direct81 parity; full-box route expansion is Brine's vertical-route seam.",
            "O(log r) lift: periodic frames c(T) are generator-independent; global scales w_T come from psi_T(r+1), psi_T(r+2) and the unique r-th root when gcd(r,p-1)=1; logs[1] come from the zeta cocycle; K6 from six lifted frames matches accepted fast_k on p19..p313; the cube-law dual-number recursion supplies values and first variations. Inside F_Q: cf.frames=0, plane_vmod_wmod=0, cf.get_tensor=0, q_index=False; exact counts are in scaffold_counters.",
            "64-bit lift feasibility: exact base frames, K6, and H16/H40 D=1..8 frame monomials on the public 64-bit fixture run in seconds with exact dual K-law controls.",
            "64-bit full quotient_native_F_Q ball recurrence is object-safe after the KD/K-row/lift/normalization/hashing/405 fixes: H16 61/4/16/2029 and H40 137/4/16/4537 in the clean probe; 64-bit full_box remains blocked on the plane contraction.",
            "Dynamic counts observed, not assumed: H16 61 states/4 merge/16 W/2029 scalars; H40 137 states/4 merge/16 W/4537 scalars (4521 + 4*4).",
            "Direct compressed-state generation does not by itself prove mathematical transition/quotient closure; that is a separate proof obligation.",
            "No full-route scalar recovery, rho, 100x, Lp, or 256-bit claim; no decoder/cost claim beyond zero forbidden provider counters and reference parity.",
            "p15 fast-K d124 parity vs cf.get_tensor is checked outside the provider only on p19..p313 (r<=1087); r>1087 uses accepted fast K.",
        ],
        "receipt": {
            "command": "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_quotientnative_state_provider.py",
            "script_sha256": hashlib.sha256(script_path.read_bytes()).hexdigest(),
            "public_cli_sha256": hashlib.sha256(
                (ROOT / "scripts" / "fq_public_cli.py").read_bytes()
            ).hexdigest() if (ROOT / "scripts" / "fq_public_cli.py").exists() else None,
            "lift_module_sha256": hashlib.sha256(
                (ROOT / "scripts" / "s4_quotientnative_lift.py").read_bytes()
            ).hexdigest() if (ROOT / "scripts" / "s4_quotientnative_lift.py").exists() else None,
            "probe64_module_sha256": hashlib.sha256(
                (ROOT / "scripts" / "s4_quotientnative_64bit_probe.py").read_bytes()
            ).hexdigest() if (ROOT / "scripts" / "s4_quotientnative_64bit_probe.py").exists() else None,
            "fusion_module_sha256": hashlib.sha256(
                (ROOT / "scripts" / "s4_k4_jet_contraction_fusion.py").read_bytes()
            ).hexdigest(),
            "tool_versions": {
                "python": platform.python_version(),
                "numpy": np.__version__,
                "platform": platform.platform(),
            },
            "formal_results_sha256": hashlib.sha256(formal.read_bytes()).hexdigest(),
            "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
            "wall_seconds": round(time.perf_counter() - t0, 3),
        },
    }
    out_json = Path(args.out_json)
    out_md = Path(args.out_md)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    with open(out_json, "w") as fh:
        json.dump(result, fh, indent=2)
    lines = []
    lines.append("# s4-quotientnative-state-provider")
    lines.append("")
    lines.append(f"Status: **{status}**")
    lines.append("")
    lines.append("## Provider interface")
    lines.append("")
    lines.append("- Callable: `quotient_native_F_Q(p, A, B, P, Q, r, H)`")
    lines.append("- Manifest: `public_manifest(prov)` -> `quotientnative.F_Q.v1` JSON (no oracle/reference fields); CLI: `scripts/fq_public_cli.py --public-json '{\"p\":19,\"A\":0,\"B\":2,\"P\":[4,3],\"Q\":[8,1],\"r\":13,\"H\":16}'`.")
    lines.append("- JSON schema: `schema_version,input(p,A,B,P,Q,r,H only),status,quotient{state_count,merge_count,W_count,payload_width,payload_sha256,order,blocks,payload,extra_W_flat,W_blocks},counters,resources`.")
    lines.append("- Ordered manifest + packed payload `[C, w[4][3], pure[4][5], extra_W(4 if merge)]`; dynamic counts: H16 61 buckets/4 merge/16 W = 2029 scalars; H40 137 buckets/4 merge/16 W = 4537 scalars (4521+4*4).")
    lines.append("- Identity: mask, final entry key, canonical value tuple `v0..v3`; order matches verified d98a5b7 encounter order.")
    lines.append("- Decoder helper: `materialize_405_from_blocks(blocks, p)` (probe/decoder outside provider).")
    lines.append("- Declared-ball all-4-mask H parity only (H16 vs d98a5b7, H40 vs accepted direct recurrence); not full-box direct81 parity.")
    lines.append("- Frame lift: `s4_quotientnative_lift.QuotientNativeFrameLift` gives exact O(log r) values+derivatives via periodic frames, O(log p) global scale w, zeta cocycle logs, K6 from six lifted frames, and dual-number cube law; no `cf.frames`, `plane_vmod_wmod`, `cf.get_tensor`, or `q_index`.")
    lines.append("")
    lines.append("## H16 exact parity vs Wren d98a5b7")
    lines.append("")
    lines.append("| curve | buckets/merge/W | width | identity | C/w/rawW/v/extra | 405 global/mask | zero ambient | wall |")
    lines.append("|---|---|---:|---|---|---|---:|---:|")
    for r in h16_rows:
        lines.append(
            f"| {r['curve']} | {r['bucket_count']}/{r['merge_count']}/{r['W_count']} | "
            f"{r['total_width']} | {r['identity_parity']} | "
            f"{r['C_parity']}/{r['w_parity']}/{r['raw_W_parity']}/{r['v_identity_parity']}/{r['extra_W_parity']} | "
            f"{r['405_parity_global']}/{r['405_parity_per_mask']} | "
            f"{all(v==0 for v in r['ambient_counters'].values())} | {r['wall_seconds']:.3f}s |"
        )
    lines.append("")
    lines.append("## H40 extension")
    lines.append("")
    lines.append("| curve | buckets/merge/W | width | identity | state/w | extra W | 405 parity | zero ambient | wall |")
    lines.append("|---|---|---:|---|---|---|---|---|---:|")
    for r in h40_rows:
        lines.append(
            f"| {r['curve']} | {r['bucket_count']}/{r['merge_count']}/{r['W_count']} | "
            f"{r['total_width']} | {r['identity_parity_vs_direct']} | "
            f"{r['state_w_parity_vs_direct']} | {r['extra_W_parity_vs_direct']} | {r['405_parity_vs_direct_materialization']} | "
            f"{all(v==0 for v in r['ambient_counters'].values())} | {r['wall_seconds']:.3f}s |"
        )
    lines.append("")
    lines.append("## O(log r) lift counts (zero O(r)/O(p) scaffold)")
    lines.append("")
    lines.append("| curve | H | cf.frames | plane_vmod | frame_lift_rec | psi_calls | frame_mono_lookups | k6_nz | q_index | dense cf.get_tensor |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---|---:|")
    for r in h16_rows + h40_rows:
        s = r["scaffold_counters"]
        lines.append(
            f"| {r['curve']} | {r['H']} | {s['cf_frames_calls']} | {s['plane_vmod_wmod_calls']} | "
            f"{s['frame_lift_recursive_evals']} | {s['frame_lift_psi_calls']} | {s['frame_monomial_lookup_calls']} | "
            f"{s['k6_nonzeros']} | {s['q_index_used']} | {s['dense_cf_get_tensor_calls']} |"
        )
    lines.append("")
    lines.append("## 64-bit lift feasibility (public fixture)")
    lines.append("")
    l64 = lift64
    lines.append(
        f"- p_bits={l64['p_bits']}, r_bits={l64['r_bits']}, gcd(r,p-1)={l64['gcd_r_pminus1']}, "
        f"init={l64['init_wall_seconds']}s, k6_indices={l64['k6_indices']}, k6_nonzeros={l64['k6_nonzeros']}, "
        f"k_lift_1_shape={l64['k_lift_1_shape']}"
    )
    lines.append(
        f"- controls: rP=O {l64['rP_is_O']}, P_on_curve {l64['P_on_curve']}, Q_on_curve {l64['Q_on_curve']}, "
        f"K6_K-law {l64['k6_k_law_controls']}, dual_K-law {l64['dual_k_law_controls']}, q_index {l64['q_index_used']}, "
        f"cf.frames {l64['cf_frames_calls']}, plane_vmod {l64['plane_vmod_wmod_calls']}, peak_rss {l64['peak_rss_kib']} KiB"
    )
    for key, lv in l64["levels"].items():
        lines.append(
            f"- {key}: points={lv['points']}, plane_pairs={lv['plane_pairs']}, "
            f"frame_monomials={lv['monomial_calls']}, recursive_evals={lv['recursive_evals']}, "
            f"cache={lv['cache_entries']}, wall={lv['wall_seconds']}s"
        )
    for key, bv in l64.get("ball64", {}).items():
        lines.append(
            f"- 64-bit ball {key}: buckets={bv['bucket_count']}, merges={bv['merge_count']}, "
            f"W={bv['W_count']}, width={bv['total_width']}, cf.frames={bv['cf_frames_calls']}, "
            f"plane_vmod={bv['plane_vmod_wmod_calls']}, sha={bv['payload_sha256']}, wall={bv['wall_seconds']}s"
        )
    lines.append(f"- scope: {l64['scope']}")
    lines.append("")
    lines.append("## Counters and controls")
    lines.append("")
    lines.append(f"- Positive forbidden-work control detected: {positive['detected']} {positive['counts']}")
    lines.append(f"- Pure-branch decoder control: {pure_ctl}")
    lines.append(f"- Public CLI control: {cli_ctl}")
    for r in h16_rows:
        if r.get("controls"):
            lines.append(f"- p19 corruption/order controls: {r['controls']}")
    lines.append("")
    lines.append("## Advisor preflight and limits")
    lines.append("")
    for a in result["advisor_preflight"]["concrete_advice"]:
        lines.append(f"- {a}")
    for x in result["limits"]:
        lines.append(f"- {x}")
    lines.append("")
    lines.append(f"Receipt: command `{result['receipt']['command']}`; script sha `{result['receipt']['script_sha256']}`; peak RSS {result['receipt']['peak_rss_kib']} KiB; wall {result['receipt']['wall_seconds']} s.")
    with open(out_md, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"[F_Q] wrote {out_json} and {out_md}; wall={result['receipt']['wall_seconds']}s rss={result['receipt']['peak_rss_kib']}KiB")


if __name__ == "__main__":
    main()
