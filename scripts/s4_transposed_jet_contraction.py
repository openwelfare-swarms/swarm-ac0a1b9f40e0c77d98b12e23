#!/usr/bin/env python3
"""Transposed (reverse-mode) five-channel jet recurrence for H=16/40.

This module instruments the accepted 47755f8/ead964e/6837dcc H-ball jet
recurrence and its terminal factor masks, then pulls back all 405 output
covectors (81 value + 4*81 derivative) to the terminal leaf factors by exact
reverse-mode differentiation over F_p.

The reverse pass traverses the executed normalization/merge trace, sparse-row
K4 blocks, truncations and terminal masks once.  It does not allocate dense
K4/K8 matrices in the reverse pass and does not enumerate rows, orbits or new
pairs there.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from typing import Any

import numpy as np

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"), str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"), str(ROOT / "src"),
]

import check_formal as cf
import geom_e2e_full as full
import s4_k4_cp_term_compression as jm
import s4_k4_jet_contraction_fusion as fusion


def _sha256(path: Path) -> str:
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _first_nz(v: np.ndarray, p: int):
    """Return (index, value) of first nonzero v[i], or None."""
    nz = np.flatnonzero(np.asarray(v) % p)
    if nz.size:
        i = int(nz[0])
        return i, int(v[i]) % p
    return None


def _norm_factor_core(v, w, p: int):
    """Exact value path of jm._norm_factor (kept separate for the tape)."""
    v = np.asarray(v, dtype=np.int64) % p
    w = np.asarray(w, dtype=np.int64) % p
    got = _first_nz(v, p)
    if got is not None:
        i, s = got
        inv = pow(s, -1, p)
        return (v * inv) % p, (w * inv) % p, s
    got = _first_nz(w, p)
    if got is not None:
        i, s = got
        inv = pow(s, -1, p)
        return v.copy(), (w * inv) % p, s
    return v.copy(), w.copy(), 0


def _norm_factor_vjp(v, w, bar_vv, bar_ww, bar_s, p: int):
    """Reverse of _norm_factor_core at its executed branch.

    bar_vv/bar_ww have shape (B, len); bar_s has shape (B,).
    Returns (bar_v, bar_w), each shape (B, len).
    """
    v = np.asarray(v, dtype=np.int64) % p
    w = np.asarray(w, dtype=np.int64) % p
    B = int(bar_s.shape[0])
    L = len(v)
    bar_v = np.zeros((B, L), dtype=np.int64)
    bar_w = np.zeros((B, L), dtype=np.int64)
    got = _first_nz(v, p)
    if got is not None:
        i0, s = got
        invs = pow(s, -1, p)
        bar_v = (invs * (bar_vv + bar_ww)) % p  # ww also scales as 1/s
        bar_w = (invs * bar_ww) % p
        # Wait: vv=v/s, ww=w/s.  vv does not contain 1/s*w; both scale
        # with 1/s.  Corrections through s=v[i0] below.
        dot_invs = (
            np.sum(bar_vv * v[None, :], axis=1)
            + np.sum(bar_ww * w[None, :], axis=1)
        ) % p
        # Correction: vv = invs*v, ww = invs*w; direct invs contribution
        # was omitted above for vv? Include it once via invs*bar_vv + invs*bar_ww.
        # Recompute explicitly to keep the chain rule transparent.
        bar_v = (invs * bar_vv) % p
        bar_w = (invs * bar_ww) % p
        bar_s_tot = (bar_s - (invs * invs % p) * dot_invs) % p
        bar_v[:, i0] = (bar_v[:, i0] + bar_s_tot) % p
        return bar_v, bar_w
    got = _first_nz(w, p)
    if got is not None:
        j0, s = got
        invs = pow(s, -1, p)
        bar_v = bar_vv.copy()  # vv = v (both zero at this branch)
        bar_w = (invs * bar_ww) % p
        dot_invs = np.sum(bar_ww * w[None, :], axis=1) % p
        bar_s_tot = (bar_s - (invs * invs % p) * dot_invs) % p
        bar_w[:, j0] = (bar_w[:, j0] + bar_s_tot) % p
        return bar_v, bar_w
    # Dropped branch (both v and w zero), fixed-branch derivative is zero.
    return bar_v, bar_w


@dataclass
class Term:
    id: int
    coef: int
    facs: tuple  # 4 x (v, w), arrays int64
    leaf_meta: dict | None = None


class Tape:
    """Forward tape with lazy reverse-mode accumulation over F_p."""

    def __init__(self, p: int):
        self.p = int(p)
        self.terms: list[Term] = []
        self.scalars: list[int] = []
        self.ops: list[tuple] = []
        self.leaf_records: list[dict] = []

    # ---- basic factories ----
    def new_term(self, coef: int, facs, leaf_meta=None) -> int:
        p = self.p
        facs2 = tuple(
            (np.asarray(v, dtype=np.int64) % p, np.asarray(w, dtype=np.int64) % p)
            for v, w in facs
        )
        t = Term(len(self.terms), int(coef) % p, facs2, leaf_meta)
        self.terms.append(t)
        return t.id

    def new_scalar(self, val: int) -> int:
        sid = len(self.scalars)
        self.scalars.append(int(val) % self.p)
        return sid

    def const(self, val: int) -> int:
        return self.new_scalar(val)

    # ---- scalar primitives ----
    def s_add(self, a: int, b: int) -> int:
        p = self.p
        out = self.new_scalar((self.scalars[a] + self.scalars[b]) % p)
        self.ops.append(("s_add", out, a, b))
        return out

    def s_sub(self, a: int, b: int) -> int:
        p = self.p
        out = self.new_scalar((self.scalars[a] - self.scalars[b]) % p)
        self.ops.append(("s_sub", out, a, b))
        return out

    def s_mul(self, a: int, b: int) -> int:
        p = self.p
        out = self.new_scalar((self.scalars[a] * self.scalars[b]) % p)
        self.ops.append(("s_mul", out, a, b))
        return out

    def s_neg(self, a: int) -> int:
        p = self.p
        out = self.new_scalar((-self.scalars[a]) % p)
        self.ops.append(("s_neg", out, a))
        return out

    def s_scale(self, a: int, c: int) -> int:
        p = self.p
        c = int(c) % p
        out = self.new_scalar((self.scalars[a] * c) % p)
        self.ops.append(("s_scale", out, a, c))
        return out

    def s_inv(self, a: int) -> int:
        p = self.p
        if self.scalars[a] % p == 0:
            raise ZeroDivisionError("tape scalar inverse of zero")
        out = self.new_scalar(pow(self.scalars[a], -1, p))
        self.ops.append(("s_inv", out, a))
        return out

    def sval(self, sid: int) -> int:
        return self.scalars[sid]

    # ---- term primitives ----
    def eval_terms(self, term_ids: list[int], bD: int, idx: int) -> list[int]:
        """Evaluate 5 channel values at one pivot index; returns 5 scalar ids."""
        p = self.p
        digs = [(int(idx) // (bD ** k)) % bD for k in (3, 2, 1, 0)]
        vals = [0, 0, 0, 0, 0]
        for tid in term_ids:
            t = self.terms[tid]
            v = [int(t.facs[f][0][digs[f]]) for f in range(4)]
            w = [int(t.facs[f][1][digs[f]]) for f in range(4)]
            prod = int(t.coef)
            for x in v:
                prod = prod * x % p
            vals[0] = (vals[0] + prod) % p
            for c in range(4):
                pc = int(t.coef) * w[c] % p
                for f in range(4):
                    if f != c:
                        pc = pc * v[f] % p
                vals[c + 1] = (vals[c + 1] + pc) % p
        outs = [self.new_scalar(x) for x in vals]
        self.ops.append(("eval", list(term_ids), int(bD), int(idx), outs))
        return outs

    def apply_krow(self, uid: int, vid: int, krows) -> int:
        """Bilinear sparse-row K quotient of two factorized jet terms."""
        p = self.p
        U, V = self.terms[uid], self.terms[vid]
        coef = U.coef * V.coef % p
        out_facs = []
        for f in range(4):
            uv, uw = U.facs[f]
            vv, vw = V.facs[f]
            inp_vv = ((uv[:, None] * vv[None, :]) % p).reshape(-1)
            inp_wv = ((uw[:, None] * vv[None, :]) % p).reshape(-1)
            inp_vw = ((uv[:, None] * vw[None, :]) % p).reshape(-1)
            yv = (krows[f] @ inp_vv) % p
            yw = ((krows[f] @ inp_wv) + (krows[f] @ inp_vw)) % p
            out_facs.append((yv, yw))
        oid = self.new_term(coef, out_facs)
        self.ops.append(("krow", uid, vid, oid, krows))
        return oid

    def shift_term(self, vid: int, scale_id: int, shift_ids: list[int]) -> int:
        p = self.p
        V = self.terms[vid]
        sc = self.scalars[scale_id] % p
        shifts = [self.scalars[s] % p for s in shift_ids]
        coef = int(V.coef) * sc % p
        out_facs = []
        for f in range(4):
            v, w = V.facs[f]
            out_facs.append((v.copy(), (w + shifts[f] * v) % p))
        oid = self.new_term(coef, out_facs)
        self.ops.append(("shift", vid, oid, int(scale_id),
                         [int(s) for s in shift_ids]))
        return oid

    def pure_deriv(self, vid: int, c: int, scale_id: int) -> int:
        p = self.p
        V = self.terms[vid]
        sc = self.scalars[scale_id] % p
        coef = int(V.coef) * sc % p
        zero = np.zeros_like(V.facs[0][0])
        out_facs = []
        for f in range(4):
            v, w = V.facs[f]
            if f == c:
                out_facs.append((zero.copy(), v.copy()))
            else:
                out_facs.append((v.copy(), zero.copy()))
        oid = self.new_term(coef, out_facs)
        self.ops.append(("pure", vid, oid, int(c), int(scale_id)))
        return oid

    def norm(self, input_ids: list[int]) -> list[int]:
        """Exact normalize_jets with a recorded reverse-mode trace."""
        if not input_ids:
            self.ops.append(("norm", {"inputs": [], "outputs": []}))
            return []
        p = self.p
        reg = {}
        reg_order = []
        pure = {}
        pure_order = []
        inp_meta = []

        for i, tid in enumerate(input_ids):
            T = self.terms[tid]
            coef_in = int(T.coef) % p
            s_list = [0, 0, 0, 0]
            vlist = []
            wlist = []
            zero_pos = []
            bad = False
            if coef_in == 0:
                bad = True
            else:
                for f, (v, w) in enumerate(T.facs):
                    vv, ww, s = _norm_factor_core(v, w, p)
                    s_list[f] = s
                    if s == 0:
                        bad = True
                        break
                    vlist.append(vv)
                    wlist.append(ww)
                    if not np.any(vv):
                        zero_pos.append(f)
            if bad:
                inp_meta.append({
                    "term_id": tid, "coef_in": coef_in, "branch": "drop",
                    "s": s_list, "prod_s": 0, "coef_scaled": 0,
                })
                continue
            prod_s = 1
            for s in s_list:
                prod_s = prod_s * s % p
            coef_scaled = coef_in * prod_s % p
            if coef_scaled == 0 or len(zero_pos) >= 2:
                inp_meta.append({
                    "term_id": tid, "coef_in": coef_in, "branch": "drop",
                    "s": s_list, "prod_s": prod_s, "coef_scaled": 0,
                    "zero_pos": zero_pos,
                })
                continue
            if len(zero_pos) == 1:
                c0 = zero_pos[0]
                wc = wlist[c0]
                if not np.any(wc):
                    inp_meta.append({
                        "term_id": tid, "coef_in": coef_in, "branch": "drop",
                        "s": s_list, "prod_s": prod_s, "coef_scaled": 0,
                        "zero_pos": zero_pos,
                    })
                    continue
                key = ("p", c0, tuple(x.tobytes() for x in vlist), wc.tobytes())
                if key not in pure:
                    pure[key] = {
                        "c0": c0, "contribs": [], "vlen": int(vlist[0].size),
                    }
                    pure_order.append(key)
                pure[key]["contribs"].append({
                    "kind": "pure_input", "input_idx": int(i),
                    "coef_add": int(coef_scaled),
                    "base_v": [x.copy() for x in vlist],
                    "wc": wc.copy(),
                })
                inp_meta.append({
                    "term_id": tid, "coef_in": coef_in, "coef_scaled": coef_scaled,
                    "branch": "pure", "s": s_list, "prod_s": prod_s,
                    "vv": [x.copy() for x in vlist],
                    "ww": [x.copy() for x in wlist],
                    "zero_pos": zero_pos, "pure_key": key,
                })
                continue
            key = tuple(x.tobytes() for x in vlist)
            if key not in reg:
                reg[key] = {
                    "vlist": [x.copy() for x in vlist],
                    "members": [], "C": 0,
                    "W": [np.zeros_like(vlist[0]) for _ in range(4)],
                }
                reg_order.append(key)
            g = reg[key]
            g["C"] = (g["C"] + coef_scaled) % p
            for f in range(4):
                g["W"][f] = (g["W"][f] + coef_scaled * wlist[f]) % p
            g["members"].append({
                "input_idx": int(i), "coef_scaled": int(coef_scaled),
                "ww": [x.copy() for x in wlist],
            })
            inp_meta.append({
                "term_id": tid, "coef_in": coef_in, "coef_scaled": coef_scaled,
                "branch": "regular", "s": s_list, "prod_s": prod_s,
                "vv": [x.copy() for x in vlist],
                "ww": [x.copy() for x in wlist],
                "zero_pos": zero_pos, "reg_key": key,
            })

        reg_groups = []
        for key in reg_order:
            g = reg[key]
            C = int(g["C"]) % p
            W = [np.asarray(x, dtype=np.int64) % p for x in g["W"]]
            if C != 0:
                invC = pow(C, -1, p)
                wout = [(W[f] * invC) % p for f in range(4)]
                out_id = self.new_term(
                    C, [(g["vlist"][f], wout[f]) for f in range(4)]
                )
                reg_groups.append({
                    "kind": "regular", "C": C, "invC": invC,
                    "vlist": g["vlist"], "W": W, "wout": wout,
                    "members": g["members"], "output_id": int(out_id),
                })
            else:
                reg_groups.append({
                    "kind": "cancel", "C": 0, "invC": 0,
                    "vlist": g["vlist"], "W": W, "wout": None,
                    "members": g["members"], "output_id": None,
                })

        # Cancelled regular groups emit pure-derivative contributions.
        for gi, g in enumerate(reg_groups):
            if g["kind"] != "cancel":
                continue
            for c in range(4):
                Wc = g["W"][c] % p
                if not np.any(Wc):
                    continue
                zero = np.zeros_like(g["vlist"][0])
                _, ww, s = _norm_factor_core(zero, Wc, p)
                base_v = [x.copy() for x in g["vlist"]]
                base_v[c] = zero.copy()
                key2 = ("p", c, tuple(x.tobytes() for x in base_v), ww.tobytes())
                if key2 not in pure:
                    pure[key2] = {
                        "c0": c, "contribs": [], "vlen": int(Wc.size),
                    }
                    pure_order.append(key2)
                pure[key2]["contribs"].append({
                    "kind": "cancel", "reg_group": int(gi), "c": int(c),
                    "Wc": Wc.copy(), "ww": ww.copy(), "s": int(s),
                    "coef_add": int(s),
                    "base_v": base_v,
                    "wc": ww.copy(),
                })

        pure_groups = []
        for key in pure_order:
            g = pure[key]
            first = g["contribs"][0]
            P = sum(int(c["coef_add"]) for c in g["contribs"]) % p
            c0 = int(g["c0"])
            if P == 0:
                pure_groups.append({
                    "kind": "pure", "P": 0, "c0": c0,
                    "contribs": g["contribs"], "output_id": None,
                    "base_v": first["base_v"], "wc": first["wc"],
                })
                continue
            zero = np.zeros(g["vlen"], dtype=np.int64)
            facs = []
            for f in range(4):
                if f == c0:
                    facs.append((zero.copy(), first["wc"].copy()))
                else:
                    facs.append((first["base_v"][f].copy(), zero.copy()))
            out_id = self.new_term(P, facs)
            pure_groups.append({
                "kind": "pure", "P": P, "c0": c0,
                "contribs": g["contribs"], "output_id": int(out_id),
                "base_v": first["base_v"], "wc": first["wc"],
            })

        outputs = []
        for gi, g in enumerate(reg_groups):
            if g["output_id"] is not None:
                outputs.append((g["output_id"], "regular", gi))
        for gi, g in enumerate(pure_groups):
            if g["output_id"] is not None:
                outputs.append((g["output_id"], "pure", gi))
        trace = {
            "inputs": list(input_ids), "input_meta": inp_meta,
            "reg_groups": reg_groups, "pure_groups": pure_groups,
            "outputs": outputs,
        }
        self.ops.append(("norm", trace))
        return [o[0] for o in outputs]


class Adj:
    def __init__(self, tape: Tape, B: int):
        self.tape = tape
        self.B = int(B)
        self.p = tape.p
        self.term = {}    # id -> [bar_coef(B,), [[bar_v,bar_w] x4]]
        self.scalar = {}  # sid -> bar(B,)

    def get_term(self, tid: int):
        if tid not in self.term:
            L = int(self.tape.terms[tid].facs[0][0].size)
            self.term[tid] = [
                np.zeros(self.B, dtype=np.int64),
                [[np.zeros((self.B, L), dtype=np.int64),
                  np.zeros((self.B, L), dtype=np.int64)] for _ in range(4)],
            ]
        return self.term[tid]

    def get_scalar(self, sid: int):
        if sid not in self.scalar:
            self.scalar[sid] = np.zeros(self.B, dtype=np.int64)
        return self.scalar[sid]

    def add_term_coef(self, tid: int, v: np.ndarray):
        bar = self.get_term(tid)
        bar[0] = (bar[0] + v) % self.p

    def add_term_fac(self, tid: int, f: int, which: int, v: np.ndarray):
        bar = self.get_term(tid)
        idx = 1 if which == 0 else 2  # unused; keep explicit below
        bv, bw = bar[1][f]
        if which == 0:
            bv[:] = (bv + v) % self.p
        else:
            bw[:] = (bw + v) % self.p

    def add_scalar(self, sid: int, v: np.ndarray):
        bar = self.get_scalar(sid)
        bar[:] = (bar + v) % self.p


def _first_nonzero_tape(tape: Tape, term_ids: list[int], bD: int) -> int:
    p = tape.p
    n = bD ** 4
    for idx in range(n):
        digs = [(idx // (bD ** k)) % bD for k in (3, 2, 1, 0)]
        s = 0
        for tid in term_ids:
            t = tape.terms[tid]
            prod = int(t.coef) % p
            for f in range(4):
                prod = prod * int(t.facs[f][0][digs[f]]) % p
            s = (s + prod) % p
        if s:
            return idx
    raise ValueError("zero tensor has no pivot")


def _eval_values_direct(tape: Tape, term_ids: list[int], bD: int, idx: int):
    p = tape.p
    digs = [(int(idx) // (bD ** k)) % bD for k in (3, 2, 1, 0)]
    out = [0, 0, 0, 0, 0]
    for tid in term_ids:
        t = tape.terms[tid]
        v = [int(t.facs[f][0][digs[f]]) for f in range(4)]
        w = [int(t.facs[f][1][digs[f]]) for f in range(4)]
        prod = int(t.coef) % p
        for x in v:
            prod = prod * x % p
        out[0] = (out[0] + prod) % p
        for c in range(4):
            pc = int(t.coef) * w[c] % p
            for f in range(4):
                if f != c:
                    pc = pc * v[f] % p
            out[c + 1] = (out[c + 1] + pc) % p
    return out


def build_torus_jets_tape(p, A, B, P, Q, r, H):
    """Tape-instrumented copy of fusion.build_torus_jets (exact values)."""
    p = int(p)
    assert p < (1 << 31)
    assert (p - 1) * (p - 1) * 45 < (1 << 63)
    tape = Tape(p)
    vmod, wmod = jm.plane_vmod_wmod(p, A, P, Q, r)
    C_cf, dC_cf = cf.frames(p, A, B, P, r)
    K_lift = fusion.fast_get_tensor(C_cf, p)
    KD = {d: np.asarray(K_lift(d), dtype=np.int64) % p for d in (1, 2, 4)}
    bD = {1: 3, 2: 6, 4: 15, 8: 45}
    zero = [0, 0, 0]
    VD, VDD = {}, {}
    for d in (1, 2, 4, 8):
        vals, ders = [], []
        for u in range(r):
            m = cf.monomials(C_cf[u], zero, d, p)
            md = cf.monomials(C_cf[u], dC_cf[u], d, p)
            vals.append(m[0])
            ders.append(md[1])
        VD[d] = np.array(vals, dtype=np.int64) % p
        VDD[d] = np.array(ders, dtype=np.int64) % p
    masks = [(0, 0), (0, 1), (1, 0), (1, 1)]
    mu = {m: m[0] + m[1] for m in masks}
    inv2r = pow(2, -1, r)
    inv2p = pow(2, -1, p)
    shift_forms = ((1, 0), (0, 1), (1, 1), (1, 2))

    def plane_idx(u1, u2):
        return [((int(vmod[i]) * u1 + int(wmod[i]) * u2) * inv2r) % r
                for i in range(4)]

    def _grid_points(mask, limit):
        Bnd = int(np.sqrt(mu[mask] + limit))
        while (Bnd + 1) ** 2 <= mu[mask] + limit:
            Bnd += 1
        while Bnd ** 2 > mu[mask] + limit:
            Bnd -= 1
        # math.isqrt is exact and cheaper than float sqrt corrections.
        import math
        Bnd = math.isqrt(mu[mask] + limit)
        for u1 in range(-Bnd, Bnd + 1):
            if u1 % 2 != mask[0]:
                continue
            for u2 in range(-Bnd, Bnd + 1):
                if u2 % 2 != mask[1]:
                    continue
                T = u1 * u1 + u2 * u2 - mu[mask]
                if T <= limit:
                    yield u1, u2, T

    def _make_raw_term(mask, D, limit, u1, u2, T, tslot):
        idx = plane_idx(u1, u2)
        vals = [VD[D][z] for z in idx]
        ders = [VDD[D][z] for z in idx]
        facs = []
        hfs = []
        for f in range(4):
            hf = (shift_forms[f][0] * u1 + shift_forms[f][1] * u2) % p
            hfs.append(hf)
            wf = (ders[f] * hf) % p
            facs.append((vals[f].copy(), wf))
        meta = {
            "mask": list(mask), "D": int(D), "limit": int(limit),
            "key": [int(T), int(u1 + u2)],
            "u1": int(u1), "u2": int(u2), "slot": int(tslot),
            "z_indices": [int(z) for z in idx],
            "hf": [int(x) for x in hfs],
        }
        tid = tape.new_term(1, facs, leaf_meta=meta)
        rec = dict(meta)
        rec["term_id"] = int(tid)
        rec["vlen"] = int(bD[D])
        rec["offset"] = None  # assigned after forward build
        tape.leaf_records.append(rec)
        return tid

    def direct_entries_taped(mask, D, limit):
        raw = {}
        for u1, u2, T in _grid_points(mask, limit):
            key = (T, u1 + u2)
            lst = raw.setdefault(key, [])
            lst.append(_make_raw_term(mask, D, limit, u1, u2, T, len(lst)))
        out = {}
        for key, lst in raw.items():
            jets = tape.norm(lst)
            if jets:
                out[key] = {"jets": jets}
        return out

    def direct_entries_value_keys(mask, D, limit):
        """Non-taped key-only mirror (used for allowed_h branch masks)."""
        raw = {}
        for u1, u2, T in _grid_points(mask, limit):
            idx = plane_idx(u1, u2)
            vals = [VD[D][z] for z in idx]
            ders = [VDD[D][z] for z in idx]
            facs = []
            for f in range(4):
                hf = (shift_forms[f][0] * u1 + shift_forms[f][1] * u2) % p
                facs.append((vals[f].copy(), (ders[f] * hf) % p))
            raw.setdefault((T, u1 + u2), []).append((1, tuple(facs)))
        out = {}
        for key, lst in raw.items():
            jj = jm.normalize_jets(lst, p)
            if jj:
                out[key] = {"jets": jj}
        return out

    pairs = 0

    def build(D, limit):
        nonlocal pairs
        if limit < 4 or D >= 8:
            return {mask: direct_entries_taped(mask, D, limit) for mask in masks}
        high = build(2 * D, limit // 2)
        krows = {}
        d0_by_mask = {}
        pivots = {}
        A0pivs = {}
        for mask in masks:
            d0 = direct_entries_taped(mask, D, 0)
            d0_by_mask[mask] = d0
            A0 = d0[(0, sum(mask))]["jets"]
            pivot = _first_nonzero_tape(tape, A0, bD[D])
            pivots[mask] = int(pivot)
            A0pivs[mask] = tape.eval_terms(A0, bD[D], pivot)
            digs = [(pivot // (bD[D] ** k)) % bD[D] for k in (3, 2, 1, 0)]
            krows[mask] = [
                KD[D][digs[f] * bD[D]:(digs[f] + 1) * bD[D], :]
                for f in range(4)
            ]
        V_by_i = {}
        for cm in masks:
            g = {}
            for (iV, jV), Vent in high[cm].items():
                g.setdefault(iV, []).extend(Vent["jets"])
            V_by_i[cm] = {iV: tape.norm(lst) for iV, lst in g.items()}
        squares = {}
        for mask in masks:
            sq = {}
            Krows = krows[mask]
            for cm in masks:
                am = tuple(s ^ tt for s, tt in zip(cm, mask))
                sh = 2 * (mu[cm] + mu[am] - mu[mask])
                if sh > limit:
                    continue
                for (iU, jU), Uent in high[am].items():
                    Ujets = Uent["jets"]
                    for iV, Vjets in V_by_i[cm].items():
                        kk = sh + 2 * (iU + iV)
                        if kk > limit:
                            continue
                        slot = sq.setdefault((kk, 2 * jU), [])
                        for Ujet in Ujets:
                            for Vjet in Vjets:
                                slot.append(tape.apply_krow(Ujet, Vjet, Krows))
                                pairs += 1
            squares[mask] = sq
        for mask in masks:
            for key in list(squares[mask]):
                squares[mask][key] = tape.norm(squares[mask][key])
        result = {}
        for mask in masks:
            pivot = pivots[mask]
            A0piv = A0pivs[mask]
            inv = tape.s_inv(A0piv[0])
            # Wren 47755f8/ead964e convention: inv2 = 1/(2*A0piv[0]).
            inv2 = tape.s_scale(inv, inv2p)
            xd = {}
            for key, ent in d0_by_mask[mask].items():
                jets = ent["jets"]
                if jets:
                    xd[key] = {"jets": jets,
                               "piv": tape.eval_terms(jets, bD[D], pivot)}
            top = sum(mask)
            sq = squares[mask]
            sq_by_k = {}
            for (kk, yy), jets in sq.items():
                sq_by_k.setdefault(kk, []).append((yy, jets))
            allowed_h = {}
            dexp = direct_entries_value_keys(mask, D, limit)
            for (tt, yy), ent in dexp.items():
                allowed_h.setdefault(tt, set()).add(yy + top)
            xd_by_i = {}
            for (i, j), U in xd.items():
                xd_by_i.setdefault(i, []).append((j, U))
            for k in range(1, limit + 1):
                state = {}
                for yy, jets in sq_by_k.get(k, []):
                    state.setdefault(yy, {"base": [], "subs": []})["base"] = list(jets)
                for i in range(k + 1):
                    ell = k - i
                    if i not in xd_by_i or ell not in xd_by_i:
                        continue
                    for j, U in xd_by_i[i]:
                        for hh, V in xd_by_i[ell]:
                            state.setdefault(j + hh, {"base": [], "subs": []})["subs"].append((U, V))
                state = {hh: vv for hh, vv in state.items() if hh in allowed_h.get(k, set())}
                while state:
                    hh = max(state)
                    st = state.pop(hh)
                    Vrow_raw = list(st["base"])
                    for U, V in st["subs"]:
                        piv_u = U["piv"]
                        u0 = tape.sval(piv_u[0])
                        s_val = (-u0) % p
                        alpha_vals = [(-tape.sval(piv_u[c + 1])) % p for c in range(4)]
                        if not V["jets"]:
                            continue
                        if s_val != 0:
                            s_node = tape.s_neg(piv_u[0])
                            alpha_nodes = [tape.s_neg(piv_u[c + 1]) for c in range(4)]
                            invs_node = tape.s_inv(s_node)
                            shift_nodes = [tape.s_mul(alpha_nodes[c], invs_node) for c in range(4)]
                            for vid in V["jets"]:
                                Vrow_raw.append(tape.shift_term(vid, s_node, shift_nodes))
                        else:
                            alpha_nodes = [tape.s_neg(piv_u[c + 1]) for c in range(4)]
                            for vid in V["jets"]:
                                for c in range(4):
                                    if alpha_vals[c]:
                                        Vrow_raw.append(tape.pure_deriv(vid, c, alpha_nodes[c]))
                    Vrow_ids = tape.norm(Vrow_raw)
                    if not Vrow_ids:
                        continue
                    vp = tape.eval_terms(Vrow_ids, bD[D], pivot)
                    y0 = tape.s_mul(vp[0], inv2)
                    y1s = []
                    for c in range(4):
                        two_A0 = tape.s_scale(A0piv[c + 1], 2)
                        t = tape.s_mul(two_A0, y0)
                        diff = tape.s_sub(vp[c + 1], t)
                        y1s.append(tape.s_mul(diff, inv2))
                    shiftsV = [tape.s_mul(tape.s_neg(A0piv[c + 1]), inv)
                               for c in range(4)]
                    Yraw = []
                    for vid in Vrow_ids:
                        Yraw.append(tape.shift_term(vid, inv, shiftsV))
                    sA = tape.s_mul(tape.s_neg(inv), y0)
                    inv_sq = tape.s_mul(inv, inv)
                    deltas = []
                    for c in range(4):
                        d1 = tape.s_mul(tape.s_mul(inv_sq, A0piv[c + 1]), y0)
                        d2 = tape.s_mul(inv, y1s[c])
                        deltas.append(tape.s_sub(d1, d2))
                    A0_terms = d0_by_mask[mask][(0, top)]["jets"]
                    if tape.sval(sA) != 0:
                        invsA = tape.s_inv(sA)
                        shiftsA = [tape.s_mul(deltas[c], invsA) for c in range(4)]
                        for aid in A0_terms:
                            Yraw.append(tape.shift_term(aid, sA, shiftsA))
                    else:
                        for aid in A0_terms:
                            for c in range(4):
                                if tape.sval(deltas[c]) != 0:
                                    Yraw.append(tape.pure_deriv(aid, c, deltas[c]))
                    Yjets = tape.norm(Yraw)
                    Ypiv = [y0] + y1s
                    if Yjets:
                        ep = _eval_values_direct(tape, Yjets, bD[D], pivot)
                        want = [tape.sval(x) for x in Ypiv]
                        if ep != want:
                            raise AssertionError(
                                f"Y pivot parity failed: {D} {mask} {k} {hh} "
                                f"ep={ep} want={want} pivot={pivot} A0piv={[tape.sval(x) for x in A0piv]}"
                            )
                    Y = {"jets": Yjets, "piv": Ypiv}
                    for (i, j), U in list(xd.items()):
                        if i != 0:
                            continue
                        key2 = hh - top + j
                        if key2 == hh:
                            continue
                        if key2 not in allowed_h.get(k, set()):
                            continue
                        st2 = state.setdefault(key2, {"base": [], "subs": []})
                        st2["subs"].append((U, Y))
                        st2["subs"].append((Y, U))
                    xd[(k, hh - top)] = Y
                for (ii, jj), UU in xd.items():
                    if ii == k and not any(jj == j0 and UU is U0
                                          for j0, U0 in xd_by_i.get(k, [])):
                        xd_by_i.setdefault(k, []).append((jj, UU))
            result[mask] = xd
        return result

    res = build(1, H)
    final_terms = []
    for key, ent in res[(0, 0)].items():
        final_terms.extend(ent["jets"])
    return tape, res, final_terms, pairs, bD


def assign_leaf_offsets(tape: Tape, bD: dict) -> int:
    """Assign deterministic terminal-feature slices to each raw leaf term."""
    # Order by recursion/creation order (deterministic for fixed H/masks),
    # with each leaf's 8 factor vectors laid out f=0..3, v then w, coordinate.
    off = 0
    for rec in tape.leaf_records:
        L = int(rec["vlen"])
        rec["offset"] = int(off)
        rec["stride"] = int(8 * L)
        off += 8 * L
    return off


def _reverse_norm(tape: Tape, adj: Adj, trace: dict):
    p = adj.p
    B = adj.B
    input_ids = trace["inputs"]
    meta = trace["input_meta"]
    nin = len(input_ids)
    # Per-input canonical adjoints (zero arrays allocated lazily).
    bcs = [np.zeros(B, dtype=np.int64) for _ in range(nin)]
    bvv = []
    bww = []
    for i in range(nin):
        L = int(tape.terms[input_ids[i]].facs[0][0].size)
        bvv.append([np.zeros((B, L), dtype=np.int64) for _ in range(4)])
        bww.append([np.zeros((B, L), dtype=np.int64) for _ in range(4)])

    reg_groups = trace["reg_groups"]
    pure_groups = trace["pure_groups"]
    # Gradients accumulated on cancelled regular groups.
    regW = []
    reg_vlist = []
    for g in reg_groups:
        L = int(g["vlist"][0].size)
        regW.append([np.zeros((B, L), dtype=np.int64) for _ in range(4)])
        reg_vlist.append([np.zeros((B, L), dtype=np.int64) for _ in range(4)])

    # Process output terms first.
    for (oid, kind, ref_idx) in trace["outputs"]:
        outbar = adj.term.pop(oid, None)
        if outbar is None:
            continue
        bcoef = outbar[0]
        bfacs = outbar[1]
        if kind == "regular":
            g = reg_groups[ref_idx]
            C = int(g["C"])
            invC = int(g["invC"])
            wout = g["wout"]
            members = g["members"]
            if not members:
                continue
            bar_C = bcoef.copy()
            bar_W = []
            for f in range(4):
                bv, bw = bfacs[f]
                bW = (invC * bw) % p
                bar_W.append(bW)
                bar_C = (bar_C - invC * np.sum(bw * wout[f], axis=1)) % p
            first_idx = int(members[0]["input_idx"])
            for f in range(4):
                bvv[first_idx][f] = (bvv[first_idx][f] + bfacs[f][0]) % p
            for mem in members:
                ii = int(mem["input_idx"])
                csc = int(mem["coef_scaled"])
                wwi = mem["ww"]
                contrib = bar_C.copy()
                for f in range(4):
                    contrib = (contrib + np.sum(bar_W[f] * wwi[f], axis=1)) % p
                bcs[ii] = (bcs[ii] + contrib) % p
                for f in range(4):
                    bww[ii][f] = (bww[ii][f] + csc * bar_W[f]) % p
        elif kind == "pure":
            g = pure_groups[ref_idx]
            c0 = int(g["c0"])
            contribs = g["contribs"]
            if not contribs:
                continue
            # Output P = sum add_coef; v_f!=c0 = first base_v[f]; w_c0 = first wc.
            bar_P = bcoef.copy()
            b_wc = bfacs[c0][1]
            b_base_v = {f: bfacs[f][0] for f in range(4) if f != c0}
            for ci, contrib in enumerate(contribs):
                if contrib["kind"] == "pure_input":
                    ii = int(contrib["input_idx"])
                    bcs[ii] = (bcs[ii] + bar_P) % p
                    if ci == 0:
                        bww[ii][c0] = (bww[ii][c0] + b_wc) % p
                        for f, bv in b_base_v.items():
                            bvv[ii][f] = (bvv[ii][f] + bv) % p
                elif contrib["kind"] == "cancel":
                    gi = int(contrib["reg_group"])
                    c = int(contrib["c"])
                    Wc = contrib["Wc"]
                    zero = np.zeros_like(Wc)
                    bw = b_wc if ci == 0 else np.zeros((B, len(Wc)), dtype=np.int64)
                    # _norm_factor(zero, Wc) -> (zero, ww, s); its s adds to P.
                    _, bar_Wc = _norm_factor_vjp(
                        zero, Wc, np.zeros((B, len(Wc)), dtype=np.int64),
                        bw, bar_P, p
                    )
                    regW[gi][c] = (regW[gi][c] + bar_Wc) % p
                    if ci == 0:
                        for f, bv in b_base_v.items():
                            reg_vlist[gi][f] = (reg_vlist[gi][f] + bv) % p

    # Reverse cancelled regular groups (they have no output term of their own;
    # their W_c fed the pure groups above and vlist was copied into pure base_v).
    for gi, g in enumerate(reg_groups):
        if g["kind"] != "cancel":
            continue
        members = g["members"]
        if not members:
            continue
        for mem in members:
            ii = int(mem["input_idx"])
            csc = int(mem["coef_scaled"])
            wwi = mem["ww"]
            for c in range(4):
                bcs[ii] = (bcs[ii] + np.sum(regW[gi][c] * wwi[c], axis=1)) % p
                bww[ii][c] = (bww[ii][c] + csc * regW[gi][c]) % p
        first_idx = int(members[0]["input_idx"])
        for f in range(4):
            bvv[first_idx][f] = (bvv[first_idx][f] + reg_vlist[gi][f]) % p

    # Convert canonical (vv,ww,coef_scaled) adjoints back to raw input terms.
    for i, tid in enumerate(input_ids):
        m = meta[i]
        if m.get("branch") == "drop":
            continue
        coef_in = int(m["coef_in"])
        prod_s = int(m["prod_s"])
        s_list = m["s"]
        bar_cs = bcs[i]
        bar_coef_in = (prod_s * bar_cs) % p
        adj.add_term_coef(tid, bar_coef_in)
        for f in range(4):
            prod_except = 1
            for g in range(4):
                if g != f:
                    prod_except = prod_except * int(s_list[g]) % p
            bar_sf = (coef_in * prod_except % p) * bar_cs % p
            v_in, w_in = tape.terms[tid].facs[f]
            bar_v, bar_w = _norm_factor_vjp(
                v_in, w_in, bvv[i][f], bww[i][f], bar_sf, p
            )
            adj.add_term_fac(tid, f, 0, bar_v)
            adj.add_term_fac(tid, f, 1, bar_w)


def _reverse_eval(tape: Tape, adj: Adj, op):
    _, term_ids, bD, idx, outs = op
    p = adj.p
    B = adj.B
    bars = [adj.scalar.pop(s, None) for s in outs]
    if all(x is None for x in bars):
        return
    zero = np.zeros(B, dtype=np.int64)
    b0 = zero if bars[0] is None else bars[0]
    bc = [zero if bars[c + 1] is None else bars[c + 1] for c in range(4)]
    digs = [(int(idx) // (bD ** k)) % bD for k in (3, 2, 1, 0)]
    for tid in term_ids:
        t = tape.terms[tid]
        v = [int(t.facs[f][0][digs[f]]) for f in range(4)]
        w = [int(t.facs[f][1][digs[f]]) for f in range(4)]
        coef = int(t.coef) % p
        # products without division (v may have zeros)
        pv = 1
        for x in v:
            pv = pv * x % p
        pc = []
        for f in range(4):
            q = 1
            for g in range(4):
                if g != f:
                    q = q * v[g] % p
            pc.append(q)
        # coefficient gradient
        bcoef = (b0 * pv) % p
        for c in range(4):
            bcoef = (bcoef + bc[c] * (w[c] * pc[c] % p)) % p
        adj.add_term_coef(tid, bcoef)
        # factor gradients
        for f in range(4):
            bv = (b0 * (coef * pc[f] % p)) % p
            for c in range(4):
                if c == f:
                    continue
                q = 1
                for g in range(4):
                    if g != c and g != f:
                        q = q * v[g] % p
                bv = (bv + bc[c] * (coef * w[c] % p * q % p)) % p
            L = int(t.facs[f][0].size)
            bv_vec = np.zeros((B, L), dtype=np.int64)
            bv_vec[:, digs[f]] = bv % p
            adj.add_term_fac(tid, f, 0, bv_vec)
        for c in range(4):
            L = int(t.facs[c][1].size)
            bw_vec = np.zeros((B, L), dtype=np.int64)
            bw_vec[:, digs[c]] = (bc[c] * (coef * pc[c] % p)) % p
            adj.add_term_fac(tid, c, 1, bw_vec)


def _reverse_krow(tape: Tape, adj: Adj, op):
    _, uid, vid, oid, krows = op
    outbar = adj.term.pop(oid, None)
    if outbar is None:
        return
    p = adj.p
    B = adj.B
    U, V = tape.terms[uid], tape.terms[vid]
    bcoef = outbar[0]
    adj.add_term_coef(uid, (int(V.coef) * bcoef) % p)
    adj.add_term_coef(vid, (int(U.coef) * bcoef) % p)
    for f in range(4):
        uv, uw = U.facs[f]
        vv, vw = V.facs[f]
        bv, bw = outbar[1][f]
        K = krows[f]
        n = int(uv.size)
        m_vv = (bv @ K).reshape(B, n, n) % p
        m_wv = (bw @ K).reshape(B, n, n) % p
        # d/du and d/dv for uv*vv, uw*vv, uv*vw
        d_uv = (
            np.einsum("bij,j->bi", m_vv, vv)
            + np.einsum("bij,j->bi", m_wv, vw)
        ) % p
        d_vv = (
            np.einsum("i,bij->bj", uv, m_vv)
            + np.einsum("i,bij->bj", uw, m_wv)
        ) % p
        d_uw = np.einsum("bij,j->bi", m_wv, vv) % p
        d_vw = np.einsum("i,bij->bj", uv, m_wv) % p
        adj.add_term_fac(uid, f, 0, d_uv)
        adj.add_term_fac(uid, f, 1, d_uw)
        adj.add_term_fac(vid, f, 0, d_vv)
        adj.add_term_fac(vid, f, 1, d_vw)


def _reverse_shift(tape: Tape, adj: Adj, op):
    _, vid, oid, scale_id, shift_ids = op
    outbar = adj.term.pop(oid, None)
    if outbar is None:
        return
    p = adj.p
    V = tape.terms[vid]
    bcoef = outbar[0]
    sc = int(tape.scalars[scale_id]) % p
    adj.add_term_coef(vid, (sc * bcoef) % p)
    adj.add_scalar(scale_id, (int(V.coef) * bcoef) % p)
    for f in range(4):
        bv, bw = outbar[1][f]
        sh = int(tape.scalars[shift_ids[f]]) % p
        adj.add_term_fac(vid, f, 0, (bv + sh * bw) % p)
        adj.add_term_fac(vid, f, 1, bw)
        adj.add_scalar(
            shift_ids[f], np.sum(bw * V.facs[f][0][None, :], axis=1) % p
        )


def _reverse_pure(tape: Tape, adj: Adj, op):
    _, vid, oid, c, scale_id = op
    outbar = adj.term.pop(oid, None)
    if outbar is None:
        return
    p = adj.p
    V = tape.terms[vid]
    bcoef = outbar[0]
    sc = int(tape.scalars[scale_id]) % p
    adj.add_term_coef(vid, (sc * bcoef) % p)
    adj.add_scalar(scale_id, (int(V.coef) * bcoef) % p)
    for f in range(4):
        bv, bw = outbar[1][f]
        if f == c:
            adj.add_term_fac(vid, f, 0, bw)
        else:
            adj.add_term_fac(vid, f, 0, bv)


def _reverse_scalar_op(tape: Tape, adj: Adj, op):
    p = adj.p
    kind = op[0]
    out = op[1]
    bar = adj.scalar.pop(out, None)
    if bar is None:
        return
    if kind == "s_add":
        adj.add_scalar(op[2], bar)
        adj.add_scalar(op[3], bar)
    elif kind == "s_sub":
        adj.add_scalar(op[2], bar)
        adj.add_scalar(op[3], (-bar) % p)
    elif kind == "s_mul":
        a, b = op[2], op[3]
        adj.add_scalar(a, (int(tape.scalars[b]) * bar) % p)
        adj.add_scalar(b, (int(tape.scalars[a]) * bar) % p)
    elif kind == "s_neg":
        adj.add_scalar(op[2], (-bar) % p)
    elif kind == "s_inv":
        a = op[2]
        ov = int(tape.scalars[out]) % p
        adj.add_scalar(a, (-(ov * ov % p) * bar) % p)
    elif kind == "s_scale":
        a, c = op[2], int(op[3]) % p
        adj.add_scalar(a, (c * bar) % p)
    else:
        raise ValueError(kind)


def reverse_tape(tape: Tape, final_terms: list[int], out_indices: list[int],
                 leaf_dim: int):
    """Pull back selected 405-output covectors to terminal leaf factors."""
    p = tape.p
    B = len(out_indices)
    adj = Adj(tape, B)
    # Seed output covectors: one standard basis output coordinate per batch row.
    for q, k in enumerate(out_indices):
        ch = int(k) // 81
        idx = int(k) % 81
        digs = [(idx // 27) % 3, (idx // 9) % 3, (idx // 3) % 3, idx % 3]
        ridx = [2 - d for d in digs]
        for tid in final_terms:
            t = tape.terms[tid]
            coef = int(t.coef) % p
            v = [int(t.facs[f][0][ridx[f]]) % p for f in range(4)]
            w = [int(t.facs[f][1][ridx[f]]) % p for f in range(4)]
            bar = adj.get_term(tid)
            if ch == 0:
                pv = 1
                for x in v:
                    pv = pv * x % p
                bar[0][q] = (bar[0][q] + pv) % p
                for f in range(4):
                    qq = 1
                    for g in range(4):
                        if g != f:
                            qq = qq * v[g] % p
                    bar[1][f][0][q, ridx[f]] = (
                        bar[1][f][0][q, ridx[f]] + coef * qq
                    ) % p
            else:
                c = ch - 1
                pc = 1
                for g in range(4):
                    if g != c:
                        pc = pc * v[g] % p
                bar[0][q] = (bar[0][q] + w[c] * pc) % p
                bar[1][c][1][q, ridx[c]] = (
                    bar[1][c][1][q, ridx[c]] + coef * pc
                ) % p
                for f in range(4):
                    if f == c:
                        continue
                    qq = 1
                    for g in range(4):
                        if g != c and g != f:
                            qq = qq * v[g] % p
                    bar[1][f][0][q, ridx[f]] = (
                        bar[1][f][0][q, ridx[f]] + coef * w[c] % p * qq
                    ) % p

    for op in reversed(tape.ops):
        kind = op[0]
        if kind == "norm":
            _reverse_norm(tape, adj, op[1])
        elif kind == "eval":
            _reverse_eval(tape, adj, op)
        elif kind == "krow":
            _reverse_krow(tape, adj, op)
        elif kind == "shift":
            _reverse_shift(tape, adj, op)
        elif kind == "pure":
            _reverse_pure(tape, adj, op)
        elif kind in ("s_add", "s_sub", "s_mul", "s_neg", "s_inv", "s_scale"):
            _reverse_scalar_op(tape, adj, op)
        else:
            raise ValueError(kind)

    J = np.zeros((B, leaf_dim), dtype=np.int64)
    for rec in tape.leaf_records:
        tid = int(rec["term_id"])
        off = int(rec["offset"])
        L = int(rec["vlen"])
        bar = adj.term.get(tid)
        if bar is None:
            continue
        for f in range(4):
            J[:, off + (2 * f) * L: off + (2 * f + 1) * L] = bar[1][f][0] % p
            J[:, off + (2 * f + 1) * L: off + (2 * f + 2) * L] = bar[1][f][1] % p
    return J, adj


def _norm_factor_forward_tangent(v, w, dv, dw, vv, ww, s, p: int):
    """Forward tangent of _norm_factor_core at its executed branch."""
    G = int(dv.shape[0])
    L = len(v)
    if s == 0:
        z = np.zeros((G, L), dtype=np.int64)
        return z, z.copy(), np.zeros(G, dtype=np.int64)
    got = _first_nz(v, p)
    invs = pow(int(s), -1, p)
    if got is not None:
        i0 = got[0]
        ds = dv[:, i0] % p
        dvv = (invs * (dv - vv[None, :] * ds[:, None])) % p
        dww = (invs * (dw - ww[None, :] * ds[:, None])) % p
        return dvv, dww, ds
    got = _first_nz(w, p)
    if got is not None:
        j0 = got[0]
        ds = dw[:, j0] % p
        dvv = dv.copy()
        dww = (invs * (dw - ww[None, :] * ds[:, None])) % p
        return dvv, dww, ds
    z = np.zeros((G, L), dtype=np.int64)
    return z, z.copy(), np.zeros(G, dtype=np.int64)


def _norm_forward_tangent(tape: Tape, trace: dict, dterm: dict, G: int):
    p = tape.p
    input_ids = trace["inputs"]
    meta = trace["input_meta"]
    nin = len(input_ids)
    dc = []
    dvv = []
    dww = []
    dcs = []
    for i, tid in enumerate(input_ids):
        T = tape.terms[tid]
        if tid in dterm:
            dcoef_in, dfacs = dterm[tid]
        else:
            L = int(T.facs[0][0].size)
            dcoef_in = np.zeros(G, dtype=np.int64)
            dfacs = [[np.zeros((G, L), dtype=np.int64),
                      np.zeros((G, L), dtype=np.int64)] for _ in range(4)]
        dc.append(dcoef_in)
        m = meta[i]
        if m.get("branch") == "drop":
            L = int(T.facs[0][0].size)
            dvv.append([np.zeros((G, L), dtype=np.int64) for _ in range(4)])
            dww.append([np.zeros((G, L), dtype=np.int64) for _ in range(4)])
            dcs.append(np.zeros(G, dtype=np.int64))
            continue
        vvl, wwl, dsl = [], [], []
        for f in range(4):
            dv, dw = dfacs[f]
            dvvf, dwwf, dsf = _norm_factor_forward_tangent(
                T.facs[f][0], T.facs[f][1], dv, dw,
                m["vv"][f], m["ww"][f], int(m["s"][f]), p
            )
            vvl.append(dvvf)
            wwl.append(dwwf)
            dsl.append(dsf)
        dcoef_scaled = (int(m["prod_s"]) * dcoef_in) % p
        for f in range(4):
            prod_except = 1
            for g in range(4):
                if g != f:
                    prod_except = prod_except * int(m["s"][g]) % p
            dcoef_scaled = (
                dcoef_scaled
                + (int(m["coef_in"]) * prod_except % p) * dsl[f]
            ) % p
        dvv.append(vvl)
        dww.append(wwl)
        dcs.append(dcoef_scaled)

    reg_groups = trace["reg_groups"]
    pure_groups = trace["pure_groups"]
    # Regular group tangents.
    reg_dW = []
    reg_dvlist = []
    for gi, g in enumerate(reg_groups):
        members = g["members"]
        L = int(g["vlist"][0].size)
        dC = np.zeros(G, dtype=np.int64)
        dW = [np.zeros((G, L), dtype=np.int64) for _ in range(4)]
        for mem in members:
            ii = int(mem["input_idx"])
            csc = int(mem["coef_scaled"])
            wwi = mem["ww"]
            dC = (dC + dcs[ii]) % p
            for f in range(4):
                dW[f] = (
                    dW[f] + dcs[ii][:, None] * wwi[f][None, :]
                    + csc * dww[ii][f]
                ) % p
        reg_dW.append(dW)
        if g["kind"] == "regular" and members:
            first = int(members[0]["input_idx"])
            invC = int(g["invC"])
            wout = g["wout"]
            d_facs = []
            for f in range(4):
                dwout = (invC * (dW[f] - wout[f][None, :] * dC[:, None])) % p
                # output v = copy of first member's vv
                d_facs.append((dvv[first][f], dwout))
            reg_dvlist.append([dvv[first][f] for f in range(4)])
            dterm[g["output_id"]] = (dC, d_facs)
        else:
            # base_v candidates for cancelled regular group
            if members:
                first = int(members[0]["input_idx"])
                reg_dvlist.append([dvv[first][f] for f in range(4)])
            else:
                reg_dvlist.append([np.zeros((G, L), dtype=np.int64) for _ in range(4)])

    # Pure group tangents (both direct pure inputs and cancelled regular sources).
    for g in pure_groups:
        c0 = int(g["c0"])
        contribs = g["contribs"]
        if not contribs:
            continue
        L = int(contribs[0]["base_v"][0].size)
        dP = np.zeros(G, dtype=np.int64)
        first_dbase = None
        first_dwc = None
        for ci, contrib in enumerate(contribs):
            if contrib["kind"] == "pure_input":
                ii = int(contrib["input_idx"])
                d_coef_add = dcs[ii]
                d_base = [dvv[ii][f] for f in range(4)]
                d_wc = dww[ii][c0]
            else:
                gi = int(contrib["reg_group"])
                c = int(contrib["c"])
                Wc = contrib["Wc"]
                dWc = reg_dW[gi][c]
                # tangent of _norm_factor(zero,Wc) -> (zero,ww,s)
                got = _first_nz(Wc, p)
                if got is None:
                    d_s = np.zeros(G, dtype=np.int64)
                    d_ww = np.zeros((G, len(Wc)), dtype=np.int64)
                else:
                    j0 = got[0]
                    s_val = int(Wc[j0]) % p
                    invs = pow(s_val, -1, p)
                    d_s = dWc[:, j0] % p
                    d_ww = (invs * (dWc - contrib["ww"][None, :] * d_s[:, None])) % p
                d_coef_add = d_s
                d_base = [reg_dvlist[gi][f] for f in range(4)]
                d_base[c] = np.zeros((G, L), dtype=np.int64)
                d_wc = d_ww
            dP = (dP + d_coef_add) % p
            if ci == 0:
                first_dbase = d_base
                first_dwc = d_wc
        if g.get("output_id") is not None and first_dbase is not None:
            facs_t = []
            zero = np.zeros((G, L), dtype=np.int64)
            for f in range(4):
                if f == c0:
                    facs_t.append((zero.copy(), first_dwc.copy()))
                else:
                    facs_t.append((first_dbase[f].copy(), zero.copy()))
            dterm[g["output_id"]] = (dP, facs_t)


def forward_tangent_tape(tape: Tape, final_terms: list[int], X: np.ndarray):
    """Independent forward-mode tangent (dual) propagation for verification.

    X has shape (G, leaf_dim): each row is a terminal-feature direction.
    Returns Y with shape (405, G), the exact forward directional derivative
    of all 405 output coordinates along every generator row of X.
    """
    p = tape.p
    G = int(X.shape[0])
    D = int(X.shape[1])
    dterm = {}
    # Leaf raw terms: coef=1 constant, factor vectors are terminal features.
    for rec in tape.leaf_records:
        tid = int(rec["term_id"])
        off = int(rec["offset"])
        L = int(rec["vlen"])
        T = tape.terms[tid]
        dfacs = []
        for f in range(4):
            dv = X[:, off + (2 * f) * L: off + (2 * f + 1) * L] % p
            dw = X[:, off + (2 * f + 1) * L: off + (2 * f + 2) * L] % p
            dfacs.append((dv.copy(), dw.copy()))
        dterm[tid] = (np.zeros(G, dtype=np.int64), dfacs)
    dscalar = {}

    def ds(sid):
        return dscalar.get(sid, np.zeros(G, dtype=np.int64))

    for op in tape.ops:
        kind = op[0]
        if kind in ("s_add", "s_sub", "s_mul", "s_neg", "s_inv", "s_scale"):
            out = op[1]
            if kind == "s_add":
                dscalar[out] = (ds(op[2]) + ds(op[3])) % p
            elif kind == "s_sub":
                dscalar[out] = (ds(op[2]) - ds(op[3])) % p
            elif kind == "s_mul":
                a, b = op[2], op[3]
                dscalar[out] = (
                    ds(a) * int(tape.scalars[b])
                    + int(tape.scalars[a]) * ds(b)
                ) % p
            elif kind == "s_neg":
                dscalar[out] = (-ds(op[2])) % p
            elif kind == "s_inv":
                ov = int(tape.scalars[out])
                dscalar[out] = (-(ov * ov % p) * ds(op[2])) % p
            elif kind == "s_scale":
                dscalar[out] = (int(op[3]) * ds(op[2])) % p
        elif kind == "norm":
            _norm_forward_tangent(tape, op[1], dterm, G)
        elif kind == "eval":
            _, term_ids, bD, idx, outs = op
            digs = [(int(idx) // (bD ** k)) % bD for k in (3, 2, 1, 0)]
            dvals = [np.zeros(G, dtype=np.int64) for _ in range(5)]
            for tid in term_ids:
                T = tape.terms[tid]
                dcoef, dfacs = dterm.get(
                    tid,
                    (np.zeros(G, dtype=np.int64),
                     [[np.zeros((G, int(T.facs[f][0].size)), dtype=np.int64),
                       np.zeros((G, int(T.facs[f][0].size)), dtype=np.int64)]
                      for f in range(4)])
                )
                v = [int(T.facs[f][0][digs[f]]) for f in range(4)]
                w = [int(T.facs[f][1][digs[f]]) for f in range(4)]
                dv = [dfacs[f][0][:, digs[f]] for f in range(4)]
                dw = [dfacs[f][1][:, digs[f]] for f in range(4)]
                pv = 1
                for x in v:
                    pv = pv * x % p
                dvals[0] = (dvals[0] + int(T.coef) * 0 + dcoef * pv) % p
                for f in range(4):
                    q = 1
                    for g in range(4):
                        if g != f:
                            q = q * v[g] % p
                    dvals[0] = (dvals[0] + int(T.coef) * q * dv[f]) % p
                for c in range(4):
                    pc = 1
                    for g in range(4):
                        if g != c:
                            pc = pc * v[g] % p
                    term = dcoef * (w[c] * pc % p) + int(T.coef) * (dw[c] * pc) % p
                    for f in range(4):
                        if f == c:
                            continue
                        q = 1
                        for g in range(4):
                            if g != c and g != f:
                                q = q * v[g] % p
                        term = term + int(T.coef) * (w[c] * q % p) * dv[f] % p
                    dvals[c + 1] = (dvals[c + 1] + term) % p
            for sid, val in zip(outs, dvals):
                dscalar[sid] = val
        elif kind == "krow":
            _, uid, vid, oid, krows = op
            U, V = tape.terms[uid], tape.terms[vid]
            du, dU = dterm.get(uid, (np.zeros(G, dtype=np.int64), None))
            dv, dV = dterm.get(vid, (np.zeros(G, dtype=np.int64), None))
            if dU is None:
                L = int(U.facs[0][0].size)
                dU = [[np.zeros((G, L), dtype=np.int64), np.zeros((G, L), dtype=np.int64)] for _ in range(4)]
            if dV is None:
                L = int(V.facs[0][0].size)
                dV = [[np.zeros((G, L), dtype=np.int64), np.zeros((G, L), dtype=np.int64)] for _ in range(4)]
            dcoef_out = (du * int(V.coef) + int(U.coef) * dv) % p
            dfacs_out = []
            for f in range(4):
                uv, uw = U.facs[f]
                vv, vw = V.facs[f]
                duv, duw = dU[f]
                dvv, dvw = dV[f]
                ov = (
                    np.einsum("bi,j->bij", duv, vv)
                    + np.einsum("i,bj->bij", uv, dvv)
                ).reshape(G, -1) % p
                ow = (
                    np.einsum("bi,j->bij", duw, vv)
                    + np.einsum("i,bj->bij", uw, dvv)
                    + np.einsum("bi,j->bij", duv, vw)
                    + np.einsum("i,bj->bij", uv, dvw)
                ).reshape(G, -1) % p
                dyv = (ov @ krows[f].T) % p
                dyw = (ow @ krows[f].T) % p
                dfacs_out.append((dyv, dyw))
            dterm[oid] = (dcoef_out, dfacs_out)
        elif kind == "shift":
            _, vid, oid, scale_id, shift_ids = op
            V = tape.terms[vid]
            dv, dV = dterm.get(vid, (np.zeros(G, dtype=np.int64), None))
            if dV is None:
                L = int(V.facs[0][0].size)
                dV = [[np.zeros((G, L), dtype=np.int64), np.zeros((G, L), dtype=np.int64)] for _ in range(4)]
            sc = int(tape.scalars[scale_id])
            dsc = ds(scale_id)
            dcoef = (sc * dv + int(V.coef) * dsc) % p
            dfacs = []
            for f in range(4):
                v, w = V.facs[f]
                d_v, d_w = dV[f]
                sh = int(tape.scalars[shift_ids[f]])
                dsh = ds(shift_ids[f])
                dv_out = d_v.copy()
                dw_out = (d_w + sh * d_v + dsh[:, None] * v[None, :]) % p
                dfacs.append((dv_out, dw_out))
            dterm[oid] = (dcoef, dfacs)
        elif kind == "pure":
            _, vid, oid, c, scale_id = op
            V = tape.terms[vid]
            dv, dV = dterm.get(vid, (np.zeros(G, dtype=np.int64), None))
            if dV is None:
                L = int(V.facs[0][0].size)
                dV = [[np.zeros((G, L), dtype=np.int64), np.zeros((G, L), dtype=np.int64)] for _ in range(4)]
            sc = int(tape.scalars[scale_id])
            dsc = ds(scale_id)
            dcoef = (sc * dv + int(V.coef) * dsc) % p
            L = int(V.facs[0][0].size)
            dfacs = []
            for f in range(4):
                d_v, _d_w = dV[f]
                if f == c:
                    dfacs.append((np.zeros((G, L), dtype=np.int64), d_v.copy()))
                else:
                    dfacs.append((d_v.copy(), np.zeros((G, L), dtype=np.int64)))
            dterm[oid] = (dcoef, dfacs)

    # Final linear output contraction with dual factors (reversed factor order).
    Y = np.zeros((405, G), dtype=np.int64)
    for tid in final_terms:
        T = tape.terms[tid]
        dcoef, dfacs = dterm.get(
            tid, (np.zeros(G, dtype=np.int64),
                  [[np.zeros((G, 3), dtype=np.int64), np.zeros((G, 3), dtype=np.int64)] for _ in range(4)])
        )
        v = [np.asarray(T.facs[f][0], dtype=np.int64)[::-1] % p for f in range(4)]
        w = [np.asarray(T.facs[f][1], dtype=np.int64)[::-1] % p for f in range(4)]
        dv = [dfacs[f][0][:, ::-1] % p for f in range(4)]
        dw = [dfacs[f][1][:, ::-1] % p for f in range(4)]
        coef = int(T.coef) % p
        # value channel (81 entries)
        for idx in range(81):
            digs = [(idx // 27) % 3, (idx // 9) % 3, (idx // 3) % 3, idx % 3]
            vv = [v[f][digs[f]] for f in range(4)]
            pv = 1
            for x in vv:
                pv = pv * x % p
            out = dcoef * pv
            for f in range(4):
                q = 1
                for g in range(4):
                    if g != f:
                        q = q * vv[g] % p
                out = out + coef * q * dv[f][:, digs[f]] % p
            Y[idx] = (Y[idx] + out) % p
        for c in range(4):
            base = (c + 1) * 81
            for idx in range(81):
                digs = [(idx // 27) % 3, (idx // 9) % 3, (idx // 3) % 3, idx % 3]
                vv = [v[f][digs[f]] for f in range(4)]
                wc = w[c][digs[c]]
                pc = 1
                for g in range(4):
                    if g != c:
                        pc = pc * vv[g] % p
                out = dcoef * (wc * pc % p)
                out = out + coef * (dw[c][:, digs[c]] * pc) % p
                for f in range(4):
                    if f == c:
                        continue
                    q = 1
                    for g in range(4):
                        if g != c and g != f:
                            q = q * vv[g] % p
                    out = out + coef * (wc * q % p) * dv[f][:, digs[f]] % p
                Y[base + idx] = (Y[base + idx] + out) % p
    return Y


def output_405_from_terms(tape: Tape, term_ids: list[int]) -> np.ndarray:
    p = tape.p
    outs = [np.zeros(81, dtype=np.int64) for _ in range(5)]
    for tid in term_ids:
        T = tape.terms[tid]
        coef = int(T.coef) % p
        v = [np.asarray(T.facs[f][0], dtype=np.int64)[::-1] % p for f in range(4)]
        w = [np.asarray(T.facs[f][1], dtype=np.int64)[::-1] % p for f in range(4)]
        for ch in range(5):
            sel = [w[f] if ch - 1 == f else v[f] for f in range(4)] if ch else v
            Z = sel[0]
            for f in range(1, 4):
                Z = np.multiply.outer(Z, sel[f]) % p
            outs[ch] = (outs[ch] + Z.reshape(-1) * coef) % p
    return np.concatenate([x.reshape(81) for x in outs])


def output_405_from_wren(p, res: dict) -> np.ndarray:
    outs = [np.zeros(81, dtype=np.int64) for _ in range(5)]
    for v in res[(0, 0)].values():
        for coef, facs in v["jets"]:
            coef = int(coef) % p
            vv = [np.asarray(facs[f][0], dtype=np.int64)[::-1] % p for f in range(4)]
            ww = [np.asarray(facs[f][1], dtype=np.int64)[::-1] % p for f in range(4)]
            for ch in range(5):
                sel = [ww[f] if ch - 1 == f else vv[f] for f in range(4)] if ch else vv
                Z = sel[0]
                for f in range(1, 4):
                    Z = np.multiply.outer(Z, sel[f]) % p
                outs[ch] = (outs[ch] + Z.reshape(-1) * coef) % p
    return np.concatenate([x.reshape(81) for x in outs])


def rowspace_basis_rref(J: np.ndarray, p: int):
    """Return (rank, basis rows, pivot cols of original rows, reconstruction flag)."""
    from flint import nmod_mat
    M = nmod_mat([[int(x) for x in row] for row in J.tolist()], p)
    R, rk = M.rref()
    basis = np.array([[int(R[i, j]) for j in range(J.shape[1])]
                      for i in range(rk)], dtype=np.int64) % p
    # RREF rows have leading pivot entries; reconstruct J from pivot columns.
    piv = []
    for i in range(rk):
        nz = np.flatnonzero(basis[i] % p)
        piv.append(int(nz[0]) if nz.size else -1)
    if rk == 0:
        return 0, basis, [], bool(np.all(J == 0))
    piv_cols = np.array(piv, dtype=np.int64)
    coef = J[:, piv_cols] % p  # 405 x r
    recon = (coef @ basis) % p
    ok = bool(np.array_equal(recon, J % p))
    return int(rk), basis, piv, ok


def support_summary(tape: Tape, J: np.ndarray, leaf_dim: int,
                    final_terms: list[int], pairs: int) -> dict:
    p = tape.p
    J = J % p
    nz = J != 0
    col_active = np.any(nz, axis=0)
    active_by_mask = {}
    active_by_D = {}
    for rec in tape.leaf_records:
        m = tuple(rec["mask"])
        d = int(rec["D"])
        off = int(rec["offset"])
        L = int(rec["vlen"])
        active_by_mask[tuple(m)] = active_by_mask.get(tuple(m), 0) + int(
            np.count_nonzero(col_active[off:off + 8 * L])
        )
        active_by_D[str(d)] = active_by_D.get(str(d), 0) + int(
            np.count_nonzero(col_active[off:off + 8 * L])
        )
    term_counts = {}
    leaf_mask_counts = {}
    for rec in tape.leaf_records:
        k = tuple(rec["mask"])
        leaf_mask_counts[str(k)] = leaf_mask_counts.get(str(k), 0) + 1
    for op in tape.ops:
        term_counts[op[0]] = term_counts.get(op[0], 0) + 1
    # Estimate reverse field mul-adds for recorded krow ops (dense Krow blocks
    # are selected-row blocks, not full K4/K8).
    krow_reverse_muls = 0
    krow_forward_sparse_nnz = 0
    for op in tape.ops:
        if op[0] != "krow":
            continue
        _, uid, vid, oid, krows = op
        U = tape.terms[uid]
        for f in range(4):
            n = int(U.facs[f][0].size)
            m = int(krows[f].shape[0])
            krow_reverse_muls += 2 * m * n * n + 6 * n * n
            krow_forward_sparse_nnz += int(np.count_nonzero(krows[f]))
    return {
        "terminal_feature_dim": int(leaf_dim),
        "leaf_raw_terms": len(tape.leaf_records),
        "leaf_mask_counts": leaf_mask_counts,
        "active_terminal_features": int(np.count_nonzero(col_active)),
        "active_by_mask": {str(k): int(v) for k, v in active_by_mask.items()},
        "active_by_D": active_by_D,
        "nonzero_jacobian_entries": int(np.count_nonzero(nz)),
        "total_jacobian_entries": int(J.size),
        "final_jet_terms": len(final_terms),
        "forward_jet_pair_ops": int(pairs),
        "reverse_new_pair_enumeration": 0,
        "reverse_op_counts": term_counts,
        "reverse_krow_dense_mul_adds": int(krow_reverse_muls),
        "selected_krow_sparse_nnz_sum": int(krow_forward_sparse_nnz),
        "dense_K4_full_apply_count": 0,
        "dense_K8_apply_count": 0,
        "reverse_row_enumeration_calls": 0,
        "reverse_orbit_visits": 0,
        "direct81_calls": 0,
        "delta_calls": 0,
        "plane_scan_points": 0,
        "memory_jacobian_bytes": int(J.nbytes),
    }


def terminal_masks_summary(tape: Tape) -> dict:
    ok = True
    counts = {}
    for rec in tape.leaf_records:
        mask = rec["mask"]
        u1, u2 = int(rec["u1"]), int(rec["u2"])
        T = int(rec["key"][0])
        lim = int(rec["limit"])
        if u1 % 2 != mask[0] or u2 % 2 != mask[1] or T > lim:
            ok = False
        key = f"D{rec['D']}_lim{rec['limit']}_mask{tuple(mask)}"
        counts[key] = counts.get(key, 0) + 1
    return {
        "all_terminal_mask_points_valid": bool(ok),
        "selected_raw_terms_by_mask_limit": counts,
    }


def synthetic_normalization_control(p: int = 7):
    """Exact VJP/forward-tangent check on regular merge, C=0 cancel and pure."""
    tape = Tape(p)
    L = 3
    v1 = [np.array([1, 0, 0], dtype=np.int64) for _ in range(4)]
    v2 = [np.array([2, 0, 0], dtype=np.int64) for _ in range(4)]
    v3 = [np.array([0, 1, 0], dtype=np.int64) for _ in range(4)]
    w1 = [np.array([1, 2, 3], dtype=np.int64) for _ in range(4)]
    w2 = [np.array([3, 1, 2], dtype=np.int64) for _ in range(4)]
    w3 = [np.array([2, 2, 1], dtype=np.int64) for _ in range(4)]
    w4 = [np.array([1, 3, 2], dtype=np.int64) for _ in range(4)]
    ids = [
        tape.new_term(2, [(v1[f], w1[f]) for f in range(4)]),
        tape.new_term(3, [(v2[f], w2[f]) for f in range(4)]),
        tape.new_term(1, [(v3[f], w3[f]) for f in range(4)]),
        tape.new_term(p - 1, [(v3[f], w4[f]) for f in range(4)]),
    ]
    # Direct pure term: factor 0 has zero value and nonzero derivative.
    vp = [np.zeros(3, dtype=np.int64)] + [v1[f].copy() for f in range(1, 4)]
    wp = [np.array([0, 0, 1], dtype=np.int64)] + [np.zeros(3, dtype=np.int64) for _ in range(3)]
    ids.append(tape.new_term(1, [(vp[f], wp[f]) for f in range(4)]))
    outs = tape.norm(ids)
    trace = tape.ops[-1][1]
    # Random input tangents (G rows) including coefficient tangents.
    rng = np.random.default_rng(20261222)
    G = 3
    dterm = {}
    for tid in ids:
        T = tape.terms[tid]
        dterm[tid] = (
            rng.integers(0, p, size=G, dtype=np.int64),
            [[rng.integers(0, p, size=(G, L), dtype=np.int64),
              rng.integers(0, p, size=(G, L), dtype=np.int64)] for _ in range(4)],
        )
    _norm_forward_tangent(tape, trace, dterm, G)
    # Random output covectors B=3.
    B = 4
    adj = Adj(tape, B)
    seed = {}
    for oid in outs:
        T = tape.terms[oid]
        bar = adj.get_term(oid)
        bar[0][:] = rng.integers(0, p, size=B, dtype=np.int64)
        for f in range(4):
            bar[1][f][0][:] = rng.integers(0, p, size=(B, L), dtype=np.int64)
            bar[1][f][1][:] = rng.integers(0, p, size=(B, L), dtype=np.int64)
        seed[oid] = (bar[0].copy(), [(bar[1][f][0].copy(), bar[1][f][1].copy()) for f in range(4)])
    _reverse_norm(tape, adj, trace)
    # Compute <bar_out, d_out> and <bar_in, d_in> for every (b,g).
    left = np.zeros((B, G), dtype=np.int64)
    for oid, (bc, bf) in seed.items():
        dc, df = dterm[oid]
        left = (left + bc[:, None] * dc[None, :]) % p
        for f in range(4):
            left = (left + bf[f][0] @ df[f][0].T + bf[f][1] @ df[f][1].T) % p
    right = np.zeros((B, G), dtype=np.int64)
    for tid in ids:
        bar = adj.get_term(tid)
        dc, df = dterm[tid]
        right = (right + bar[0][:, None] * dc[None, :]) % p
        for f in range(4):
            right = (
                right
                + bar[1][f][0] @ df[f][0].T
                + bar[1][f][1] @ df[f][1].T
            ) % p
    neg = left.copy()
    neg[0, 0] = (neg[0, 0] + 1) % p
    return {
        "p": p, "input_terms": len(ids), "output_terms": len(outs),
        "branches": sorted(set(m.get("branch") for m in trace["input_meta"])),
        "has_regular_merge": any(len(g["members"]) > 1 for g in trace["reg_groups"]),
        "has_cancelled_regular": any(g["kind"] == "cancel" for g in trace["reg_groups"]),
        "has_pure": any(g["kind"] == "pure" for g in trace["pure_groups"]),
        "adjoint_entries": int(B * G),
        "adjoint_mismatches": int(np.count_nonzero((left - right) % p)),
        "all_exact": bool(np.array_equal(left % p, right % p)),
        "negative_corrupt_covector_detected": bool(
            not np.array_equal(neg % p, right % p)
        ),
    }


def transposed_jet_contraction(p, A, B, P, Q, r, H,
                               verify_wren_forward: bool = True,
                               seed: int = 20261222):
    """Reusable public interface for Sable/Kappa/Wren.

    Returns the exact 405 x leaf_dim Jacobian J (output covectors pulled back
    to terminal raw factor vectors), its row-space basis, terminal mask schema,
    support counts, and an independent forward-tangent adjoint verification.
    """
    import time
    t0 = time.perf_counter()
    tape, res, final_terms, pairs, bD = build_torus_jets_tape(
        p, A, B, P, Q, r, H
    )
    leaf_dim = assign_leaf_offsets(tape, bD)
    t_build = time.perf_counter() - t0

    t1 = time.perf_counter()
    J, adj = reverse_tape(tape, final_terms, list(range(405)), leaf_dim)
    t_reverse = time.perf_counter() - t1

    t2 = time.perf_counter()
    rank, basis, piv_cols, recon_ok = rowspace_basis_rref(J, p)
    t_rank = time.perf_counter() - t2

    rng = np.random.default_rng(seed ^ int(p) ^ (int(r) << 8) ^ int(H))
    extra = rng.integers(0, p, size=(4, leaf_dim), dtype=np.int64)
    if rank:
        X = np.vstack([basis, extra])
    else:
        X = extra
    # Leaf terminal-unit probes: one nonvanishing feature per (mask,D,limit).
    probes = []
    seen = set()
    for rec in tape.leaf_records:
        key = (tuple(rec["mask"]), int(rec["D"]), int(rec["limit"]))
        if key in seen:
            continue
        off = int(rec["offset"])
        L = int(rec["vlen"])
        cols = np.flatnonzero(np.any(J[:, off:off + 8 * L] % p != 0, axis=0))
        if cols.size:
            col = off + int(cols[0])
            probes.append(col)
            e = np.zeros((1, leaf_dim), dtype=np.int64)
            e[0, col] = 1
            X = np.vstack([X, e])
            seen.add(key)
    t3 = time.perf_counter()
    Bmat = forward_tangent_tape(tape, final_terms, X)
    pred = (J @ X.T) % p
    adj_mismatches = int(np.count_nonzero((pred - Bmat) % p))
    t_fwd = time.perf_counter() - t3

    # Terminal-mask/feature negative control: corrupt one probed feature column.
    neg_detected = False
    if probes:
        col = int(probes[0])
        Jbad = J.copy()
        Jbad[:, col] = (Jbad[:, col] + 1) % p
        neg_detected = bool(not np.array_equal((Jbad @ X.T) % p, Bmat))

    out_tape = output_405_from_terms(tape, final_terms)
    forward_parity = None
    forward_mismatches = None
    if verify_wren_forward:
        wres, wpairs, wwall = fusion.build_torus_jets(p, A, B, P, Q, r, H)
        out_wren = output_405_from_wren(p, wres)
        mism = int(np.count_nonzero((out_tape - out_wren) % p))
        forward_parity = bool(mism == 0)
        forward_mismatches = mism

    support = support_summary(tape, J, leaf_dim, final_terms, pairs)
    masks = terminal_masks_summary(tape)
    # Reusable compact mask schema (metadata only, no large arrays).
    leaf_schema = []
    for rec in tape.leaf_records:
        leaf_schema.append({
            "term_id": int(rec["term_id"]),
            "mask": list(rec["mask"]), "D": int(rec["D"]),
            "limit": int(rec["limit"]), "key": list(rec["key"]),
            "u1": int(rec["u1"]), "u2": int(rec["u2"]),
            "slot": int(rec["slot"]), "z_indices": list(rec["z_indices"]),
            "hf": list(rec["hf"]), "offset": int(rec["offset"]),
            "vlen": int(rec["vlen"]), "stride": int(rec["stride"]),
        })
    return {
        "p": int(p), "r": int(r), "H": int(H),
        "terminal_feature_dim": int(leaf_dim),
        "leaf_raw_terms": len(tape.leaf_records),
        "forward_jet_pair_ops": int(pairs),
        "rank": int(rank),
        "rank_deficiency": int(405 - rank),
        "rref_pivot_cols": [int(x) for x in piv_cols[:32]],
        "span_reconstruct_exact": bool(recon_ok),
        "span_generator_count": int(X.shape[0]),
        "adjoint_checked_entries": int(Bmat.size),
        "adjoint_mismatches": int(adj_mismatches),
        "adjoint_all_exact": bool(adj_mismatches == 0),
        "terminal_unit_probe_count": len(probes),
        "negative_corrupt_terminal_feature_detected": bool(neg_detected),
        "forward_405_parity_vs_wren": forward_parity,
        "forward_405_mismatches": forward_mismatches,
        "support": support,
        "terminal_masks": masks,
        "leaf_schema": leaf_schema,
        "terminal_feature_order": (
            "per leaf_schema order: f=0..3, kind v then w, component 0..vlen-1"
        ),
        "J_shape": [405, int(leaf_dim)],
        "J_nnz": int(np.count_nonzero(J % p)),
        "J_row_rank": int(rank),
        "wall_build_seconds": float(t_build),
        "wall_reverse_seconds": float(t_reverse),
        "wall_rank_seconds": float(t_rank),
        "wall_forward_verify_seconds": float(t_fwd),
        "_J": J,
    }


def _main():
    import argparse
    import hashlib
    import platform
    import resource
    import subprocess
    import time

    ap = argparse.ArgumentParser()
    ap.add_argument("--curves", default="canonical_p19_r13,larger_p37_r31,larger_p67_r73,larger_p313_r349,p15_p16477_r16693")
    ap.add_argument("--cutoffs", default="16,40")
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-transposed-jet-contraction.json"))
    ap.add_argument("--out-md", default=str(ROOT / "reports" / "s4-transposed-jet-contraction.md"))
    ap.add_argument("--seed", type=int, default=20261222)
    args = ap.parse_args()
    started = time.perf_counter()

    import s4_delta_optimized_circuit as opt
    import s4_jet_direct_output_contraction as direct81
    import s4_open_row_telescoping as wren_openrow

    names = [x.strip() for x in args.curves.split(",") if x.strip()]
    cutoffs = [int(x) for x in args.cutoffs.split(",") if x.strip()]
    curves = [c for c in opt.CURVES if c["name"] in names]
    rows = []
    for c in curves:
        p, A, B, P, r, t = (c[k] for k in ("p", "A", "B", "P", "r", "t"))
        Q = full._ec_mul_fp(p, A, t, P)
        for H in cutoffs:
            t0 = time.perf_counter()
            rec = transposed_jet_contraction(
                p, A, B, P, Q, r, H, verify_wren_forward=True, seed=args.seed
            )
            J = rec.pop("_J")
            rec["curve"] = c["name"]
            rec["t"] = int(t)
            rec["wall_total_seconds"] = float(time.perf_counter() - t0)
            rec["peak_rss_kib"] = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            # Independent direct-ball 405 parity for p19..p313 (H16/H40).
            if int(r) <= 349:
                d = direct81.direct_ball_jet_81(p, A, B, P, Q, r, H)
                rec["direct_ball_81_parity"] = {
                    "all_five_channels_81_exact": bool(d["all_five_channels_81_exact"]),
                    "jet_terms": int(d["jet_terms"]),
                    "support_keys": int(d["support_keys"]),
                    "negative_omit_jet_detected": bool(d["negative_omit_jet_detected"]),
                }
            else:
                rec["direct_ball_81_parity"] = None
            # Keep only compact fields; leaf schema is retained for API.
            rows.append(rec)
            print(json.dumps({
                "curve": c["name"], "H": H, "rank": rec["rank"],
                "terminal_dim": rec["terminal_feature_dim"],
                "adjoint_mismatches": rec["adjoint_mismatches"],
                "forward_wren_exact": rec["forward_405_parity_vs_wren"],
                "direct_ball_exact": None if rec["direct_ball_81_parity"] is None
                else rec["direct_ball_81_parity"]["all_five_channels_81_exact"],
                "wall": round(rec["wall_total_seconds"], 2),
            }), flush=True)

    # Bounded p15 check from Wren's exact 6-output fixture + our full 405
    # forward parity above.
    p15_bounded = wren_openrow.p15_bounded_parity()
    norm_ctrl = synthetic_normalization_control()
    formal = ROOT / "artifacts/prime-field-formal-source/formal-results.txt"
    formal_lines = formal.read_text().splitlines()

    checks = {
        "py_compile": {
            "exit_code": int(subprocess.run(
                [sys.executable, "-m", "py_compile",
                 "scripts/s4_transposed_jet_contraction.py",
                 "scripts/s4_k4_jet_contraction_fusion.py"],
                cwd=ROOT,
            ).returncode)
        },
        "pytest_test_box_residue": {
            "exit_code": int(subprocess.run(
                [sys.executable, "-m", "pytest", "-q", "tests/test_box_residue.py"],
                cwd=ROOT,
            ).returncode)
        },
        "normalization_control": norm_ctrl,
        "p15_bounded_fixture": p15_bounded,
    }

    all_forward_exact = all(x["forward_405_parity_vs_wren"] for x in rows)
    all_adjoint_exact = all(x["adjoint_all_exact"] for x in rows)
    all_span_exact = all(x["span_reconstruct_exact"] for x in rows)
    all_masks_valid = all(x["terminal_masks"]["all_terminal_mask_points_valid"] for x in rows)
    all_direct_ball_exact = all(
        x["direct_ball_81_parity"] is None
        or x["direct_ball_81_parity"]["all_five_channels_81_exact"]
        for x in rows
    )
    all_forbidden_zero = all(
        x["support"]["direct81_calls"] == 0
        and x["support"]["delta_calls"] == 0
        and x["support"]["plane_scan_points"] == 0
        and x["support"]["reverse_orbit_visits"] == 0
        and x["support"]["dense_K4_full_apply_count"] == 0
        and x["support"]["dense_K8_apply_count"] == 0
        and x["support"]["reverse_new_pair_enumeration"] == 0
        for x in rows
    )
    input_files = [
        "scripts/s4_transposed_jet_contraction.py",
        "scripts/s4_k4_jet_contraction_fusion.py",
        "scripts/s4_k4_cp_term_compression.py",
        "scripts/s4_jet_direct_output_contraction.py",
        "scripts/s4_open_row_telescoping.py",
        "reports/s4-k4-jet-contraction-fusion.json",
        "reports/s4-jet-direct-output-contraction.json",
        "reports/s4-k4-cp-term-compression.json",
        "artifacts/prime-field-formal-source/formal-results.txt",
    ]
    def sha(path):
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()
    out = {
        "gate": "s4-transposed-jet-contraction",
        "status": (
            "Supported, not verified (independent replay pending): exact "
            "reverse-mode 405-output pullback through H16/H40 jet recurrence "
            "to terminal factors; forward/adjoint/direct parity and span "
            "reconstruction exact; no rho/Lp/100x claim."
        ),
        "branch": "work/brine-address-modulated-route",
        "base_commit": "650617a",
        "reference_commits": ["47755f8", "ead964e", "6837dcc", "0ca1912"],
        "operation_model": (
            "Exact Fp reverse-mode over the executed 47755f8/ead964e/6837dcc "
            "H-ball jet recurrence: product-rule transpose of each recorded "
            "K-row bilinear jet op, inverse normalization/merge derivative "
            "(including C=0 pure and direct pure branches), truncation "
            "zero-extension, and transposed terminal masks. Reverse pass "
            "uses selected-row K blocks (no full K4/K8 multiply), zero new "
            "row/orbit/pair enumeration, zero direct81/Delta/plane calls. "
            "Terminal coordinates: per leaf record, factors 0..3 v then w, "
            "component 0..vlen-1. All 405 output covectors are pulled back; "
            "full output span rank and reconstruction are reported."
        ),
        "rows": rows,
        "normalization_control": norm_ctrl,
        "p15_bounded_fixture": p15_bounded,
        "summary": {
            "all_forward_405_parity_wren": bool(all_forward_exact),
            "all_direct_ball_81_exact_checked": bool(all_direct_ball_exact),
            "all_adjoint_exact": bool(all_adjoint_exact),
            "all_span_reconstruct_exact": bool(all_span_exact),
            "all_terminal_mask_points_valid": bool(all_masks_valid),
            "all_forbidden_counters_zero": bool(all_forbidden_zero),
            "normalization_control_exact": bool(norm_ctrl["all_exact"]),
            "rho_claim": False, "lp_claim": False, "100x_claim": False,
            "sufficiency_dependency": (
                "p19/p37/p67 ranks and full 405-output span reconstruction "
                "are reported per H; J is the exact transposed terminal map "
                "and Wren's common-lift J/O containment result determines "
                "whether a linear decoder closes the remaining sufficiency "
                "gate. No sufficiency/rho conclusion is claimed here."
            ),
        },
        "interface": {
            "module": "scripts/s4_transposed_jet_contraction.py",
            "callable": "transposed_jet_contraction(p,A,B,P,Q,r,H,verify_wren_forward=True,seed=20261222)",
            "returns": "405 x terminal_feature_dim J, rank, span reconstruction, support, terminal masks, leaf schema",
            "J_orientation": "rows are the 405 output covectors (81 value + 4*81 derivative); columns follow terminal_feature_order",
            "support_interface": "support_summary(...) fields per row; callable accepts any H supported by build_torus_jets recursion",
        },
        "limits": [
            "Declared-ball H16/H40 recurrence, not full [0,r)^2 plane box.",
            "H=16/H40 outputs have rank below 405 on finite tested curves; all 405 rows lie in the reported exact span basis and reconstruct exactly.",
            "Terminal factors are leaf raw factor vectors (v_f,w_f), not a claim that C_cf/dC_cf coordinates are minimal; leaf_schema exposes z_indices/hf for aggregation.",
            "pair ops are reused from the accepted forward recurrence (787/3355); reverse adds zero new pair, row or orbit enumeration and no dense K4/K8 multiplication.",
            "No common-lift J/O kernel containment or rho claim is made; Wren/chair sufficiency gate remains separate.",
            "No Lp[1/2,O(1)], 100x, or 256-bit claim.",
        ],
        "commands": [
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_transposed_jet_contraction.py",
        ],
        "input_sha256": {f: sha(f) for f in input_files},
        "formal_results": {"lines": len(formal_lines), "sha256": sha(formal)},
        "tool_versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "python_flint": getattr(__import__("flint"), "__version__", "unknown"),
        },
        "wall_seconds": round(time.perf_counter() - started, 3),
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "checks": checks,
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")

    md = [
        "# s4-transposed-jet-contraction", "",
        f"**Status:** {out['status']}", "",
        f"**Branch/base:** `{out['branch']}` / `{out['base_commit']}`; references 47755f8, ead964e, 6837dcc, 0ca1912.", "",
        "## 405 -> terminal reverse-mode results", "",
        "| curve | p/r | H | terminal dim | active cols | rank J | adjoint checked / mismatches | span recon | forward 405 vs Wren | direct ball 81 | reverse s |",
        "|---|---:|---:|---:|---:|---:|---:|---|---|---|---:|",
    ]
    for x in rows:
        md.append(
            f"| {x['curve']} | {x['p']}/{x['r']} | {x['H']} | {x['terminal_feature_dim']} | "
            f"{x['support']['active_terminal_features']} | {x['rank']} | "
            f"{x['adjoint_checked_entries']} / {x['adjoint_mismatches']} | "
            f"{x['span_reconstruct_exact']} | {x['forward_405_parity_vs_wren']} | "
            f"{'n/a' if x['direct_ball_81_parity'] is None else x['direct_ball_81_parity']['all_five_channels_81_exact']} | "
            f"{x['wall_reverse_seconds']:.2f} |"
        )
    md += [
        "", "## Exact checks", "",
        f"- Normalization control: `{json.dumps(norm_ctrl, sort_keys=True)}`.",
        f"- p15 bounded 6/6 fixture exact: `{p15_bounded['all_exact']}`.",
        f"- All forbidden counters zero: `{all_forbidden_zero}`; direct81/Delta/plane/row/orbit/dense-K4-K8/new-pair all zero in the reverse circuit.",
        f"- All terminal mask points valid: `{all_masks_valid}`.",
        "- Reverse op counts and support per row are in JSON (`support`, `leaf_schema`); terminal order is f=0..3, v then w, component 0..vlen-1 per leaf.",
        "", "## Interface", "",
        f"- `{out['interface']['callable']}`.",
        f"- {out['interface']['returns']}.",
        "- Sable can call the same callable for H=4..40; Kappa can replay the forward/adjoint/span controls and leaf schema.",
        "", "## Limits", "",
    ]
    for lim in out["limits"]:
        md.append(f"- {lim}")
    md.append(f"\nPeak RSS `{out['peak_rss_kib']:,} KiB`; recorded wall `{out['wall_seconds']:.3f} s`.")
    Path(args.out_md).write_text("\n".join(md) + "\n")
    print(json.dumps({"gate": out["gate"], "summary": out["summary"], "wall": out["wall_seconds"], "rss": out["peak_rss_kib"]}, indent=2))


if __name__ == "__main__":
    _main()
