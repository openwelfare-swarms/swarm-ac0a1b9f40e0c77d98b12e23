#!/usr/bin/env python3
"""Integrated production seam and reference composition for s4-frontier-compose-all.

Active production (independently derived from public (p,A,B,P,Q,r)):
  P. exactly one producer: 6837dcc direct 81-output contraction, or a supplied
     component-sum provider behind the same seam; followed by the fixed hs
     contraction and route invariants.  No second producer is active.

Independent reference probes (run only after the production block freezes and
excluded from the production denominator):
  A. 6837dcc direct 5-channel 81-output contraction:
     declared-ball H=16/40 K4 jet parity and full [0,r)^2 G-invariant output
     subspace contraction, zero orbit representatives, exact D/dD/c/alpha/beta,
     K/B/plane/t_hat/negatives.
  C. 32b71ee zero-representative four-index Delta_n reduction:
     exact digit bijection and exact parity against all three direct sums.
  B. 100538c lifted paired kernel:
     K1/K4 lifted identity, O(r) paired sum W_sum=K4(Xsum tensor Ysum), direct
     paired reference on r<=349, and raw rank/readout obstruction.
  D. Dechirped shift readout interface:
     q^(-t^2) C[t], D/dD tables, explicit contract
       E_i(x,y) := D_i[x+y],
       C_i[x+y] = Q(x)Q(y)q^(2xy) E_i(x,y),
       E_i(x,y) = sum_{k<s} D_i[x+k] L_k[y]
     with optional provider and exact recurrence verification.

Legacy support-orbit, direct-stream, inversion-orbit and full_box_table
fallback paths are instrumented to count zero active calls during production;
legacy probes run only after the production outputs are frozen.  A mismatch
raises, never selects a fallback.  References never feed normalization,
permutation, reconstruction or producer answers.
"""
from __future__ import annotations

import argparse, hashlib, json, platform, resource, sys, time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Optional

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"), str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"), str(ROOT / "src"),
]

import check_formal as cf
import deep_compress_probe as deep
import formal_fseries_full_box as fbf
import geom_e2e_full as full
import s3_b_full_route as route
import s3_scalable_b as sb
import s4_cross_orbit_final_subquadratic as delta
import s4_delta_optimized_circuit as opt
import s4_fseries_cross_orbit as fsx
import s4_jet_direct_output_contraction as direct81
import s4_k4_full_derivative_box as k4
import s4_k4_jet_contraction_fusion as fusion
import s4_k4_stream_noquadratic as stream
import s4_lifted_kernel_separation as lifted

CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    {"name": "larger_p1033_r1087", "p": 1033, "A": 0, "B": 5, "P": (1, 218), "r": 1087, "t": 7},
    {"name": "p16477_r16693", "p": 16477, "A": 0, "B": 2, "P": (14928, 11036), "r": 16693, "t": 7},
]


def _sha256_arr(a: np.ndarray) -> str:
    a = np.ascontiguousarray(np.asarray(a, dtype=np.int64))
    return hashlib.sha256(a.tobytes()).hexdigest()


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---------------- legacy path instrumentation ----------------

class LegacyCounter:
    """Count zero-active legacy calls; full_box_table raises during production."""
    def __init__(self):
        self.active = {
            "legacy_orbit_provider": 0,
            "legacy_direct_stream": 0,
            "legacy_full_box_table": 0,
            "legacy_support_orbit": 0,
            "legacy_route_eval_batch": 0,
        }
        self._orig = {}

    def __enter__(self):
        self._orig = {
            "orbit": k4.route_label_provider,
            "stream": fusion.streamed_full_box_contraction,
            "table": fbf.full_box_table,
            "support": stream.support_route_labels_fast,
            "route_eval": route._eval_labels_batch,
        }
        def orbit(*a, **kw):
            self.active["legacy_orbit_provider"] += 1
            return self._orig["orbit"](*a, **kw)
        def st(*a, **kw):
            self.active["legacy_direct_stream"] += 1
            return self._orig["stream"](*a, **kw)
        def table(*a, **kw):
            self.active["legacy_full_box_table"] += 1
            raise RuntimeError("legacy full_box_table fallback called during production")
        def sup(*a, **kw):
            self.active["legacy_support_orbit"] += 1
            return self._orig["support"](*a, **kw)
        def rev(*a, **kw):
            self.active["legacy_route_eval_batch"] += 1
            return self._orig["route_eval"](*a, **kw)
        k4.route_label_provider = orbit
        fusion.streamed_full_box_contraction = st
        fbf.full_box_table = table
        stream.support_route_labels_fast = sup
        route._eval_labels_batch = rev
        return self

    def __exit__(self, *exc):
        k4.route_label_provider = self._orig["orbit"]
        fusion.streamed_full_box_contraction = self._orig["stream"]
        fbf.full_box_table = self._orig["table"]
        stream.support_route_labels_fast = self._orig["support"]
        route._eval_labels_batch = self._orig["route_eval"]
        return False


# ---------------- dechirped shift interface ----------------

@dataclass
class DechirpedShiftInterface:
    p: int
    r: int
    q: int
    q_inv: int
    Q_t: np.ndarray                    # q^(t^2) for t=0..r-1 (mod p)
    D: np.ndarray                      # D_i[t] = Q(t)^-1 C_i[t], shape (r,3)
    dD: np.ndarray                     # dD_i[t] = Q(t)^-1 dC_i[t]
    frame_sha256: str
    dC_sha256: str
    D_sha256: str
    dD_sha256: str
    q_r_equals_one: bool
    D_periodic_mod_r: bool
    D_equals_Qinv_C_exact: bool
    dD_equals_Qinv_dC_exact: bool
    forms: list[list[int]]
    vmod: list[int]
    wmod: list[int]
    output_selectors: list[Any]
    derivative_convention: str
    Q_definition: str
    E_definition: str
    recurrence: str
    s: Optional[int] = None
    L: Optional[np.ndarray] = None
    dL: Optional[np.ndarray] = None
    s_rank_certified: Optional[bool] = None
    shift_recurrence_exact: Optional[bool] = None
    derivative_recurrence_exact: Optional[bool] = None
    readout_provider: Optional[Callable[..., Any]] = None
    readout_provider_cost: Optional[dict] = None
    readout_status: str = "blocked_no_dechirped_shift_provider"
    readout_outputs: Any = None
    blocking_readout: str = (
        "dechirped shift s and L_k (and an independently costed provider) "
        "are required to convert paired W_sum to unpaired S; paired outputs "
        "alone have no universal linear readout"
    )

    def verify_shift_recurrence(self, s: int, L: np.ndarray,
                                dL: Optional[np.ndarray] = None) -> dict:
        """Verify E_i(x,y)=sum_{k<s} D_i[x+k] L_k[y] for all i,x,y in Z/r."""
        p = self.p; r = self.r
        L = np.asarray(L, dtype=np.int64) % p
        if L.shape != (s, r):
            raise ValueError(f"L shape {L.shape} != ({s},{r})")
        ok = True
        for x in range(r):
            for y in range(r):
                e = self.D[(x + y) % r]
                rhs = np.zeros(3, dtype=np.int64)
                for k in range(s):
                    rhs = (rhs + self.D[(x + k) % r] * int(L[k, y])) % p
                if not np.array_equal(e, rhs):
                    ok = False; break
            if not ok: break
        dok = None
        if dL is not None:
            dL = np.asarray(dL, dtype=np.int64) % p
            if dL.shape != (s, r):
                raise ValueError(f"dL shape {dL.shape} != ({s},{r})")
            dok = True
            for x in range(r):
                for y in range(r):
                    de = self.dD[(x + y) % r]
                    rhs = np.zeros(3, dtype=np.int64)
                    for k in range(s):
                        rhs = (rhs + self.dD[(x + k) % r] * int(L[k, y])
                               + self.D[(x + k) % r] * int(dL[k, y])) % p
                    if not np.array_equal(de, rhs):
                        dok = False; break
                if not dok: break
        # rank of stacked shift matrix [D_i[x+k]] over k for output i/x
        # if s is advertised as rank, it must equal the rank of the shift space.
        M = np.zeros((3 * r, s), dtype=np.int64)
        for i in range(3):
            for x in range(r):
                for k in range(s):
                    M[i * r + x, k] = int(self.D[(x + k) % r, i]) % p
        from flint import nmod_mat
        _, rank = nmod_mat(M.tolist(), p).rref()
        rank_ok = bool(int(rank) == int(s))
        return {"recurrence_exact": bool(ok),
                "derivative_exact": None if dok is None else bool(dok),
                "s": int(s), "L_shape": list(L.shape),
                "shift_matrix_rank": int(rank),
                "s_rank_certified": rank_ok,
                "certificate_ok": bool(ok and (dok is not False) and rank_ok)}

    def summary(self) -> dict:
        return {
            "p": self.p, "r": self.r, "q": self.q, "q_inv": self.q_inv,
            "Q_t_sha256": _sha256_arr(self.Q_t),
            "D_sha256": self.D_sha256, "dD_sha256": self.dD_sha256,
            "frame_sha256": self.frame_sha256, "dC_sha256": self.dC_sha256,
            "q_r_equals_one": self.q_r_equals_one,
            "D_periodic_mod_r": self.D_periodic_mod_r,
            "D_equals_Qinv_C_exact": self.D_equals_Qinv_C_exact,
            "dD_equals_Qinv_dC_exact": self.dD_equals_Qinv_dC_exact,
            "q_definition": "q = C[1,i]/D[1,i] = frame chirp factor (w^3); "
                            "accepts arbitrary q via build_dechirped_shift_interface",
            "Q_definition": self.Q_definition,
            "E_definition": self.E_definition,
            "recurrence": self.recurrence,
            "forms": self.forms, "vmod": self.vmod, "wmod": self.wmod,
            "output_selectors": self.output_selectors,
            "derivative_convention": self.derivative_convention,
            "s": self.s, "L_sha256": None if self.L is None else _sha256_arr(self.L),
            "dL_sha256": None if self.dL is None else _sha256_arr(self.dL),
            "shift_recurrence_exact": self.shift_recurrence_exact,
            "derivative_recurrence_exact": self.derivative_recurrence_exact,
            "s_rank_certified": self.s_rank_certified,
            "readout_provider_cost": self.readout_provider_cost,
            "readout_status": self.readout_status,
            "blocking_readout": self.blocking_readout,
            "nonzero_rows_D": int(np.count_nonzero(np.any(self.D != 0, axis=1))),
            "nonzero_rows_dD": int(np.count_nonzero(np.any(self.dD != 0, axis=1))),
        }


def build_dechirped_shift_interface(p, A, B, P, r, Q=None, q=None,
                                    s=None, L=None, dL=None,
                                    readout_provider=None,
                                    readout_provider_cost=None,
                                    paired_data=None) -> DechirpedShiftInterface:
    """Construct the exact dechirped-shift readout interface.

    C is the periodic chirped frame table; D[t]=q^{-t^2}C[t] is the dechirped
    table.  q defaults to the actual chirp factor C[1]/D[1]=w^3 from the
    periodic frame normalization.  All fields required by the advisor contract
    are materialized; an optional provider can be attached to obtain unpaired
    outputs from paired data without falling back to a plane loop.
    """
    p = int(p); r = int(r)
    C_cf, dC_cf = cf.frames(p, A, B, P, r)
    C = np.array(C_cf, dtype=np.int64) % p
    dC = np.array(dC_cf, dtype=np.int64) % p
    _, D_raw, dD_raw = full._frames_y(p, A, B, P, r)
    D0 = np.array(D_raw, dtype=np.int64) % p
    dD0 = np.array(dD_raw, dtype=np.int64) % p
    if q is None:
        k = next((i for i in range(3) if int(D0[1, i]) % p), None)
        if k is None:
            raise ValueError("cannot derive chirp q from D[1]")
        q = int(C[1, k]) * pow(int(D0[1, k]), -1, p) % p
    q = int(q) % p
    if q == 0:
        raise ValueError("q must be nonzero")
    q_inv = pow(q, -1, p)
    Q_t = np.array([pow(q, t * t, p) for t in range(r)], dtype=np.int64)
    Qinv_t = np.array([pow(q_inv, t * t, p) for t in range(r)], dtype=np.int64)
    D = (Qinv_t[:, None] * C) % p
    dD = (Qinv_t[:, None] * dC) % p
    D_eq = bool(np.array_equal(D, D0))
    dD_eq = bool(np.array_equal(dD, dD0))
    q_r_one = (pow(q, r, p) == 1)
    # periodic extension D[t+r] = q^{-(t+r)^2} C[t] equals D[t] iff q^r=1
    D_periodic = bool(q_r_one)
    ex = sb.extract_B(p, A, P, Q, r) if Q is not None else None
    vmod = [] if ex is None else [int(v) % r for v in ex["vmod"]]
    wmod = [] if ex is None else [int(v) % r for v in ex["wmod"]]
    # output selectors if Q supplied
    selectors = []
    if ex is not None:
        specs = [list(s) for s in (fsx.fusion.specs_from_cols(p, ex["cols"])[:3])]
        selectors = [[list(s[0]), s[1]] for s in specs]
    I = DechirpedShiftInterface(
        p=p, r=r, q=q, q_inv=q_inv, Q_t=Q_t, D=D, dD=dD,
        frame_sha256=_sha256_arr(C), dC_sha256=_sha256_arr(dC),
        D_sha256=_sha256_arr(D), dD_sha256=_sha256_arr(dD),
        q_r_equals_one=q_r_one, D_periodic_mod_r=D_periodic,
        D_equals_Qinv_C_exact=D_eq, dD_equals_Qinv_dC_exact=dD_eq,
        forms=[[vmod, wmod]], vmod=vmod, wmod=wmod,
        output_selectors=selectors,
        derivative_convention="first derivative in frame coordinates; fixed q so dQ=0; dD=Q^{-1} dC",
        Q_definition="Q(t)=q^{t^2} mod p; D_i[t]=Q(t)^{-1}C_i[t]; E_i(x,y)=D_i[(x+y) mod r]",
        E_definition="E_i(x,y)=D_i[(x+y) mod r]; C_i[x+y]=Q(x)Q(y)q^{2xy}E_i(x,y)",
        recurrence="E_i(x,y)=sum_{k=0}^{s-1} D_i[(x+k) mod r] L_k[y]",
    )
    if s is not None and L is not None:
        cert = I.verify_shift_recurrence(int(s), L, dL=dL)
        I.s = int(s); I.L = np.asarray(L, dtype=np.int64) % p
        I.dL = None if dL is None else np.asarray(dL, dtype=np.int64) % p
        I.shift_recurrence_exact = cert["recurrence_exact"]
        I.derivative_recurrence_exact = cert["derivative_exact"]
        I.s_rank_certified = cert["s_rank_certified"]
        if not cert["certificate_ok"]:
            I.readout_status = "blocked_invalid_shift_certificate"
        elif readout_provider is None:
            I.readout_status = "blocked_no_readout_provider"
        else:
            I.readout_provider = readout_provider
            I.readout_provider_cost = readout_provider_cost
            I.readout_outputs = readout_provider(I, paired_data)
            I.readout_status = "provider_returned"
    elif readout_provider is not None and s is None:
        I.readout_provider = readout_provider
        I.readout_provider_cost = readout_provider_cost
        I.readout_status = "blocked_missing_s_L"
    return I


# ---------------- production stages ----------------

def delta_stage(p, A, B, P, Q, r, direct_outputs):
    """Zero-representative Delta_n stage; independent of direct_box construction."""
    t0 = time.perf_counter()
    dsetup = fsx._setup(p, A, B, P, Q, r)
    perm, coeffs, t_norm, n = delta._normalize_directions(
        dsetup["vmod"], dsetup["wmod"], r
    )
    sample = None if r <= 349 else 50000
    bij = delta._verify_digit_bijection(r, t_norm, n, sample=sample)
    if not bij:
        raise AssertionError("digit bijection failed")
    slot_tabs = delta._scale_tables_for_terms(dsetup, perm, coeffs, r)
    # Evaluate all three designated terms independently; do not use direct outputs
    # to choose which terms to evaluate.
    deltas, prep, mon = delta._delta_all_terms(
        slot_tabs, n, r, p, dsetup["nr"], t_norm, terms=None
    )
    vals = [None if d is None else tuple(int(x) for x in d) for d in deltas]
    direct_tuples = [tuple(int(x) for x in v) for v in direct_outputs]
    exact = [vals[i] == direct_tuples[i] for i in range(3)]
    if not all(exact):
        raise AssertionError(f"Delta_n readout mismatch: {vals} vs {direct_tuples}")
    # per-term operation count: 2 carries, 3 Fp2 muls per monomial
    total_terms_mon = int(mon)
    naive_fp2 = 3 * total_terms_mon
    # hyperclique alpha bounds
    n4e = float(n) ** (4.0 - 1.0 / 6144.0)
    return {
        "n_base": int(n), "digit_bijection_verified": bool(bij),
        "bijection_sample": sample,
        "direction_perm": [int(x) for x in perm],
        "direction_scalars": [int(x) for x in coeffs],
        "t_normalized": int(t_norm),
        "delta_values": vals,
        "direct_outputs": direct_tuples,
        "exact_vs_direct_81": exact,
        "all_exact": bool(all(exact)),
        "monomial_terms": total_terms_mon,
        "naive_fp2_muls": int(naive_fp2),
        "naive_fp2_muls_over_r2": float(naive_fp2 / (r * r)),
        "prep_table_entries_formula": int(8 * (n ** 3) * 3),
        "n4_minus_eps_over_r2": n4e / (r * r),
        "two_carries_times_three_terms_n4e_over_r2": 6.0 * n4e / (r * r),
        "wall_seconds": time.perf_counter() - t0,
    }


def optimized_delta_component_provider(p, A, B, P, Q, r, hash_mode=None):
    """Optional Fp component-sum producer: 2ebe194 bucketed 405 circuit.

    This is the first production-shaped provider for the 81 value + 4*81
    derivative component sums.  It derives everything from public
    (p,A,B,P,Q,r), returns original factor order, and records its exact
    counted products.  It is schoolbook > r^2 at finite p15 and is therefore
    a reference/provider seam, not a sub-r^2 claim.
    """
    t0 = time.perf_counter()
    ex = sb.extract_B(p, A, P, Q, r)
    vmod, wmod = ex["vmod"], ex["wmod"]
    perm, coeffs, t_norm, n = opt.normalize_directions(vmod, wmod, r)
    C, dC = cf.frames(p, A, B, P, r)
    tabs = opt.scaled_tables(C, dC, perm, coeffs, r, p)
    mode = hash_mode or ("advisor130" if n == 130 else "pair_b")
    if mode == "advisor130":
        if n != 130:
            raise ValueError("advisor130 hash requires n=130")
        M, G, buckets, hmetrics = opt.build_advisor_hash_130()
    else:
        M, G, buckets, hmetrics = opt.build_generic_hash(n, mode=mode)
    res = opt.compute_405_bucketed(tabs, n, r, p, t_norm, M, G, buckets)
    out_v, out_d = opt.remap_slot_to_orig(
        res["out_val_slot"], res["out_deriv_slot"], perm
    )
    c = res["counts"]
    total = int(c["P"] + c["stage2"] + c["corr"] + c["dot"])
    return {
        "name": f"delta_opt_405_{mode}",
        "field": "Fp",
        "component_sums": (
            np.array(out_v, dtype=np.int64).reshape(81) % p,
            np.array(out_d, dtype=np.int64).reshape(4, 81) % p,
        ),
        "counts": c,
        "fp_mul_ops": total,
        "fp_mul_ops_over_r2": float(total / (r * r)),
        "hash": hmetrics,
        "perm": [int(x) for x in perm],
        "coeffs": [int(x) for x in coeffs],
        "t_norm": int(t_norm),
        "n": int(n),
        "wall_seconds": time.perf_counter() - t0,
    }


def component_provider_box(p, A, B, P, Q, r, t, provider):
    """Run a component-sum provider, then exact hs contraction and invariants."""
    t0 = time.perf_counter()
    rec = provider(p, A, B, P, Q, r)
    t_provider = time.perf_counter() - t0
    if "component_sums" not in rec:
        raise ValueError("component provider must return component_sums")
    box = direct81.direct_box_81(
        p, A, B, P, Q, r, t=t, run_route=False, run_negatives=True,
        include_k=True, return_full_outputs=True,
        component_sums=rec["component_sums"],
    )
    meta = {k: v for k, v in rec.items() if k != "component_sums"}
    meta["provider_wall_seconds"] = float(t_provider)
    if "fp_mul_ops" not in meta:
        for alt in ("fp_mul_ops_total", "total_fp_mul_ops"):
            if alt in meta:
                meta["fp_mul_ops"] = int(meta[alt])
                break
    if "fp_mul_ops" not in meta:
        raise ValueError(
            "component provider must report exact fp_mul_ops "
            "(or fp_mul_ops_total/total_fp_mul_ops)"
        )
    if meta.get("field") not in (None, "Fp"):
        raise ValueError(f"component provider field must be Fp, got {meta.get('field')!r}")
    box["component_provider"] = meta
    return box


def legacy_probe(p, A, B, P, Q, r, direct_box):
    """Probe-only legacy providers, run strictly after production output frozen."""
    out = {"mode": "probe_only_after_production"}
    # 1. 4db063b route reference probe (legacy route eval batch / route)
    t0 = time.perf_counter()
    rr = route._scalable_route(p, A, B, P, Q, r, fast_norm_w=route.fast_norm_w)
    direct_D = direct_box.get("D_total")
    direct_dD = direct_box.get("dD_total")
    out["route_reference"] = {
        "route_ok": bool(rr["ok"]),
        "route_eq_ok": bool(rr["eq_ok"]),
        "c_exact": bool(tuple(direct_box["c"]) == tuple(rr["_c"])),
        "alpha_exact": bool(tuple(direct_box["alpha"]) == tuple(rr["_alpha"])),
        "beta_exact": bool(tuple(direct_box["beta"]) == tuple(rr["_beta"])),
        "D_exact": None if direct_D is None else bool(
            [tuple(v) for v in direct_D] == [tuple(v) for v in rr["_D"]]
        ),
        "dD_exact": None if direct_dD is None else bool(
            [[tuple(v) for v in row] for row in direct_dD]
            == [[tuple(rr["_dD"][k][dd]) for k in range(81)] for dd in range(4)]
        ),
        "wall_seconds": time.perf_counter() - t0,
    }
    # 2. legacy inversion-orbit provider (k4.route_label_provider)
    t0 = time.perf_counter()
    orb = k4.route_label_provider(p, A, B, P, Q, r, chunk=min(262144, max(1, (r * r + 1) // 2)))
    out["legacy_orbit_provider"] = {
        "all_exact": bool(
            tuple(direct_box["c"]) == tuple(orb["c"])
            and tuple(direct_box["alpha"]) == tuple(orb["alpha"])
            and tuple(direct_box["beta"]) == tuple(orb["beta"])
        ),
        "support_points": int(orb.get("support_points", 0)),
        "wall_seconds": time.perf_counter() - t0,
    }
    # 3. legacy support-orbit provider (str² fast support contraction)
    t0 = time.perf_counter()
    sup = stream.support_route_labels_fast(p, A, B, P, Q, r, verify_transforms=False)
    out["legacy_support_orbit"] = {
        "all_exact": bool(
            tuple(direct_box["c"]) == tuple(sup["c"])
            and tuple(direct_box["gcomp"]) == tuple(sup["gcomp"])
            and tuple(direct_box["g1"]) == tuple(sup["g1"])
        ),
        "support_orbits": int(sup.get("support_orbits", 0)),
        "wall_seconds": time.perf_counter() - t0,
    }
    # 4. legacy direct-stream provider (ead964e stream)
    t0 = time.perf_counter()
    F, hs, hsv = fusion.setup_hs(p, A, B)
    ex = sb.extract_B(p, A, P, Q, r)
    specs = list(fusion.specs_from_cols(p, ex["cols"])[:3])
    old = fusion.streamed_full_box_contraction(
        p, A, B, P, r, specs, F, hs, ex["vmod"], ex["wmod"], return_stats=True
    )
    old_totals = [tuple(int(x) for x in row) for row in old[0]]
    out["legacy_direct_stream"] = {
        "all_exact": bool(
            old_totals[0] == tuple(direct_box["c"])
            and old_totals[1] == tuple(direct_box["gcomp"])
            and old_totals[2] == tuple(direct_box["g1"])
        ),
        "stats": old[1],
        "wall_seconds": time.perf_counter() - t0,
    }
    return out


def run_curve(curve, *, include_ball=True, include_delta=True,
              include_paired=True, include_legacy_probe=True,
              dechirped_provider=None, dechirped_provider_cost=None,
              s=None, L=None, dL=None, include_paired_direct_ref=False,
              component_provider=None, include_direct81_reference=False):
    name = curve["name"]; p = int(curve["p"]); A = int(curve["A"]); B = int(curve["B"])
    P = curve["P"]; r = int(curve["r"]); t = int(curve["t"])
    Q = full._ec_mul_fp(p, A, t, P)
    t0 = time.perf_counter()
    # Production block: exactly one active 405-sum producer (direct81 scan or
    # an explicitly supplied component provider) plus its mandatory hs
    # contraction and route invariants.  All independent references below run
    # after this block freezes.
    t_prod = time.perf_counter()
    with LegacyCounter() as lc:
        if component_provider is None:
            box = direct81.direct_box_81(
                p, A, B, P, Q, r, t=t, run_route=False, run_negatives=True,
                include_k=True, return_full_outputs=True
            )
            provider_name = "direct81_box_81"
            provider_fp = 0
            box_stage_fp = int(box["fp_mul_ops_total"])
            box_index_fp = int(box["fp_mul_ops_index_mod_r"])
        else:
            box = component_provider_box(
                p, A, B, P, Q, r, t, component_provider
            )
            provider_name = str(box["component_provider"].get("name", "custom_provider"))
            provider_fp = int(box["component_provider"].get("fp_mul_ops", 0))
            box_stage_fp = int(box["fp_mul_ops_total"])
            box_index_fp = 0
        active_counts = dict(lc.active)
    production_wall = time.perf_counter() - t_prod
    if not all(v == 0 for v in active_counts.values()):
        raise AssertionError(f"active legacy calls nonzero: {active_counts}")
    # Freeze production outputs and counts before any reference probe runs.
    production_frozen = {
        "provider": provider_name,
        "provider_fp_mul_ops": int(provider_fp),
        "box_fp_mul_ops_box": int(box["fp_mul_ops_box"]),
        "box_fp_mul_ops_index_mod_r": int(box["fp_mul_ops_index_mod_r"]),
        "box_contraction_fp2_muls": int(box["fp_mul_ops_contract81"]) // 5,
        "box_contraction_counter_units": int(box["fp_mul_ops_contract81"]),
        "box_fp_mul_ops_total": int(box["fp_mul_ops_total"]),
        "active_legacy_counts": dict(active_counts),
        "output_commitment_sha256": hashlib.sha256(
            json.dumps({
                "D_total": box.get("D_total"),
                "dD_total": box.get("dD_total"),
                "c": list(box.get("c", [])),
                "alpha": list(box.get("alpha", [])),
                "beta": list(box.get("beta", [])),
                "t_hat": box.get("t_hat"),
                "fp_mul_ops_total": int(box["fp_mul_ops_total"]),
                "provider_counts": box.get("component_provider", {}).get("counts"),
            }, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest(),
    }

    # Independent reference probes after production outputs are frozen.
    t_ref = time.perf_counter()
    balls = []
    if include_ball:
        balls = [direct81.direct_ball_jet_81(p, A, B, P, Q, r, H) for H in (16, 40)]
    direct81_reference = None
    if component_provider is not None and include_direct81_reference:
        refbox = direct81.direct_box_81(
            p, A, B, P, Q, r, t=t, run_route=False, run_negatives=True,
            include_k=True, return_full_outputs=True,
        )
        direct81_reference = {
            "S81_exact": bool(list(box.get("S81", [])) == list(refbox.get("S81", []))),
            "Sd81_exact": bool(list(box.get("Sd81", [])) == list(refbox.get("Sd81", []))),
            "D_dD_exact": bool(
                box.get("D_total") == refbox.get("D_total")
                and box.get("dD_total") == refbox.get("dD_total")
            ),
            "c_exact": bool(tuple(box["c"]) == tuple(refbox["c"])),
            "alpha_exact": bool(tuple(box["alpha"]) == tuple(refbox["alpha"])),
            "beta_exact": bool(tuple(box["beta"]) == tuple(refbox["beta"])),
            "fp_mul_ops_total": int(refbox["fp_mul_ops_total"]),
            "wall_seconds": float(refbox["wall_seconds"]),
        }
        if not all(direct81_reference[k] for k in
                   ("S81_exact", "Sd81_exact", "D_dD_exact", "c_exact", "alpha_exact", "beta_exact")):
            raise AssertionError(f"direct81 reference parity failed: {name}")
    delta_res = None
    if include_delta:
        delta_res = delta_stage(
            p, A, B, P, Q, r,
            [box["c"], box["gcomp"], box["g1"]],
        )
    paired_res = None
    if include_paired:
        paired_res = lifted.run_curve(
            curve, direct_paired=(r <= 349), raw_ranks=(r <= 73)
        )
    dech_res = build_dechirped_shift_interface(
        p, A, B, P, r, Q=Q, s=s, L=L, dL=dL,
        readout_provider=dechirped_provider,
        readout_provider_cost=dechirped_provider_cost,
        paired_data=paired_res,
    )
    paired_direct_ref = None
    if include_paired_direct_ref:
        paired_direct_ref = paired_direct_probe(p, A, B, P, Q, r)
    # Legacy probe strictly after production counters frozen.
    probe_res = None
    if include_legacy_probe and r <= 1087:
        probe_res = legacy_probe(p, A, B, P, Q, r, box)
    reference_wall = time.perf_counter() - t_ref
    # Readout / invariant parity summary
    ball40 = next((b for b in balls if b["cutoff_H"] == 40), None)
    ball_exact = bool(ball40 and ball40["all_five_channels_81_exact"])
    inv_parity = {
        "declared_ball_H40_keys_21": None if not include_ball
        else bool(ball40 and ball40["support_keys"] == 21),
        "declared_ball_H40_exact": None if not include_ball else ball_exact,
        "declared_ball_H16_exact": None if not include_ball
        else bool(balls and balls[0]["all_five_channels_81_exact"]),
        "K_rank_323": bool(box["K_rank"] == 323),
        "K_rows_328": bool(box["K_rows"] == 328),
        "B_orthogonal": bool(box["B_orthogonal"]),
        "plane_witness": box["plane_witness"],
        "t_hat": box["t_hat"],
        "t_hat_matches_t": box["t_hat_matches_t"],
        "t_hat_point_eq_Q": box["t_hat_point_eq_Q"],
        "D_analytic_equal": box["D_analytic_equal"],
        "neg_omit_origin": box["negative_omit_origin_detected"],
        "neg_corrupt_component": box["negative_corrupt_component_detected"],
        "neg_wrong_label": box["negative_wrong_label_detected"],
        "neg_vmod_shift": box["negative_vmod_shift_detected"],
    }
    route_probe_parity = None if probe_res is None else probe_res.get("route_reference")
    # Production invariants must fail rather than select a fallback.
    if include_ball and not (ball_exact and ball40 and ball40["support_keys"] == 21
                             and balls and balls[0]["all_five_channels_81_exact"]):
        raise AssertionError(f"declared ball parity failed: {name}")
    if not (box["K_rank"] == 323 and box["K_rows"] == 328
            and box["B_orthogonal"] and box["plane_witness"] is not None
            and box["t_hat_matches_t"] and box["t_hat_point_eq_Q"]
            and box["D_analytic_equal"]
            and box["negative_omit_origin_detected"]
            and box["negative_corrupt_component_detected"]
            and box["negative_wrong_label_detected"]):
        raise AssertionError(f"producer invariants failed: {name}")
    if delta_res is not None and not delta_res["all_exact"]:
        raise AssertionError(f"Delta_n parity failed: {name}")
    if all(v == 0 for v in active_counts.values()) is False:
        raise AssertionError(f"active legacy calls nonzero: {name} {active_counts}")
    # Selected production sections (drop full arrays from JSON-ready summary copy)
    box_json = {k: v for k, v in box.items()
                if k not in ("D_total", "dD_total", "S81", "Sd81")}
    production_total_fp = int(provider_fp + box_stage_fp + box_index_fp)
    out = {
        "name": name, "p": p, "A": A, "B": B, "P": list(P), "r": r, "t": t,
        "r2": r * r,
        "production_path": [
            provider_name,
            "hs_contraction_and_route_invariants",
            "dechirped_shift_interface (provider-blocked)",
        ],
        "reference_probe_path": [
            "declared_ball_H16_H40",
            "delta_n_zero_representative",
            "paired_lifted_kernel",
            "direct81_full_box (when provider != direct81)",
            "legacy_probe_only",
        ],
        "production_provider": provider_name,
        "production_frozen": production_frozen,
        "production_wall_seconds": float(production_wall),
        "reference_probe_wall_seconds": float(reference_wall),
        "declared_balls": balls,
        "direct81_box": box_json,
        "direct81_reference": direct81_reference,
        "delta_n": delta_res,
        "paired_lifted": paired_res,
        "paired_direct_full_probe": paired_direct_ref,
        "dechirped_shift": dech_res.summary(),
        "legacy_active_counters": active_counts,
        "legacy_probe_only": probe_res,
        "route_reference_probe": route_probe_parity,
        "invariant_parity": inv_parity,
        "readout_parity": {
            "delta_vs_direct81_exact": None if delta_res is None else delta_res["all_exact"],
            "direct81_D_analytic_equal": bool(box["D_analytic_equal"]),
            "route_reference_c_alpha_beta_D_dD": None if route_probe_parity is None else route_probe_parity,
            "paired_direct_exact": None if paired_res is None else paired_res.get("direct_paired_exact"),
            "paired_lifted_identity_exact": None if paired_res is None else paired_res.get("lifted_value_identity_exact"),
            "paired_to_unpaired_universal_readout": False,
            "paired_readout_blocking": "dechirped shift s,L/provider required; paired rank counterexample p103/r17 13->14",
        },
        "total_work": {
            "production_provider": provider_name,
            "production_provider_fp_mul_ops": int(provider_fp),
            "production_box_contraction_fp_mul_ops": int(box_stage_fp),
            "production_box_index_mod_r_fp_mul_ops": int(box_index_fp),
            "production_total_fp_mul_ops": production_total_fp,
            "production_total_over_r2": float(production_total_fp / (r * r)),
            "production_hs_contraction_fp2_muls": int(box["fp_mul_ops_contract81"]) // 5,
            "production_reconciled_fp_karatsuba_muls_if_Fp_provider": (
                int(provider_fp + box_index_fp + int(box["fp_mul_ops_box"])
                    + 3 * (int(box["fp_mul_ops_contract81"]) // 5))
                if (component_provider is None
                    or box.get("component_provider", {}).get("field") in (None, "Fp"))
                else None
            ),
            "production_duplicate_contraction_calls": 0,
            "production_selected_producer_count": 1,
            "direct81_fp_mul_box": int(box["fp_mul_ops_box"]),
            "direct81_fp_mul_index_mod_r": int(box["fp_mul_ops_index_mod_r"]),
            "direct81_fp_mul_contract81": int(box["fp_mul_ops_contract81"]),
            "direct81_fp_mul_total": int(box["fp_mul_ops_total"]),
            "direct81_fp_mul_total_over_r2": float(box["fp_mul_ops_total"] / (r * r)),
            "direct81_38r2_plus_27540": bool(
                component_provider is None and r > 349
                and box["fp_mul_ops_total"] == 39 * r * r + 27540
            ),
            "direct81_47r2_plus_27540_including_index": bool(
                component_provider is None and r > 349
                and production_total_fp == 47 * r * r + 27540
            ),
            "delta_naive_fp2_muls": None if delta_res is None else delta_res["naive_fp2_muls"],
            "delta_naive_fp2_over_r2": None if delta_res is None else delta_res["naive_fp2_muls_over_r2"],
            "paired_total_lifted_muls": None if paired_res is None else paired_res["total_lifted_muls"],
            "paired_lifted_over_39r2": None if paired_res is None else paired_res["ratio_lifted_to_39r2"],
            "ball_H16_fp_mul_ops": balls[0]["fp_mul_ops_jet_contraction"] if balls else None,
            "ball_H40_fp_mul_ops": ball40["fp_mul_ops_jet_contraction"] if ball40 else None,
            "legacy_probe_counts": "separate (not active production)",
            "reference_probes_excluded_from_production": True,
            "full_route_100x_claim": False,
            "full_route_100x_blocker": (
                "production producer is direct81 39r^2+const unless a sub-r^2 "
                "mixed-cut provider is supplied; reference Delta/ball/paired "
                "stages are excluded from production denominator; unpaired "
                "readout remains blocked"
            ),
            "no_sub_r2_lp_256_claim": True,
        },
        "wall_seconds": time.perf_counter() - t0,
    }
    return out


def _shift_certificate_control():
    """Synthetic valid recurrence and negative mutation control for verifier."""
    p, r, s = 101, 7, 1
    D = np.ones((r, 3), dtype=np.int64)
    dD = np.ones((r, 3), dtype=np.int64)
    L = np.ones((s, r), dtype=np.int64)
    I = DechirpedShiftInterface(
        p=p, r=r, q=1, q_inv=1, Q_t=np.ones(r, dtype=np.int64),
        D=D, dD=dD, frame_sha256="synthetic", dC_sha256="synthetic",
        D_sha256="synthetic", dD_sha256="synthetic",
        q_r_equals_one=True, D_periodic_mod_r=True,
        D_equals_Qinv_C_exact=True, dD_equals_Qinv_dC_exact=True,
        forms=[], vmod=[], wmod=[], output_selectors=[],
        derivative_convention="fixed", Q_definition="Q=1",
        E_definition="E_i(x,y)=D_i[(x+y) mod r]",
        recurrence="E_i(x,y)=sum_k D_i[x+k] L_k[y]",
    )
    good = I.verify_shift_recurrence(s, L)
    Lbad = L.copy(); Lbad[0, 0] = 2
    bad = I.verify_shift_recurrence(s, Lbad)
    dL = np.zeros((s, r), dtype=np.int64)
    good_d = I.verify_shift_recurrence(s, L, dL=dL)
    dLbad = dL.copy(); dLbad[0, 0] = 1
    bad_d = I.verify_shift_recurrence(s, L, dL=dLbad)
    # s=2 with rank-one stacked matrix still satisfies the recurrence, but must
    # fail the rank certificate because s is advertised as the rank.
    L2 = np.zeros((2, r), dtype=np.int64); L2[0] = L[0]
    rank_bad = I.verify_shift_recurrence(2, L2)
    return {
        "valid_recurrence": good,
        "mutated_L_rejected": bool(not bad["recurrence_exact"]),
        "valid_derivative": good_d,
        "mutated_dL_rejected": bool(not bad_d["derivative_exact"]),
        "rank_mismatch_rejected": bool(
            rank_bad["recurrence_exact"] and not rank_bad["s_rank_certified"]
            and not rank_bad["certificate_ok"]
        ),
    }

def _compute_lifted_W(p, A, B, P, Q, r):
    C, dC = cf.frames(p, A, B, P, r)
    C = np.array(C, dtype=np.int64) % p
    ex = sb.extract_B(p, A, P, Q, r)
    vmod, wmod = ex["vmod"], ex["wmod"]
    Kfast, K_rank, K_rows, _ = deep.fast_k(p, A, B)
    K = np.array(Kfast, dtype=np.int64).reshape(3, 3, 6, 6) % p
    X = np.zeros((6, 6, 6, 6), dtype=np.int64)
    Y = np.zeros((6, 6, 6, 6), dtype=np.int64)
    for h in range(r):
        vs = [lifted.V2(C[(h * int(vmod[f])) % r], p) for f in range(4)]
        T = vs[0]
        for f in range(1, 4):
            T = np.multiply.outer(T, vs[f]) % p
        X = (X + T) % p
    for j in range(r):
        vs = [lifted.V2(C[(j * int(wmod[f])) % r], p) for f in range(4)]
        T = vs[0]
        for f in range(1, 4):
            T = np.multiply.outer(T, vs[f]) % p
        Y = (Y + T) % p
    return lifted.K4_apply(K, X, Y, p), C, vmod, wmod


def _direct_paired_fast(p, A, B, P, Q, r, chunk=100000):
    C, _ = cf.frames(p, A, B, P, r)
    C = np.array(C, dtype=np.int64) % p
    ex = sb.extract_B(p, A, P, Q, r)
    v = np.array([int(x) % r for x in ex["vmod"]], dtype=np.int64)
    w = np.array([int(x) % r for x in ex["wmod"]], dtype=np.int64)
    W = np.zeros((81, 81), dtype=np.int64)
    r2 = r * r
    for start in range(0, r2, chunk):
        end = min(r2, start + chunk); N = end - start
        idx = np.arange(start, end, dtype=np.int64)
        h = idx // r; j = idx % r
        us1 = np.stack([(h * v[f] + j * w[f]) % r for f in range(4)], axis=1)
        us2 = np.stack([(h * v[f] - j * w[f]) % r for f in range(4)], axis=1)
        C1 = C[us1]; C2 = C[us2]
        T1 = C1[:, 0]; T2 = C2[:, 0]
        for f in range(1, 4):
            T1 = (T1[:, :, None] * C1[:, f][:, None, :] % p).reshape(N, -1)
            T2 = (T2[:, :, None] * C2[:, f][:, None, :] % p).reshape(N, -1)
        assert N * (p ** 2) < (1 << 53), "float64 dot guard failed"
        D = T1.astype(np.float64).T @ T2.astype(np.float64)
        W = (W + np.rint(D).astype(np.int64) % p) % p
    return W


def paired_direct_probe(p, A, B, P, Q, r, chunk=100000):
    t0 = time.perf_counter()
    Wl, _, _, _ = _compute_lifted_W(p, A, B, P, Q, r)
    tl = time.perf_counter() - t0
    t1 = time.perf_counter()
    Wd = _direct_paired_fast(p, A, B, P, Q, r, chunk=chunk)
    td = time.perf_counter() - t1
    return {
        "mode": "full_81x81_W_direct_vs_W_lift",
        "r": r, "chunk": int(chunk),
        "exact_81x81_equal": bool(np.array_equal(Wl % p, Wd % p)),
        "W_lifted_sha256": _sha256_arr(Wl % p),
        "W_direct_sha256": _sha256_arr(Wd % p),
        "nonzero_W_lifted": int(np.count_nonzero(Wl % p)),
        "nonzero_W_direct": int(np.count_nonzero(Wd % p)),
        "lifted_wall_seconds": float(tl),
        "direct_wall_seconds": float(td),
        "max_dot_guard_safe": bool(chunk * (p ** 2) < (1 << 53)),
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
    }

def main():
    started = time.perf_counter()
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-frontier-compose-all.json"))
    ap.add_argument("--out-md", default=None)
    ap.add_argument("--include-p15", action="store_true")
    ap.add_argument("--only-p15", action="store_true")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--no-legacy-probe", action="store_true")
    ap.add_argument("--paired-direct-ref", action="store_true")
    ap.add_argument("--paired-direct-only", action="store_true")
    ap.add_argument("--chunk", type=int, default=100000)
    ap.add_argument("--curves", default="")
    args = ap.parse_args()
    if args.only_p15:
        curves = [c for c in CURVES if c["r"] > 1087]
    else:
        curves = [c for c in CURVES if c["r"] <= 1087 or args.include_p15]
    if args.curves:
        names = set(args.curves.split(","))
        curves = [c for c in CURVES if c["name"] in names]
    if args.quick:
        curves = curves[:2]
    if args.paired_direct_only:
        probed = []
        for c in curves:
            p = int(c["p"]); A = int(c["A"]); B = int(c["B"]); r = int(c["r"]); t = int(c["t"])
            Q = full._ec_mul_fp(p, A, t, c["P"])
            row = paired_direct_probe(p, A, B, c["P"], Q, r, chunk=args.chunk)
            row["name"] = c["name"]
            probed.append(row)
        out = {"gate": "s4-frontier-compose-all-paired-direct-probe",
               "rows": probed, "wall_seconds": time.perf_counter() - started,
               "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)}
        Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
        print(json.dumps(out, indent=2))
        return
    rows = [run_curve(c, include_legacy_probe=(not args.no_legacy_probe),
                      include_paired_direct_ref=args.paired_direct_ref)
            for c in curves]
    out = {
        "gate": "s4-frontier-compose-all",
        "status": (
            "Supported, not verified: one active producer (direct81 or a "
            "supplied component-sum provider) followed by exact hs contraction; "
            "32b71ee Delta_n, 100538c paired kernel, declared balls, direct81 "
            "reference and legacy providers run after the production freeze and "
            "are excluded from the production denominator.  Exact p19..p15 "
            "(with --include-p15) 21-key/K/B/plane/t_hat/negatives and "
            "Delta_vs_producer parity; no duplicate active contraction; no "
            "component-only 100x or sub-r^2/Lp/256-bit claim."
        ),
        "operation_model": (
            "exact F_p/F_p2; production derives independently from "
            "(p,A,B,P,Q,r). Exactly one producer (direct81 G-invariant pivot "
            "scan or a component-sum provider) supplies the 405 base-field sums; "
            "the fixed hs contraction and route invariants are mandatory "
            "post-processing. Delta_n, paired kernel, balls, direct81 reference "
            "and legacy providers run only after production commitments/counters "
            "freeze; mismatch raises, never selects fallback."
        ),
        "rows": rows,
        "legacy_contract": {
            "probe_only_paths": [
                "k4.route_label_provider (inversion-orbit 636907b)",
                "fusion.streamed_full_box_contraction (ead964e direct stream)",
                "fbf.full_box_table (fallback table; raises if called active)",
                "stream.support_route_labels_fast (old support-orbit path)",
                "route._eval_labels_batch (legacy route evaluator)",
            ],
            "active_calls_must_be_zero": True,
            "mismatch_policy": "raise; no fallback producer",
        },
        "dechirped_shift_contract": {
            "q": "q in F_p^* (extension field allowed by interface); default q=C[1]/D[1]=chirp factor",
            "D": "D_i[t]=q^{-t^2} C_i[t]; dD_i[t]=q^{-t^2} dC_i[t] (fixed q -> dQ=0)",
            "E": "E_i(x,y)=D_i[(x+y) mod r]; C_i[x+y]=Q(x)Q(y)q^{2xy}E_i(x,y)",
            "recurrence": "E_i(x,y)=sum_{k=0}^{s-1} D_i[(x+k) mod r] L_k[y]",
            "required_certificate": [
                "D and dD exact; q^r=1 for periodic extension (record actual flag)",
                "E recurrence for every i,x,y in Z/r; derivative relation including dL",
                "s is rank of stacked shift matrix, not merely factor width",
                "explicit independently costed provider; absent/invalid -> blocked, no direct evaluation",
            ],
        },
        "advisor_preflight": {
            "status": "transport_ok_technical_advice",
            "provider": "codex", "model": "gpt-6.3-astra",
            "protocol": "official CODEX_HOME=/home/majorplayer/.codex, clean scratch git repo /tmp/advisor-compose-all-scratch, pure finite-ring algebra",
            "evidence": "reports/s4-frontier-compose-all-advisor.txt",
            "advice_summary": (
                "Composition sound as exact producer with independent verification "
                "stages, not a faster unpaired algorithm. P6-High checks: (A)/(C) "
                "parity on identically normalized coordinate sums including derivative "
                "slots and F_p2 vanishing components; (B) parity must be against "
                "W_direct=sum T(h,j)⊗T(h,-j), not S⊗S; neither reference may consume "
                "producer answers; legacy calls strictly after production freeze. "
                "Dechirped shift contract requires q,D,dD,E,periodicity, recurrence "
                "E_i(x+y)=sum_{k<s}D_i[x+k]L_k[y] for all i,x,y, derivative certificate "
                "with dL, rank certificate for s, and an independently costed provider; "
                "absent/invalid provider means blocked. Even s=o(r) is insufficient due "
                "s^4 expansion and residual q^{2hj sum a_f b_f}; witness p=103,r=17 "
                "shows width 1 can still have full plane rank 17. No full-route 100x claim."
            ),
        },
        "limits": [
            "Production is exactly one producer plus hs contraction and route invariants; Delta_n, balls, paired kernel, direct81 reference and legacy probes are post-freeze references and excluded from production_total_fp_mul_ops.",
            "p15 legacy probes and 4db063b route comparator are skipped for runtime; ball H16/H40, direct81/Delta/producer D_analytic/K/B/plane/t_hat/negatives and parity are recorded.",
            "Paired direct reference W_direct is executed for r<=349; separate full 81x81 W_direct probes are recorded for p1087 (chunk 200000, 4.887s) and p15 (chunk 200000, 876.564s) in reports/s4-frontier-compose-all.json.",
            "Dechirped shift interface is exact D/dD/q and recurrence contract; no s,L/provider is supplied yet, so unpaired readout remains blocked and q^r!=1 means D periodic extension needs an explicit provider/period decision.",
            "External readout probe 6f57c07 finds full shift rank s=r on geometric frames p19/r13, p37/r31, p67/r73, p313/r349 (q=1 and primitive r-th roots) and p1033/r1087 (q=1), so the dechirped-shift readout is blocked on actual frames; p15 shift matrix was not bounded in that probe.",
            "Advisor P6-High recommendation: full derivative recurrence certificate remains open until a provider is supplied; no component-only 100x or Lp/256-bit claim.",
        ],
        "integrated_falsifiers": {
            "non_square_r17_n5_digit_coverage": {
                "r": 17, "n": 5, "pairs": 17 * 17,
                "exact_bijection": bool(delta._verify_digit_bijection(17, 0, 5, sample=None)),
            },
            "readout_counterexample_p103_r17": lifted.readout_counterexample(),
            "shift_certificate_control": _shift_certificate_control(),
            "lifted_6561_direct_parity": [
                {"name": x["name"], "r": x["r"],
                 "direct_paired_exact": x["readout_parity"]["paired_direct_exact"],
                 "lifted_identity_exact": x["readout_parity"]["paired_lifted_identity_exact"]}
                for x in rows
            ],
            "production_isolation": {
                "all_active_legacy_zero": all(
                    all(v == 0 for v in x["legacy_active_counters"].values())
                    for x in rows
                ),
                "legacy_probes_after_production_only": all(
                    x["legacy_probe_only"] is None or
                    x["legacy_probe_only"].get("mode") == "probe_only_after_production"
                    for x in rows
                ),
            },
        },
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
            "scripts/s4_frontier_compose_all.py --include-p15 "
            "--out-json reports/s4-frontier-compose-all.json"
        ),
        "seed": None,
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__,
                          "python_flint": "0.9.0"},
        "input_sha256": {
            "scripts/s4_frontier_compose_all.py": _sha256(Path(__file__)),
            "scripts/s4_cross_orbit_final_subquadratic.py": _sha256(ROOT / "scripts" / "s4_cross_orbit_final_subquadratic.py"),
            "scripts/s4_lifted_kernel_separation.py": _sha256(ROOT / "scripts" / "s4_lifted_kernel_separation.py"),
            "scripts/s4_jet_direct_output_contraction.py": _sha256(ROOT / "scripts" / "s4_jet_direct_output_contraction.py"),
            "scripts/s3_b_full_route.py": _sha256(ROOT / "scripts" / "s3_b_full_route.py"),
        },
        "wall_seconds": time.perf_counter() - started,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({
        "rows": [{
            "name": x["name"], "r": x["r"],
            "ball40_exact": x["invariant_parity"]["declared_ball_H40_exact"],
            "keys21": x["invariant_parity"]["declared_ball_H40_keys_21"],
            "K": [x["direct81_box"]["K_rank"], x["direct81_box"]["K_rows"]],
            "t_hat": x["invariant_parity"]["t_hat"],
            "delta_exact": None if x["delta_n"] is None else x["delta_n"]["all_exact"],
            "delta_naive_over_r2": None if x["delta_n"] is None else round(x["delta_n"]["naive_fp2_muls_over_r2"], 3),
            "paired_direct": x["readout_parity"]["paired_direct_exact"],
            "legacy_active": x["legacy_active_counters"],
            "D_analytic": x["invariant_parity"]["D_analytic_equal"],
            "wall": round(x["wall_seconds"], 2),
        } for x in rows],
        "wall_seconds": round(out["wall_seconds"], 2),
        "peak_rss_kib": out["peak_rss_kib"],
    }, indent=2))


if __name__ == "__main__":
    main()
