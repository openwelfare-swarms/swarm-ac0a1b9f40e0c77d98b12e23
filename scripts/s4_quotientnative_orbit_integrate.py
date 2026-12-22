#!/usr/bin/env python3
"""Public vertical-route integration of Wren 36e5d18 diagonal-orbit fullbox.

This driver checks:
  * full_box p19..p313 exact 405/all-21/DdD/K/Bplane/t_hat parity against the
    accepted direct-lift route hashes, with plane_pairs=0 and honest r^2
    representative-discovery / expanded-member counters;
  * p15 exact orbit-count classification (tensor skipped);
  * small-p ball H16/H40 preservation against an independent direct-lift ball
    summation;
  * 64-bit object-safe ball H16/H40 exactness against the same direct-lift
    reference, including wide canonical output hashing;
  * diagonal-symmetry group/D-cocycle invariants and negative controls.

No 100x, sub-r^2, Lp, or rho claim is made.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import resource
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import s4_quotientnative_vertical_route as qn
import s4_quotientnative_state_provider as sprov
import s4_quotientnative_fullbox_contract as fbc
import geom_e2e_full as full

MASKS = ((0, 0), (0, 1), (1, 0), (1, 1))
MU = {m: m[0] + m[1] for m in MASKS}
SHIFT_FORMS = ((1, 0), (0, 1), (1, 1), (1, 2))

CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7,
     "accepted_fullbox_sha": "c0367c10a507cf911e4876bed6ee571a752978791bdbf4ac347181f072e82f61"},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12,
     "accepted_fullbox_sha": "23b1fbcfa6e5f3a5eccfe8ba6d4ab1888de51e6b9b7b8f20856b94087bf9d12c"},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3,
     "accepted_fullbox_sha": "0cf4df9dc8949921a55d22f0e664d3538511d8615b18eda6b06e0a5031dd5fb6"},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17,
     "accepted_fullbox_sha": "26326bb649ba2fc9062409ea310b40ece29b8433db5c40d9535229842e78b6c8"},
    {"name": "p15_p16477_r16693", "p": 16477, "A": 0, "B": 2, "P": (14928, 11036), "r": 16693, "t": 7,
     "accepted_fullbox_sha": None},
]

FIX64 = {
    "name": "s3_64bit_fixture", "p": 9223372037854778803, "A": 0, "B": 2,
    "r": 9223372043186831161,
    "P": (2956600822393573338, 6122711628536858124),
    "Q": (4020367408607334044, 2958899958361699228),
}
EXPECTED_64_PAYLOAD = {
    16: "1e88175317a036a076772ef7a7bbcafb2ce6202c87fb9ec705160007ccdcbaab",
    40: "b01e1886b447e83afb3195effaaf35404b03951dc801a18bd953ffebb5520757",
}


def direct_ball_405(p, A, B, P, Q, r, H):
    """Independent direct-lift ball sum (bypasses fusion/KD/block normalization)."""
    lift = qn.qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
    dt = qn.jm._dtype_for_p(p)
    out = [np.zeros(81, dtype=dt) for _ in range(5)]
    for mask in MASKS:
        bnd = math.isqrt(MU[mask] + H)
        ranges = [[x for x in range(-bnd, bnd + 1) if x % 2 == mask[i]] for i in range(2)]
        raw = {}
        for u1 in ranges[0]:
            for u2 in ranges[1]:
                t = u1 * u1 + u2 * u2 - MU[mask]
                if t > H:
                    continue
                idx = lift.plane_idx(u1, u2)
                facs = []
                for f in range(4):
                    Fv, dFv = lift._fdual(*idx[f])
                    hf = (SHIFT_FORMS[f][0] * u1 + SHIFT_FORMS[f][1] * u2) % p
                    # cf.labels(1) order is [z,y,x]; match frame_monomials(1).
                    v = tuple(int(Fv[k]) % p for k in (2, 1, 0))
                    w = tuple((int(dFv[k]) % p) * hf % p for k in (2, 1, 0))
                    facs.append((v, w))
                raw.setdefault((t, u1 + u2), []).append((1, tuple(facs)))
        for terms in raw.values():
            jets = qn.jm.normalize_jets(terms, p)
            mats = qn.jm.materialize_jets(jets, 81, p)
            for c in range(5):
                out[c] = (out[c] + mats[c]) % p
    return np.concatenate(out)


def check_orbit_invariants(p, r, syms, reps, materialize):
    mults = [int(c) for c, _ in syms]
    dm = {int(c): tuple(int(x) % p for x in D) for c, D in syms}
    group_closed = all((a * b) % r in dm for a in mults for b in mults)
    d_hom = all(
        tuple((dm[a][i] * dm[b][i]) % p for i in range(3)) == dm[(a * b) % r]
        for a in mults for b in mults
    )
    if not materialize:
        return {
            "symmetry_multipliers": mults, "symmetry_order": len(mults),
            "group_closed": bool(group_closed), "D_homomorphism": bool(d_hom),
            "orbit_count_formula": int(1 + (r * r - 1) // len(mults)),
            "orbit_count_times_group": int((1 + (r * r - 1) // len(mults) - 1) * len(mults)),
            "r2_minus_1": int(r * r - 1),
            "canonical_reps": None, "partition_exact": None,
        }
    reps = [(int(h), int(j)) for h, j in reps]
    canonical = all(
        (h, j) == min(((c * h) % r, (c * j) % r) for c in mults)
        for h, j in reps
    )
    expanded = {
        ((c * h) % r, (c * j) % r)
        for h, j in reps for c in mults
    }
    full_nonzero = {(h, j) for h in range(r) for j in range(r) if (h, j) != (0, 0)}
    return {
        "symmetry_multipliers": mults, "symmetry_order": len(mults),
        "group_closed": bool(group_closed), "D_homomorphism": bool(d_hom),
        "canonical_reps": bool(canonical),
        "reps_distinct": bool(len(set(reps)) == len(reps)),
        "origin_excluded": bool((0, 0) not in set(reps)),
        "partition_exact": bool(expanded == full_nonzero),
        "partition_size": int(len(expanded)),
        "r2_minus_1": int(r * r - 1),
        "orbit_count_formula": int(1 + (r * r - 1) // len(mults)),
    }


def orbit_controls(p, A, B, P, Q, r):
    lift = qn.qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
    syms = fbc.find_diagonal_symmetries(lift)
    reps, _ = fbc.orbit_data(r, syms, materialize=True)
    ref = fbc.fullbox_orbits(lift, syms, reps, p)
    out = {}
    # Wrong D_c on first non-identity multiplier.
    k = next(i for i, (c, _) in enumerate(syms) if c != 1)
    c, D = syms[k]
    bad_D = ((int(D[0]) + 1) % p, int(D[1]) % p, int(D[2]) % p)
    bad_syms = list(syms)
    bad_syms[k] = (c, bad_D)
    bad = fbc.fullbox_orbits(lift, bad_syms, reps, p)
    out["wrong_D_c_detected"] = bool(not np.array_equal(bad, ref))
    # Wrong cocycle/log derivative: value channels unchanged, derivatives change.
    orig_zeta = fbc.qlift.zeta_cocycle_mul
    def bad_zeta(pp, AA, T, n):
        pt, L = orig_zeta(pp, AA, T, n)
        return pt, (L + (1 if int(n) % r != 1 else 0)) % pp
    fbc.qlift.zeta_cocycle_mul = bad_zeta
    try:
        badc = fbc.fullbox_orbits(lift, syms, reps, p)
    finally:
        fbc.qlift.zeta_cocycle_mul = orig_zeta
    out["wrong_cocycle_values_unchanged"] = bool(np.array_equal(badc[:81], ref[:81]))
    out["wrong_cocycle_derivatives_detected"] = bool(not np.array_equal(badc[81:], ref[81:]))
    # Missing / duplicate orbit members.
    miss = fbc.fullbox_orbits(lift, syms, reps[:-1], p)
    dup = fbc.fullbox_orbits(lift, syms, reps + [reps[0]], p)
    out["missing_orbit_member_detected"] = bool(not np.array_equal(miss, ref))
    out["duplicate_orbit_member_detected"] = bool(not np.array_equal(dup, ref))
    out["missing_member_partition_fails"] = bool(1 + (len(reps) - 1) * len(syms) != r * r)
    out["duplicate_member_partition_fails"] = bool(1 + (len(reps) + 1) * len(syms) != r * r)
    # Origin double count / omission.
    origin = fbc.fullbox_orbits(lift, syms, [], p)
    plus_origin = np.array([(int(ref[i]) + int(origin[i])) % p for i in range(405)], dtype=object)
    minus_origin = np.array([(int(ref[i]) - int(origin[i])) % p for i in range(405)], dtype=object)
    out["origin_double_count_detected"] = bool(not np.array_equal(plus_origin, ref))
    out["origin_omission_detected"] = bool(not np.array_equal(minus_origin, ref))
    out["origin_nonzero"] = bool(np.any(origin))
    # Noncanonical representative: orbit sum invariant, canonicality fails.
    mults = [int(c) for c, _ in syms]
    rep0 = reps[0]
    alt = next(
        ((c * rep0[0]) % r, (c * rep0[1]) % r)
        for c in mults if c != 1
    )
    alt_reps = [alt] + list(reps[1:])
    alt_out = fbc.fullbox_orbits(lift, syms, alt_reps, p)
    out["noncanonical_rep_output_invariant"] = bool(np.array_equal(alt_out, ref))
    out["noncanonical_rep_canonicality_fails"] = bool(
        alt != min(((c * alt[0]) % r, (c * alt[1]) % r) for c in mults)
    )
    # Wrong symmetry member (not in G) changes output.
    nonmember = next(c for c in range(2, r) if c not in mults)
    wrong_syms = list(syms) + [(nonmember, (1, 1, 1))]
    wout = fbc.fullbox_orbits(lift, wrong_syms, reps, p)
    out["wrong_symmetry_member_detected"] = bool(not np.array_equal(wout, ref))
    return out


def run_full_box_curve(curve, do_reference=False):
    p, A, B, P, r = (curve[k] for k in ("p", "A", "B", "P", "r"))
    Q = tuple(curve["Q"]) if "Q" in curve else full._ec_mul_fp(p, A, curve["t"], P)
    t0 = time.perf_counter()
    q = qn.compute_quotient_full_box(p, A, B, P, Q, r, 16)
    wall_q = time.perf_counter() - t0
    if q["outputs_405"] is None:
        mults = [int(c) for c in q["orbit"]["symmetry_multipliers"]]
        closure = all((a * b) % r in set(mults) for a in mults for b in mults)
        return {
            "curve": curve["name"], "p": p, "r": r, "r2": r * r,
            "tensor_skipped": True, "orbit": q.get("orbit"),
            "symmetry_group_closure": bool(closure),
            "orbit_count_times_group_equals_r2_minus_1": bool(
                (q["orbit"]["orbit_count"] - 1) * len(mults) == r * r - 1
            ),
            "counters": q["counters"], "wall_seconds": wall_q,
            "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        }
    out405 = q["outputs_405"]
    t1 = time.perf_counter()
    down = qn.downstream_and_keys(out405, p, A, B, P, Q, r, lift=q["lift"])
    wall_d = time.perf_counter() - t1
    sha = qn._sha_canonical(out405, p)
    row = {
        "curve": curve["name"], "p": p, "r": r, "r2": r * r,
        "outputs_405_sha256": sha,
        "accepted_direct_sha256": curve["accepted_fullbox_sha"],
        "accepted_direct_sha_match": bool(sha == curve["accepted_fullbox_sha"]),
        "t_hat": down["t_hat"], "verify": down["verify"],
        "keys_21_ok": down["keys_21"]["ok"],
        "keys_21_t_hat": down["keys_21"]["t_hat"],
        "D_analytic_equal": down["D_analytic_equal"],
        "K_rank": down["K_rank"], "K_rows": down["K_rows"],
        "B_plane_q_in_plane": bool(down["B_plane"]["q_in_plane"]),
        "B_plane_orth_ok": bool(down["B_plane"]["orth_ok"]),
        "orbit": q["orbit"],
        "counters": q["counters"],
        "ambient_counters": q["ambient_counters"],
        "wall_seconds": wall_q + wall_d, "gather_wall_seconds": wall_q,
        "downstream_wall_seconds": wall_d,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
    }
    lift = q["lift"]
    syms = fbc.find_diagonal_symmetries(lift)
    reps, _ = fbc.orbit_data(r, syms, materialize=True)
    row["orbit_invariants"] = check_orbit_invariants(p, r, syms, reps, True)
    if do_reference:
        t2 = time.perf_counter()
        ref = fbc.reference_fullbox(p, A, B, P, Q, r)
        row["direct_reference_exact"] = bool(np.array_equal(out405, ref))
        row["direct_reference_wall_seconds"] = time.perf_counter() - t2
    else:
        row["direct_reference_exact"] = None
    return row


def run_ball_curve(curve, H, small_p=True, include_downstream=False):
    p, A, B, P, r = (curve[k] for k in ("p", "A", "B", "P", "r"))
    Q = tuple(curve["Q"]) if "Q" in curve else full._ec_mul_fp(p, A, curve["t"], P)
    t0 = time.perf_counter()
    q = qn.compute_quotient_ball(p, A, B, P, Q, r, H)
    if small_p:
        dec = qn.build_decoders(q["blocks"], p)
        out405 = dec["outputs_405"]
        decinfo = {
            "decoder_mode": "exact_linear_decoders_on_S_b",
            "decoder_mul_ops_dense": dec["decoder_mul_ops_dense"],
            "decoder_add_ops_dense": dec["decoder_add_ops_dense"],
        }
    else:
        out405 = q["outputs_405"]
        decinfo = {
            "decoder_mode": q.get("decoder_mode", "object_safe_bucket_materialization"),
            "decoder_mul_ops_dense": None, "decoder_add_ops_dense": None,
        }
    wall_q = time.perf_counter() - t0
    t1 = time.perf_counter()
    ref = direct_ball_405(p, A, B, P, Q, r, H)
    wall_ref = time.perf_counter() - t1
    exact = bool(np.array_equal(out405, ref))
    ctrs = q["counters"]
    forbidden_zero = all(int(ctrs.get(k, 0)) == 0 for k in (
        "cf_frames_calls", "plane_vmod_wmod_calls", "cf_get_tensor_calls",
        "frame_table_calls", "q_index_used", "direct81_calls", "point_table_calls",
    ))
    row = {
        "p": p, "r": r, "H": H,
        "state_count": q["bucket_count"], "merge_count": q["merge_count"],
        "W_count": q["W_count"], "payload_width": int(q["payload"].size),
        "payload_sha256": q["payload_sha256"],
        "outputs_405_sha256": qn._sha_canonical(out405, p),
        "direct_ball_exact": exact,
        "decoder": decinfo,
        "forbidden_zero": bool(forbidden_zero),
        "plane_pairs": ctrs.get("plane_pairs"),
        "r2_plane_scan": ctrs.get("r2_plane_scan"),
        "object_dtype": bool(ctrs.get("object_dtype", False)),
        "counters": ctrs,
        "wall_seconds": wall_q, "direct_reference_wall_seconds": wall_ref,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
    }
    if include_downstream:
        down = qn.downstream_and_keys(
            out405, p, A, B, P, Q, r, lift=None, lightweight=True
        )
        row["lightweight_downstream"] = {
            "keys_21_complete": down["keys_21_complete"],
            "D_zero_labels": down["keys_21"]["zeros"],
            "t_hat": down["t_hat"],
            "t_hat_recovered_from_ball": bool(down["t_hat"] is not None),
            "note": "H16/H40 ball has no zero D labels; scalar recovery is a full_box gate",
        }
    return row


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=str(ROOT / "reports"))
    args = ap.parse_args(argv)
    t_all = time.perf_counter()
    solver_sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

    full_rows = []
    p15_row = None
    for c in CURVES:
        if c["name"].startswith("p15"):
            p15_row = run_full_box_curve(c)
        else:
            full_rows.append(run_full_box_curve(c, do_reference=(c["r"] <= 73)))

    small_ball_rows = []
    for c in CURVES:
        for H in (16, 40):
            row = run_ball_curve(c, H, small_p=True)
            row["curve"] = c["name"]
            small_ball_rows.append(row)

    ball64 = []
    for H in (16, 40):
        row = run_ball_curve(FIX64, H, small_p=False, include_downstream=True)
        row["curve"] = FIX64["name"]
        row["expected_payload_sha256"] = EXPECTED_64_PAYLOAD[H]
        row["payload_sha256_matches_wren36e5d18"] = bool(
            row["payload_sha256"] == EXPECTED_64_PAYLOAD[H]
        )
        ball64.append(row)

    controls = orbit_controls(
        19, 0, 2, (4, 3), (8, 1), 13
    )
    p19_full = full_rows[0]
    controls["zero_pair_counter_honest"] = bool(
        p19_full["counters"]["plane_pairs"] == 0
        and p19_full["orbit"]["grid_indices_examined"] == 169
        and p19_full["orbit"]["expanded_outer_products"] == 169
        and p19_full["counters"]["r2_plane_scan"] is True
    )
    controls["not_sub_r2_claim"] = bool(
        p19_full["orbit"]["expanded_outer_products"] == p19_full["r2"]
        and p19_full["orbit"]["orbit_reps_evaluated"] < p19_full["r2"]
    )

    checks = {
        "full_box_p19_exact": full_rows[0]["accepted_direct_sha_match"] and full_rows[0]["keys_21_ok"] and full_rows[0]["t_hat"] == 7,
        "full_box_p37_exact": full_rows[1]["accepted_direct_sha_match"] and full_rows[1]["keys_21_ok"] and full_rows[1]["t_hat"] == 12,
        "full_box_p67_exact": full_rows[2]["accepted_direct_sha_match"] and full_rows[2]["keys_21_ok"] and full_rows[2]["t_hat"] == 3,
        "full_box_p313_exact": full_rows[3]["accepted_direct_sha_match"] and full_rows[3]["keys_21_ok"] and full_rows[3]["t_hat"] == 17,
        "full_box_plane_pairs_zero": all(r["counters"]["plane_pairs"] == 0 for r in full_rows),
        "full_box_forbidden_zero": all(
            all(int(r["counters"].get(k, 0)) == 0 for k in (
                "cf_frames_calls", "plane_vmod_wmod_calls", "cf_get_tensor_calls",
                "frame_table_calls", "q_index_used", "direct81_calls", "point_table_calls"))
            for r in full_rows
        ),
        "full_box_orbit_invariants": all(
            r["orbit_invariants"]["group_closed"] and r["orbit_invariants"]["D_homomorphism"]
            and r["orbit_invariants"]["canonical_reps"] and r["orbit_invariants"]["partition_exact"]
            for r in full_rows
        ),
        "p15_orbit_count_exact": bool(
            p15_row and p15_row["orbit"]["orbit_count"] == 46442709
            and p15_row["orbit"]["symmetry_order"] == 6
            and p15_row["tensor_skipped"]
            and p15_row["symmetry_group_closure"]
            and p15_row["orbit_count_times_group_equals_r2_minus_1"]
        ),
        "small_ball_exact_all": all(r["direct_ball_exact"] and r["forbidden_zero"] for r in small_ball_rows),
        "ball64_h16_exact": bool(
            ball64[0]["direct_ball_exact"] and ball64[0]["payload_sha256_matches_wren36e5d18"]
            and ball64[0]["forbidden_zero"] and ball64[0]["object_dtype"]
        ),
        "ball64_h40_exact": bool(
            ball64[1]["direct_ball_exact"] and ball64[1]["payload_sha256_matches_wren36e5d18"]
            and ball64[1]["forbidden_zero"] and ball64[1]["object_dtype"]
        ),
        "negative_controls_all_pass": all(
            bool(v) for k, v in controls.items()
            if k.endswith("_detected") or k.endswith("_fails") or k in (
                "wrong_cocycle_values_unchanged",
                "noncanonical_rep_output_invariant",
                "zero_pair_counter_honest",
                "not_sub_r2_claim",
            )
        ),
    }
    all_pass = all(checks.values())
    wall = time.perf_counter() - t_all
    rss = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    receipt = {
        "gate": "s4-quotientnative-orbit-integrate",
        "status": "Supported, not verified (independent replay pending): Wren 36e5d18 diagonal-orbit full_box integrated; exact p19..p313 full_box 405/all-21/DdD/K/Bplane/t_hat, plane_pairs=0; 64-bit object-safe ball H16/H40 exact; no sub-r^2/100x/rho claim.",
        "advisor_transcript": "reports/s4-quotientnative-orbit-integrate-advisor.txt",
        "script": "scripts/s4_quotientnative_orbit_integrate.py",
        "script_sha256": solver_sha,
        "all_checks_pass": all_pass,
        "checks": checks,
        "operation_model": {
            "full_box": "sum over [0,r)^2 diagonal-symmetry orbits: origin once + reps*G; exact derivative cocycle",
            "full_box_representative_scan": "r^2 grid indices examined when materialized; orbit count O(1) when r^2>200000",
            "full_box_expanded_members": "r^2 tensor contributions (symmetry members r^2-1 + origin 1) when materialized",
            "plane_pairs": "0 independent ordered-pair block evaluations; not a sub-r^2 runtime claim",
            "ball": "H16/H40 declared-ball recurrence; object-safe arbitrary-precision F_Q on 64-bit fixture",
        },
        "hash_encoding": {
            "small_p": "int64 little-endian canonical residues (p^2 < 2^63)",
            "large_p": "unsigned ceil(bitlength(p-1)/8) little-endian canonical residues",
            "large_p_width_bytes": 8,
        },
        "full_box_ladder": full_rows,
        "p15_full_box_orbit_count": p15_row,
        "small_ball_ladder": small_ball_rows,
        "ball_64bit_ladder": ball64,
        "orbit_negative_controls_p19": controls,
        "scope_limits": {
            "no_sub_r2": True,
            "no_100x": True,
            "no_Lp": True,
            "no_rho": True,
            "64bit_full_box": "not run (r^2 = 8.5e37; ball H16/H40 exact)",
            "p15_full_box": "orbit count 46,442,709 exact; tensor contraction skipped",
            "independent_replay": "pending (Kappa)",
        },
        "resources": {"wall_seconds": wall, "peak_rss_kib": rss},
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
        "command": "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_quotientnative_orbit_integrate.py",
    }
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "s4-quotientnative-orbit-integrate.json").write_text(
        json.dumps(receipt, indent=2) + "\n"
    )
    lines = [
        "# s4-quotientnative-orbit-integrate",
        "",
        f"Status: **{receipt['status']}**",
        "",
        f"- Script: `{receipt['script']}` (sha256 `{solver_sha}`)",
        f"- Advisor: `{receipt['advisor_transcript']}`",
        f"- Overall checks: `{'PASS' if all_pass else 'FAIL'}`",
        f"- Wall: `{wall:.2f}s`; peak RSS: `{rss} KiB`",
        "",
        "## Full-box p19..p313 orbit gate",
        "",
        "| curve | r^2 | orbit count | reps | G | plane_pairs | expanded | t_hat | accepted sha | keys/DdD/K/B |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---|---|",
    ]
    for r in full_rows:
        o = r["orbit"]
        ok = (r["accepted_direct_sha_match"] and r["keys_21_ok"] and r["D_analytic_equal"]
              and r["K_rank"] == 323 and r["K_rows"] == 328 and r["B_plane_q_in_plane"])
        lines.append(
            f"| {r['curve']} | {r['r2']} | {o['orbit_count']} | {o['orbit_reps_evaluated']} | "
            f"{o['symmetry_order']} | {r['counters']['plane_pairs']} | {o['expanded_outer_products']} | "
            f"{r['t_hat']} | {r['accepted_direct_sha_match']} | {ok} |"
        )
    lines += [
        "",
        "`plane_pairs=0` counts independent ordered-pair block evaluations. Representative discovery",
        "still examines `r^2` grid indices, and the exact symmetry expansion evaluates `r^2` member",
        "contributions (`r^2-1` symmetry members plus the origin once). No sub-r^2 runtime claim.",
        "",
        f"p15 full-box: orbit_count=`{p15_row['orbit']['orbit_count']}`, G=`{p15_row['orbit']['symmetry_order']}`, "
        f"tensor skipped=`{p15_row['tensor_skipped']}`.",
        "",
        "## 64-bit ball fixture (object-safe)",
        "",
        "| H | states/merge/W | payload sha | output sha | exact vs direct | forbidden zero | wall |",
        "|---:|---|---|---|---|---|---:|",
    ]
    for r in ball64:
        lines.append(
            f"| {r['H']} | {r['state_count']}/{r['merge_count']}/{r['W_count']} | "
            f"`{r['payload_sha256'][:16]}..` | `{r['outputs_405_sha256'][:16]}..` | "
            f"{r['direct_ball_exact']} | {r['forbidden_zero']} | {r['wall_seconds']:.2f}s |"
        )
    lines += [
        "",
        "H16/H40 ball has no zero D labels, so the lightweight downstream leaves `t_hat=None`;",
        "scalar recovery is a full-box gate, and 64-bit full-box remains unrun (`r^2 ~ 8.5e37`).",
        "",
        "## Controls and scope",
        "",
        f"- p19 orbit controls: `{controls}`",
        "- No 100x, sub-r^2, Lp, or rho claim.",
    ]
    (out_dir / "s4-quotientnative-orbit-integrate.md").write_text("\n".join(lines) + "\n")
    print(json.dumps({
        "all_checks_pass": all_pass,
        "failed_checks": [k for k, v in checks.items() if not v],
        "wall_seconds": wall, "peak_rss_kib": rss,
        "full_box_hashes": [(r["curve"], r["outputs_405_sha256"][:16]) for r in full_rows],
        "ball64_ok": [(r["H"], r["direct_ball_exact"], r["payload_sha256_matches_wren36e5d18"]) for r in ball64],
    }, indent=2))
    return 0 if all_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
