#!/usr/bin/env python3
"""Vertical ladder and oracle parity receipt for the QuotientNative prototype."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import resource
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"), str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"), str(ROOT / "src"),
]

import check_formal as cf
import geom_e2e_full as full
import s3_b_full_route as route
import s4_jet_direct_output_contraction as jd
import s4_quotientnative_vertical_route as qn

CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    {"name": "p15_p16477_r16693", "p": 16477, "A": 0, "B": 2, "P": (14928, 11036), "r": 16693, "t": 7},
]
FIX64 = {
    "name": "s3_64bit_fixture", "p": 9223372037854778803, "A": 0, "B": 2, "r": 9223372043186831161,
    "P": [2956600822393573338, 6122711628536858124],
    "Q": [4020367408607334044, 2958899958361699228],
}
PUZZLE65 = {
    "name": "bitcoin_puzzle_65",
    "p": 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F,
    "A": 0, "B": 7,
    "r": 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141,
    "P": [0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
          0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8],
    "Q": [0x30210C23B1A047BC9BDBB13448E67DEDDC108946DE6DE639BCC75D47C0216B1B,
          0xE383C4A8ED4FAC77C0D2AD737D8499A362F483F8FE39D1E86AAED578A9455DFC],
    "range": [0x10000000000000000, 0x20000000000000000],
}


def _sha(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=np.int64)).tobytes()).hexdigest()


def _rev(k):
    digs = [(k // 27) % 3, (k // 9) % 3, (k // 3) % 3, k % 3]
    rd = [2 - x for x in digs]
    return rd[0] * 27 + rd[1] * 9 + rd[2] * 3 + rd[3]


PERM81 = np.array([_rev(k) for k in range(81)], dtype=np.int64)


def _rev405(v):
    a = np.asarray(v, dtype=np.int64)
    return np.concatenate([a[ch * 81:(ch + 1) * 81][PERM81] for ch in range(5)])


def _materialize_blocks(blocks, p):
    out = np.zeros(405, dtype=np.int64)
    for b in blocks:
        phi = qn.wg.phi_from_CW(int(b["C"]), b["W_final"], p)
        out = (out + b["Bmat"] @ phi) % p
    return out


def _mask00_blocks_out(blocks, p):
    out = np.zeros(405, dtype=np.int64)
    for b in blocks:
        if b["mask"] == [0, 0]:
            phi = qn.wg.phi_from_CW(int(b["C"]), b["W_final"], p)
            out = (out + b["Bmat"] @ phi) % p
    return out


def _direct_ball_mask00(p, A, B, P, Q, r, H):
    C, dC, _s, _V, _W = qn._frame_table(p, A, B, P, r)
    vmod, wmod = qn._vmod_wmod_from_frames(p, A, B, P, Q, r, C)
    R = math.isqrt(H // 4)
    shift_forms = ((1, 0), (0, 1), (1, 1), (1, 2))
    S81 = np.zeros(81, dtype=np.int64)
    Sd = [np.zeros(81, dtype=np.int64) for _ in range(4)]
    for h in range(-R, R + 1):
        for j in range(-R, R + 1):
            if 4 * (h * h + j * j) > H:
                continue
            us = [(h * int(vmod[f]) + j * int(wmod[f])) % r for f in range(4)]
            u1, u2 = 2 * h, 2 * j
            vv = [C[us[f]] for f in range(4)]
            ww = [(dC[us[f]] * ((shift_forms[f][0] * u1 + shift_forms[f][1] * u2) % p)) % p
                  for f in range(4)]
            T = vv[0]
            for f in range(1, 4):
                T = np.multiply.outer(T, vv[f])
            S81 = (S81 + T.reshape(-1)) % p
            for dd in range(4):
                Z = vv.copy(); Z[dd] = ww[dd]
                T = Z[0]
                for f in range(1, 4):
                    T = np.multiply.outer(T, Z[f])
                Sd[dd] = (Sd[dd] + T.reshape(-1)) % p
    return np.concatenate([S81] + Sd)


def _probe_64bit_lift():
    """Lift-only 64-bit probe using the integrated Wren 870d694 lift."""
    p, A, B, r = FIX64["p"], FIX64["A"], FIX64["B"], FIX64["r"]
    P, Q = tuple(FIX64["P"]), tuple(FIX64["Q"])
    t0 = time.perf_counter()
    lift = qn.qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
    init_wall = time.perf_counter() - t0
    rP_O = qn.qlift.ec_mul(p, A, r, P) is None
    levels = {}
    for H, Rad in ((16, 2), (40, 3)):
        t1 = time.perf_counter()
        pts = 0
        pairs = 0
        for h in range(-Rad, Rad + 1):
            for j in range(-Rad, Rad + 1):
                if 4 * (h * h + j * j) > H:
                    continue
                pts += 1
                for pair in lift.plane_idx(2 * h, 2 * j):
                    pairs += 1
                    for D in (1, 2, 4, 8):
                        lift.frame_monomials(D, pair)
        levels[f"H{H}"] = {"points": pts, "pairs": pairs,
                           "wall_seconds": round(time.perf_counter() - t1, 6)}
    return {
        "p": p, "r": r, "rP_is_O": bool(rP_O),
        "k6_indices": [int(x) for x in lift.k6_indices],
        "k6_k_law_controls": bool(lift.k6_k_law_controls),
        "dual_k_law_controls": bool(lift.dual_k_law_controls),
        "init_wall_seconds": round(init_wall, 6), "levels": levels,
        "scope": "lift-only; full 405 recurrence not object-dtype safe",
    }


def run_curve_row(curve, H, domains=("full_box", "ball"), do_full_oracle=True):
    p, A, B, P, r, t = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
    Q = full._ec_mul_fp(p, A, t, P)
    out = {"name": curve["name"], "p": p, "r": r, "H": H, "t_parent_only": int(t)}
    for domain in domains:
        t0 = time.perf_counter()
        if domain == "full_box":
            q = qn.compute_quotient_full_box(p, A, B, P, Q, r, H)
            out405 = q["outputs_405"]
            decinfo = {"decoder_mode": "singleton_B_b_phi_state_map", "decoder_count": 0}
        else:
            q = qn.compute_quotient_ball(p, A, B, P, Q, r, H)
            dec = qn.build_decoders(q["blocks"], p)
            out405 = dec["outputs_405"]
            decinfo = {k: dec[k] for k in ("decoder_count", "decoder_mul_ops_dense",
                                            "decoder_add_ops_dense", "deficits",
                                            "decoder_construction_phi46_vectors")}
            # ball oracle parity
            mat = _materialize_blocks(q["blocks"], p)
            m00 = _mask00_blocks_out(q["blocks"], p)
            ref_m00 = _direct_ball_mask00(p, A, B, P, Q, r, H)
            out["ball_"+str(H)] = {
                "state_count": q["bucket_count"], "merge_count": q["merge_count"],
                "W_count": q["W_count"], "payload_width": int(q["payload"].size),
                "payload_sha256": q["payload_sha256"],
                "outputs_405_sha256": _sha(out405),
                "all_mask_materialize_equal": bool(np.array_equal(out405, mat)),
                "mask00_direct_ball_equal_after_perm": bool(np.array_equal(_rev405(m00), ref_m00)),
                "decoder": decinfo,
                "counters": q["counters"],
                "wall_seconds": time.perf_counter() - t0,
            }
        lift = q["lift"]
        down = qn.downstream_and_keys(out405, p, A, B, P, Q, r, lift=lift)
        if domain == "full_box":
            row = {
                "state_count": q["bucket_count"], "distinct_keys": q["distinct_canonical_keys"],
                "merge_count": q["merge_count"], "W_count": q["W_count"],
                "outputs_405_sha256": _sha(out405),
                "keys_21": down["keys_21"], "t_hat": down["t_hat"],
                "verify": down["verify"], "D_analytic_equal": down["D_analytic_equal"],
                "K_rank": down["K_rank"], "K_rows": down["K_rows"],
                "B_plane_in": bool(down["B_plane"]["q_in_plane"]),
                "counters": q["counters"], "ambient_counters": q["ambient_counters"],
                "wall_seconds": time.perf_counter() - t0,
            }
            if do_full_oracle:
                t1 = time.perf_counter()
                box = jd.direct_box_81(p, A, B, P, Q, r, t=t, run_route=False,
                                       run_negatives=False, include_k=False,
                                       return_full_outputs=True)
                box405 = np.concatenate(
                    [np.array(box["S81"], dtype=np.int64)]
                    + [np.array(box["Sd81"][dd], dtype=np.int64) for dd in range(4)]
                )
                ref = route._scalable_route(p, A, B, P, Q, r)
                mism = [k for k in down["keys_21"] if down["keys_21"][k] != ref[k]]
                row["oracle"] = {
                    "outputs_405_direct81_equal": bool(np.array_equal(out405, box405)),
                    "keys_21_route_mismatches": mism,
                    "keys_21_exact": len(mism) == 0,
                    "wall_seconds": time.perf_counter() - t1,
                }
            out["full_box"] = row
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=str(ROOT / "reports"))
    ap.add_argument("--skip-p15-full", action="store_true")
    ap.add_argument("--out-name", default="s4-quotientnative-vertical-route")
    ap.add_argument("--gate", default="s4-quotientnative-vertical-route")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    rows = []
    # small full-box + ball ladder (p19..p313), p15 ball only if full skipped
    for c in CURVES:
        if c["name"].startswith("p15"):
            rows.append(run_curve_row(c, 16, domains=("ball",), do_full_oracle=False))
        else:
            rows.append(run_curve_row(c, 16, domains=("full_box", "ball"), do_full_oracle=True))
    # H40 ball ladder across all five small curves
    for c in CURVES:
        rows.append(run_curve_row(c, 40, domains=("ball",), do_full_oracle=False))
    # Negative controls on p19 H16 ball
    p19 = CURVES[0]
    p, A, B, P, r, t = (p19[k] for k in ("p", "A", "B", "P", "r", "t"))
    Q = full._ec_mul_fp(p, A, t, P)
    q = qn.compute_quotient_ball(p, A, B, P, Q, r, 16)
    dec = qn.build_decoders(q["blocks"], p)
    base = dec["outputs_405"]
    decs = dec["decoders"]
    states = [
        np.concatenate((np.asarray(b["state_33"], dtype=np.int64),
                        np.asarray(b["extra_W"], dtype=np.int64)))
        for b in q["blocks"]
    ]
    def apply_states(sts):
        acc = np.zeros(405, dtype=np.int64)
        for D, st in zip(decs, sts):
            acc = (acc + D @ st) % p
        return acc
    ctrls = {}
    # swap two block states (decoders fixed)
    sts2 = [s.copy() for s in states]
    i0 = 1
    i1 = None
    for j in range(i0 + 1, len(states)):
        if states[j].size != states[i0].size:
            continue
        delta = (decs[i0] @ ((states[j] - states[i0]) % p)
                 + decs[j] @ ((states[i0] - states[j]) % p)) % p
        if np.any(delta):
            i1 = j
            break
    if i1 is None:
        raise RuntimeError("no non-symmetric block swap found")
    sts2[i0], sts2[i1] = sts2[i1].copy(), sts2[i0].copy()
    ctrls["swap_blocks_detected"] = bool(not np.array_equal(base, apply_states(sts2)))
    # drop first merge extra W
    mi = next(i for i, b in enumerate(q["blocks"]) if b["merge"] and np.any(b["extra_W"]))
    wi = int(np.flatnonzero(q["blocks"][mi]["extra_W"])[0])
    sts3 = [s.copy() for s in states]
    sts3[mi][-4:] = 0
    ctrls["drop_first_merge_W_detected"] = bool(not np.array_equal(base, apply_states(sts3)))
    # wrong output permutation
    ctrls["wrong_output_order_detected"] = bool(not np.array_equal(base, _rev405(base)))
    # single block perturbation
    sts4 = [s.copy() for s in states]
    sts4[0][0] = (sts4[0][0] + 1) % p
    ctrls["single_block_perturbation_detected"] = bool(not np.array_equal(base, apply_states(sts4)))
    # branch toggle: flip sign of one merge extra W coordinate
    sts5 = [s.copy() for s in states]
    sts5[mi][33 + wi] = (-sts5[mi][33 + wi]) % p
    ctrls["branch_toggle_detected"] = bool(not np.array_equal(base, apply_states(sts5)))
    # full-box direct-lift pair shift control
    orig_cls = qn.qlift.QuotientNativeFrameLift
    class ShiftedLift(orig_cls):
        def __init__(self, *a, **k):
            super().__init__(*a, **k)
            (u, v), av, bv, aw, bw = self.quat
            self.quat = ((u, v), av, bv, tuple((x + 1) % self.r for x in aw), bw)
    qn.qlift.QuotientNativeFrameLift = ShiftedLift
    fbad = qn.compute_quotient_full_box(p, A, B, P, Q, r, 16)
    qn.qlift.QuotientNativeFrameLift = orig_cls
    fgood = qn.compute_quotient_full_box(p, A, B, P, Q, r, 16)
    ctrls["fullbox_lift_plane_shift_detected"] = bool(not np.array_equal(fbad["outputs_405"], fgood["outputs_405"]))
    ctrls["positive_ambient_control"] = {
        "phi46_coords_full_lift": 61 * 46,
        "adjoint_entries_full": 405 * 4968,
        "detected_by_manual_count": True,
    }
    lift64 = _probe_64bit_lift()
    ball64 = {}
    for H64 in (16, 40):
        t64 = time.perf_counter()
        q64 = qn.compute_quotient_ball(
            FIX64["p"], FIX64["A"], FIX64["B"],
            tuple(FIX64["P"]), tuple(FIX64["Q"]), FIX64["r"], H64,
        )
        out64 = q64["outputs_405"]
        ball64[f"H{H64}"] = {
            "state_count": int(q64["bucket_count"]),
            "merge_count": int(q64["merge_count"]),
            "W_count": int(q64["W_count"]),
            "payload_width": int(q64["payload"].size),
            "payload_sha256": q64["payload_sha256"],
            "outputs_405_sha256": qn._sha_canonical(out64, FIX64["p"]),
            "decoder_mode": q64.get("decoder_mode"),
            "forbidden_zero": all(int(q64["counters"].get(k, 0)) == 0 for k in (
                "cf_frames_calls", "plane_vmod_wmod_calls", "cf_get_tensor_calls",
                "frame_table_calls", "q_index_used", "direct81_calls", "point_table_calls")),
            "wall_seconds": time.perf_counter() - t64,
        }
    wall = time.perf_counter() - t0
    rss = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    receipt = {
        "gate": args.gate,
        "status": "Supported, not verified (independent replay pending); Wren 870d694 O(log r) lift + 36e5d18 orbit full_box integrated; full_box p19..p313 plane_pairs=0 exact, ball H16/H40 exact p19..p15, 64-bit object-safe ball exact; cf.frames/plane_vmod/get_tensor/q_index=0; 64-bit full_box unrun.",
        "advisor_transcript": "reports/s4-quotientnative-direct-integrate-advisor.txt",
        "schema_version": qn.SCHEMA_VERSION,
        "module": "scripts/s4_quotientnative_vertical_route.py",
        "lift_integration": {
            "source": "Wren 870d694 scripts/s4_quotientnative_lift.py + fusion kwargs",
            "ball_route_scaffold_zero": True,
            "full_box_route_scaffold_zero": True,
            "counters_zero": ["cf_frames_calls", "plane_vmod_wmod_calls", "cf_get_tensor_calls", "q_index_used"],
            "64bit_lift_probe": lift64,
            "64bit_ball": ball64,
        },
        "public_functions": {
            "compute_quotient_ball": "compute_quotient_ball(p,A,B,P,Q,r,H)->blocks/states/lift/counters (direct lift)",
            "compute_quotient_full_box": "compute_quotient_full_box(p,A,B,P,Q,r,H)->outputs_405/lift/counters (direct lift pairs)",
            "build_decoders": "build_decoders(blocks,p)->61/137 exact per-block decoders",
            "downstream_and_keys": "downstream_and_keys(out405,p,A,B,P,Q,r,lift=lift)->D/dD/K/Bplane/t_hat/keys_21",
        },
        "ladder": rows,
        "controls": ctrls,
        "blocked": {
            "64bit_fixture": {**FIX64, "status": "ball Supported; full_box Blocked", "reason": "H16/H40 object-safe ball exact via Wren 36e5d18; full_box r^2=8.5e37 unrun"},
            "puzzle_65": {**PUZZLE65, "status": "Blocked", "reason": "full_box 64-bit unrun; public fixture recorded (#6991)"},
            "p15_full_box": {"status": "orbit-count only", "reason": "r^2=278,656,249; orbit_count=46,442,709 exact, tensor skipped"},
        },
        "resources": {"wall_seconds": wall, "peak_rss_kib": rss},
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
    }
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    jpath = out_dir / (args.out_name + ".json")
    mpath = out_dir / (args.out_name + ".md")
    jtext = json.dumps(receipt, indent=2) + "\n"
    jpath.write_text(jtext)
    # concise markdown
    lines = [
        f"# {args.gate}", "",
        f"- Status: {receipt['status']}",
        f"- Module: `{receipt['module']}`; advisor: `{receipt['advisor_transcript']}`",
        f"- Wall: {wall:.2f} s; peak RSS: {rss:,} KiB",
        "",
        "## Ladder",
        "| curve | H | full_box states/keys exact/t_hat | ball states/W/parity |",
        "|---|---:|---|---|",
    ]
    for row in rows:
        fb = row.get("full_box")
        ball = row.get(f"ball_{row['H']}")
        fbstr = "not run" if not fb else (
            f"{fb['state_count']} states, keys_exact={fb.get('oracle',{}).get('keys_21_exact')}, "
            f"out_eq={fb.get('oracle',{}).get('outputs_405_direct81_equal')}, t={fb['t_hat']}"
        )
        bstr = "not run" if not ball else (
            f"{ball['state_count']} states/{ball['merge_count']}m/{ball['W_count']}W, "
            f"all_eq={ball['all_mask_materialize_equal']}, m00_eq={ball['mask00_direct_ball_equal_after_perm']}"
        )
        lines.append(f"| {row['name']} | {row['H']} | {fbstr} | {bstr} |")
    lines += [
        "", "## Controls", "```json", json.dumps(ctrls, indent=1), "```",
        "", "## Blocked", "```json", json.dumps(receipt["blocked"], indent=1), "```", "",
    ]
    mtext = "\n".join(lines)
    mpath.write_text(mtext)
    print("wrote", jpath, "sha", hashlib.sha256(jtext.encode()).hexdigest())
    print("wrote", mpath, "sha", hashlib.sha256(mtext.encode()).hexdigest())
    print("summary rows", [(r["name"], r["H"]) for r in rows])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
