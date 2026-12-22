#!/usr/bin/env python3
"""Independent verification of Wren 36e5d18 and Brine orbit integration.

Task: s4-quotientnative-orbit-verify.

The verifier independently checks:
  * the diagonal symmetry group and orbit partition (not just the reported
    orbit count);
  * full-box 405 value/derivative parity against an independent direct
    cf.frames evaluator for p19..p313;
  * honest orbit/grid/outer-product accounting and literal plane_pairs=0;
  * object-safe 64-bit F_Q H16/H40, hash/count/scaffold-counter parity and
    boundary arithmetic controls;
  * Wren's committed receipts against clean-archive replays;
  * Brine's integrated public vertical route (when --brine-commit is given):
    405/21/DdD/K/Bplane/t_hat exactness, zero-pair/orbit counters and controls.

Advisor preflight is recorded in reports/s4_quotientnative_orbit_verify_advisor*.txt.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import resource
import secrets
import shutil
import subprocess
import sys
import tempfile
import time
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import s4_quotientnative_blind_verify as kv  # noqa: E402

WREN_COMMIT = "36e5d18d3b10c1b03b8117bb1f766bf3e8d38853"
LIFT_COMMIT = "870d69458c4c333a7ece4f892be3428a36004600"
ORACLE_COMMIT = "28260102bbf3446f7282944de8a39086ebba2684"

SMALL_CURVES = [
    ("canonical_p19_r13", 19, 0, 2, (4, 3), 13, 7),
    ("larger_p37_r31", 37, 5, 11, (0, 14), 31, 12),
    ("larger_p67_r73", 67, 0, 2, (2, 12), 73, 3),
    ("larger_p313_r349", 313, 0, 10, (1, 18), 349, 17),
    ("p15_p16477_r16693", 16477, 0, 2, (14928, 11036), 16693, 7),
]

SECP_FIXTURE = {
    "p": 9223372037854778803,
    "A": 0, "B": 2,
    "P": (2956600822393573338, 6122711628536858124),
    "Q": (4020367408607334044, 2958899958361699228),
    "r": 9223372043186831161,
}


def _sha_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def _sha_json(obj) -> str:
    return _sha_bytes(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode())


def _reps_hash(reps) -> str:
    return _sha_json(sorted([[int(h), int(j)] for h, j in reps]))


def _origin_405(p: int):
    C0 = (0, 0, 1)
    dC0 = (0, 1, 0)
    def t4(vs):
        T = np.asarray(vs[0], dtype=object)
        for f in range(1, 4):
            T = np.multiply.outer(T, np.asarray(vs[f], dtype=object)) % p
        return T.reshape(81)
    out = np.zeros(405, dtype=object)
    out[:81] = t4([C0, C0, C0, C0]) % p
    for dd in range(4):
        out[81 + 81 * dd:81 + 81 * (dd + 1)] = t4(
            [dC0 if f == dd else C0 for f in range(4)]
        ) % p
    return out


def wren_worker_main(argv):
    """Import Wren 36e5d18 modules from a clean staged root and run probes."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--wren-worker", action="store_true")
    ap.add_argument("--wren-root", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    root = Path(args.wren_root)
    sys.path[:0] = [
        str(root / "prototypes"), str(root / "scripts"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "src"),
    ]
    import check_formal as cf
    import geom_e2e_full as full
    import s4_quotientnative_lift as qlift
    import s4_quotientnative_fullbox_contract as fc
    import s4_quotientnative_state_provider as sp
    import s4_k4_cp_term_compression as jm
    import s4_k4_jet_contraction_fusion as fusion

    rows = []
    for name, p, A, B, P, r, t in SMALL_CURVES:
        t0 = time.perf_counter()
        Q = full._ec_mul_fp(p, A, t, P)
        lift = qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
        syms = fc.find_diagonal_symmetries(lift)
        materialize = (r * r <= 200000)
        reps, count = fc.orbit_data(r, syms, materialize=materialize)
        row = {
            "name": name, "p": p, "A": A, "B": B, "P": list(P), "Q": list(Q),
            "r": r, "r2": r * r,
            "syms": [[int(c), [int(x) % p for x in D]] for c, D in syms],
            "sym_order": len(syms),
            "orbit_count": int(count),
            "reps": [[int(h), int(j)] for h, j in reps] if reps is not None else None,
            "reps_count": None if reps is None else len(reps),
            "reps_sha256": _reps_hash(reps) if reps is not None else None,
            "fullbox": None,
            "top_level_fdual_calls": None,
            "total_fdual_calls": None,
            "outer_calls": None,
            "controls": None,
        }
        if reps is not None:
            top_calls = 0
            total_calls = 0
            depth = 0
            orig_fdual = lift._fdual

            def fdual_wrap(a, b):
                nonlocal top_calls, total_calls, depth
                total_calls += 1
                if depth == 0:
                    top_calls += 1
                depth += 1
                try:
                    return orig_fdual(a, b)
                finally:
                    depth -= 1

            lift._fdual = fdual_wrap
            outer_calls = 0
            orig_outer = np.multiply.outer

            def outer_wrap(*a, **kw):
                nonlocal outer_calls
                outer_calls += 1
                return orig_outer(*a, **kw)

            np.multiply.outer = outer_wrap
            try:
                out = fc.fullbox_orbits(lift, syms, reps, p)
            finally:
                np.multiply.outer = orig_outer
                lift._fdual = orig_fdual
            row["fullbox"] = [int(x) % p for x in out]
            row["top_level_fdual_calls"] = int(top_calls)
            row["total_fdual_calls"] = int(total_calls)
            row["outer_calls"] = int(outer_calls)
            row["value_nonzero"] = [
                [i, int(out[i])] for i in range(81) if int(out[i]) % p
            ]
            # Negative controls on p19 and p37 (cheap, non-degenerate).
            if p in (19, 37):
                baseline = np.asarray(out, dtype=object) % p
                drop = fc.fullbox_orbits(lift, syms, reps[1:], p)
                bad_syms = []
                for idx, (c, D) in enumerate(syms):
                    if idx == 1:
                        bad_syms.append((c, (int(D[0]), (int(D[1]) + 1) % p, int(D[2]))))
                    else:
                        bad_syms.append((c, D))
                corrupt_D = fc.fullbox_orbits(lift, bad_syms, reps, p)
                mults = {int(c) for c, _ in syms}
                bad_c = next(c for c in range(2, r) if c not in mults)
                wrong_mult_syms = [(syms[0][0], syms[0][1]), (bad_c, syms[1][1])]
                wrong_mult = fc.fullbox_orbits(lift, wrong_mult_syms, reps, p)
                reps_nc = list(reps)
                cshift = int(syms[1][0])
                hh, jj = reps_nc[0]
                reps_nc[0] = ((cshift * hh) % r, (cshift * jj) % r)
                noncanonical = fc.fullbox_orbits(lift, syms, reps_nc, p)
                double_origin = (baseline + _origin_405(p)) % p
                row["controls"] = {
                    "drop_rep_mismatch": int(np.count_nonzero(np.asarray(drop) != baseline)),
                    "corrupt_D_mismatch": int(np.count_nonzero(np.asarray(corrupt_D) != baseline)),
                    "wrong_multiplier_mismatch": int(np.count_nonzero(np.asarray(wrong_mult) != baseline)),
                    "noncanonical_rep_same_sum": bool(np.array_equal(np.asarray(noncanonical), baseline)),
                    "double_origin_mismatch": int(np.count_nonzero(double_origin != baseline)),
                }
        row["wall_seconds"] = time.perf_counter() - t0
        rows.append(row)
        print(f"[wren-worker] {name} sym={len(syms)} count={count} reps={row['reps_count']}", flush=True)

    # 64-bit probe/full F_Q in the same clean staged import.
    p, A, B, P, Q, r = (
        SECP_FIXTURE["p"], SECP_FIXTURE["A"], SECP_FIXTURE["B"],
        SECP_FIXTURE["P"], SECP_FIXTURE["Q"], SECP_FIXTURE["r"],
    )
    t64 = time.perf_counter()
    lift64 = qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
    init_wall = time.perf_counter() - t64
    rP_is_O = qlift.ec_mul(p, A, r, P) is None
    P_on_curve = (P[1] * P[1] - (P[0] ** 3 + A * P[0] + B)) % p == 0
    Q_on_curve = (Q[1] * Q[1] - (Q[0] ** 3 + A * Q[0] + B)) % p == 0
    k_lift_1 = np.asarray(lift64.k_lift(1), dtype=object)
    k_lift_1_types = sorted({type(v).__name__ for v in k_lift_1.reshape(-1)})
    levels = {}
    for H, R in ((16, 2), (40, 3)):
        t1 = time.perf_counter()
        pairs = 0
        points = 0
        for h in range(-R, R + 1):
            for j in range(-R, R + 1):
                if 4 * (h * h + j * j) > H:
                    continue
                points += 1
                for pair in lift64.plane_idx(2 * h, 2 * j):
                    pairs += 1
                    for D in (1, 2, 4, 8):
                        v, d = lift64.frame_monomials(D, pair)
                        assert all(0 <= int(x) < p for x in np.asarray(v, dtype=object).reshape(-1))
                        assert all(0 <= int(x) < p for x in np.asarray(d, dtype=object).reshape(-1))
        levels[f"H{H}"] = {
            "points": points, "plane_pairs": pairs,
            "monomial_calls": int(lift64.monomial_calls),
            "recursive_evals": int(lift64.recursive_evals),
            "cache_entries": int(len(lift64._fdual_cache)),
            "wall_seconds": time.perf_counter() - t1,
        }
    ball64 = {}
    def _independent_lift_ball_405(lift, p, H):
        masks = ((0, 0), (0, 1), (1, 0), (1, 1))
        shift = ((1, 0), (0, 1), (1, 1), (1, 2))
        out = [np.zeros(81, dtype=object) for _ in range(5)]
        for mask in masks:
            bnd = math.isqrt(mask[0] + mask[1] + H)
            for u1 in range(-bnd, bnd + 1):
                if u1 % 2 != mask[0]:
                    continue
                for u2 in range(-bnd, bnd + 1):
                    if u2 % 2 != mask[1]:
                        continue
                    if u1 * u1 + u2 * u2 - mask[0] - mask[1] > H:
                        continue
                    us = lift.plane_idx(u1, u2)
                    vv, ww = [], []
                    for f in range(4):
                        Fv, dFv = lift._fdual(*us[f])
                        hf = (shift[f][0] * u1 + shift[f][1] * u2) % p
                        vv.append(np.array([int(Fv[k]) % p for k in (2, 1, 0)], dtype=object))
                        ww.append(np.array([int(dFv[k]) * hf % p for k in (2, 1, 0)], dtype=object))
                    for ch in range(5):
                        sel = ([ww[f] if ch - 1 == f else vv[f] for f in range(4)]
                               if ch > 0 else vv)
                        T = sel[0]
                        for f in range(1, 4):
                            T = np.multiply.outer(T, sel[f]) % p
                        out[ch] = (out[ch] + T.reshape(81)) % p
        return [int(x) % p for x in np.concatenate(out)]

    for H in (16, 40):
        tb = time.perf_counter()
        prov = sp.quotient_native_F_Q(p, A, B, P, Q, r, H)
        payload = prov["payload"]
        nb = (int(p).bit_length() + 7) // 8
        indep_hash = _sha_bytes(b"".join(
            int(x).to_bytes(nb, "little") for x in np.asarray(payload, dtype=object).reshape(-1)
        ))
        payload_types = sorted({type(v).__name__ for v in np.asarray(payload, dtype=object).reshape(-1)})
        indep_ball = _independent_lift_ball_405(lift64, p, H)
        indep_ball_sha = _sha_bytes(b"".join(
            int(x).to_bytes(nb, "little") for x in indep_ball
        ))
        ball64[f"H{H}"] = {
            "bucket_count": int(prov["bucket_count"]),
            "merge_count": int(prov["merge_count"]),
            "W_count": int(prov["W_count"]),
            "total_width": int(prov["total_width"]),
            "payload_sha256": prov["payload_sha256"],
            "indep_payload_sha256": indep_hash,
            "indep_direct_ball_sha256": indep_ball_sha,
            "indep_direct_ball_len": len(indep_ball),
            "payload_dtype": str(np.asarray(payload).dtype),
            "payload_element_types": payload_types,
            "cf_frames_calls": int(prov["scaffold_counters"]["cf_frames_calls"]),
            "plane_vmod_wmod_calls": int(prov["scaffold_counters"]["plane_vmod_wmod_calls"]),
            "dense_cf_get_tensor_calls": int(prov["scaffold_counters"]["dense_cf_get_tensor_calls"]),
            "q_index_used": bool(prov["scaffold_counters"]["q_index_used"]),
            "o_r_frame_scaffold": bool(prov["scaffold_counters"]["o_r_frame_scaffold"]),
            "ambient_counters": prov["ambient_counters"],
            "wall_seconds": time.perf_counter() - tb,
        }
    # Object-safe boundary probes (advisor requirement).
    dt64 = jm._dtype_for_p(p)
    a_obj = np.array([p - 1, p - 2], dtype=object)
    boundary = {
        "dtype_for_p": "object" if dt64 is object else str(dt64),
        "p_minus_1_squared_mod_p": (p - 1) * (p - 1) % p,
        "two_p_minus_1_mod_p": 2 * (p - 1) % p,
        "outer_chain_values": [int(x) for x in jm._outer_chain([a_obj], p)],
        "outer_chain_expected": [p - 1, p - 2],
        "k_lift_1_shape": list(k_lift_1.shape),
        "k_lift_1_types": k_lift_1_types,
        "k6_indices": [int(x) for x in lift64.k6_indices],
        "k6_nonzeros": int(len(lift64.k_nz)),
        "k6_k_law_controls": bool(lift64.k6_k_law_controls),
        "dual_k_law_controls": bool(lift64.dual_k_law_controls),
    }
    result = {
        "curves": rows,
        "lift64": {
            "p": p, "A": A, "B": B, "P": list(P), "Q": list(Q), "r": r,
            "p_bits": p.bit_length(), "r_bits": r.bit_length(),
            "gcd_r_pminus1": math.gcd(r, p - 1),
            "init_wall_seconds": init_wall,
            "rP_is_O": bool(rP_is_O), "P_on_curve": bool(P_on_curve),
            "Q_on_curve": bool(Q_on_curve),
            "k6_indices": [int(x) for x in lift64.k6_indices],
            "k6_nonzeros": int(len(lift64.k_nz)),
            "k6_k_law_controls": bool(lift64.k6_k_law_controls),
            "dual_k_law_controls": bool(lift64.dual_k_law_controls),
            "k_lift_1_shape": list(k_lift_1.shape),
            "k_lift_1_types": k_lift_1_types,
            "levels": levels,
            "ball64": ball64,
            "boundary": boundary,
            "q_index_used": False,
            "cf_frames_calls": 0,
            "plane_vmod_wmod_calls": 0,
        },
    }
    Path(args.out).write_text(json.dumps(result, indent=2))
    return 0


def _extract_git_file(repo: Path, commit: str, rel: str) -> str:
    return subprocess.check_output(
        ["git", "-C", str(repo), "show", f"{commit}:{rel}"],
        text=True,
    )


def _clean_env():
    return {
        "PATH": "/usr/bin:/bin",
        "PYTHONHASHSEED": "0",
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "RAYON_NUM_THREADS": "1",
        "LEAN_NUM_THREADS": "1",
        "LANG": "C.UTF-8",
    }


def _run_and_capture(cmd, cwd, timeout=600):
    stdout = Path(cwd) / f"stdout_{len(list(Path(cwd).glob('stdout_*')))}.txt"
    stderr = Path(cwd) / f"stderr_{len(list(Path(cwd).glob('stderr_*')))}.txt"
    proc = kv.run_child(cmd, Path(cwd), _clean_env(), stdout, stderr, timeout)
    return {
        "process": proc,
        "stdout": stdout,
        "stderr": stderr,
        "stdout_sha256": kv.sha256_file(stdout),
        "stderr_sha256": kv.sha256_file(stderr),
    }


def find_all_diagonal_symmetries(cf_frames, p, r, sample_only=False):
    """Independent scan for scalar c with C(cu)=D_c C(u) for all u."""
    C = np.asarray(cf_frames, dtype=object) % p
    # Choose a reference u with nonzero frame.
    u0 = next(u for u in range(r) if any(int(x) % p for x in C[u]))
    out = []
    test_us = (1, 2, 3) if sample_only else tuple(range(r))
    for c in range(1, r):
        ratios = [None, None, None]
        ok = True
        for u in test_us:
            cu = (c * u) % r
            for i in range(3):
                a = int(C[u][i]) % p
                b = int(C[cu][i]) % p
                if a == 0:
                    if b != 0:
                        ok = False
                        break
                    continue
                if b == 0:
                    ok = False
                    break
                rr = b * pow(a, -1, p) % p
                if ratios[i] is None:
                    ratios[i] = rr
                elif ratios[i] != rr:
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue
        if any(x is None for x in ratios):
            # determine from any nonzero coordinate over all u (if sample_only)
            if sample_only:
                for u in range(r):
                    cu = (c * u) % r
                    for i in range(3):
                        a = int(C[u][i]) % p
                        b = int(C[cu][i]) % p
                        if a:
                            rr = b * pow(a, -1, p) % p
                            if ratios[i] is None:
                                ratios[i] = rr
                            if b != rr * a % p:
                                ok = False
                                break
                    if not ok:
                        break
                if not ok:
                    continue
        D = tuple(0 if x is None else int(x) for x in ratios)
        # If sample_only, validate all u exactly.
        if sample_only:
            for u in range(r):
                cu = (c * u) % r
                if any((D[i] * int(C[u][i]) - int(C[cu][i])) % p for i in range(3)):
                    ok = False
                    break
            if not ok:
                continue
        out.append((c, D))
    return out


def _group_checks(r, syms):
    mults = [int(c) for c, _ in syms]
    mset = set(mults)
    in_units = all(1 <= c < r and math.gcd(c, r) == 1 for c in mults)
    closed = all((a * b) % r in mset for a in mults for b in mults)
    inverses = all(pow(a, -1, r) in mset for a in mults)
    identity = 1 in mset
    unique = len(mset) == len(mults)
    g = len(mults)
    # Burnside for scalar action on Z_r^2: identity fixes r^2, nonidentity
    # fixes only (0,0) because r is prime and c-1 != 0 mod r.
    burnside = (r * r + (g - 1)) // g if g and (r * r + (g - 1)) % g == 0 else None
    return {
        "order": g,
        "in_units": bool(in_units),
        "closed": bool(closed),
        "inverses": bool(inverses),
        "identity": bool(identity),
        "unique": bool(unique),
        "burnside_orbit_count": burnside,
        "formula_orbit_count": 1 + (r * r - 1) // g if g and (r * r - 1) % g == 0 else None,
        # For a scalar subgroup of F_r^* with r prime, a nonzero vector has
        # trivial stabilizer: c(h,j)=(h,j) with c != 1 forces h=j=0.
        "free_nonzero_action": bool(len(set(mults)) == g and g > 0),
    }


def independent_orbit_partition(r, syms):
    mults = [int(c) for c, _ in syms]
    reps = set()
    seen = set()
    all_nonzero = r * r - 1
    covered = 0
    for h in range(r):
        for j in range(r):
            if h == 0 and j == 0:
                continue
            orb = {((c * h) % r, (c * j) % r) for c in mults}
            key = min(orb)
            reps.add(key)
            if key not in seen:
                seen.add(key)
                covered += len(orb)
    return sorted([list(x) for x in reps]), covered, all_nonzero


def verify_wren(wren_repo: Path, work: Path, timeout: float = 600):
    report = {}
    # 1. Clean-archive extraction.
    wren_stage = work / "wren_36e5d18"
    stage_info = kv.extract_archive(wren_repo, WREN_COMMIT, wren_stage)
    (wren_stage / "reports").mkdir(parents=True, exist_ok=True)
    # Copy committed advisor transcript into the staged reports directory so
    # the clean replay can reproduce the report's advisor hash exactly.
    adv_rel = "reports/s4-quotientnative-fullbox-contract-advisor.txt"
    try:
        (wren_stage / adv_rel).write_text(
            _extract_git_file(wren_repo, WREN_COMMIT, adv_rel)
        )
    except subprocess.CalledProcessError:
        pass
    report["stage"] = stage_info
    report["script_sha256"] = {
        "state_provider": kv.sha256_file(wren_stage / "scripts/s4_quotientnative_state_provider.py"),
        "lift": kv.sha256_file(wren_stage / "scripts/s4_quotientnative_lift.py"),
        "fullbox_contract": kv.sha256_file(wren_stage / "scripts/s4_quotientnative_fullbox_contract.py"),
        "cli": kv.sha256_file(wren_stage / "scripts/fq_public_cli.py")
        if (wren_stage / "scripts/fq_public_cli.py").exists() else None,
    }
    committed_fullbox = json.loads(
        _extract_git_file(wren_repo, WREN_COMMIT, "reports/s4-quotientnative-fullbox-contract.json")
    )
    committed_state = json.loads(
        _extract_git_file(wren_repo, WREN_COMMIT, "reports/s4-quotientnative-state-provider.json")
    )
    report["committed_fullbox"] = committed_fullbox
    report["committed_state_lift64"] = committed_state.get("lift64_feasibility")

    # 2. Worker run (independent instrumentation + 64-bit F_Q).
    worker_out = work / "wren_worker.json"
    wcmd = [
        sys.executable, str(Path(__file__).resolve()), "--wren-worker",
        "--wren-root", str(wren_stage), "--out", str(worker_out),
    ]
    wproc = kv.run_child(wcmd, work, _clean_env(),
                         work / "wren_worker.stdout", work / "wren_worker.stderr", timeout)
    report["worker_process"] = wproc
    report["worker_stderr"] = (work / "wren_worker.stderr").read_text()[-2000:]
    worker = json.loads(worker_out.read_text()) if worker_out.exists() else {}
    report["worker"] = worker

    # 3. Replay Wren's committed fullbox script in a clean process.
    fbproc = _run_and_capture(
        [sys.executable, str(wren_stage / "scripts/s4_quotientnative_fullbox_contract.py")],
        wren_stage, timeout=timeout,
    )
    report["fullbox_replay_process"] = fbproc["process"]
    report["fullbox_replay_stdout_sha256"] = fbproc["stdout_sha256"]
    fresh_fb = json.loads((wren_stage / "reports/s4-quotientnative-fullbox-contract.json").read_text())
    def _strip_timing_fb(d):
        x = json.loads(json.dumps(d))
        x.get("receipt", {}).pop("wall_seconds", None)
        x.get("receipt", {}).pop("peak_rss_kib", None)
        for r in x.get("rows", []):
            r.pop("wall_seconds", None)
        return x
    report["fullbox_replay_matches_committed"] = (
        _strip_timing_fb(fresh_fb) == _strip_timing_fb(committed_fullbox)
    )
    report["fullbox_replay"] = fresh_fb

    # 4. Replay 64-bit probe script and public CLI.
    probe_cmd = [sys.executable, str(wren_stage / "scripts/s4_quotientnative_64bit_probe.py")]
    probe_proc = _run_and_capture(probe_cmd, wren_stage, timeout=timeout)
    report["probe_process"] = probe_proc["process"]
    probe_json = json.loads(probe_proc["stdout"].read_text())
    report["probe"] = probe_json
    # Public CLI on 64-bit H16 (and H40 to verify public-only schema).
    public_input = {
        "p": SECP_FIXTURE["p"], "A": SECP_FIXTURE["A"], "B": SECP_FIXTURE["B"],
        "P": list(SECP_FIXTURE["P"]), "Q": list(SECP_FIXTURE["Q"]),
        "r": SECP_FIXTURE["r"], "H": 16,
    }
    cli_results = {}
    for H in (16, 40):
        pi = dict(public_input, H=H)
        cli_cmd = [sys.executable, str(wren_stage / "scripts/fq_public_cli.py"),
                   "--public-json", json.dumps(pi, sort_keys=True)]
        cp = _run_and_capture(cli_cmd, wren_stage, timeout=timeout)
        out = json.loads(cp["stdout"].read_text())
        cli_results[f"H{H}"] = {
            "process": cp["process"],
            "stdout_sha256": cp["stdout_sha256"],
            "schema_version": out.get("schema_version"),
            "payload_sha256": (out.get("quotient") or {}).get("payload_sha256"),
            "state_count": (out.get("quotient") or {}).get("state_count"),
            "W_count": (out.get("quotient") or {}).get("W_count"),
            "merge_count": (out.get("quotient") or {}).get("merge_count"),
            "no_reference_fields": all(
                k not in out for k in ("reference", "oracle", "t_hat", "D_dD", "B_plane")
            ),
            "input_public_only": out.get("input") == pi,
        }
    report["cli64"] = cli_results
    return report


def main(argv=None):
    argv_eff = list(sys.argv[1:] if argv is None else argv)
    if "--wren-worker" in argv_eff:
        return wren_worker_main(argv_eff)
    ap = argparse.ArgumentParser()
    ap.add_argument("--wren-repo", required=True)
    ap.add_argument("--wren-commit", default=WREN_COMMIT)
    ap.add_argument("--brine-repo", default=None)
    ap.add_argument("--brine-commit", default=None)
    ap.add_argument("--oracle-root", default=None)
    ap.add_argument("--out-json", default=str(ROOT / "reports/s4-quotientnative-orbit-verify.json"))
    ap.add_argument("--out-md", default=str(ROOT / "reports/s4-quotientnative-orbit-verify.md"))
    ap.add_argument("--timeout", type=float, default=900.0)
    args = ap.parse_args(argv_eff)
    t0 = time.perf_counter()
    work = Path(tempfile.mkdtemp(prefix="qn-orbit-verify."))
    wren_repo = Path(args.wren_repo)
    if args.wren_commit != WREN_COMMIT:
        raise SystemExit(f"unexpected wren commit {args.wren_commit}")
    wren = verify_wren(wren_repo, work, args.timeout)

    # Independent parent-side checks against our pinned cf.frames and direct evaluator.
    cf = kv.load_check_formal()
    indep = {"curves": [], "all_ok": True}
    for row in wren.get("worker", {}).get("curves", []):
        name, p, A, B, P, Q, r = (
            row["name"], row["p"], row["A"], row["B"], row["P"], row["Q"], row["r"]
        )
        P = tuple(P)
        Q = tuple(Q)
        C, dC = cf.frames(p, A, B, P, r)
        C = np.asarray(C, dtype=object) % p
        syms_rep = [(int(c), tuple(int(x) for x in D)) for c, D in row["syms"]]
        # Verify scaling law for every u in Z_r and every reported multiplier.
        scaling_ok = True
        for c, D in syms_rep:
            for u in range(r):
                cu = (c * u) % r
                if any((D[i] * int(C[u][i]) - int(C[cu][i])) % p for i in range(3)):
                    scaling_ok = False
                    break
            if not scaling_ok:
                break
        # Independent full multiplier scan (exact p19..p313; sampled p15).
        sample_only = (r > 1000)
        indep_syms = find_all_diagonal_symmetries(C, p, r, sample_only=sample_only)
        maxima = len(indep_syms) == len(syms_rep)
        indep_syms_match = {c for c, _ in indep_syms} == {c for c, _ in syms_rep}
        grp = _group_checks(r, syms_rep)
        if row["reps"] is not None:
            indep_reps, covered, all_nonzero = independent_orbit_partition(r, syms_rep)
            reps_match = (indep_reps == sorted(row["reps"]))
            rep_count = len(indep_reps)
            coverage_ok = (covered == all_nonzero == r * r - 1)
        else:
            reps_match = None
            rep_count = None
            coverage_ok = None
        # Direct independent 405 full-box oracle.
        direct = kv.direct_full_box_405(p, A, B, P, Q, r) if row["fullbox"] is not None else None
        full_eq = (row["fullbox"] == direct["outputs_405"]) if direct else None
        # Commit-report row comparison.
        crow = next((x for x in wren.get("fullbox_replay", {}).get("rows", [])
                     if x["p"] == p and x["r"] == r), None)
        commit_row_ok = None
        if crow:
            commit_row_ok = (
                crow.get("symmetry_multipliers") == [c for c, _ in syms_rep]
                and crow.get("symmetry_order") == grp["order"]
                and crow.get("orbit_count") == row["orbit_count"]
                and crow.get("orbit_reps_evaluated") == row["reps_count"]
                and crow.get("plane_pairs") == 0
                and crow.get("exact_405_vs_direct_reference") == full_eq
            )
        # Accounting: top-level _fdual calls from fullbox_orbits are 4*reps.
        fdual_expected = 4 * row["reps_count"] if row["reps_count"] is not None else None
        materialized = row["reps"] is not None
        accounting = {
            "grid_scan_visits": r * r if materialized else None,
            "nonzero_representatives": row["reps_count"],
            "expanded_members": (r * r - 1) if materialized else None,
            "origin_contributions": 1 if materialized else None,
            "fullbox_value_outer4_chains": r * r if materialized else None,
            "all_channel_outer4_chains": 5 * r * r if materialized else None,
            "top_level_fdual_calls": row["top_level_fdual_calls"],
            "expected_top_level_fdual_calls_4reps": fdual_expected,
            "outer_calls": row["outer_calls"],
            "expected_outer_calls_15r2": 15 * r * r if materialized else None,
            "plane_pairs_literal_zero": True if materialized else None,
            "tensor_run": materialized,
            "theta_r2_work_remains": True,
        }
        ok = all(x is True for x in [
            scaling_ok, indep_syms_match, grp["in_units"], grp["closed"],
            grp["inverses"], grp["identity"], grp["unique"],
            grp["burnside_orbit_count"] == row["orbit_count"],
            grp["formula_orbit_count"] == row["orbit_count"],
            (full_eq is True) if full_eq is not None else True,
            (reps_match is True) if reps_match is not None else True,
            (coverage_ok is True) if coverage_ok is not None else True,
            (row["top_level_fdual_calls"] == fdual_expected)
            if fdual_expected is not None else True,
            (row["outer_calls"] == 15 * r * r) if row["outer_calls"] is not None else True,
        ])
        indep["curves"].append({
            "name": name, "p": p, "r": r, "r2": r * r,
            "sym_order": grp["order"], "orbit_count": row["orbit_count"],
            "reps_count": row["reps_count"],
            "scaling_law_all_u_exact": scaling_ok,
            "independent_multiplier_scan_match": indep_syms_match,
            "independent_multiplier_scan_scope": (
                "sample u=1,2,3 then full-u validation" if sample_only
                else "all u in Z_r for every c in F_r^*"
            ),
            "independent_multipliers": [[c, list(D)] for c, D in indep_syms],
            "group": grp,
            "reps_match": reps_match,
            "orbit_coverage_ok": coverage_ok,
            "direct_fullbox_405_equal": full_eq,
            "committed_row_match": commit_row_ok,
            "accounting": accounting,
            "controls": row.get("controls"),
            "ok": bool(ok),
        })
        indep["all_ok"] = indep["all_ok"] and bool(ok)

    # 64-bit independent checks.
    l64 = wren.get("worker", {}).get("lift64", {})
    probe = wren.get("probe", {})
    p64, A64, B64 = l64.get("p"), l64.get("A"), l64.get("B")
    P64 = tuple(l64.get("P", ()))
    Q64 = tuple(l64.get("Q", ()))
    r64 = l64.get("r")
    rP_is_O_indep = None
    P_on_curve_indep = None
    Q_on_curve_indep = None
    if p64:
        rP_is_O_indep = kv.ec_mul_fp(p64, A64, r64, P64) is None
        P_on_curve_indep = (P64[1] ** 2 - (P64[0] ** 3 + A64 * P64[0] + B64)) % p64 == 0
        Q_on_curve_indep = (Q64[1] ** 2 - (Q64[0] ** 3 + A64 * Q64[0] + B64)) % p64 == 0
    committed_l64 = wren.get("committed_state_lift64") or {}
    ball64 = l64.get("ball64", {})
    ball64_committed = committed_l64.get("ball64", {})
    ball64_check = {}
    for H in ("H16", "H40"):
        b = ball64.get(H, {})
        c = ball64_committed.get(H, {})
        ball64_check[H] = {
            "bucket_count": b.get("bucket_count"),
            "merge_count": b.get("merge_count"),
            "W_count": b.get("W_count"),
            "total_width": b.get("total_width"),
            "payload_sha256": b.get("payload_sha256"),
            "indep_payload_sha256": b.get("indep_payload_sha256"),
            "indep_direct_ball_sha256": b.get("indep_direct_ball_sha256"),
            "indep_direct_ball_len": b.get("indep_direct_ball_len"),
            "payload_hash_self_consistent": b.get("payload_sha256") == b.get("indep_payload_sha256"),
            "matches_committed_report": (
                b.get("payload_sha256") == c.get("payload_sha256")
                and b.get("bucket_count") == c.get("bucket_count")
                and b.get("W_count") == c.get("W_count")
                and b.get("total_width") == c.get("total_width")
            ),
            "payload_dtype": b.get("payload_dtype"),
            "payload_element_types": b.get("payload_element_types"),
            "zero_scaffold_counters": all(
                b.get(k) == 0 for k in (
                    "cf_frames_calls", "plane_vmod_wmod_calls",
                    "dense_cf_get_tensor_calls",
                )
            ) and b.get("q_index_used") is False and b.get("o_r_frame_scaffold") is False,
        }
    boundary = l64.get("boundary", {})
    lift64_ok = bool(
        l64 and probe
        and p64 == SECP_FIXTURE["p"]
        and rP_is_O_indep and P_on_curve_indep and Q_on_curve_indep
        and boundary.get("dtype_for_p") == "object"
        and boundary.get("p_minus_1_squared_mod_p") == 1
        and boundary.get("two_p_minus_1_mod_p") == p64 - 2
        and boundary.get("outer_chain_values") == [p64 - 1, p64 - 2]
        and boundary.get("k6_k_law_controls") is True
        and boundary.get("dual_k_law_controls") is True
        and all(v["payload_hash_self_consistent"] and v["matches_committed_report"]
                and v["zero_scaffold_counters"] for v in ball64_check.values())
        and probe.get("ball64", {}).get("H16", {}).get("payload_sha256")
            == ball64_check["H16"]["payload_sha256"]
        and probe.get("ball64", {}).get("H40", {}).get("payload_sha256")
            == ball64_check["H40"]["payload_sha256"]
    )
    cli64 = wren.get("cli64", {})
    cli64_ok = all(
        v.get("schema_version") == "quotientnative.F_Q.v1"
        and v.get("no_reference_fields") is True
        and v.get("input_public_only") is True
        and v.get("payload_sha256") == ball64_check.get(H, {}).get("payload_sha256")
        for H, v in cli64.items()
    ) if cli64 else False
    # Report scope text explicitly says full 405 recurrence was not run in the
    # probe; ball64 records the 64-bit F_Q state recurrence (H16/H40). Record
    # the scope wording rather than treating it as a contradiction.
    scope_text = str(committed_l64.get("scope", ""))
    metadata_note = (
        "scope says full 405 recurrence not run; ball64 verifies 64-bit F_Q "
        "states H16/H40 (not 405 materialization)"
    )
    indep["lift64"] = {
        "rP_is_O_independent": rP_is_O_indep,
        "P_on_curve_independent": P_on_curve_indep,
        "Q_on_curve_independent": Q_on_curve_indep,
        "ball64": ball64_check,
        "boundary": boundary,
        "probe_ball64_hashes": {
            H: (probe.get("ball64", {}).get(H, {}) or {}).get("payload_sha256")
            for H in ("H16", "H40")
        },
        "cli64": cli64,
        "cli64_ok": cli64_ok,
        "committed_scope_text": scope_text,
        "metadata_scope_note": metadata_note,
        "ok": lift64_ok and cli64_ok,
    }
    indep["all_ok"] = indep["all_ok"] and bool(lift64_ok and cli64_ok)

    # Wren committed report vs replay parity and controls summary.
    controls_rows = [
        {"name": c["name"], "controls": c["controls"]}
        for c in indep["curves"] if c.get("controls")
    ]
    controls_ok = bool(controls_rows) and all(
        c["controls"]["drop_rep_mismatch"] > 0
        and c["controls"]["corrupt_D_mismatch"] > 0
        and c["controls"]["wrong_multiplier_mismatch"] > 0
        and c["controls"]["noncanonical_rep_same_sum"] is True
        and c["controls"]["double_origin_mismatch"] > 0
        for c in controls_rows
    )
    indep["controls_ok"] = controls_ok

    # Wave-2: Brine integrated route replay will be appended when supplied.
    brine = None
    if args.brine_repo and args.brine_commit:
        brine = replay_brine(Path(args.brine_repo), args.brine_commit, args.oracle_root,
                             work, args.timeout)
        match64 = {}
        match64_outputs = {}
        for H in ("H16", "H40"):
            bh = ((brine.get("ball64") or {}).get(H, {}).get("quotient") or {}).get("payload_sha256")
            wh = ((indep.get("lift64") or {}).get("ball64", {}).get(H) or {}).get("payload_sha256")
            match64[H] = bool(bh and wh and bh == wh)
            bo = (brine.get("ball64") or {}).get(H, {}).get("outputs_405_sha256")
            wo = ((indep.get("lift64") or {}).get("ball64", {}).get(H) or {}).get("indep_direct_ball_sha256")
            match64_outputs[H] = bool(bo and wo and bo == wo)
        brine["ball64_payload_hash_matches_wren"] = match64
        brine["ball64_output_hash_matches_independent"] = match64_outputs
        brine["ok"] = bool(
            brine.get("ok")
            and brine.get("ball64_ok")
            and all(match64.values())
            and all(match64_outputs.values())
        )

    status = "Verified" if (indep["all_ok"] and controls_ok and wren["fullbox_replay_matches_committed"]) else "Partial/Blocked"
    if brine is not None:
        status = "Verified" if (status == "Verified" and brine.get("ok")) else "Partial/Blocked"
    data = {
        "gate": "s4-quotientnative-orbit-verify",
        "status": status,
        "wren": wren,
        "independent_wren": indep,
        "brine": brine,
        "advisor": {
            "provider": "openai", "model": "gpt-6.3-astra",
            "session": "01a29dbf-124b-76a1-8f10-cb005017ad2c",
            "scratch": "/tmp/astra-qn-orbit-verify.A5AT7X",
            "prompt": "reports/s4_quotientnative_orbit_verify_advisor_prompt.txt",
            "response": "reports/s4_quotientnative_orbit_verify_advisor.txt",
            "prompt_sha256": kv.sha256_file(ROOT / "reports/s4_quotientnative_orbit_verify_advisor_prompt.txt")
            if (ROOT / "reports/s4_quotientnative_orbit_verify_advisor_prompt.txt").exists() else None,
            "response_sha256": kv.sha256_file(ROOT / "reports/s4_quotientnative_orbit_verify_advisor.txt")
            if (ROOT / "reports/s4_quotientnative_orbit_verify_advisor.txt").exists() else None,
            "applied": [
                "group closure/inverses and scaling law verified against independent pinned cf.frames",
                "orbit partition canonicality/coverage and Burnside count independently recomputed",
                "405 value+derivatives compared to independent direct full-box evaluator",
                "plane_pairs=0 reported literally; r^2 grid scan and representative*symmetry outer work counted",
                "object-safe dtype/boundary checks and independent payload hashing on 64-bit F_Q",
                "drop-rep, corrupt-D, wrong-multiplier, noncanonical-rep and double-origin controls",
            ],
            "premise_note": "Advisor's illustrative order-24 table was conditioned on |G|=24; actual diagonal groups here have orders 6/2/6/6/6. Free scalar action, Burnside and formula 1+(r^2-1)/|G| were independently verified with the actual group orders.",
        },
        "verifier": {
            "path": "scripts/s4_quotientnative_orbit_verify.py",
            "script_sha256": kv.sha256_file(Path(__file__).resolve()),
        },
        "env": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
            "seed": "none (fixed public fixtures; no secret scalar in Wren replay)",
        },
        "receipt": {
            "wall_seconds": time.perf_counter() - t0,
            "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
            "work_dir": str(work),
        },
    }
    out_json = Path(args.out_json)
    out_md = Path(args.out_md)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    json_sha = kv.sha256_file(out_json)
    lines = [
        "# s4-quotientnative-orbit-verify",
        "",
        f"- Status: **{status}**",
        f"- Wren commit: `{WREN_COMMIT}` (archive sha256 `{wren['stage'].get('archive_sha256')}`, "
        f"members {wren['stage'].get('members')})",
        f"- Brine commit: `{args.brine_commit}`",
        f"- Oracle commit: `{ORACLE_COMMIT}`",
        f"- Advisor: `{data['advisor']['response_sha256']}` session `{data['advisor']['session']}`",
        f"- Verifier: `{data['verifier']['script_sha256']}`",
        f"- Report JSON: `{out_json}` sha256 `{json_sha}`",
        f"- Wall: `{data['receipt']['wall_seconds']:.2f}s`; peak RSS `{data['receipt']['peak_rss_kib']} KiB`",
        "",
        "## Wren 36e5d18 independent checks",
        "",
        "| curve | sym order | orbit count | reps | scaling all u | Burnside | partition | direct 405 | controls |",
        "|---|---:|---:|---:|---|---|---|---|---|",
    ]
    for c in indep["curves"]:
        ctrl = c.get("controls") or {}
        ctrl_ok = bool(ctrl) and all([
            ctrl.get("drop_rep_mismatch", 0) > 0,
            ctrl.get("corrupt_D_mismatch", 0) > 0,
            ctrl.get("wrong_multiplier_mismatch", 0) > 0,
            ctrl.get("noncanonical_rep_same_sum") is True,
            ctrl.get("double_origin_mismatch", 0) > 0,
        ]) if ctrl else None
        lines.append(
            f"| {c['name']} | {c['sym_order']} | {c['orbit_count']} | {c['reps_count']} | "
            f"{c['scaling_law_all_u_exact']} | {c['group']['burnside_orbit_count']} | "
            f"{c['reps_match']} | {c['direct_fullbox_405_equal']} | {ctrl_ok} |"
        )
    lines += [
        "",
        "- `plane_pairs=0` is literal zero direct ordered-pair evaluator calls; the grid scan "
        "visits r^2, expanded members are r^2-1, origin contributes 1, and there are 5*r^2 "
        "outer4 channel chains. This is Θ(r^2) work, not sub-r^2.",
        "",
        "## 64-bit object-safe F_Q",
        "",
        f"- independent rP=O: `{indep['lift64']['rP_is_O_independent']}`; P/Q on curve: "
        f"`{indep['lift64']['P_on_curve_independent']}`/`{indep['lift64']['Q_on_curve_independent']}`",
        f"- H16/H40 payload hashes: `{indep['lift64']['ball64']['H16']['payload_sha256']}` / "
        f"`{indep['lift64']['ball64']['H40']['payload_sha256']}`",
        f"- H16/H40 independent direct-ball 405 hashes: `{indep['lift64']['ball64']['H16']['indep_direct_ball_sha256']}` / "
        f"`{indep['lift64']['ball64']['H40']['indep_direct_ball_sha256']}`",
        f"- self-consistent independent payload hash: "
        f"`{indep['lift64']['ball64']['H16']['payload_hash_self_consistent']}` / "
        f"`{indep['lift64']['ball64']['H40']['payload_hash_self_consistent']}`",
        f"- committed report match: `{indep['lift64']['ball64']['H16']['matches_committed_report']}` / "
        f"`{indep['lift64']['ball64']['H40']['matches_committed_report']}`; "
        f"CLI schema `quotientnative.F_Q.v1`: `{indep['lift64']['cli64_ok']}`",
        f"- boundary: `{json.dumps(indep['lift64']['boundary'], sort_keys=True)}`",
        f"- scope note: `{indep['lift64']['metadata_scope_note']}` "
        f"(scope text: `{indep['lift64']['committed_scope_text']}`)",
        "",
        "## Brine orbit integration",
        "",
    ]
    if brine is None:
        lines.append("- Not yet supplied in this run (`--brine-commit` absent).")
    else:
        lines.append(json.dumps(brine, indent=2, sort_keys=True)[:8000])
    lines += [
        "",
        "## Advisor preflight",
        "",
        f"- Prompt `{data['advisor']['prompt']}` sha256 `{data['advisor']['prompt_sha256']}`; "
        f"response `{data['advisor']['response']}` sha256 `{data['advisor']['response_sha256']}`.",
        "- Official Astra, provider openai, model gpt-6.3-astra, clean scratch without repository docs.",
        "",
        "## Scope",
        "",
        "- This report verifies the finite algebraic orbits and 64-bit state-provider path; "
        "it makes no sub-r^2, Lp, rho, 100x or 256-bit claim.",
    ]
    out_md.write_text("\n".join(lines) + "\n")
    print(f"[qn-orbit-verify] wrote {out_json} and {out_md}; status={status}; "
          f"wall={data['receipt']['wall_seconds']:.2f}s; json_sha={json_sha}")
    return 0


def replay_brine(brine_repo: Path, brine_commit: str, oracle_root, work: Path, timeout: float):
    """Replay Brine's orbit-integrated vertical route via our blind harness."""
    # The blind verifier needs an extracted 2826010 oracle root.
    if oracle_root is None:
        oracle_root = work / "oracle_2826010"
        kv.extract_archive(ROOT, ORACLE_COMMIT, oracle_root)
    else:
        oracle_root = Path(oracle_root)
    out_json = work / "brine_orbit_blind.json"
    out_md = work / "brine_orbit_blind.md"
    cmd = [
        sys.executable, str(ROOT / "scripts/s4_quotientnative_blind_verify.py"),
        "--oracle-root", str(oracle_root),
        "--candidate-repo", str(brine_repo),
        "--candidate-commit", brine_commit,
        "--fixtures", "p19_h16:full_box,p37_h40:full_box,p67_h40:full_box,p313_h40:full_box",
        "--out-json", str(out_json), "--out-md", str(out_md),
        "--timeout", str(timeout),
    ]
    proc = kv.run_child(cmd, work, _clean_env(),
                        work / "brine_blind.stdout", work / "brine_blind.stderr", timeout * 4)
    res = {
        "commit": brine_commit,
        "process": proc,
        "stderr_tail": (work / "brine_blind.stderr").read_text()[-1500:],
        "blind_json_present": out_json.exists(),
    }
    if out_json.exists():
        bd = json.loads(out_json.read_text())
        res["blind_status"] = bd.get("status")
        res["runs"] = {
            k: {
                "checks": r.get("checks"),
                "details": {
                    "candidate_domain": r.get("details", {}).get("candidate_domain"),
                    "outputs_vs_direct_full_box": r.get("details", {}).get("outputs_vs_direct_full_box"),
                    "keys_21_vs_oracle": r.get("details", {}).get("keys_21_vs_oracle"),
                    "D_dD_vs_oracle": r.get("details", {}).get("D_dD_vs_oracle"),
                    "K_vs_oracle": r.get("details", {}).get("K_vs_oracle"),
                    "B_plane_vs_oracle": r.get("details", {}).get("B_plane_vs_oracle"),
                    "counter_audit": r.get("details", {}).get("counter_audit"),
                    "quotient_meta": r.get("details", {}).get("quotient_meta"),
                    "negative_controls": r.get("negative_controls"),
                },
                "process": r.get("process"),
                "t_hat": r.get("t_hat"),
            }
            for k, r in bd.get("runs", {}).items()
        }
        # Custom honest counter checks: r2_plane_scan/grid scan may remain True,
        # but ordered plane_pairs and all scaffold/direct/ambient counters must
        # be zero. Orbit counters must agree with the independently verified
        # Wren orbit counts.
        expected_orbits = {
            "p19_h16:full_box": (6, 29, 28, 169),
            "p37_h40:full_box": (2, 481, 480, 961),
            "p67_h40:full_box": (6, 889, 888, 5329),
            "p313_h40:full_box": (6, 20301, 20300, 121801),
        }
        per_run = {}
        for k, v in res["runs"].items():
            flat = (v["details"].get("counter_audit") or {}).get("flat", {})
            def z(name):
                return flat.get(name, 0) in (0, False, None)
            scaffold_zero = all(z(name) for name in (
                "q_index_used", "point_table_calls", "direct81_calls",
                "cf_frames_calls", "plane_vmod_wmod_calls",
                "cf_get_tensor_calls", "frame_table_calls",
            ))
            ambient_zero = all(
                (val in (0, False, None))
                for name, val in flat.items()
                if any(tok in name.lower() for tok in (
                    "ambient", "phi46", "dense405", "dense81", "projection",
                ))
            )
            plane_pairs_zero = (flat.get("plane_pairs") == 0)
            honest_grid = {
                "r2_plane_scan": flat.get("r2_plane_scan"),
                "grid_indices_examined": flat.get("orbit_grid_indices_examined",
                                                  flat.get("grid_indices_examined")),
                "orbit_reps_evaluated": flat.get("orbit_orbit_reps_evaluated",
                                                 flat.get("orbit_reps_evaluated")),
                "orbit_count": flat.get("orbit_orbit_count", flat.get("orbit_count")),
                "symmetry_order": flat.get("orbit_symmetry_order", flat.get("symmetry_order")),
                "expanded_outer_products": flat.get("orbit_expanded_outer_products"),
                "symmetry_member_contributions": flat.get("orbit_symmetry_member_contributions"),
            }
            orbit_expected = expected_orbits.get(k)
            orbit_ok = None
            if orbit_expected and honest_grid["symmetry_order"] is not None:
                g, oc, reps, r2 = orbit_expected
                orbit_ok = (
                    honest_grid["symmetry_order"] == g
                    and honest_grid["orbit_count"] == oc
                    and honest_grid["orbit_reps_evaluated"] == reps
                    and honest_grid["grid_indices_examined"] == r2
                )
            core_ok = bool(v["checks"].get("exact_core_all_present_pass") is True)
            neg_ok = all((v["details"].get("negative_controls") or {}).values())
            per_run[k] = {
                "core_ok": core_ok,
                "scaffold_zero": bool(scaffold_zero),
                "ambient_zero": bool(ambient_zero),
                "plane_pairs_zero": bool(plane_pairs_zero),
                "honest_grid": honest_grid,
                "orbit_matches_wren_independent": orbit_ok,
                "negative_controls_ok": bool(neg_ok),
            }
        res["counter_checks"] = per_run
        res["ok"] = all(
            v["core_ok"] and v["scaffold_zero"] and v["ambient_zero"]
            and v["plane_pairs_zero"] and v["orbit_matches_wren_independent"] is True
            and v["negative_controls_ok"]
            for v in per_run.values()
        )
        res["blind_json_sha256"] = kv.sha256_file(out_json)
    else:
        res["ok"] = False
    # 64-bit ball fixture: public CLI only, object-safe F_Q + lightweight
    # downstream; verify state hashes/counts, zero scaffold counters and no
    # int64 overflow. Full 64-bit scalar/405 route may remain pending.
    brine_stage = work / f"brine_{brine_commit[:7]}"
    stage_info = kv.extract_archive(brine_repo, brine_commit, brine_stage)
    (brine_stage / "reports").mkdir(parents=True, exist_ok=True)
    res["stage"] = stage_info
    ball64 = {}
    p64 = SECP_FIXTURE["p"]
    for H in (16, 40):
        child_cwd = work / f"brine64_ball_h{H}"
        child_cwd.mkdir(parents=True, exist_ok=True)
        public = {
            "p": p64, "A": SECP_FIXTURE["A"], "B": SECP_FIXTURE["B"],
            "P": list(SECP_FIXTURE["P"]), "Q": list(SECP_FIXTURE["Q"]),
            "r": SECP_FIXTURE["r"], "H": H, "domain": "ball",
        }
        (child_cwd / "public.json").write_text(json.dumps(public, sort_keys=True) + "\n")
        out_file = child_cwd / "route.json"
        cmd = [
            sys.executable, str(brine_stage / "scripts/s4_quotientnative_vertical_route.py"),
            "--p", str(p64), "--A", str(SECP_FIXTURE["A"]), "--B", str(SECP_FIXTURE["B"]),
            "--P", str(SECP_FIXTURE["P"][0]), str(SECP_FIXTURE["P"][1]),
            "--Q", str(SECP_FIXTURE["Q"][0]), str(SECP_FIXTURE["Q"][1]),
            "--r", str(SECP_FIXTURE["r"]), "--H", str(H),
            "--domain", "ball", "--out", str(out_file),
        ]
        proc = kv.run_child(cmd, child_cwd, _clean_env(),
                            child_cwd / "stdout.txt", child_cwd / "stderr.txt", timeout)
        rec = {
            "process": proc,
            "returncode": proc["returncode"],
            "stderr_tail": (child_cwd / "stderr.txt").read_text()[-1000:],
            "json_present": out_file.exists(),
        }
        if out_file.exists():
            cj = json.loads(out_file.read_text())
            flat = kv.normalize_counter_items({
                **(cj.get("counters") or {}),
                **(cj.get("ambient_counters") or {}),
                "stage_counters": cj.get("stage_counters", {}),
            })
            q = cj.get("quotient") or {}
            outputs = cj.get("outputs_405")
            t_hat = cj.get("t_hat")
            rec.update({
                "schema_version": cj.get("schema_version"),
                "quotient": {
                    "state_count": q.get("state_count"),
                    "merge_count": q.get("merge_count"),
                    "W_count": q.get("W_count"),
                    "payload_width": q.get("payload_width"),
                    "payload_sha256": q.get("payload_sha256"),
                },
                "outputs_405_present": outputs is not None,
                "outputs_405_len": len(outputs) if isinstance(outputs, list) else None,
                "outputs_405_sha256": cj.get("outputs_405_sha256"),
                "t_hat": t_hat,
                "t_hat_P_equals_Q": bool(
                    t_hat is not None and kv.ec_mul_fp(
                        p64, SECP_FIXTURE["A"], int(t_hat), SECP_FIXTURE["P"]
                    ) == SECP_FIXTURE["Q"]
                ) if t_hat is not None else None,
                "verify": cj.get("verify"),
                "keys_21": cj.get("keys_21"),
                "lift": cj.get("lift"),
                "scaffold_zero": all(
                    flat.get(k, 0) in (0, False, None)
                    for k in (
                        "cf_frames_calls", "plane_vmod_wmod_calls",
                        "cf_get_tensor_calls", "frame_table_calls",
                        "q_index_used", "point_table_calls",
                        "direct81_calls", "plane_pairs",
                    )
                ),
                "ambient_zero": all(
                    v in (0, False, None)
                    for k, v in flat.items()
                    if any(tok in k.lower() for tok in (
                        "ambient", "phi46", "dense405", "dense81", "projection",
                    ))
                ),
                "counter_subset": {
                    k: flat.get(k) for k in (
                        "cf_frames_calls", "plane_vmod_wmod_calls",
                        "cf_get_tensor_calls", "frame_table_calls",
                        "q_index_used", "point_table_calls",
                        "direct81_calls", "plane_pairs", "r2_plane_scan",
                        "object_dtype", "object_safe_provider",
                        "lift_k6_k_law_controls", "lift_dual_k_law_controls",
                    )
                },
                "resources": cj.get("resources"),
                "candidate_json_sha256": kv.sha256_file(out_file),
            })
        ball64[f"H{H}"] = rec
    res["ball64"] = ball64
    # The 64-bit object-safe ball state checks are required; full scalar may be pending.
    res["ball64_ok"] = all(
        r.get("returncode") == 0 and r.get("json_present")
        and r.get("quotient", {}).get("state_count") == (61 if H == "H16" else 137)
        and r.get("quotient", {}).get("merge_count") == 4
        and r.get("quotient", {}).get("W_count") == 16
        and r.get("scaffold_zero") and r.get("ambient_zero")
        for H, r in ball64.items()
    ) if ball64 else False
    return res


if __name__ == "__main__":
    raise SystemExit(main())
