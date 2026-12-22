#!/usr/bin/env python3
"""Run the public full_box route with the Fseries component provider.

Exercises the actual public CLI (`s4_quotientnative_vertical_route.py`) on
p19..p313, p1033 and p15 and checks:
  * exact t_hat and [t]P=Q;
  * keys_21, D/dD analytic parity, K rank/rows, B_plane;
  * r2_plane_scan=0, plane_pairs=0, direct81_calls=0, q_index_used=0;
  * charged setup, support, field-op and wall/RSS costs;
  * 64-bit attempt/timeout blocker.

The default provider is `s4_fseries_component_provider.py` (the exact
cross-orbit Fseries contraction plus the 3x3 F_p2 basis inverse).  The CLI
also supports `--provider-module/--provider-function` for a future Wren
sub-r^2 label-sum provider.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import geom_e2e_full as full

ROUTE = ROOT / "scripts" / "s4_quotientnative_vertical_route.py"
CURVES = [
    ("canonical_p19_r13", 19, 0, 2, (4, 3), 13, 7,
     "c0367c10a507cf911e4876bed6ee571a752978791bdbf4ac347181f072e82f61",
     "7d550556b5aaccd536b2e9a98f05565adcaed3f36fc977efdebbcda18391593a"),
    ("larger_p37_r31", 37, 5, 11, (0, 14), 31, 12,
     "23b1fbcfa6e5f3a5eccfe8ba6d4ab1888de51e6b9b7b8f20856b94087bf9d12c",
     "04dc8584a4f96e0f24e6eed91013a56a60d20824c6303392cc4951272301ad6c"),
    ("larger_p67_r73", 67, 0, 2, (2, 12), 73, 3,
     "0cf4df9dc8949921a55d22f0e664d3538511d8615b18eda6b06e0a5031dd5fb6",
     "d81f771e93d1688731fd96c154f89d3bb1450ea2dc12a988f10922d9fabb9869"),
    ("larger_p313_r349", 313, 0, 10, (1, 18), 349, 17,
     "26326bb649ba2fc9062409ea310b40ece29b8433db5c40d9535229842e78b6c8",
     "10babe2c52e02837736cfa33e6fa78d2e6685c981e50f2e6df3b1196eebf281f"),
    ("larger_p1033_r1087", 1033, 0, 5, (1, 218), 1087, 7, None, None),
    ("p15_p16477_r16693", 16477, 0, 2, (14928, 11036), 16693, 7,
     None, "9d621802f4214ef6216e09340435888a65b69a40ef408b4d33f0faa9204d5a47"),
]
FIX64 = {
    "p": 9223372037854778803, "A": 0, "B": 2, "r": 9223372043186831161,
    "P": (2956600822393573338, 6122711628536858124),
    "Q": (4020367408607334044, 2958899958361699228),
}


def _cmd_for_curve(name, p, A, B, P, Q, r, out_path, H=16):
    return [
        sys.executable, str(ROUTE),
        "--p", str(p), "--A", str(A), "--B", str(B),
        "--P", str(P[0]), str(P[1]),
        "--Q", str(Q[0]), str(Q[1]),
        "--r", str(r), "--H", str(H),
        "--domain", "full_box", "--fullbox-provider", "fseries",
        "--out", str(out_path),
    ]


def run_one(name, p, A, B, P, r, t, accepted_sha, accepted_json_sha):
    Q = full._ec_mul_fp(p, A, t, P)
    with tempfile.TemporaryDirectory(prefix="s4-fseries-route-") as td:
        out_path = Path(td) / "route.json"
        cmd = _cmd_for_curve(name, p, A, B, P, Q, r, out_path)
        t0 = time.perf_counter()
        cp = subprocess.run(
            cmd, cwd=str(ROOT), capture_output=True, text=True, timeout=180
        )
        wall = time.perf_counter() - t0
        if cp.returncode != 0:
            return {"curve": name, "exit_code": cp.returncode,
                    "stderr": cp.stderr[-2000:], "wall_seconds": wall}
        d = json.loads(out_path.read_text())
    out405 = d["outputs_405"]
    json_sha = hashlib.sha256(json.dumps(out405).encode()).hexdigest()
    forbidden = d["stage_counters"]["forbidden"]
    support = d.get("support") or {}
    counts = d["counters"]
    return {
        "curve": name, "p": p, "r": r, "r2": r * r,
        "exit_code": 0,
        "producer": d.get("producer"),
        "provider": d.get("provider"),
        "scalar_path": d["quotient"].get("scalar_path"),
        "t_hat": d["t_hat"], "expected_t_hat": t,
        "verify": d["verify"],
        "keys_21_ok": d["keys_21"].get("ok"),
        "D_analytic_equal": d["D_dD"].get("D_analytic_equal"),
        "K_rank": d["K"]["rank"], "K_rows": d["K"]["rows"],
        "B_plane_q_in_plane": d["B_plane"].get("q_in_plane"),
        "B_plane_orth_ok": d["B_plane"].get("orth_ok"),
        "outputs_405_sha256": d.get("outputs_405_sha256"),
        "outputs_405_json_sha256": json_sha,
        "accepted_output_sha256": accepted_sha,
        "accepted_output_sha_match": None if accepted_sha is None else d.get("outputs_405_sha256") == accepted_sha,
        "accepted_json_sha256": accepted_json_sha,
        "accepted_json_sha_match": None if accepted_json_sha is None else json_sha == accepted_json_sha,
        "forbidden": {
            "r2_plane_scan": forbidden.get("r2_plane_scan"),
            "plane_pairs": forbidden.get("plane_pairs"),
            "direct81_calls": forbidden.get("direct81_calls"),
            "q_index_used": forbidden.get("q_index_used"),
            "cf_frames_calls": forbidden.get("cf_frames_calls"),
            "point_table_calls": forbidden.get("point_table_calls"),
        },
        "support": support,
        "counter_costs": {
            "setup_r_loop": counts.get("setup_r_loop"),
            "p_table_entries": counts.get("p_table_entries"),
            "cf_frames_calls": counts.get("cf_frames_calls"),
            "support_orbits": counts.get("support_orbits"),
            "nonzero_orbit_reps": counts.get("nonzero_orbit_reps"),
            "total_fp2_muls": counts.get("total_fp2_muls"),
            "total_fp_scalar_muls": counts.get("total_fp_scalar_muls"),
            "basis_inverse_fp2_muls": counts.get("basis_inverse_fp2_muls"),
        },
        "resources": d.get("resources"),
        "wall_seconds": wall,
        "cli_command": " ".join(cmd),
    }


def attempt_64bit(timeout=15):
    Q = FIX64["Q"]
    with tempfile.TemporaryDirectory(prefix="s4-fseries-64-") as td:
        out_path = Path(td) / "route64.json"
        cmd = _cmd_for_curve(
            "s3_64bit_fixture", FIX64["p"], FIX64["A"], FIX64["B"],
            FIX64["P"], Q, FIX64["r"], out_path, H=16,
        )
        t0 = time.perf_counter()
        try:
            cp = subprocess.run(
                cmd, cwd=str(ROOT), capture_output=True, text=True, timeout=timeout
            )
            return {
                "status": "completed" if cp.returncode == 0 else "failed",
                "exit_code": cp.returncode, "wall_seconds": time.perf_counter() - t0,
                "stdout_tail": cp.stdout[-1000:], "stderr_tail": cp.stderr[-1000:],
                "out_exists": out_path.exists(),
            }
        except subprocess.TimeoutExpired as exc:
            return {
                "status": "timeout",
                "timeout_seconds": timeout,
                "wall_seconds": time.perf_counter() - t0,
                "blocker": (
                    "cross-orbit Fseries setup has O(r) loops (build_p_table, cf.frames, "
                    "lambda tables) with r=9223372043186831161 and int64 p^2 arrays; "
                    "no 64-bit output before timeout"
                ),
                "stdout_tail": (exc.stdout or "")[-1000:] if isinstance(exc.stdout, str) else "",
                "stderr_tail": (exc.stderr or "")[-1000:] if isinstance(exc.stderr, str) else "",
                "cmd": " ".join(cmd),
            }


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=str(ROOT / "reports"))
    ap.add_argument("--timeout64", type=int, default=15)
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    script_sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

    rows = [run_one(*c) for c in CURVES]
    attempt64 = attempt_64bit(args.timeout64)

    # Compare D/dD/c/alpha/beta against the committed 4db063b parity receipt
    # for p1033 and p15 (405 scalar-critical path).
    parity_path = ROOT / "reports" / "s4-fseries-cross-orbit-aggregation.json"
    parity = json.loads(parity_path.read_text()) if parity_path.exists() else {"rows": []}
    parity_rows = {r["name"]: r for r in parity.get("rows", [])}
    for row in rows:
        pr = parity_rows.get(row["curve"])
        if pr is None:
            pr = parity_rows.get(f"p{row['p']}_r{row['r']}")
        if pr is None:
            pr = next(
                (x for x in parity.get("rows", [])
                 if x.get("p") == row["p"] and x.get("r") == row["r"]),
                None,
            )
        if pr is not None:
            row["accepted_c_alpha_beta_4db063b"] = {
                "c_exact": pr.get("c_exact_vs_4db"),
                "alpha_exact": pr.get("alpha_exact_vs_4db"),
                "beta_exact": pr.get("beta_exact_vs_4db"),
                "D_dD_exact": pr.get("D_dD_exact_vs_4db"),
                "t_hat": pr.get("t_hat"),
            }

    checks = {
        "all_cli_exit_zero": all(r.get("exit_code") == 0 for r in rows),
        "all_t_hat_expected": all(r.get("t_hat") == r.get("expected_t_hat") for r in rows),
        "all_t_hat_P_equals_Q": all(r.get("verify", {}).get("t_hat_P_equals_Q") for r in rows),
        "all_keys_21_ok": all(r.get("keys_21_ok") for r in rows),
        "all_D_analytic_equal": all(r.get("D_analytic_equal") for r in rows),
        "all_K_rank_323_rows_328": all(r.get("K_rank") == 323 and r.get("K_rows") == 328 for r in rows),
        "all_B_plane_in_plane": all(r.get("B_plane_q_in_plane") for r in rows),
        "forbidden_four_zero": all(
            r["forbidden"].get(k) == 0
            for r in rows for k in (
                "r2_plane_scan", "plane_pairs", "direct81_calls", "q_index_used"
            )
        ),
        "all_scalar_path_label_sums": all(r.get("scalar_path") == "label_sums" for r in rows),
        "accepted_405_sha_matches": all(
            r.get("accepted_output_sha_match") is not False for r in rows
        ) and all(r["accepted_output_sha_match"] for r in rows if r.get("accepted_output_sha256")),
        "accepted_json_405_sha_matches": all(
            r["accepted_json_sha_match"] for r in rows if r.get("accepted_json_sha256")
        ),
        "support_below_r2_all": all(
            r.get("support", {}).get("support_orbits", r["r2"]) < r["r2"] for r in rows
        ),
        "p1033_p15_parity_available": all(
            r.get("accepted_c_alpha_beta_4db063b", {}).get("D_dD_exact")
            for r in rows if r["curve"] in (
                "larger_p1033_r1087", "p15_p16477_r16693"
            )
        ),
    }
    all_pass = all(checks.values())
    wall = time.perf_counter() - t0
    rss = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    receipt = {
        "gate": "s4-fseries-public-route",
        "status": "Supported, not verified (independent replay pending): public full_box route wired to Fseries component provider; exact t_hat/keys/DdD/K/B on p19..p313,p1033,p15 with r2_plane_scan=plane_pairs=direct81=q_index=0; 64-bit attempt timeout/O(r) blocker; no sub-r^2 field-op claim.",
        "advisor_transcript": "reports/s4-fseries-public-route-advisor.txt",
        "script": "scripts/s4_fseries_public_route.py",
        "script_sha256": script_sha,
        "all_checks_pass": all_pass,
        "checks": checks,
        "rows": rows,
        "attempt_64bit": attempt64,
        "scope": {
            "provider": "s4_fseries_component_provider (cross-orbit Fseries + H-basis inverse); CLI provider seam supports --provider-module/--provider-function",
            "scalar_path": "label sums c/alpha/beta -> deep.analytic_dl -> recover_from_DdD -> t_hat; 405 retained as parity/invariant output",
            "no_hidden_r2": "r2_plane_scan=0, plane_pairs=0, direct81_calls=0, q_index_used=0 in all rows",
            "support_vs_field_ops": "support_orbits < r^2 on all rows; total_fp2_muls > r^2 for p37+ (honest finite counts; no sub-r^2 field-op claim)",
            "setup_charges": "O(r) build_p_table, cf.frames table and lambda setup explicitly counted",
            "64bit": "attempt timed out on O(r) setup + int64 p^2 arrays; no full 64-bit [t]P=Q claim",
        },
        "resources": {"driver_wall_seconds": wall, "driver_peak_rss_kib": rss},
        "tool_versions": {"python": platform.python_version(),
                          "numpy": __import__("numpy").__version__},
        "command": "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_fseries_public_route.py",
    }
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "s4-fseries-public-route.json").write_text(json.dumps(receipt, indent=2) + "\n")
    lines = [
        "# s4-fseries-public-route",
        "",
        f"Status: **{receipt['status']}**",
        "",
        f"- Script: `{receipt['script']}` (sha256 `{script_sha}`)",
        f"- Advisor: `{receipt['advisor_transcript']}`",
        f"- Checks: `{'PASS' if all_pass else 'FAIL'}`; driver wall `{wall:.2f}s`; peak RSS `{rss} KiB`",
        "",
        "| curve | r | support/r^2 | fp2/r^2 | t_hat | verify | keys | D anal | K | B plane | r2=0/pairs=0/d81=0/qidx=0 |",
        "|---|---:|---:|---:|---:|---|---|---|---|---|---|",
    ]
    for r in rows:
        s = r.get("support", {})
        lines.append(
            f"| {r['curve']} | {r['r']} | {s.get('support_orbits')}/{r['r2']} | "
            f"{s.get('total_fp2_muls')} ({s.get('fp2_over_r2', 0):.3f}x) | "
            f"{r['t_hat']} | {r['verify'].get('t_hat_P_equals_Q')} | {r['keys_21_ok']} | "
            f"{r['D_analytic_equal']} | {r['K_rank']}/{r['K_rows']} | "
            f"{r['B_plane_q_in_plane']} | "
            f"{r['forbidden']['r2_plane_scan']}/{r['forbidden']['plane_pairs']}/"
            f"{r['forbidden']['direct81_calls']}/{r['forbidden']['q_index_used']} |"
        )
    lines += [
        "",
        "- p1033/p15 scalar route parity: c/alpha/beta/DdD exact vs committed 4db063b",
        "  receipt (`reports/s4-fseries-cross-orbit-aggregation.json`); p15 405 JSON",
        "  hash matches Wren `7c5590d` (`9d621802...`).",
        "- 64-bit attempt:",
        f"  `{attempt64}`",
        "- No 100x/sub-r^2/Lp/rho claim.",
    ]
    (out_dir / "s4-fseries-public-route.md").write_text("\n".join(lines) + "\n")
    print(json.dumps({
        "all_checks_pass": all_pass,
        "failed": [k for k, v in checks.items() if not v],
        "rows": [(r["curve"], r["t_hat"], r["keys_21_ok"], r["forbidden"]) for r in rows],
        "attempt_64bit": attempt64.get("status"),
        "wall_seconds": wall, "peak_rss_kib": rss,
    }, indent=2))
    return 0 if all_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
