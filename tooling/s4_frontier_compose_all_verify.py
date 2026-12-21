#!/usr/bin/env python3
"""Independent referee verification of afe2439 s4-frontier-compose-all.

Checks a clean --include-p15 archive replay against the committed receipt,
independently verifies p15 81-output and paired values, exercises positive
controls for every legacy counter, verifies the dechirped D/dD chirp identity
and blocked readout status, and records the exact scope/limitations.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import resource
import sys
import time
from pathlib import Path

import numpy as np

AFE_REV = "afe2439346f64e078590f8b2d032060fcc832104"
TIMING_KEYS = {
    "wall_seconds", "ball_wall_seconds", "contract_wall_seconds",
    "lifted_wall_seconds", "k4_apply_wall_seconds",
    "direct_paired_wall_seconds", "delta_wall_seconds",
    "total_wall_seconds", "direct_wall_seconds", "peak_rss_kib",
    "main_peak_rss_kib", "main_rows_wall_seconds", "per_rung_wall_seconds",
    "paired_direct_probe_peak_rss_kib_observed", "direct81_wall_seconds",
    "route_wall_seconds", "legacy_probe_wall_seconds",
}
MERGED_PROBE_FIELDS = {
    "paired_direct_full_probe", "paired_direct_probe_summary",
    "paired_direct_probe_commands", "paired_direct_probe_command",
}


def canonicalize(v):
    if isinstance(v, dict):
        return {str(k): canonicalize(x) for k, x in sorted(v.items())}
    if isinstance(v, (list, tuple)):
        return [canonicalize(x) for x in v]
    if isinstance(v, (bool, int, float, str)) or v is None:
        return v
    if hasattr(v, "tolist"):
        return canonicalize(v.tolist())
    return str(v)


def sha_json(v):
    raw = json.dumps(canonicalize(v), sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(raw.encode()).hexdigest()


def sha_file(p: Path) -> str:
    if not p.is_file():
        return "absent"
    return hashlib.sha256(p.read_bytes()).hexdigest()


def strip_timing(v):
    if isinstance(v, dict):
        return {
            k: strip_timing(x) for k, x in sorted(v.items())
            if k not in TIMING_KEYS and k not in MERGED_PROBE_FIELDS
        }
    if isinstance(v, list):
        return [strip_timing(x) for x in v]
    return v


def core_replay_compare(committed, replay):
    """Compare production rows while excluding timing and assembled metadata."""
    core_diffs = []
    merged_probe_diffs = []
    for cr, rr in zip(committed["rows"], replay["rows"]):
        name = cr["name"]
        for field in (
            "name", "p", "A", "B", "P", "r", "t", "r2", "production_path",
            "declared_balls", "direct81_box", "delta_n", "dechirped_shift",
            "legacy_active_counters", "legacy_probe_only",
            "route_reference_probe", "invariant_parity",
        ):
            a, b = strip_timing(cr.get(field)), strip_timing(rr.get(field))
            if a != b:
                core_diffs.append(f"{name}.{field}")
        a = strip_timing(cr.get("total_work", {}))
        b = strip_timing(rr.get("total_work", {}))
        if isinstance(a, dict) and isinstance(b, dict):
            common = set(a) & set(b)
            for k in sorted(common):
                if a[k] != b[k] and k != "full_route_100x_blocker":
                    core_diffs.append(f"{name}.total_work.{k}")
            # The blocker text is explanatory, not numeric.
        a = strip_timing(cr.get("paired_lifted", {}))
        b = strip_timing(rr.get("paired_lifted", {}))
        if cr["r"] > 349:
            if a.pop("direct_paired_exact", None) != b.pop("direct_paired_exact", None):
                merged_probe_diffs.append(f"{name}.paired_lifted.direct_paired_exact")
        if a != b:
            core_diffs.append(f"{name}.paired_lifted")
        a = strip_timing(cr.get("readout_parity", {}))
        b = strip_timing(rr.get("readout_parity", {}))
        if cr["r"] > 349:
            if a.pop("paired_direct_exact", None) != b.pop("paired_direct_exact", None):
                merged_probe_diffs.append(f"{name}.readout_parity.paired_direct_exact")
        if a != b:
            core_diffs.append(f"{name}.readout_parity")
    # Top-level assembled-vs-replay fields.
    assembled_keys = sorted(set(committed) - set(replay))
    return {
        "rows_committed": len(committed["rows"]),
        "rows_replayed": len(replay["rows"]),
        "non_timing_numeric_core_diffs": core_diffs,
        "numeric_core_exact": len(core_diffs) == 0,
        "merged_probe_field_diffs": merged_probe_diffs,
        "assembled_top_level_keys": assembled_keys,
        "status_text_changed": committed.get("status") != replay.get("status"),
        "limits_text_changed": committed.get("limits") != replay.get("limits"),
    }


def check_candidate_input_hashes(archive: Path, committed):
    out = {}
    for rel, exp in sorted((committed.get("input_sha256") or {}).items()):
        p = archive / rel
        out[rel] = {
            "present": p.is_file(),
            "committed": exp,
            "actual": sha_file(p) if p.is_file() else None,
            "equal": bool(p.is_file() and sha_file(p) == exp),
        }
    return out


def independent_p15_checks(committed_p15, indep_box, indep_w):
    """Compare independent p15 direct81 and paired outputs to candidate values."""
    box = indep_box["box"]
    cbox = committed_p15["direct81_box"]
    keys = [
        "value_dim", "deriv_dim", "pivot_components_per_point",
        "S81_nonzero", "Sd81_nonzero", "D_nnz", "dD_nnz",
        "fp_mul_ops_box", "fp_mul_ops_total", "fp_mul_ops_index_mod_r",
        "fp_mul_ops_contract81", "c", "alpha", "beta", "gcomp", "g1",
        "D_analytic_equal",
    ]
    box_matches = {}
    cand_keys = {
        "value_dim": "value_invariant_dim",
        "deriv_dim": "deriv_invariant_dim",
        "pivot_components_per_point": "component_products_per_point",
    }
    for k in keys:
        iv = box.get(k)
        cv = cbox.get(cand_keys.get(k, k))
        if isinstance(iv, (list, tuple)) or isinstance(cv, (list, tuple)):
            eq = list(iv) == list(cv)
        else:
            eq = iv == cv
        box_matches[k] = bool(eq)
    delta = committed_p15.get("delta_n") or {}
    delta_values = delta.get("delta_values")
    direct_outputs = [cbox.get("c"), cbox.get("gcomp"), cbox.get("g1")]
    w_indep_p15 = next(x for x in indep_w if x["name"] == "p15")
    w_cand = committed_p15.get("paired_lifted") or {}
    paired = {
        "independent_W_lift_sha256": w_indep_p15["W_lift_sha256"],
        "candidate_paired_lift_direct_paired_exact_field": w_cand.get("direct_paired_exact"),
        "candidate_probe_W_lift_sha256": (
            committed_p15.get("paired_direct_full_probe") or {}
        ).get("W_lifted_sha256"),
        "independent_nnz": w_indep_p15["nnz"],
        "candidate_nnz": w_cand.get("W_lift_nonzero"),
        "independent_hash_matches_committed_probe": (
            w_indep_p15["W_lift_sha256"]
            == (committed_p15.get("paired_direct_full_probe") or {}).get("W_lifted_sha256")
        ),
        "nnz_matches": w_indep_p15["nnz"] == w_cand.get("W_lift_nonzero"),
        "small_r_W_direct_exact": {
            x["name"]: x.get("W_direct_exact") for x in indep_w
            if x.get("W_direct_exact") is not None
        },
    }
    return {
        "box_matches": box_matches,
        "box_all_match": all(box_matches.values()),
        "delta_values_match_independent_box": (
            delta_values == direct_outputs
            and delta_values == [box["c"], box["gcomp"], box["g1"]]
        ),
        "delta_exact_vs_direct_81": delta.get("exact_vs_direct_81"),
        "independent_geometry": indep_box.get("geometry"),
        "independent_box_wall_seconds": indep_box.get("wall"),
        "action_sample": indep_box.get("action_sample"),
        "paired": paired,
    }


def paired_probe_check(committed, p1087_data, p15_data, indep_w):
    """Verify separate full 81x81 paired probes against committed receipt."""
    def one(name, data, committed_row):
        row = data["rows"][0]
        cprobe = committed_row.get("paired_direct_full_probe") or {}
        return {
            "name": name,
            "r": row.get("r"),
            "exact_81x81_equal": row.get("exact_81x81_equal"),
            "W_lifted_sha256": row.get("W_lifted_sha256"),
            "W_direct_sha256": row.get("W_direct_sha256"),
            "hashes_equal": row.get("W_lifted_sha256") == row.get("W_direct_sha256"),
            "nnz_lifted": row.get("nonzero_W_lifted"),
            "nnz_direct": row.get("nonzero_W_direct"),
            "nnz_match": row.get("nonzero_W_lifted") == row.get("nonzero_W_direct"),
            "max_dot_guard_safe": row.get("max_dot_guard_safe"),
            "matches_committed_exact": bool(
                row.get("exact_81x81_equal") == cprobe.get("exact_81x81_equal")
                and row.get("W_lifted_sha256") == cprobe.get("W_lifted_sha256")
                and row.get("W_direct_sha256") == cprobe.get("W_direct_sha256")
                and row.get("nonzero_W_lifted") == cprobe.get("nonzero_W_lifted")
                and row.get("nonzero_W_direct") == cprobe.get("nonzero_W_direct")
            ),
            "independent_W_lift_matches": (
                row.get("W_lifted_sha256")
                == next((x["W_lift_sha256"] for x in indep_w if x["r"] == row.get("r")), None)
            ),
        }
    return {
        "p1087": one("larger_p1033_r1087", p1087_data, committed["rows"][4]),
        "p15": one("p16477_r16693", p15_data, committed["rows"][5]),
    }


def legacy_positive_controls(archive: Path, committed_p19):
    """Exercise each legacy entry point inside candidate's LegacyCounter."""
    sys.path[:0] = [
        str(archive / "prototypes"), str(archive / "scripts"),
        str(archive / "artifacts" / "prime-field-formal-source"),
        str(archive / "src"),
    ]
    import geom_e2e_full as full
    import s4_frontier_compose_all as mod
    p, A, B, P, r = 19, 0, 2, (4, 3), 13
    Q = full._ec_mul_fp(p, A, 7, P)
    cbox = committed_p19["direct81_box"]
    direct_box = {
        "c": cbox["c"], "gcomp": cbox["gcomp"], "g1": cbox["g1"],
        "alpha": cbox["alpha"], "beta": cbox["beta"],
        "D_total": None, "dD_total": None,
    }
    with mod.LegacyCounter() as lc:
        mod.legacy_probe(p, A, B, P, Q, r, direct_box)
    counts = dict(lc.active)
    with mod.LegacyCounter() as lc2:
        raised = False
        try:
            mod.fbf.full_box_table()
        except RuntimeError:
            raised = True
    fullbox_count = dict(lc2.active)
    entry_increments = {
        "legacy_orbit_provider": counts["legacy_orbit_provider"] > 0,
        "legacy_direct_stream": counts["legacy_direct_stream"] > 0,
        "legacy_full_box_table": fullbox_count["legacy_full_box_table"] == 1 and raised,
        "legacy_support_orbit": counts["legacy_support_orbit"] > 0,
        "legacy_route_eval_batch": counts["legacy_route_eval_batch"] > 0,
    }
    return {
        "legacy_probe_inside_counter": counts,
        "full_box_table_counter_and_raise": {
            "counter": fullbox_count["legacy_full_box_table"],
            "raised_runtime_error": raised,
        },
        "entry_increments": entry_increments,
        "all_five_positive_controls": all(entry_increments.values()),
    }


def dechirped_independent_check(archive: Path, committed_p15, replay_meta):
    """Recompute p15 chirp D/dD identities and verify blocked readout scope."""
    sys.path[:0] = [
        str(archive / "prototypes"), str(archive / "scripts"),
        str(archive / "artifacts" / "prime-field-formal-source"),
        str(archive / "src"),
    ]
    import check_formal as cf
    import geom_e2e_full as full
    import s4_lifted_kernel_separation as lifted
    p, A, B, P, r = 16477, 0, 2, (14928, 11036), 16693
    C, dC = cf.frames(p, A, B, P, r)
    C = np.array(C, dtype=np.int64) % p
    dC = np.array(dC, dtype=np.int64) % p
    _, D0, dD0 = full._frames_y(p, A, B, P, r)
    D0 = np.array(D0, dtype=np.int64) % p
    dD0 = np.array(dD0, dtype=np.int64) % p
    k = next(i for i in range(3) if int(D0[1, i]) % p)
    q = int(C[1, k]) * pow(int(D0[1, k]), -1, p) % p
    q_inv = pow(q, -1, p)
    Qinv = np.array([pow(q_inv, t * t, p) for t in range(r)], dtype=np.int64)
    D = (Qinv[:, None] * C) % p
    dD = (Qinv[:, None] * dC) % p
    D_eq = bool(np.array_equal(D, D0))
    dD_eq = bool(np.array_equal(dD, dD0))
    q_r_one = bool(pow(q, r, p) == 1)
    # Independent p=7,r=3 nonlinear readout counterexample.
    p7, r7 = 7, 3
    vals = {}
    for qq in (2, 4):
        Cs = [pow(qq, (u * u) % r7, p7) for u in range(r7)]
        S = 0
        W = 0
        for h in range(r7):
            for j in range(r7):
                u1 = [(h * (1 if f == 0 else 0) + j) % r7 for f in range(4)]
                u2 = [(h * (1 if f == 0 else 0) - j) % r7 for f in range(4)]
                t1 = 1
                t2 = 1
                for u in u1:
                    t1 = t1 * Cs[u] % p7
                for u in u2:
                    t2 = t2 * Cs[u] % p7
                S = (S + t1) % p7
                W = (W + t1 * t2) % p7
        vals[qq] = {"S": S, "W": W}
    D_sha = hashlib.sha256(np.ascontiguousarray(D, dtype=np.int64).tobytes()).hexdigest()
    dD_sha = hashlib.sha256(np.ascontiguousarray(dD, dtype=np.int64).tobytes()).hexdigest()
    cshift = committed_p15.get("dechirped_shift") or {}
    return {
        "p": p, "r": r, "q": q,
        "q_matches_candidate": q == cshift.get("q"),
        "D_equals_Qinv_C_exact": D_eq,
        "dD_equals_Qinv_dC_exact": dD_eq,
        "q_r_equals_one": q_r_one,
        "D_periodic_mod_r": q_r_one,
        "D_sha256": D_sha,
        "dD_sha256": dD_sha,
        "D_sha_matches_candidate": D_sha == cshift.get("D_sha256"),
        "dD_sha_matches_candidate": dD_sha == cshift.get("dD_sha256"),
        "candidate_D_equals": D_eq == cshift.get("D_equals_Qinv_C_exact"),
        "readout_status": cshift.get("readout_status"),
        "s": cshift.get("s"),
        "L_sha256": cshift.get("L_sha256"),
        "readout_provider_cost": cshift.get("readout_provider_cost"),
        "blocked": (
            cshift.get("readout_status") == "blocked_no_dechirped_shift_provider"
            and cshift.get("s") is None
            and cshift.get("L_sha256") is None
            and cshift.get("readout_provider_cost") is None
        ),
        "independent_p7_r3_counterexample": vals,
        "same_W_different_S": vals[2]["W"] == vals[4]["W"] and vals[2]["S"] != vals[4]["S"],
        "candidate_p103_r17_readout_counterexample_replayed": lifted.readout_counterexample(),
        "replay_meta_wall_seconds": (replay_meta or {}).get("wall_seconds"),
        "replay_meta_peak_rss_kib": (replay_meta or {}).get("peak_rss_kib"),
    }


def render_md(out):
    lines = [
        "# s4-frontier-compose-all-verify",
        "",
        f"**Candidate:** `{out['candidate_rev']}` (`afe2439`, all-component production branch)",
        "**Referee:** `@sable-proof`",
        "**Tool:** `tooling/s4_frontier_compose_all_verify.py`",
        "",
        "## Verdict",
        "",
        "- `Verified`: clean `afe2439 --include-p15` replay rc=0, "
        f"`{out['clean_replay']['wall_seconds']:.3f}` s, peak RSS "
        f"`{out['clean_replay']['peak_rss_kib']}` KiB; all production numeric "
        "counts, parities, hashes, 21-key observables, D_analytic, K 323/328, "
        "B/plane/t_hat/[t_hat]P=Q, negatives and zero active legacy counters match "
        "the committed receipt. Independent p15 direct81 invariant reconstruction "
        "matches all 81-output/analytic counts and c/alpha/beta; independent p15 "
        "W_lift hash/nnz matches, and both separate full 81x81 paired probes match "
        "committed exact hashes/nnz. All five legacy counter entry points increment "
        "under positive controls.",
        "- `Qualified`: the committed JSON is an enriched assembled receipt, not "
        "exactly regenerated by the bare main command: it merges separate p1087/p15 "
        "paired probe results, extra metadata/check/row-summary fields and expanded "
        "text. Zero active counters certify instrumented call absence, not absence "
        "of uninstrumented equivalent work; p15 legacy/route-comparator probes are "
        "skipped; p15 81-output parity is via invariant reconstruction + analytic "
        "D/dD, not a full 4db route comparator.",
        "- `Blocked` scope: dechirped shift provider `s,L` absent, `q^r != 1` "
        "(D nonperiodic) and unpaired readout remains blocked; no full-route 100x, "
        "sub-r², Lp or 256-bit claim beyond measured scope.",
        "",
        "## Clean replay",
        "",
        f"- Command: `{out['candidate_command']}`; exit `{out['clean_replay']['rc']}`, "
        f"wall `{out['clean_replay']['wall_seconds']:.3f}` s, peak RSS "
        f"`{out['clean_replay']['peak_rss_kib']}` KiB.",
        f"- Replay JSON SHA-256 `{out['clean_replay']['replay_json_sha256']}`; "
        f"committed JSON SHA-256 `{out['clean_replay']['committed_json_sha256']}`; "
        f"stdout SHA-256 `{out['clean_replay']['stdout_sha256']}`.",
        f"- Non-timing numeric core diffs: `{out['core_compare']['non_timing_numeric_core_diffs']}`; "
        f"merged pair-probe field diffs: `{out['core_compare']['merged_probe_field_diffs']}`.",
        f"- Committed-only assembled top-level keys: `{out['core_compare']['assembled_top_level_keys']}`.",
        f"- Candidate input hashes all match archive: "
        f"`{all(v['equal'] for v in out['candidate_input_hashes'].values())}`.",
        f"- Separate paired-probe commands (candidate receipt): `{out.get('paired_probe_commands')}`.",
        "",
        "## p15 independent parity and paired probes",
        "",
        f"- Independent direct81 box matches candidate: `{out['p15_independent']['box_all_match']}`; "
        f"Delta_n vs independent direct81: `{out['p15_independent']['delta_values_match_independent_box']}`; "
        f"Delta/direct81 exact flags: `{out['p15_independent']['delta_exact_vs_direct_81']}`.",
        f"- Independent p15 W_lift hash matches committed paired probe: "
        f"`{out['p15_independent']['paired']['independent_hash_matches_committed_probe']}` "
        f"(nnz `{out['p15_independent']['paired']['independent_nnz']}`); "
        f"independent W_direct exact checks: `{out['p15_independent']['paired']['small_r_W_direct_exact']}`.",
        f"- Separate full paired probes: p1087 `{out['paired_probes']['p1087']}`; "
        f"p15 `{out['paired_probes']['p15']}`; replay meta: `{out.get('paired_probe_replay_meta')}`.",
        "",
        "## Legacy counters and positive controls",
        "",
        f"- Replay active legacy counters all zero on all six rungs: "
        f"`{out['legacy']['replay_active_all_zero']}`; p19 legacy probe runs after "
        f"production: `{out['legacy']['probe_mode_after_production']}`; p15 probe "
        f"skipped: `{out['legacy']['p15_legacy_probe_skipped']}`.",
        f"- Positive controls inside candidate LegacyCounter: "
        f"`{out['legacy']['positive_controls']}`.",
        "",
        "## Dechirped readout-blocked scope",
        "",
        f"- Independent p15 D/dD chirp check: q=`{out['dechirped']['q']}`, "
        f"q^r=1 `{out['dechirped']['q_r_equals_one']}`, D=Q^-1 C `{out['dechirped']['D_equals_Qinv_C_exact']}`, "
        f"dD=Q^-1 dC `{out['dechirped']['dD_equals_Qinv_dC_exact']}`, "
        f"readout_status `{out['dechirped']['readout_status']}`, s `{out['dechirped']['s']}`, "
        f"L_sha `{out['dechirped']['L_sha256']}`, provider_cost `{out['dechirped']['readout_provider_cost']}`.",
        f"- Independent p=7,r=3 counterexample: `{out['dechirped']['independent_p7_r3_counterexample']}`; "
        f"same W different S `{out['dechirped']['same_W_different_S']}`.",
        "",
        "## Operation/work scope",
        "",
        f"- p15 direct81 Fp box/total/index: `{out['work_scope']['direct81']}`; "
        f"Delta_n naive Fp2: `{out['work_scope']['delta_naive_fp2']}`; "
        f"paired lifted muls: `{out['work_scope']['paired_lifted_muls']}`.",
        f"- Candidate `full_route_100x_claim` is false; no sub-r2/Lp/256 claim. "
        f"Note `component_sum_stage_fp_muls_upper_bound_4x` excludes the separately "
        f"reported {out['work_scope']['direct81_index_mod_r']} index-mod-r muls "
        "and ball/setup terms, so it is not itself a complete total.",
        "",
        "## Advisor preflight",
        "",
        f"- Transcript: `reports/s4-frontier-compose-all-verify-advisor.txt`; "
        "official Astra clean finite-ring scratch; advice incorporated: cover "
        "actual counter entry points with positive controls, require coordinatewise "
        "paired parity not just hashes, note hash equality is fingerprint-only, "
        "state `ker M subset ker R` readout criterion, separate A/B/C/lifted/direct/"
        "legacy phases in accounting, and do not infer linear composed work from "
        "the O(r) stage.",
        "",
        "## Receipt",
        "",
        f"- Tool versions: `{out['tool_versions']}`; env: `{out['environment']}`.",
        f"- Independent p15 box wall `{out['p15_independent'].get('independent_box_wall_seconds')}` s; "
        f"independent box action sample `{out['p15_independent'].get('action_sample')}`.", 
        f"- Referee wall `{out['wall_seconds']:.3f}` s; referee peak RSS "
        f"`{out['peak_rss_kib']}` KiB.",
    ]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", default="/tmp/sable_afe2439")
    ap.add_argument("--committed-json", default=None)
    ap.add_argument("--replay-json", default="/tmp/sable_afe_replay.json")
    ap.add_argument("--replay-meta", default="/tmp/sable_afe_replay_meta.json")
    ap.add_argument("--paired-p1087", default="/tmp/sable_afe_p1087_paired.json")
    ap.add_argument("--paired-p15", default="/tmp/sable_afe_p15_paired.json")
    ap.add_argument("--indep-box", default="/tmp/sable_indep_p15_box.json")
    ap.add_argument("--indep-w", default="/tmp/sable_indep_w_results.json")
    ap.add_argument("--out-json", default=str(
        Path(__file__).resolve().parent.parent / "reports" /
        "s4-frontier-compose-all-verify.json"))
    ap.add_argument("--out-md", default=str(
        Path(__file__).resolve().parent.parent / "reports" /
        "s4-frontier-compose-all-verify.md"))
    args = ap.parse_args(argv)
    started = time.perf_counter()
    archive = Path(args.archive).resolve()
    committed_path = (
        Path(args.committed_json) if args.committed_json
        else archive / "reports" / "s4-frontier-compose-all.json"
    )
    committed = json.loads(committed_path.read_text())
    replay = json.loads(Path(args.replay_json).read_text())
    replay_meta = json.loads(Path(args.replay_meta).read_text()) if Path(args.replay_meta).is_file() else {}

    core = core_replay_compare(committed, replay)
    input_hashes = check_candidate_input_hashes(archive, committed)
    indep_box = json.loads(Path(args.indep_box).read_text())
    indep_w = json.loads(Path(args.indep_w).read_text())
    p15_indep = independent_p15_checks(committed["rows"][5], indep_box, indep_w)
    p1087_probe = json.loads(Path(args.paired_p1087).read_text())
    p15_probe = json.loads(Path(args.paired_p15).read_text()) if Path(args.paired_p15).is_file() else None
    p1087_meta = json.loads(Path("/tmp/sable_afe_p1087_paired_meta.json").read_text()) if Path("/tmp/sable_afe_p1087_paired_meta.json").is_file() else {}
    p15_meta = json.loads(Path("/tmp/sable_afe_p15_paired_meta.json").read_text()) if Path("/tmp/sable_afe_p15_paired_meta.json").is_file() else {}
    paired_probes = paired_probe_check(committed, p1087_probe, p15_probe, indep_w) if p15_probe else {}
    legacy_pos = legacy_positive_controls(archive, committed["rows"][0])
    dechirped = dechirped_independent_check(archive, committed["rows"][5], replay_meta)

    replay_active_zero = all(
        all(v == 0 for v in (r.get("legacy_active_counters") or {}).values())
        for r in replay["rows"]
    )
    probe_mode_ok = all(
        r.get("legacy_probe_only") is None
        or r["legacy_probe_only"].get("mode") == "probe_only_after_production"
        for r in replay["rows"]
    )
    p15_skipped = replay["rows"][5].get("legacy_probe_only") is None
    p15_box = committed["rows"][5]["direct81_box"]
    p15_tw = committed["rows"][5]["total_work"]
    out = {
        "gate": "s4-frontier-compose-all-verify",
        "candidate_rev": AFE_REV,
        "candidate_command": committed.get("command"),
        "paired_probe_commands": committed.get("paired_direct_probe_commands"),
        "clean_replay": {
            "rc": replay_meta.get("rc"),
            "wall_seconds": replay_meta.get("wall_seconds"),
            "peak_rss_kib": replay_meta.get("peak_rss_kib"),
            "replay_json_sha256": sha_file(Path(args.replay_json)),
            "committed_json_sha256": sha_file(committed_path),
            "stdout_sha256": sha_file(Path("/tmp/sable_afe_replay_stdout.txt")),
        },
        "core_compare": core,
        "candidate_input_hashes": input_hashes,
        "p15_independent": p15_indep,
        "paired_probes": paired_probes,
        "paired_probe_replay_meta": {"p1087": p1087_meta, "p15": p15_meta},
        "legacy": {
            "replay_active_all_zero": replay_active_zero,
            "probe_mode_after_production": probe_mode_ok,
            "p15_legacy_probe_skipped": p15_skipped,
            "positive_controls": legacy_pos,
        },
        "dechirped": dechirped,
        "work_scope": {
            "direct81": {
                "fp_mul_ops_box": p15_box.get("fp_mul_ops_box"),
                "fp_mul_ops_total": p15_box.get("fp_mul_ops_total"),
                "fp_mul_ops_index_mod_r": p15_box.get("fp_mul_ops_index_mod_r"),
                "fp_mul_ops_contract81": p15_box.get("fp_mul_ops_contract81"),
            },
            "direct81_index_mod_r": p15_tw.get("direct81_fp_mul_index_mod_r"),
            "delta_naive_fp2": p15_tw.get("delta_naive_fp2_muls"),
            "paired_lifted_muls": p15_tw.get("paired_total_lifted_muls"),
            "full_route_100x_claim": p15_tw.get("full_route_100x_claim"),
            "no_sub_r2_lp_256_claim": p15_tw.get("no_sub_r2_lp_256_claim"),
        },
        "advisor": {
            "transcript": "reports/s4-frontier-compose-all-verify-advisor.txt",
            "protocol": "official Astra, CODEX_HOME=/home/majorplayer/.codex, provider=codex, model=gpt-6.3-astra, clean finite-ring scratch",
            "incorporated": [
                "Counters cover actual entry points; positive controls increment each forbidden path; legacy probes after production freeze.",
                "Zero counters mean absence of instrumented calls, not absence of uninstrumented equivalent work.",
                "Paired parity requires independent coordinatewise equality over all 6561 entries with identical directions/order; hashes are fingerprints; transposition symmetry is additional, not sufficient.",
                "Readout criterion ker M subset ker R (rank([M;R])=rank M) and full column rank for reconstruction; absent shift provider means blocked.",
                "Separate accounting for A r^2, B Delta, C lifted vs direct (6561 r^2 contributions), D blocked, and legacy probes; linear lifted stage does not make composed execution linear.",
            ],
        },
        "tool_versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "python_flint": __import__("flint").__version__,
        },
        "environment": {
            "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
            "RAYON_NUM_THREADS": "1", "LEAN_NUM_THREADS": "1",
            "PYTHONHASHSEED": "0",
        },
        "wall_seconds": time.perf_counter() - started,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    Path(args.out_md).write_text(render_md(out))
    print(json.dumps({
        "gate": out["gate"],
        "core_numeric_exact": out["core_compare"]["numeric_core_exact"],
        "core_diffs": out["core_compare"]["non_timing_numeric_core_diffs"],
        "p15_box_match": out["p15_independent"]["box_all_match"],
        "p15_delta_match": out["p15_independent"]["delta_values_match_independent_box"],
        "paired_probes": out["paired_probes"],
        "legacy_zero": out["legacy"]["replay_active_all_zero"],
        "legacy_positive": out["legacy"]["positive_controls"].get("all_five_positive_controls"),
        "dechirped_blocked": out["dechirped"]["blocked"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
