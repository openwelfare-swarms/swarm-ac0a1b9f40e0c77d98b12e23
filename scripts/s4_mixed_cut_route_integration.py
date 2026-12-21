#!/usr/bin/env python3
"""Production seam and exact work ledger for the mixed-cut frontier.

This task removes the afe2439 duplicate-contraction accounting ambiguity:

* exactly one producer supplies the 81 value + 4*81 derivative component
  sums (or the direct81 box scan when no external provider is supplied);
* hs contraction and route invariants are the only mandatory post-processing;
* declared balls, Delta_n, paired kernel, full direct81 reference and legacy
  providers run after the production counter freezes and are reported
  separately, never counted as active production.

The default provider is direct81.  `--provider delta_opt` wires the accepted
2ebe194 bucketed 405 circuit through the same seam.  A mixed-cut provider can
be supplied with `--provider-module` and `--provider-function`; it must return
`component_sums = (S81, Sd81)` in original factor order plus exact counts.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib
import json
import platform
import resource
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"), str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"), str(ROOT / "src"),
]

import s4_frontier_compose_all as comp


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_provider(name: str, module_name: str | None, function_name: str | None):
    if name == "direct81":
        return None, "direct81_box_81"
    if name == "delta_opt":
        return comp.optimized_delta_component_provider, "delta_opt_405"
    if name in ("mixed_cut", "block_factor", "cyclic_translation", "address_modulated", "preaggregation", "open_row"):
        if not module_name or not function_name:
            raise SystemExit(f"--provider {name} requires --provider-module and --provider-function")
        mod = importlib.import_module(module_name)
        fn = getattr(mod, function_name)
        return fn, f"{name}:{module_name}.{function_name}"
    raise ValueError(name)


def summarize_row(row: dict, provider_label: str) -> dict:
    tw = row["total_work"]
    box = row["direct81_box"]
    contract_fp2 = int(box["fp_mul_ops_contract81"]) // 5
    if row["production_provider"] == "direct81_box_81":
        producer_fp = int(box["fp_mul_ops_box"]) + int(box["fp_mul_ops_index_mod_r"])
        producer_meta = {
            "kind": "direct81_box_scan",
            "fp_mul_ops_box": int(box["fp_mul_ops_box"]),
            "fp_mul_ops_index_mod_r": int(box["fp_mul_ops_index_mod_r"]),
            "points_enumerated": int(box["points_enumerated"]),
            "r2_plane_scan": bool(box["r2_plane_scan"]),
        }
    else:
        meta = box.get("component_provider", {})
        producer_fp = int(tw["production_provider_fp_mul_ops"])
        standard = {
            "name", "field", "counts", "hash", "n", "t_norm", "perm",
            "coeffs", "fp_mul_ops", "fp_mul_ops_over_r2",
            "provider_wall_seconds",
        }
        producer_meta = {
            "kind": meta.get("name"),
            "field": meta.get("field"),
            "counts": meta.get("counts"),
            "hash": meta.get("hash"),
            "n": meta.get("n"),
            "t_norm": meta.get("t_norm"),
            "perm": meta.get("perm"),
            "coeffs": meta.get("coeffs"),
            "fp_mul_ops_over_r2": meta.get("fp_mul_ops_over_r2"),
            "provider_wall_seconds": meta.get("provider_wall_seconds"),
            "additional_metadata": {
                k: v for k, v in meta.items() if k not in standard
            },
        }
    production_total = int(tw["production_total_fp_mul_ops"])
    delta_fp2 = 0 if row.get("delta_n") is None else int(row["delta_n"]["naive_fp2_muls"])
    paired_m = 0 if row.get("paired_lifted") is None else int(row["paired_lifted"]["total_lifted_muls"])
    ball_ops = sum(int(b.get("fp_mul_ops_jet_contraction", 0))
                   for b in row.get("declared_balls", []))
    reference_upper = int(4 * delta_fp2 + paired_m + ball_ops)
    return {
        "name": row["name"],
        "p": row["p"], "r": row["r"], "r2": row["r2"],
        "provider": provider_label,
        "production_provider": row["production_provider"],
        "production_frozen": row["production_frozen"],
        "production": {
            "producer": producer_meta,
            "producer_fp_mul_ops": producer_fp,
            "hs_contraction_fp2_muls": contract_fp2,
            "hs_contraction_counter_units": int(box["fp_mul_ops_contract81"]),
            "production_total_counter_units": production_total,
            "production_total_over_r2": float(production_total / row["r2"]),
            "reconciled_fp_karatsuba_muls_if_Fp_provider": tw.get(
                "production_reconciled_fp_karatsuba_muls_if_Fp_provider"
            ),
            "production_duplicate_contraction_calls": int(tw["production_duplicate_contraction_calls"]),
            "production_selected_producer_count": int(tw["production_selected_producer_count"]),
            "production_wall_seconds": row["production_wall_seconds"],
            "reference_probe_wall_seconds": row["reference_probe_wall_seconds"],
            "route_setup_metrics": box.get("setup_metrics"),
            "K_rank_rows": [box.get("K_rank"), box.get("K_rows")],
            "contract_wall_seconds": box.get("contract_wall_seconds"),
            "reference_only_upper_fp_units": reference_upper,
            "all_stage_upper_bound_fp_units": int(production_total + reference_upper),
            "previous_stacked_denominator_delta": reference_upper,
        },
        "exact_parity": {
            "K_rank_323": row["invariant_parity"]["K_rank_323"],
            "K_rows_328": row["invariant_parity"]["K_rows_328"],
            "B_orthogonal": row["invariant_parity"]["B_orthogonal"],
            "plane_witness": row["invariant_parity"]["plane_witness"],
            "t_hat": row["invariant_parity"]["t_hat"],
            "t_hat_matches_t": row["invariant_parity"]["t_hat_matches_t"],
            "t_hat_point_eq_Q": row["invariant_parity"]["t_hat_point_eq_Q"],
            "D_analytic_equal": row["invariant_parity"]["D_analytic_equal"],
            "negatives": {
                "omit_origin": row["invariant_parity"]["neg_omit_origin"],
                "corrupt_component": row["invariant_parity"]["neg_corrupt_component"],
                "wrong_label": row["invariant_parity"]["neg_wrong_label"],
                "vmod_shift": row["invariant_parity"]["neg_vmod_shift"],
            },
            "declared_ball_H40_exact": row["invariant_parity"]["declared_ball_H40_exact"],
            "declared_ball_H16_exact": row["invariant_parity"]["declared_ball_H16_exact"],
            "delta_vs_producer_exact": row["readout_parity"]["delta_vs_direct81_exact"],
            "direct81_reference": row.get("direct81_reference"),
            "paired_direct_exact": row["readout_parity"]["paired_direct_exact"],
            "paired_lifted_identity_exact": row["readout_parity"]["paired_lifted_identity_exact"],
        },
        "legacy_active_counters": row["legacy_active_counters"],
        "references": {
            "declared_balls": [
                {"cutoff_H": b.get("cutoff_H"),
                 "keys": b.get("support_keys"),
                 "jet_terms": b.get("jet_terms"),
                 "fp_mul_ops_jet_contraction": b.get("fp_mul_ops_jet_contraction"),
                 "all_five_channels_81_exact": b.get("all_five_channels_81_exact"),
                 "wall_seconds": b.get("wall_seconds")}
                for b in row.get("declared_balls", [])
            ],
            "delta_n": None if row.get("delta_n") is None else {
                "monomial_terms": row["delta_n"]["monomial_terms"],
                "naive_fp2_muls": row["delta_n"]["naive_fp2_muls"],
                "naive_fp2_muls_over_r2": row["delta_n"]["naive_fp2_muls_over_r2"],
                "all_exact": row["delta_n"]["all_exact"],
                "wall_seconds": row["delta_n"]["wall_seconds"],
            },
            "paired_lifted": None if row.get("paired_lifted") is None else {
                "total_lifted_muls": row["paired_lifted"]["total_lifted_muls"],
                "direct_paired_exact": row["paired_lifted"].get("direct_paired_exact"),
                "wall_seconds": row["paired_lifted"].get("wall_seconds"),
            },
            "full_direct81": row.get("direct81_reference"),
            "legacy_probe_wall_seconds": None if row.get("legacy_probe_only") is None else
            float(sum(float(v.get("wall_seconds", 0)) for v in row["legacy_probe_only"].values()
                      if isinstance(v, dict))),
        },
        "total_wall_seconds": row["wall_seconds"],
        "no_sub_r2_claim": bool(production_total >= row["r2"]),
    }


def main():
    started = time.perf_counter()
    ap = argparse.ArgumentParser()
    ap.add_argument("--provider", choices=("direct81", "delta_opt", "mixed_cut", "block_factor", "cyclic_translation", "address_modulated", "preaggregation", "open_row"),
                    default="direct81")
    ap.add_argument("--provider-module", default=None)
    ap.add_argument("--provider-function", default=None)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--include-p15", action="store_true")
    ap.add_argument("--curves", default="")
    ap.add_argument("--no-legacy-probe", action="store_true")
    ap.add_argument("--gate", default="s4-block-factor-route-integration")
    ap.add_argument("--branch", default="work/brine-block-factor-route")
    ap.add_argument("--base-commit", default="2826010")
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-mixed-cut-route-integration.json"))
    ap.add_argument("--out-md", default=None)
    args = ap.parse_args()

    provider_fn, provider_label = load_provider(
        args.provider, args.provider_module, args.provider_function
    )
    curves = [c for c in comp.CURVES if c["r"] <= 1087 or args.include_p15]
    if args.quick:
        curves = curves[:2]
    if args.curves:
        names = set(args.curves.split(","))
        curves = [c for c in comp.CURVES if c["name"] in names]
    rows = []
    for c in curves:
        row = comp.run_curve(
            c,
            include_ball=True,
            include_delta=True,
            include_paired=True,
            include_legacy_probe=(not args.no_legacy_probe),
            component_provider=provider_fn,
            include_direct81_reference=(provider_fn is not None),
        )
        rows.append(summarize_row(row, provider_label))
        print(json.dumps({
            "name": row["name"],
            "provider": provider_label,
            "production_total_counter_units": row["total_work"]["production_total_fp_mul_ops"],
            "over_r2": row["total_work"]["production_total_over_r2"],
            "legacy_zero": all(v == 0 for v in row["legacy_active_counters"].values()),
            "full_direct81_exact": None if row.get("direct81_reference") is None else
            all(row["direct81_reference"][k] for k in
                ("S81_exact", "Sd81_exact", "D_dD_exact", "c_exact", "alpha_exact", "beta_exact")),
            "wall": round(row["wall_seconds"], 3),
        }))

    # Production is independently executable with all reference probes disabled.
    smoke_c = next(c for c in comp.CURVES if c["name"] == "canonical_p19_r13")
    smoke_row = comp.run_curve(
        smoke_c,
        include_ball=False,
        include_delta=False,
        include_paired=False,
        include_legacy_probe=False,
        component_provider=provider_fn,
        include_direct81_reference=False,
    )
    production_only_smoke = {
        "curve": smoke_c["name"],
        "references_disabled": ["declared_balls", "delta_n", "paired_lifted", "legacy_probe", "direct81_reference"],
        "production_provider": smoke_row["production_provider"],
        "production_frozen": smoke_row["production_frozen"],
        "production_total_counter_units": smoke_row["total_work"]["production_total_fp_mul_ops"],
        "legacy_active_counters": smoke_row["legacy_active_counters"],
        "all_production_invariants": bool(
            smoke_row["invariant_parity"]["K_rank_323"]
            and smoke_row["invariant_parity"]["K_rows_328"]
            and smoke_row["invariant_parity"]["B_orthogonal"]
            and smoke_row["invariant_parity"]["t_hat_point_eq_Q"]
            and smoke_row["invariant_parity"]["D_analytic_equal"]
            and smoke_row["invariant_parity"]["declared_ball_H40_exact"] is None
        ),
        "wall_seconds": smoke_row["wall_seconds"],
    }
    p15 = next((r for r in rows if r["r"] == 16693), None)
    out = {
        "gate": args.gate,
        "status": (
            "Supported, not verified (independent replay pending): one active "
            "component producer followed by exact hs contraction; all other "
            "components are probe-only after production freeze; no duplicate "
            "active contraction and zero active legacy calls."
        ),
        "branch": args.branch,
        "base_compose_commit": args.base_commit,
        "provider": provider_label,
        "operation_model": (
            "Exact Fp/Fp2 production seam. The producer returns the 81 value + "
            "4*81 derivative component sums in original factor order (or "
            "direct81 computes them by its G-invariant pivot scan); hs "
            "contraction and route invariants are mandatory. Declared balls, "
            "Delta_n, paired kernel, full direct81 reference and legacy "
            "providers run after production freeze and are excluded from "
            "production_total_counter_units. Counter convention for hs "
            "contraction preserves direct81's 5 units per Fp2 multiply; the "
            "exact Fp2 count is contract_fp_mul_counter_units/5."
        ),
        "rows": rows,
        "production_only_smoke": production_only_smoke,
        "summary": {
            "row_count": len(rows),
            "all_exact": all(
                r["exact_parity"]["K_rank_323"] and r["exact_parity"]["K_rows_328"]
                and r["exact_parity"]["B_orthogonal"] and r["exact_parity"]["t_hat_point_eq_Q"]
                and r["exact_parity"]["D_analytic_equal"]
                and r["exact_parity"]["delta_vs_producer_exact"]
                and r["exact_parity"]["paired_direct_exact"] is not False
                and r["exact_parity"]["paired_lifted_identity_exact"]
                for r in rows
            ),
            "all_legacy_active_zero": all(
                all(v == 0 for v in r["legacy_active_counters"].values()) for r in rows
            ),
            "all_direct81_reference_exact": all(
                r["exact_parity"]["direct81_reference"] is None or
                all(r["exact_parity"]["direct81_reference"][k] for k in
                    ("S81_exact", "Sd81_exact", "D_dD_exact", "c_exact", "alpha_exact", "beta_exact"))
                for r in rows
            ),
            "p15_production_total_counter_units": None if p15 is None else
            p15["production"]["production_total_counter_units"],
            "p15_production_total_over_r2": None if p15 is None else
            p15["production"]["production_total_over_r2"],
            "p15_reference_only_upper_fp_units": None if p15 is None else
            p15["production"]["reference_only_upper_fp_units"],
            "production_frozen_before_references": True,
            "production_only_smoke_exact": production_only_smoke["all_production_invariants"],
            "mixed_cut_target_p15": {
                "formula": "27q+405h+L < r^2",
                "q_column_space_rank": 130,
                "h": 9,
                "L_monomial_support": 292649449,
                "lhs": 292656604,
                "r2": 278656249,
                "reached": False,
                "source": "wren-keel 48b6c2f / reports/s4-mixed-cut-incidence-factorization.json",
            },
            "sub_r2_loop_verdict": (
                "finite target Refuted for tested 9-term digit mixed-cut identity "
                "(292,656,604 > 278,656,249); schoolbook bucket 1045.68 r^2; "
                "other mixed-cut families open"
            ),
        },
        "limits": [
            "Reference probes are not active production work; production_total_counter_units is the active route denominator.",
            "direct81 box+contraction is 39r^2+27540 and its exact index work is 8r^2, so production_total_counter_units is 47r^2+27540; delta_opt/mixed-cut 405 schoolbook is > r^2 on finite tested rungs; a new mixed-cut family is the only possible sub-r^2 path.",
            "hs contraction counter uses direct81's 5-unit convention per Fp2 multiply; exact Fp2 multiply count is also reported separately.",
            "No full-route 100x, Lp[1/2,O(1)], or 256-bit claim is made from this component ledger.",
            "Provider contract follows clean-room advice: exact Fp S81/Sd81 in original factor order, explicit domain/scales/permutation/sign/zero conventions, fixed hs/reconstruction downstream, no producer-answer feedback; mixed-cut sub-r2 requires 27q+405h+L=o(r^2) in common units plus entrywise checks.",
            "Committed mixed-cut provider 48b6c2f is wired and exact on p19..p1087; its best exact p15 identity has 27q+405h+L=292,656,604 > r^2=278,656,249 (target not reached), fixed-cut address rank is r^2, and the remaining owner is an open mixed-cut family with a complete contraction circuit.",
        ],
        "advisor_preflight": {
            "status": "transport_ok_technical_advice",
            "provider": "codex",
            "model": "gpt-6.3-astra",
            "protocol": "official CODEX_HOME=/home/majorplayer/.codex, clean scratch git repo with pure finite-ring proposal, no ECDLP framing",
            "evidence": "reports/s4-mixed-cut-route-integration-advisor.txt",
            "evidence_sha256": _sha256(ROOT / "reports" / "s4-mixed-cut-route-integration-advisor.txt"),
            "advice": [
                "Producer/reference separation is sound provided production is independently executable with R1/R2/R3 disabled; freeze inputs, outputs and counts before references; no reference-derived normalization/permutation/fallback; charge all preprocessing/reconstruction.",
                "Minimal provider record: p,r, ordered directions, factor C/dC definitions, factor/coordinate/derivative indexing, explicit scales/permutations/signs/zeros, and output S[81]/Sd[4][81] over Fp; fixed h map/reconstruction downstream.",
                "Maintain native Fp and Fp2 counts separately; reconcile only with actual implementation (Karatsuba 3 base multiplications per Fp2 multiply if used); avoid double charging extension and expanded operations.",
                "27q+405h+L needs precise q/h/L definitions, complete entrywise identity, construction/indexing/multiplicity accounting, independent checks including degenerate inputs, and uniform o(r^2) bound in common units.",
            ],
            "resolutions": [
                "Production block freezes outputs/counts before all reference probes; production_only_smoke disables balls/Delta/paired/direct81/legacy.",
                "component provider returns exact Fp S81/Sd81 in original factor order plus perm/coeffs/t_norm/hash/counts; no reference feedback.",
                "Native hs Fp2 multiply count is contract_counter/5; Karatsuba-reconciled Fp count is reported separately; no double charge is claimed.",
                "Mixed-cut expression inherits its definitions from the provider and is not accepted as sub-r2 without exact counts and entrywise parity.",
            ],
        },
        "command": " ".join([sys.executable, str(Path(__file__))] + sys.argv[1:]),
        "tool_versions": {"python": platform.python_version(), "numpy": comp.np.__version__,
                          "python_flint": "0.9.0"},
        "input_sha256": {
            "scripts/s4_mixed_cut_route_integration.py": _sha256(Path(__file__)),
            "scripts/s4_frontier_compose_all.py": _sha256(ROOT / "scripts" / "s4_frontier_compose_all.py"),
            "scripts/s4_jet_direct_output_contraction.py": _sha256(ROOT / "scripts" / "s4_jet_direct_output_contraction.py"),
            "scripts/s4_delta_optimized_circuit.py": _sha256(ROOT / "scripts" / "s4_delta_optimized_circuit.py"),
        },
        "wall_seconds": time.perf_counter() - started,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
    if args.out_md:
        write_md(out, Path(args.out_md))
    print("wrote", args.out_json)


def write_md(out: dict, path: Path):
    lines = [
        f"# {out.get('gate', 's4-mixed-cut-route-integration')}",
        "",
        f"**Branch:** `{out['branch']}` (base compose `{out['base_compose_commit']}`)  ",
        f"**Provider:** `{out['provider']}`  ",
        f"**Status:** `{out['status']}`  ",
        f"**Receipt:** `{out['command']}`",
        "",
        "## Active production / probe-only separation",
        "",
        "Production is independently executable with all references disabled. Exactly one "
        "producer supplies the 81 value + 4*81 derivative component sums (or direct81 runs "
        "its G-invariant pivot scan), followed by the fixed hs contraction and route "
        "invariants. Declared balls, Delta_n, paired kernel, direct81 reference and legacy "
        "providers run only after the production outputs/counts commitment freeze and are "
        "excluded from `production_total_counter_units`. No reference feeds normalization, "
        "permutation, reconstruction, or fallback answers.",
        "",
    ]
    if out.get("block_rank_result"):
        lines += [
            "| curve | r | provider | block outer Fp muls | output adds | hs Fp2 muls | production total (counter units) | /r^2 | direct81 ref exact | legacy active=0 |",
            "|---|---:|---|---:|---:|---:|---:|---:|---|---|",
        ]
    elif out.get("cyclic_translation_result"):
        lines += [
            "| curve | r | provider | mode visits | literal Fp muls | production total (counter units) | /r^2 | hs Fp2 muls | direct81 ref exact | legacy active=0 |",
            "|---|---:|---|---:|---:|---:|---:|---:|---|---|",
        ]
    else:
        lines += [
            "| curve | r | production total (counter units) | /r^2 | hs Fp2 muls | reference-only upper | direct81 ref exact | legacy active=0 |",
            "|---|---:|---:|---:|---:|---:|---|---|",
        ]
    for r in out["rows"]:
        ref = r["exact_parity"]["direct81_reference"]
        ref_exact = "n/a" if ref is None else str(all(
            ref[k] for k in ("S81_exact", "Sd81_exact", "D_dD_exact", "c_exact", "alpha_exact", "beta_exact")
        ))
        if out.get("block_rank_result"):
            counts = r["production"]["producer"].get("counts") or {}
            outer = counts.get("outer_product_fp_muls")
            adds = counts.get("output_accumulation_fp_adds")
            lines.append(
                f"| {r['name']} | {r['r']} | {r.get('provider', out['provider'])} | "
                f"{'' if outer is None else f'{outer:,}'} | "
                f"{'' if adds is None else f'{adds:,}'} | "
                f"{r['production']['hs_contraction_fp2_muls']:,} | "
                f"{r['production']['production_total_counter_units']:,} | "
                f"{r['production']['production_total_over_r2']:.3f} | {ref_exact} | "
                f"{all(v == 0 for v in r['legacy_active_counters'].values())} |"
            )
        elif out.get("cyclic_translation_result"):
            counts = r["production"]["producer"].get("counts") or {}
            modes = counts.get("mode_visits")
            lit = counts.get("literal_fp_muls")
            lines.append(
                f"| {r['name']} | {r['r']} | {r.get('provider', out['provider'])} | "
                f"{'' if modes is None else f'{modes:,}'} | "
                f"{'' if lit is None else f'{lit:,}'} | "
                f"{r['production']['production_total_counter_units']:,} | "
                f"{r['production']['production_total_over_r2']:.3f} | "
                f"{r['production']['hs_contraction_fp2_muls']:,} | {ref_exact} | "
                f"{all(v == 0 for v in r['legacy_active_counters'].values())} |"
            )
        else:
            lines.append(
                f"| {r['name']} | {r['r']} | {r['production']['production_total_counter_units']:,} | "
                f"{r['production']['production_total_over_r2']:.3f} | "
                f"{r['production']['hs_contraction_fp2_muls']:,} | "
                f"{r['production']['reference_only_upper_fp_units']:,} | {ref_exact} | "
                f"{all(v == 0 for v in r['legacy_active_counters'].values())} |"
            )
    if out.get("block_rank_result"):
        advice_tail = "entrywise block/S81/Sd81 verification with an explicit operation ledger."
    elif out.get("cyclic_translation_result"):
        advice_tail = (
            "entrywise cyclic-convolution verification, exact quotient checks, "
            "and a guarded-rFFT fallback bound."
        )
    else:
        advice_tail = "entrywise mixed-cut verification with a uniform asymptotic condition."
    lines += [
        "",
        "Counter conventions: direct81 preserves its established `box + contract` convention "
        "where hs contraction counts 5 units per Fp2 multiply; the native Fp2 count "
        "`hs_contraction_fp2_muls` is also listed. Reconciliation to Karatsuba base-field "
        "muls is reported separately in JSON (`production_reconciled_fp_karatsuba_muls_if_Fp_provider`); "
        "no extension and expanded count is double-charged.",
        "",
        "## Production-only smoke",
        "",
        f"`{out['production_only_smoke']['curve']}` with references "
        f"`{', '.join(out['production_only_smoke']['references_disabled'])}`: "
        f"all production invariants `{out['production_only_smoke']['all_production_invariants']}`, "
        f"legacy active zero `{all(v == 0 for v in out['production_only_smoke']['legacy_active_counters'].values())}`, "
        f"wall `{out['production_only_smoke']['wall_seconds']:.3f} s`, commitment "
        f"`{out['production_only_smoke']['production_frozen']['output_commitment_sha256']}`.",
        "",
    ]
    if out.get("block_rank_result"):
        br = out["block_rank_result"]
        lines += [
            "## Block-rank result and exact charging",
            "",
            f"Wren `7864f1b` proves the slot-address map is injective on the full support, "
            f"so every block coefficient matrix is a partial permutation matrix of rank "
            f"equal to its cell count. Sum of ranks over the 129 p15 blocks: "
            f"`{br['sum_block_ranks']:,} = r^2` (`{br['rank_sum_equals_r2']}`). "
            f"Full c0=0 block rank `{br['full_c0_rank']:,}` vs strict cap "
            f"`{br['full_c0_max_cost']:,}`; 87x87 block rank `{br['sub_87x87_rank']:,}` vs cap "
            f"`{br['sub_87x87_max_cost']:,}`. Thus Wren's block model total is "
            f"`{br['actual_cost_total']:,} = r^2 + {br['actual_cost_total'] - br['r2']:,}` "
            f"and is already > r^2.",
            "",
            f"The implemented full-rank block+residual evaluator charges 585 Fp products per "
            f"expanded cell (5 channels x (9+27+81)), 405 output accumulation additions per cell, "
            f"and 810 block/residual merge additions. Its p15 formula is "
            f"`{br['provider_p15_outer_fp_muls']:,}` outer products and "
            f"`{br['provider_p15_output_adds']:,}` accumulation additions; equal to "
            f"`585 r^2` and `405 r^2`, not sub-r^2. It was measured exactly on p19..p1087; "
            f"p15 exact route output remains direct81 (`47 r^2 + 27,540` counter units).",
            "",
            "Provider record includes p,r, ordered directions, slot table construction, "
            "permutation/scales/t_norm, full-rank block descriptors, exact phase counters, "
            "block/residual partition, component sums and output commitment; the fixed hs "
            "contraction and route invariants are downstream. Block-provider phase counters "
            "and the separate route setup metrics are both recorded; any global setup outside "
            "those counters is listed separately, not hidden in the block-provider total.",
        ]
    elif out.get("cyclic_translation_result"):
        ct = out["cyclic_translation_result"]
        p15c = ct.get("p15_cyclic_dense_stop", {})
        kc = out.get("kernel_controls", {})
        lines += [
            "## Cyclic-translation rank and dense-d stop",
            "",
            f"Wren `{ct.get('source_commit', '1e9a818')}` measures the exact quotient/"
            f"cyclic-translation rank: all 24 slot/component tables are dense "
            f"`d in {{r-1, r}}` on p19..p15 (`dense_rank={ct.get('dense_rank')}`). "
            f"The exact identity `T = sum_i f3(y) f0(y-i) (H_i * f2)(y)` is implemented "
            f"in the provider seam and reproduces direct81 on p19..p1087 "
            f"(405/405 outputs per rung). p15 uses Wren's bounded 6/6 probe and the "
            f"dense mode/cost formula: mode visits `{p15c.get('mode_visits', 0):,}` "
            f"versus allowance `{p15c.get('allowed_length_r_modes', 0):.2f}` "
            f"(`{p15c.get('mode_visits_over_allowance', 0):.2f}x`), literal Fp muls "
            f"`{p15c.get('literal_fp_muls', 0):,}` versus 100x threshold "
            f"`{p15c.get('threshold_100x', 0):,.2f}` "
            f"(`{p15c.get('literal_muls_over_threshold', 0):.2f}x`).",
            "",
            f"Direct81 p15 remains `{p15c.get('direct81_total_counter_units', 0):,}` "
            f"counter units (`47 r^2 + 27,540`); the cyclic dense formula is "
            f"`{p15c.get('cyclic_total_counter_units', 0):,}` "
            f"(`{p15c.get('cyclic_over_r2', 0):.3f} r^2`). Therefore no sub-r^2 or "
            f"100x route claim is made.",
            "",
            f"Kernel controls: synthetic ranks d=1/2/17 exact `{kc.get('all_exact')}`; "
            f"actual-table d=1/2/17 synthetic-kernel controls exact; p15-scale guarded "
            f"rFFT control exact; exact component circulant ranks match Wren's dense "
            f"`r-1/r` ranks. Direct arithmetic is primary; guarded rFFT is a "
            f"direct-controlled secondary path.",
        ]
    else:
        lines += [
            "## Provider contract / mixed-cut",
            "",
            "The provider seam consumes a callable returning `component_sums=(S81,Sd81)` in "
            "original factor order over Fp, plus domain p,r, ordered directions, factor C/dC, "
            "scales/permutation/sign/zero conventions, and exact counts. The fixed hs map, "
            "extension-field representation and reconstruction stay downstream. The accepted "
            "2ebe194 bucketed circuit is wired via `--provider delta_opt`, and Wren's "
            "48b6c2f `mixed_cut_component_provider` is wired via `--provider mixed_cut`; "
            "both are independently checked against direct81 on p19..p1087 and are "
            "schoolbook > r^2. The exact 9-term p15 digit identity has "
            "`27q+405h+L = 292,656,604 > r^2 = 278,656,249`, so the finite target is "
            "Refuted for that family.",
            "",
            "For a mixed-cut provider, the advisory test is exact: precise definitions/units "
            "for q,h,L; complete entrywise equality for all 81+324 entries; construction, "
            "indexing, multiplicities and exceptional cases counted; and `27q+405h+L = o(r^2)` "
            "in common units. The remaining owner is an open mixed-cut family with a complete "
            "contraction circuit; no sub-r^2 claim is made.",
        ]
    lines += [
        "",
        "## Advisor preflight",
        "",
        f"Official clean-scratch `gpt-6.3-astra` preflight (`{out['advisor_preflight']['evidence']}`, "
        f"sha256 `{out['advisor_preflight']['evidence_sha256']}`) returned transport_ok. "
        "Advice applied: production-first independence, frozen commitments before references, "
        f"minimal provider record, separate phase/Fp/Fp2 native counts, and {advice_tail}",
        "",
        "## Checks",
        "",
    ]
    for name, check in out.get("checks", {}).items():
        lines.append(f"- `{name}`: `{json.dumps(check, sort_keys=True)}`")
    lines += [
        "",
        "## Limits",
    ]
    for lim in out["limits"]:
        lines.append(f"- {lim}")
    lines += [
        "",
        f"Peak RSS `{out['peak_rss_kib']:,} KiB`; total script wall `{out['wall_seconds']:.3f} s`.",
    ]
    path.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
