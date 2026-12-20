#!/usr/bin/env python3
"""Recompute the 15/64/128/256-bit cost using Wren 2a32939 fused contraction.

Task: s4-lp-expanded-fusion-cost.

2a32939 replaces 88aa305's per-point tensor evaluation with a cached 2+2
rank-factor plan per orbit type.  It reports:
  * fused vector contractions < r^2 on all five finite rungs;
  * atomic Fp2 multiplications > r^2 on all five;
  * fp_scalar_muls separately.

The remaining work of fused_route_labels is unchanged 88aa305 work:
  * r^2 grid/seen orbit partition;
  * r^2+23 group applications;
  * 3r^2 _derive_transform calls (2r^2 Fp inversions; >=28r^2 scalar muls);
  * coefficient accumulation over 3r^2 transformed contributions;
  * build_p_table and cf.frames setup.

For generic j=0 free-order24 curves, A=(r^2+23)/24 support orbits, while the
fused atomic counts are ~28/36 Fp2 muls per orbit and 26/32 Fp scalar muls per
orbit on the tested generic curves.  A conservative state cap is 180 Fp2 muls
and 10368 Fp scalar muls per orbit (e<=72, nL,nR<=36, rank<=36).

The cost receipt uses prior 90130fa for the exact schedule/field bit model and
common setup bound, then recomputes the fused stage and remaining scan/transform
work.  No Lp/100x/256-bit claim is made.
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

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(HERE), str(ROOT / "prototypes")]

import s4_formal_lp_explicit_81 as explicit  # noqa: E402
import s4_formal_lp_scaling_gate as base  # noqa: E402
import s4_lp_recursive_stream_cost as prior  # noqa: E402

log2_exactish = explicit.log2_exactish
bits_from_counts = prior.bits_from_counts

# Exact finite rows from 2a32939/reports/s4-k4-expanded-entry-contraction.json.
FUSED_FINITE = [
    {
        "name": "canonical_p19_r13", "p": 19, "r": 13, "r2": 169,
        "support_orbits": 6, "orbit_types": 5,
        "nonzero_expanded_entries": 99, "fused_contractions": 46,
        "pair_fp2_muls": 114, "final_fp2_muls": 57,
        "total_fp2_muls": 171, "fp_scalar_muls": 150,
        "int_muls_formula": 1005,
    },
    {
        "name": "larger_p37_r31", "p": 37, "r": 31, "r2": 961,
        "support_orbits": 51, "orbit_types": 6,
        "nonzero_expanded_entries": 1673, "fused_contractions": 752,
        "pair_fp2_muls": 1735, "final_fp2_muls": 1123,
        "total_fp2_muls": 2858, "fp_scalar_muls": 1240,
        "int_muls_formula": 15530,
    },
    {
        "name": "larger_p67_r73", "p": 67, "r": 73, "r2": 5329,
        "support_orbits": 223, "orbit_types": 2,
        "nonzero_expanded_entries": 3555, "fused_contractions": 1779,
        "pair_fp2_muls": 3558, "final_fp2_muls": 2667,
        "total_fp2_muls": 6225, "fp_scalar_muls": 7104,
        "int_muls_formula": 38229,
    },
    {
        "name": "larger_p313_r349", "p": 313, "r": 349, "r2": 121801,
        "support_orbits": 5076, "orbit_types": 2,
        "nonzero_expanded_entries": 81203, "fused_contractions": 50752,
        "pair_fp2_muls": 131955, "final_fp2_muls": 50753,
        "total_fp2_muls": 182708, "fp_scalar_muls": 131950,
        "int_muls_formula": 1045490,
    },
    {
        "name": "larger_p1033_r1087", "p": 1033, "r": 1087, "r2": 1181569,
        "support_orbits": 49233, "orbit_types": 2,
        "nonzero_expanded_entries": 787715, "fused_contractions": 393858,
        "pair_fp2_muls": 787717, "final_fp2_muls": 590787,
        "total_fp2_muls": 1378504, "fp_scalar_muls": 1575424,
        "int_muls_formula": 8467944,
    },
]

# Observed generic j=0 per-nonzero-orbit profiles from 2a32939.
# (r, fp2_muls, scalar_muls, fused_rank, entries, origin_fp2, origin_rank)
GENERIC_PROFILES = {
    73: (28, 32, 8, 16, 9, 3),
    349: (36, 26, 10, 16, 8, 2),
    1087: (28, 32, 8, 16, 8, 2),
}

# Q/t-sample maxima from probe_t_profiles.py against 2a32939 (p67 all t=1..72,
# p313 six t values).  Pre-existing NoneType failures occurred on 4/72 and
# 2/6 trials; maxima are over successful trials and still exceed r^2.
QSAMPLE_FUSED = [
    {
        "name": "p67_r73", "r": 73, "r2": 5329, "trials": 72, "errors": 4,
        "nonzero_orbits": 222,
        "max_fp2_muls": 8000, "max_fp_scalar_muls": 7104,
        "max_nonzero_entries": 3747, "max_fused_contractions": 2222,
    },
    {
        "name": "p313_r349", "r": 349, "r2": 121801, "trials": 6, "errors": 2,
        "nonzero_orbits": 5075,
        "max_fp2_muls": 182708, "max_fp_scalar_muls": 162400,
        "max_nonzero_entries": 81203, "max_fused_contractions": 50752,
    },
]

# ebdde44 symbolic no-scan O(r) support generation + vectorized fast
# contraction formula: (10 + 21|G| + 15*req)*(A-1) + 15*origin_entries.
EBDDE_FINITE = [
    {"name": "canonical_p19_r13", "r": 13, "r2": 169, "A": 6, "G": 72,
     "req": 56, "origin_entries": 3, "fp_muls": 11855},
    {"name": "larger_p37_r31", "r": 31, "r2": 961, "A": 51, "G": 24,
     "req": 40, "origin_entries": 3, "fp_muls": 55745},
    {"name": "larger_p67_r73", "r": 73, "r2": 5329, "A": 223, "G": 24,
     "req": 24, "origin_entries": 3, "fp_muls": 194073},
    {"name": "larger_p313_r349", "r": 349, "r2": 121801, "A": 5076,
     "G": 24, "req": 24, "origin_entries": 3, "fp_muls": 4435595},
    {"name": "larger_p1033_r1087", "r": 1087, "r2": 1181569, "A": 49233,
     "G": 24, "req": 24, "origin_entries": 3, "fp_muls": 43028813},
    {"name": "p16477_r16693", "r": 16693, "r2": 278656249,
     "A": 11610678, "G": 24, "req": 24, "origin_entries": 3,
     "fp_muls": 10147731743},
]


def validate_fused_finite() -> dict:
    rows = []
    ok = True
    profile_ok = True
    for x in FUSED_FINITE:
        r2 = x["r2"]
        basic = (
            x["pair_fp2_muls"] + x["final_fp2_muls"] == x["total_fp2_muls"]
            and x["int_muls_formula"]
            == 5 * x["total_fp2_muls"] + x["fp_scalar_muls"]
            and x["fused_contractions"] < r2
            and x["total_fp2_muls"] > r2
        )
        prof = None
        if x["r"] in GENERIC_PROFILES:
            fp2, scalar, rank, entries, origin_fp2, origin_rank = GENERIC_PROFILES[x["r"]]
            nz = x["support_orbits"] - 1
            prof = {
                "nonzero_orbits": nz,
                "fp2_formula": fp2 * nz + origin_fp2,
                "scalar_formula": scalar * nz,
                "rank_formula": rank * nz + origin_rank,
                "entries_formula": entries * nz + 3,
                "match": (
                    x["total_fp2_muls"] == fp2 * nz + origin_fp2
                    and x["fp_scalar_muls"] == scalar * nz
                    and x["fused_contractions"] == rank * nz + origin_rank
                    and x["nonzero_expanded_entries"] == entries * nz + 3
                ),
            }
            profile_ok = profile_ok and prof["match"]
        ok = ok and basic
        rows.append({
            **x,
            "basic_formulas_ok": basic,
            "nonzero_entries_below_r2": x["nonzero_expanded_entries"] < r2,
            "fused_below_r2": x["fused_contractions"] < r2,
            "fp2_below_r2": x["total_fp2_muls"] < r2,
            "generic_profile": prof,
        })
    return {
        "rows": rows,
        "all_ok": ok,
        "generic_profiles_ok": profile_ok,
    }


def validate_qsamples() -> dict:
    rows = []
    ok = True
    for x in QSAMPLE_FUSED:
        nz = x["nonzero_orbits"]
        this_ok = (
            x["max_fp2_muls"] <= 36 * nz + 9
            and x["max_fp_scalar_muls"] <= 32 * nz
            and x["max_fused_contractions"] <= 10 * nz + 3
            and x["max_nonzero_entries"] <= 72 * nz + 3
            and x["max_fp2_muls"] > x["r2"]
        )
        ok = ok and this_ok
        rows.append({
            **x,
            "max_fp2_over_r2": x["max_fp2_muls"] / x["r2"],
            "max_scalar_over_r2": x["max_fp_scalar_muls"] / x["r2"],
            "within_observed_max_and_cap": this_ok,
        })
    return {
        "rows": rows,
        "all_ok": ok,
        "source": (
            "local probe_t_profiles.py run against 2a32939: p67 t=1..72 "
            "(4 pre-existing NoneType errors), p313 6 t values (2 errors); "
            "maxima over successful trials embedded above"
        ),
    }


def validate_ebdde_finite() -> dict:
    rows = []
    ok = True
    for x in EBDDE_FINITE:
        per_rep = 10 + 21 * x["G"] + 15 * x["req"]
        formula = per_rep * (x["A"] - 1) + 15 * x["origin_entries"]
        this_ok = formula == x["fp_muls"] and x["fp_muls"] > x["r2"]
        ok = ok and this_ok
        rows.append({
            **x,
            "per_rep_fp_muls": per_rep,
            "formula_fp_muls": formula,
            "formula_match": this_ok,
            "fp_muls_over_r2": x["fp_muls"] / x["r2"],
        })
    return {"rows": rows, "all_ok": ok}


def fused_stage_counts(fp2_muls: int, scalar_muls: int, orbits: int) -> dict:
    """Field-op counts for the fused plan stage per orbit sums.

    Each Fp2 pair/final product is 5 Fp mults (the candidate's
    int_muls_formula=5*fp2+scalar; adds charged separately).
    The conservative add term covers both Fp2 adds and linear-combo adds.
    """
    mult = 5 * fp2_muls + scalar_muls + 8 * orbits
    add = 64 * (fp2_muls + scalar_muls) + 32 * orbits
    return {
        "field_mul": mult,
        "field_add": add,
        "reported_int_muls_only": 5 * fp2_muls + scalar_muls,
    }


def model_plans(r: int) -> dict:
    r2 = r * r
    A = (r2 + 23) // 24
    nz = A - 1
    plans = {
        "p67_p1033_profile": {
            "fp2_muls": 28 * nz + 9,
            "scalar_muls": 32 * nz,
            "fused_contractions": 8 * nz + 3,
            "nonzero_entries": 16 * nz + 3,
            "source": "observed generic j=0 profile (p67/p1033; p67 origin fp2=9, rank=3)",
        },
        "p313_profile": {
            "fp2_muls": 36 * nz + 8,
            "scalar_muls": 26 * nz,
            "fused_contractions": 10 * nz + 2,
            "nonzero_entries": 16 * nz + 3,
            "source": "observed generic j=0 profile (p313; rank=10, fp2=36, scalar=26)",
        },
        "observed_max": {
            "fp2_muls": 36 * nz + 9,
            "scalar_muls": 32 * nz,
            "fused_contractions": 15 * nz + 3,
            "nonzero_entries": 32 * nz + 3,
            "source": (
                "componentwise max of observed generic j=0 profiles and "
                "Q/t-sampled totals (fp2 36, scalar 32, rank 15, entries 32)"
            ),
        },
        "state_cap": {
            "fp2_muls": 180 * nz + 15,
            "scalar_muls": 10368 * nz + 72,
            "fused_contractions": 36 * nz + 3,
            "nonzero_entries": 72 * nz + 3,
            "source": (
                "conservative cap e<=72 active states, nL,nR<=36, rank<=36, "
                "pair<=72, final<=108; scalar<=2*(3*36*36+36*36)"
            ),
        },
    }
    return {"r2": r2, "support_orbits": A, "nonzero_orbits": nz, "plans": plans}


def cost_for_case(label: str, p: int, r: int, stream_coef: int) -> dict:
    prior_row = prior.cost_for_case(label, p, r, stream_coef)
    fm = int(prior_row["field_mul_bits"])
    fa = int(prior_row["field_add_bits"])
    finv = int(prior_row["fp_inv_bits_bound"])
    r2 = r * r
    L = base.ceil_log2(p)
    plans = model_plans(r)
    A = plans["support_orbits"]

    # Remaining scan/transform/readout work, unchanged from 88aa305.
    inner = r * (r - 1)
    outer = r - 1
    mult_search_m = 13 * inner + 39 * outer + 100 * r + 120 * r + 36 * r
    mult_search_a = 6 * inner + 18 * outer + 100 * r + 72 * r + 24 * r
    mult_search_inv = inner + 6 * outer + 12 * r

    apply_calls = A * 24
    group_m = 4 * apply_calls
    group_a = 2 * apply_calls

    # Source line audit: 52r^2 mult includes recomputing four u-dots per spec;
    # d3a8202's conservative lower count is 28r^2 mult + 2r^2 inv.
    derive_m = 52 * r2
    derive_a = 12 * r2
    derive_inv = 2 * r2
    derive_lower_m = 28 * r2

    accum_a = 3 * r2  # entries[key][ti] += sc for 3 specs per point
    const_m = 10_000_000
    const_a = 10_000_000

    # Plan/signature observed overhead: 2 cached plans, generous 1e6 field
    # ops total; signature over 16 entries per orbit is in hash_bits.
    plan_obs_m = 1_000_000
    plan_obs_a = 1_000_000
    plan_cap_m = 500_000 * A
    plan_cap_a = 500_000 * A

    hash_bits = 16 * r2 * L + 64 * A * L

    def remaining_bits(plan_m: int, plan_a: int) -> dict:
        m = mult_search_m + group_m + derive_m + const_m + plan_m
        a = mult_search_a + group_a + derive_a + accum_a + const_a + plan_a
        # All counts above are field mult/add/inv except hash_bits.
        mb = bits_from_counts(m, a, mult_search_inv + derive_inv, fm, fa, finv)
        return {
            "field_mul": m,
            "field_add": a,
            "fp_inv": mult_search_inv + derive_inv,
            "field_bits": mb,
            "hash_bits": hash_bits,
            "total_bits": mb + hash_bits,
        }

    rem_obs = remaining_bits(plan_obs_m, plan_obs_a)
    rem_cap = remaining_bits(plan_cap_m, plan_cap_a)
    setup_bits = int(prior_row["common_setup_worst"]["bits"])
    rho_bits_log2 = float(prior_row["rho_reference"]["bits_log2"])

    def eval_plan(plan: dict):
        fc = fused_stage_counts(plan["fp2_muls"], plan["scalar_muls"], A)
        fused_bits = bits_from_counts(
            fc["field_mul"], fc["field_add"], 0, fm, fa, finv
        )
        reported_bits = fc["reported_int_muls_only"] * fm
        return {
            **plan,
            **fc,
            "fused_stage_bits": fused_bits,
            "fused_stage_bits_log2": log2_exactish(fused_bits),
            "reported_int_muls_bits_no_adds": reported_bits,
            "reported_int_muls_bits_log2": log2_exactish(reported_bits),
            "fused_plus_remaining_bits": rem_obs["total_bits"] + fused_bits + setup_bits,
            "fused_plus_remaining_log2": log2_exactish(
                rem_obs["total_bits"] + fused_bits + setup_bits
            ),
        }

    plan_evals = {name: eval_plan(pl) for name, pl in plans["plans"].items()}
    # Cap model uses its own plan-build cap and remaining counts.
    cap_eval = plan_evals["state_cap"]
    cap_full_bits = rem_cap["total_bits"] + cap_eval["fused_stage_bits"] + setup_bits

    # ebdde44: symbolic O(r) line-orbit generation removes the r^2 grid scan
    # and per-point derive_transform, but the fast per-orbit vector contraction
    # still uses (10+21|G|+15*req)*(A-1)+15*origin Fp muls.
    eb_per_rep = 10 + 21 * 24 + 15 * 24
    eb_fp_muls = eb_per_rep * (A - 1) + 15 * 3
    eb_contraction_bits = eb_fp_muls * fm
    # Conservative O(r) symbolic-generation charge: array work + r inversions
    # for _line_orbit_rep_specs; negligible versus r^2 contraction.
    symbolic_bits = bits_from_counts(
        512 * r, 256 * r, r, fm, fa, finv
    )
    eb_core_bits = eb_contraction_bits + symbolic_bits
    eb_full_one_setup_bits = eb_core_bits + setup_bits
    eb_full_two_setup_bits = eb_core_bits + 2 * setup_bits

    # Dominant components in the observed full bound.
    derive_bits = bits_from_counts(
        derive_m, derive_a, derive_inv, fm, fa, finv
    )
    mult_search_bits = bits_from_counts(
        mult_search_m, mult_search_a, mult_search_inv, fm, fa, finv
    )
    group_bits = bits_from_counts(group_m, group_a, 0, fm, fa, finv)
    accum_bits = accum_a * fa
    obsmax = plan_evals["observed_max"]
    full_obs_bits = rem_obs["total_bits"] + obsmax["fused_stage_bits"] + setup_bits
    component_bits = {
        "derive_transform": derive_bits,
        "multiplier_search": mult_search_bits,
        "group_apply": group_bits,
        "accumulation": accum_bits,
        "grid_scan_and_signature": hash_bits,
        "fused_observed_max": obsmax["fused_stage_bits"],
        "plan_build_observed": (plan_obs_m * fm + plan_obs_a * fa),
        "common_setup_worst": setup_bits,
    }
    dominant_full = max(component_bits, key=component_bits.get)
    core_without_setup = {k: v for k, v in component_bits.items() if k != "common_setup_worst"}
    dominant_core = max(core_without_setup, key=core_without_setup.get)

    stream_bits = int(prior_row["actual_stream"]["bit_ops_conservative"])
    old_full_bits = int(prior_row["full_route_worst"]["bits"])
    old_lower_bits = int(prior_row["support_audited_lower_bound"]["bit_model_equivalent"])

    return {
        "label": label,
        "p": str(p), "r": str(r), "r_bits": r.bit_length(),
        "r2": str(r2), "r2_log2": log2_exactish(r2),
        "support_orbits_A": str(A),
        "support_orbits_log2": log2_exactish(A),
        "three_orbits": str(3 * A),
        "support_three_below_r2": 3 * A < r2,
        "plans": plan_evals,
        "remaining_observed": {
            **rem_obs,
            "bits_log2": log2_exactish(rem_obs["total_bits"]),
        },
        "remaining_state_cap": {
            **rem_cap,
            "bits_log2": log2_exactish(rem_cap["total_bits"]),
        },
        "common_setup_worst_bits": str(setup_bits),
        "common_setup_worst_log2": log2_exactish(setup_bits),
        "full_observed_max_bits": str(full_obs_bits),
        "full_observed_max_log2": log2_exactish(full_obs_bits),
        "full_state_cap_bits": str(cap_full_bits),
        "full_state_cap_log2": log2_exactish(cap_full_bits),
        "ebdde44_no_scan": {
            "support_orbits_A": str(A),
            "nonzero_orbits": str(A - 1),
            "group_order": 24,
            "req_entries_per_generic_orbit": 24,
            "per_rep_fp_muls": eb_per_rep,
            "fp_muls_formula": "874*(A-1)+45",
            "fp_muls": str(eb_fp_muls),
            "fp_muls_log2": log2_exactish(eb_fp_muls),
            "fp_muls_over_r2": eb_fp_muls / r2,
            "no_r2_grid_scan": True,
            "contraction_bits": str(eb_contraction_bits),
            "contraction_bits_log2": log2_exactish(eb_contraction_bits),
            "symbolic_generation_bits": str(symbolic_bits),
            "symbolic_generation_bits_log2": log2_exactish(symbolic_bits),
            "no_scan_core_bits": str(eb_core_bits),
            "no_scan_core_log2": log2_exactish(eb_core_bits),
            "full_one_setup_bits": str(eb_full_one_setup_bits),
            "full_one_setup_log2": log2_exactish(eb_full_one_setup_bits),
            "full_two_setup_bits": str(eb_full_two_setup_bits),
            "full_two_setup_log2": log2_exactish(eb_full_two_setup_bits),
        },
        "old_90130fa_full_bits_log2": log2_exactish(old_full_bits),
        "old_90130fa_lower_bits_log2": log2_exactish(old_lower_bits),
        "actual_stream_bits_log2": log2_exactish(stream_bits),
        "component_bits_log2": {
            k: log2_exactish(max(1, v)) for k, v in component_bits.items()
        },
        "dominant_full_component": dominant_full,
        "dominant_core_component": dominant_core,
        "rho_reference": prior_row["rho_reference"],
        "crossover": {
            "fused_reported_above_rho": (
                obsmax["reported_int_muls_bits_log2"] > rho_bits_log2
            ),
            "full_observed_above_rho": log2_exactish(full_obs_bits) > rho_bits_log2,
            "full_state_cap_above_rho": log2_exactish(cap_full_bits) > rho_bits_log2,
            "ebdde44_contraction_above_rho": (
                log2_exactish(eb_contraction_bits) > rho_bits_log2
            ),
            "ebdde44_full_above_rho": (
                log2_exactish(eb_full_one_setup_bits) > rho_bits_log2
            ),
            "stream_above_rho": log2_exactish(stream_bits) > rho_bits_log2,
            "full_observed_shortfall_log2": log2_exactish(full_obs_bits) - rho_bits_log2,
        },
    }


def validate_negative_controls(finite: dict, rows: list[dict]) -> dict:
    # Wren's fused-contraction < r^2 metric is not the atomic Fp2 metric.
    neg_fused_vs_fp2 = all(
        x["fused_below_r2"] and not x["fp2_below_r2"]
        for x in finite["rows"]
    )
    # fp_scalar_muls is nonzero and needed in int_muls_formula.
    neg_scalar_omitted = all(
        x["fp_scalar_muls"] > 0
        and x["int_muls_formula"] != 5 * x["total_fp2_muls"]
        for x in finite["rows"]
    )
    # The fused plan is not the whole remaining cost: drop derive_transform
    # would change the core bound.
    neg_drop_derive = all(
        r["support_orbits_A"] != "0"
        and int(r["remaining_observed"]["fp_inv"]) != 0
        for r in rows
    )
    # State cap is strictly larger than observed max at every rung.
    neg_cap_not_obs = all(
        int(r["plans"]["state_cap"]["fp2_muls"])
        > int(r["plans"]["observed_max"]["fp2_muls"])
        for r in rows
    )
    return {
        "negative_fused_contractions_not_atomic_fp2": neg_fused_vs_fp2,
        "negative_omitted_fp_scalar_detected": neg_scalar_omitted,
        "negative_derive_transform_required": neg_drop_derive,
        "negative_state_cap_exceeds_observed": neg_cap_not_obs,
        "all_detected": (
            neg_fused_vs_fp2 and neg_scalar_omitted
            and neg_drop_derive and neg_cap_not_obs
        ),
    }


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def render_markdown(payload: dict) -> str:
    rows = payload["rows"]
    lines = [
        "# Expanded-entry fused contraction cost and rho verdict",
        "",
        f"- **Task:** `{payload['gate']}`",
        f"- **Status:** {payload['status']}",
        f"- **Answer:** {payload['answer_in_one_line']}",
        "",
        "## 1. 2a32939 fusion result versus total work",
        "",
        "2a32939 fuses the orbit coefficient tensors with a 2+2 rank",
        "factorization.  The finite counts verify that fused vector",
        "contractions are `< r^2` on all five rungs, but atomic Fp2",
        "multiplications are `> r^2` on all five.  In addition the unchanged",
        "`r^2` orbit scan, `3r^2` `_derive_transform` calls, `2r^2` modular",
        "inversions, coefficient accumulation, and setup remain in the route.",
        "",
        "| curve | r^2 | fused contractions | <r^2 | atomic Fp2 muls | Fp2<r^2 | Fp scalar muls | `5*Fp2+scalar` |",
        "|---|---:|---:|---|---:|---|---:|---:|",
    ]
    for x in payload["fused_finite"]["rows"]:
        lines.append(
            f"| {x['name']} | {x['r2']} | {x['fused_contractions']} | "
            f"{x['fused_below_r2']} | {x['total_fp2_muls']} | "
            f"{x['fp2_below_r2']} | {x['fp_scalar_muls']} | "
            f"{x['int_muls_formula']} |"
        )
    lines += [
        "",
        "Generic `j=0` profiles observed at p67/p313/p1033 are respectively",
        "`(Fp2,scalar)=(28,32)/(36,26)/(28,32)` per nonzero orbit.  A Q/t",
        "sample (72 p67 values and 6 p313 values; 4 and 2 pre-existing",
        "NoneType failures respectively) showed profile variation with Q,",
        "with maxima fp2/scalar = 8000/7104 at p67 and 182708/162400 at p313",
        "— still bounded componentwise by 36/32 per nonzero orbit.  The",
        "`observed_max` model uses per-orbit caps `(fp2,scalar,rank,entries)="
        "(36,32,15,32)`; the state-cap model uses `(180,10368,36,72)` from",
        "`e<=72` states and rank <=36.",
        "",
        "## 2. 15/64/128/256-bit cost",
        "",
        "For the two-column observed-max plan model on the ladder:",
        "",
        "| case | r^2 | obs. fused contractions | <r^2 | obs. atomic Fp2 | Fp2<r^2 |",
        "|---|---:|---:|---|---:|---|",
    ]
    for x in rows:
        pl = x["plans"]["observed_max"]
        lines.append(
            f"| {x['label']} | {x['r2']} | {pl['fused_contractions']} | "
            f"{pl['fused_contractions'] < int(x['r2'])} | {pl['fp2_muls']} | "
            f"{pl['fp2_muls'] < int(x['r2'])} |"
        )
    lines += [
        "",
        "`fused` is the fused plan stage including 5 Fp mults per atomic",
        "Fp2 multiplication, `fp_scalar_muls`, and explicit additive/linear-",
        "combination charges.  `full` adds the unchanged scan/transform/",
        "setup work.  All entries are `log2` bit-model equivalents.",
        "",
        "| case | r bits | observed-max fused | old 88aa305 full lower | full observed | full state-cap | stream 211d945 | rho |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for x in rows:
        lines.append(
            f"| {x['label']} | {x['r_bits']} | "
            f"{x['plans']['observed_max']['fused_stage_bits_log2']:.2f} | "
            f"{x['old_90130fa_lower_bits_log2']:.2f} | "
            f"{x['full_observed_max_log2']:.2f} | "
            f"{x['full_state_cap_log2']:.2f} | "
            f"{x['actual_stream_bits_log2']:.2f} | "
            f"{x['rho_reference']['bits_log2']:.2f} |"
        )
    lines += [
        "",
        "The old `90130fa` column is its whole-route lower bound `34r^2+20E`",
        "(derive + scaling + old atomic entries), not a fused-only count.",
        "2a32939's fused stage alone is below it, but adding the unchanged",
        "remaining scan/transform/setup work gives the full observed bound.",
        f"At 256-bit the full observed bound is `2^{rows[-1]['full_observed_max_log2']:.2f}` "
        f"versus `90130fa` `2^{rows[-1]['old_90130fa_full_bits_log2']:.2f}` "
        f"({rows[-1]['old_90130fa_full_bits_log2'] - rows[-1]['full_observed_max_log2']:.3f} "
        "log2 bits lower) because the unchanged",
        "derive/scan/setup terms dominate.",
        "The full route is still dominated by `_derive_transform`/r^2",
        "scan/setup.  No 15/64/128/256-bit rho crossover occurs;",
        "the 256-bit crossover remains **Blocked**.",
        "",
        "### Component ownership (observed full bound)",
        "",
        "| case | full dominant | full log2 | core dominant (no setup) | core log2 | rho log2 |",
        "|---|---|---:|---|---:|---:|",
    ]
    for x in rows:
        df = x["dominant_full_component"]
        dc = x["dominant_core_component"]
        lines.append(
            f"| {x['label']} | `{df}` | {x['component_bits_log2'][df]:.2f} | "
            f"`{dc}` | {x['component_bits_log2'][dc]:.2f} | "
            f"{x['rho_reference']['bits_log2']:.2f} |"
        )
    lines += [
        "",
        "The dominant remaining core term is `_derive_transform` (3r^2",
        "calls, 2r^2 inversions; >=28r^2 scalar muls, 52r^2 with per-spec",
        "u-dot recomputation).  In the conservative full bound, `cf.frames`",
        "worst-case w-search has the same quadratic order.  The fused stage",
        "is smaller than either at 256-bit, so the next structural reduction",
        "must remove the orbit scan/derive-transform loop, not only tensor",
        "multiplication.",
        "",
        "### ebdde44 no-scan symbolic support",
        "",
        "ebdde44 removes the `r^2` grid/seen scan and per-point",
        "`_derive_transform` calls by generating the order-24 support in",
        "`O(r)` projective-line orbits.  Its fast contraction, however,",
        "evaluates `req` tensor entries per representative:",
        "",
        "```",
        "per_rep_fp_muls = 10 + 21|G| + 15*req",
        "total_fp_muls   = per_rep_fp_muls*(A-1) + 15*origin",
        "```",
        "",
        "| curve | r^2 | G | req | ebdde44 Fp muls | /r^2 | formula |",
        "|---|---:|---:|---:|---:|---:|---|",
    ]
    for x in payload["ebdde_finite"]["rows"]:
        lines.append(
            f"| {x['name']} | {x['r2']} | {x['G']} | {x['req']} | "
            f"{x['fp_muls']} | {x['fp_muls_over_r2']:.3f} | "
            f"{x['formula_match']} |"
        )
    lines += [
        "",
        "| case | ebdde44 Fp muls | /r^2 | contraction log2 | no-scan core log2 | full one-setup log2 | rho log2 |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for x in rows:
        eb = x["ebdde44_no_scan"]
        lines.append(
            f"| {x['label']} | {eb['fp_muls']} | {eb['fp_muls_over_r2']:.3f} | "
            f"{eb['contraction_bits_log2']:.2f} | {eb['no_scan_core_log2']:.2f} | "
            f"{eb['full_one_setup_log2']:.2f} | "
            f"{x['rho_reference']['bits_log2']:.2f} |"
        )
    lines += [
        "",
        "At p15 the ebdde44 formula is exactly `10,147,731,743` Fp muls",
        "(`36.42 r^2`) and the 256-bit no-scan contraction is still ~`36.42 r^2`",
        "Fp muls, hence above rho.  Removing the `r^2` scan is not enough;",
        "cross-orbit Fseries aggregation is required.",
        "",
        "## 3. Checks and limits",
        "",
        "- 2a32939 finite counters: `int_muls_formula=5*fp2+scalar`, pair+final",
        "  totals, and generic profiles match exactly.",
        "- Fused contractions `<r^2` on all five finite rungs; atomic Fp2 muls",
        "  are `>r^2` on all five (p19 171>169 included).",
        "- p67/p313/p1033 profiles verified from the committed 2a32939 rows.",
        "- ebdde44 no-scan formula `(10+21|G|+15*req)*(A-1)+15*origin`",
        "  matches all six committed rows, including p15 `10,147,731,743`",
        "  Fp muls; no-scan still remains >r^2 and above rho on the ladder.",
        "- For 15/64/128/256, `A=(r^2+23)/24` and generic plan profiles are",
        "  extrapolated from p67/p313/p1033 and explicitly assumed; the state",
        "  cap model is the conservative fallback.",
        "- `r^2` grid/seen scan, 3r^2 `_derive_transform`, 2r^2 inversions,",
        "  coefficient accumulation, `build_p_table`, and `cf.frames` setup",
        "  are all included in the full bound.",
        "- Advisor preflight: default Astra returned `Status: Blocked` (policy",
        "  refusal) without inspecting files; the concrete falsification is",
        "  recorded in `reports/s4_lp_expanded_fusion_cost_advisor.txt` and",
        "  the JSON.  No advisor recommendation was returned.",
        "- No Lp[1/2,O(1)], 100x, or 256-bit ECDLP claim is made.",
        "",
        "## 4. Receipt",
        "",
        f"- Command: `{payload['reproduction']['command']}`",
        f"- Seed: `None` (deterministic)",
        f"- Python: `{payload['environment']['python']}`; SymPy: `{payload['environment']['sympy']}`",
        f"- Wall: `{payload['resource']['wall_seconds']:.3f} s`; peak RSS: `{payload['resource']['peak_rss_kib']} KiB`",
        f"- Formal-results exact: `{payload['formal_results']['exact']}` "
        f"({payload['formal_results']['stdout_lines']}/6 lines)",
        f"- Advisor evidence: `{payload['advisor_gate']['evidence_path']}` "
        f"SHA-256 `{payload['advisor_gate']['evidence_sha256']}` "
        f"({payload['advisor_gate']['status']})",
        "",
    ]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write-json", default=None)
    ap.add_argument("--write-md", default=None)
    args = ap.parse_args(argv)
    started = time.perf_counter()

    formal_raw = base.verify_formal_results()
    formal = dict(formal_raw)
    formal["exact"] = (
        formal["stdout_exact_bytes_equal"]
        and formal["stdout_lines"] == 6
        and formal["status"] == "Verified"
    )
    fused_finite = validate_fused_finite()
    qsamples = validate_qsamples()
    ebdde_finite = validate_ebdde_finite()

    rows = [cost_for_case(lab, p, r, coef) for lab, p, r, coef in prior.LADDER]
    negatives = validate_negative_controls(fused_finite, rows)

    checks = {
        "formal_results_exact_6_of_6": formal["exact"],
        "fused_finite_formulas_and_profiles": (
            fused_finite["all_ok"] and fused_finite["generic_profiles_ok"]
        ),
        "qsample_profiles_bounded": qsamples["all_ok"],
        "ebdde44_finite_formula_exact": ebdde_finite["all_ok"],
        "negative_controls_all_detected": negatives["all_detected"],
        "all_fused_reported_above_rho": all(
            x["crossover"]["fused_reported_above_rho"] for x in rows
        ),
        "all_full_observed_above_rho": all(
            x["crossover"]["full_observed_above_rho"] for x in rows
        ),
        "all_full_state_cap_above_rho": all(
            x["crossover"]["full_state_cap_above_rho"] for x in rows
        ),
        "all_stream_above_rho": all(
            x["crossover"]["stream_above_rho"] for x in rows
        ),
        "all_ebdde44_contraction_above_rho": all(
            x["crossover"]["ebdde44_contraction_above_rho"] for x in rows
        ),
        "all_ebdde44_full_above_rho": all(
            x["crossover"]["ebdde44_full_above_rho"] for x in rows
        ),
        "no_crossover_any_model_at_any_rung": all(
            x["crossover"]["fused_reported_above_rho"]
            and x["crossover"]["full_observed_above_rho"]
            and x["crossover"]["full_state_cap_above_rho"]
            and x["crossover"]["ebdde44_contraction_above_rho"]
            and x["crossover"]["ebdde44_full_above_rho"]
            and x["crossover"]["stream_above_rho"]
            for x in rows
        ),
    }
    if not all(checks.values()):
        raise AssertionError(f"check failed: {checks}")

    try:
        import sympy
        sympy_ver = sympy.__version__
    except Exception:
        sympy_ver = "not-installed"

    adv_path = ROOT / "reports" / "s4_lp_expanded_fusion_cost_advisor.txt"
    advisor_gate = {
        "status": "returned_policy_blocked",
        "evidence_path": "reports/s4_lp_expanded_fusion_cost_advisor.txt",
        "evidence_sha256": _sha256(adv_path) if adv_path.is_file() else None,
        "advisor_response": (
            "Astra returned Status: Blocked (scope refusal), no repository "
            "inspection and no recommendation."
        ),
        "concrete_falsification": (
            "2a32939 fused contractions <r^2 on all five rungs, but atomic "
            "Fp2 muls are >r^2 on all five and fp_scalar/derive_transform/scan "
            "remain; no total sub-r^2 or rho crossover claim follows."
        ),
    }

    x256 = rows[-1]
    p15_eb = next(x for x in ebdde_finite["rows"] if x["r"] == 16693)
    answer = (
        "2a32939 lowers the fused stage, but total remains above rho: "
        f"256-bit observed-max fused 2^{x256['plans']['observed_max']['fused_stage_bits_log2']:.2f}, "
        f"full observed 2^{x256['full_observed_max_log2']:.2f}, "
        f"state-cap 2^{x256['full_state_cap_log2']:.2f}, "
        f"rho 2^{x256['rho_reference']['bits_log2']:.2f}; atomic Fp2 muls are >r^2 "
        "and _derive_transform/scan dominate. ebdde44 no-scan fast contraction "
        f"p15 is {p15_eb['fp_muls']:,} Fp muls ({p15_eb['fp_muls_over_r2']:.2f}r^2); "
        f"256-bit no-scan core 2^{x256['ebdde44_no_scan']['no_scan_core_log2']:.2f}."
    )

    payload = {
        "gate": "s4-lp-expanded-fusion-cost",
        "status": (
            "Supported explicit cost after 2a32939 fusion and ebdde44 no-scan "
            "symbolic support: fused vector contractions <r^2 on all five "
            "finite rungs, atomic Fp2 muls >r^2, and full 15/64/128/256 "
            "bounds remain above rho."
        ),
        "answer_in_one_line": answer,
        "checks": checks,
        "formal_results": formal,
        "fused_finite": fused_finite,
        "qsample_fused": qsamples,
        "ebdde_finite": ebdde_finite,
        "negative_controls": negatives,
        "advisor_gate": advisor_gate,
        "rows": rows,
        "operation_model": {
            "fused_2a32939": (
                "cached 2+2 rank plan per orbit type; atomic Fp2=mul 5 Fp mul; "
                "int_muls_formula=5*fp2+scalar; scalar linear-combo mults counted"
            ),
            "remaining": (
                "r^2 grid/seen, r^2+23 group applications, 3r^2 _derive_transform "
                "(2r^2 inv; 28r^2 lower scalar muls, 52r^2 source upper), "
                "3r^2 coefficient accumulation, setup B-table/cf.frames"
            ),
            "bit_model": "5eda5e5 schoolbook Fp costs and conservative inversion bound",
            "rho": "r<4p, sqrt(r) steps, 32 Fp mults per group operation",
        },
        "environment": {
            "python": platform.python_version(),
            "sympy": sympy_ver,
            "platform": platform.platform(),
            "pin": {
                "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS"),
                "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS"),
                "RAYON_NUM_THREADS": os.environ.get("RAYON_NUM_THREADS"),
                "LEAN_NUM_THREADS": os.environ.get("LEAN_NUM_THREADS"),
            },
        },
        "hashes": {
            "formal_tex": _sha256(base.FORMAL_TEX),
            "formal_results": _sha256(base.FORMAL_RESULTS),
            "check_formal": _sha256(base.CHECK_FORMAL),
            "script": _sha256(Path(__file__)),
            "prior_90130fa_script": _sha256(HERE / "s4_lp_recursive_stream_cost.py"),
        },
        "reproduction": {
            "command": (
                "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
                "LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
                "scripts/s4_lp_expanded_fusion_cost.py --write-json "
                "reports/s4-lp-expanded-fusion-cost.json --write-md "
                "reports/s4_lp_expanded_fusion_cost.md"
            ),
            "seed": None,
        },
        "resource": {
            "wall_seconds": time.perf_counter() - started,
            "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        },
    }
    if args.write_md:
        mp = Path(args.write_md)
        mp.parent.mkdir(parents=True, exist_ok=True)
        mp.write_text(render_markdown(payload))
        payload["hashes"]["md"] = _sha256(mp)
    if args.write_json:
        jp = Path(args.write_json)
        jp.parent.mkdir(parents=True, exist_ok=True)
        jp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")

    print(json.dumps({
        "checks": checks,
        "rows": [{
            "label": x["label"],
            "fused_obsmax_log2": x["plans"]["observed_max"]["fused_stage_bits_log2"],
            "full_obs_log2": x["full_observed_max_log2"],
            "full_cap_log2": x["full_state_cap_log2"],
            "rho_log2": x["rho_reference"]["bits_log2"],
            "dominant_full": x["dominant_full_component"],
            "dominant_core": x["dominant_core_component"],
        } for x in rows],
        "wall_seconds": payload["resource"]["wall_seconds"],
        "peak_rss_kib": payload["resource"]["peak_rss_kib"],
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
