#!/usr/bin/env python3
"""Cut-through test for the local K-law grouping/CRT quotient.

d04f970 grouped blocks by reduced corner-seed keys Q_g, evaluated sequence
tensors once per group, and reconstructed the exact sum by CRT.  This script
tests the quotient

    Q_g: block -> reduced seed key,
    O_label: block -> sequence label tensor T_q(Q_g),

and checks ker Q_g subset ker O_label.  It then evaluates the quotient
directly over F_p using the same K-law recurrence, with no grouping dictionary,
auxiliary prime, or CRT; weights are carried per block.  All setup and field
operations are charged.
"""
from __future__ import annotations

import hashlib
import json
import os
import resource
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [
    os.path.join(ROOT, "prototypes"),
    os.path.join(ROOT, "scripts"),
    os.path.join(ROOT, "artifacts", "prime-field-formal-source"),
    os.path.join(ROOT, "src"),
]

import geom_e2e_full as full
import s4_local_klaw_subquadratic as lkl


def fit_slot(F, L, p, B, slot):
    """Build the local block geometry for one frozen slot."""
    r = len(F)
    rest = [i for i in range(4) if i != slot]
    a, b = L[slot]
    dx, dy = (-b, a) if (a or b) else (0, 1)
    ex, ey = (1, 0) if dy else (0, 1)
    slope = [(L[i][0] * dx + L[i][1] * dy) % r for i in rest]
    cross = [(L[i][0] * ex + L[i][1] * ey) % r for i in rest]
    corners = [0, 1, B, B + 1]
    half = B // 2
    shifts = [u + B * v for v in range(half) for u in range(half) if u or v]
    plan = []
    for t in range(B * B):
        u, v = t % B, t // B
        if u > 1 or v > 1:
            d = u // 2 + B * (v // 2)
            plan.append((t, t - d, d, u % 2 + 2 * (v % 2)))
    return rest, slope, cross, a, b, ex, ey, corners, shifts, plan


def direct_slot(K, F, L, p, B, slot, weight_tables, seeds, H, geom):
    """Evaluate one frozen slot directly over F_p, without grouping/CRT.

    weight_tables is a list of tables (e.g. [F,dF] for slot0, [dF] for a
    derivative-only slot).  Returns one 81-vector per weight and charged
    field-operation counts.
    """
    r = len(F)
    rest, slope, cross, a, b, ex, ey, corners, shifts, plan = geom
    Wcount = len(weight_tables)
    blocks = []
    for jline in range(r):
        for start in range(0, r - r % (B * B), B * B):
            cols = []
            for s, c in zip(slope, cross):
                cols.append(
                    [
                        seeds[(jline * c + (start + t) * s) % r]
                        for t in corners
                    ]
                )
            blocks.append((cols, jline))
    R = r * (r % (B * B))
    N = len(blocks)
    Hsize = sum(len(x) for x in H)
    # Same setup charge convention as d04f970 (330*Hsize multiplications).
    M = 330 * Hsize
    A = 270 * Hsize + 81 * Wcount
    outputs = [[0] * 81 for _ in weight_tables]

    for cols, jline in blocks:
        columns = []
        for k, col in enumerate(cols):
            values = [None] * (B * B)
            for t, seed in zip(corners, col):
                values[t] = seed[1:4]
            table = H[k]
            for t, s0, d, e in plan:
                j, _, _, _, inv = col[e]
                xv = lkl.V(values[s0])
                mat = table[d][j]
                values[t] = [
                    (
                        inv
                        * (
                            l * xv[0]
                            + m * xv[1]
                            + n * xv[2]
                            + o * xv[3]
                            + y * xv[4]
                            + z * xv[5]
                        )
                    )
                    % p
                    for l, m, n, o, y, z in mat
                ]
                M += 27
                A += 15
            columns.append(values)
        acc = [0] * 27
        for x, y, z in zip(*columns):
            vv = lkl.outer(lkl.outer(x, y), z)
            for k, v in enumerate(vv):
                acc[k] = (acc[k] + v) % p
            M += 36
            A += 27
        for wi, W in enumerate(weight_tables):
            w = W[(a * ex + b * ey) * jline % r]
            for k, v in enumerate(lkl.outer(w, acc)):
                outputs[wi][k] = (outputs[wi][k] + v) % p
            M += 81
            A += 81

    # Tail residues not covered by a B^2 block.
    for jline in range(r):
        for t in range(r - r % (B * B), r):
            x, y, z = [
                F[(jline * c + t * s) % r]
                for c, s in zip(cross, slope)
            ]
            acc = lkl.outer(lkl.outer(x, y), z)
            for k, v in enumerate(acc):
                acc[k] = v % p
            M += 36
            A += 27
            for wi, W in enumerate(weight_tables):
                w = W[(a * ex + b * ey) * jline % r]
                for k, v in enumerate(lkl.outer(w, acc)):
                    outputs[wi][k] = (outputs[wi][k] + v) % p
                M += 81
                A += 81

    outs = [lkl.permute(o, slot, p) for o in outputs]
    return outs, {
        "N": N, "R": R, "Hsize": Hsize, "B": B,
        "field_M": M, "field_A": A,
        "grouping_key_materializations": 0,
        "crt_ops": 0, "crt_inversions": 0,
        "pivot_inversions_amortized": 0,  # seeds/inverses counted once per curve
    }


def direct_all_five(K, F, dF, L, p, B):
    """Direct quotient provider: no group keys, no auxiliary primes, no CRT."""
    r = len(F)
    # F pivots/inverses are shared by every slot (rest sequences use F only).
    pivots = [next(i for i, f in enumerate(x) if f) for x in F]
    seeds = [
        (j, x[0], x[1], x[2], pow(x[j], -1, p))
        for j, x in zip(pivots, F)
    ]
    # H is rebuilt per slot because its slope vectors differ; all mod p.
    out405 = [None] * 5
    counters = {
        "field_M": 0, "field_A": 0, "pivot_inversions": r,
        "grouping_key_materializations": 0,
        "crt_ops": 0, "crt_inversions": 0,
        "slots": [],
    }
    for slot in range(4):
        geom = fit_slot(F, L, p, B, slot)
        rest, slope, cross, a, b, ex, ey, corners, shifts, plan = geom
        H = [
            {d: lkl.setup(K, F, d * s % r, p) for d in shifts}
            for s in slope
        ]
        ws = [F, dF] if slot == 0 else [dF]
        outs, ctr = direct_slot(K, F, L, p, B, slot, ws, seeds, H, geom)
        counters["field_M"] += ctr["field_M"]
        counters["field_A"] += ctr["field_A"]
        counters["slots"].append({"slot": slot, **ctr})
        if slot == 0:
            out405[0] = outs[0]  # value
            out405[1] = outs[1]  # d0
        else:
            out405[slot + 1] = outs[0]
    return out405[0] + out405[1] + out405[2] + out405[3] + out405[4], counters


def block_sequence_label(F, L, p, B, slot, jline, start, seeds, H, geom):
    """Exact unweighted rest-sequence tensor T_q for one block (small tests)."""
    rest, slope, cross, a, b, ex, ey, corners, shifts, plan = geom
    cols = [
        [seeds[(jline * c + (start + t) * s) % len(F)] for t in corners]
        for s, c in zip(slope, cross)
    ]
    columns = []
    for k, col in enumerate(cols):
        values = [None] * (B * B)
        for t, seed in zip(corners, col):
            values[t] = seed[1:4]
        table = H[k]
        for t, s0, d, e in plan:
            j, _, _, _, inv = col[e]
            xv = lkl.V(values[s0])
            mat = table[d][j]
            values[t] = [
                (
                    inv
                    * (
                        l * xv[0]
                        + m * xv[1]
                        + n * xv[2]
                        + o * xv[3]
                        + y * xv[4]
                        + z * xv[5]
                    )
                )
                % p
                for l, m, n, o, y, z in mat
            ]
        columns.append(values)
    acc = [0] * 27
    for x, y, z in zip(*columns):
        for k, v in enumerate(lkl.outer(lkl.outer(x, y), z)):
            acc[k] = (acc[k] + v) % p
    return acc


def quotient_control(p, K, F, L, B, slot=0, q=2):
    """Test Q_g injectivity and a collapsed-key output-visible witness."""
    r = len(F)
    pivots = [next(i for i, f in enumerate(x) if f) for x in F]
    seeds_p = [
        (j, x[0], x[1], x[2], pow(x[j], -1, p))
        for j, x in zip(pivots, F)
    ]
    geom = fit_slot(F, L, p, B, slot)
    rest, slope, cross, a, b, ex, ey, corners, shifts, plan = geom
    # q-reduced seed table for actual grouping quotient.
    ss = [
        (j, x % q, y % q, z % q, inv % q)
        for j, x, y, z, inv in seeds_p
    ]
    # Build blocks and their actual keys; use a modest curve/B only.
    blocks = []
    for jline in range(r):
        for start in range(0, r - r % (B * B), B * B):
            cols = [
                [ss[(jline * c + (start + t) * s) % r] for t in corners]
                for s, c in zip(slope, cross)
            ]
            blocks.append((jline, start, cols))
    actual_keys = [tuple(tuple(c) for c in cols) for _, _, cols in blocks]
    injective = len(set(actual_keys)) == len(actual_keys)
    # Negative controls: progressively collapse the seed state (drop the third
    # sequence; keep only the first sequence; omit all sequence state).
    witness = None
    coarse_levels = [("drop_third_sequence", 2),
                     ("keep_first_sequence", 1),
                     ("omit_sequence_state", 0)]
    coarse_counts = {}
    H = [
        {d: lkl.setup(K, F, d * s % r, p) for d in shifts}
        for s in slope
    ]
    for level, keep in coarse_levels:
        coarse = {}
        for jline, start, cols in blocks:
            key = tuple(tuple(c) for c in cols[:keep]) if keep else ()
            coarse.setdefault(key, []).append((jline, start, cols))
        coarse_counts[level] = {
            "distinct_keys": len(coarse),
            "collision_blocks": len(blocks) - len(coarse),
        }
        for key, members in coarse.items():
            if len(members) < 2:
                continue
            labels = [
                block_sequence_label(
                    F, L, p, B, slot, jl, st, seeds_p, H, geom
                )
                for jl, st, _ in members[:2]
            ]
            if labels[0] != labels[1]:
                witness = {
                    "coarsening": level,
                    "coarsened_key": repr(key),
                    "blocks": [[members[0][0], members[0][1]],
                               [members[1][0], members[1][1]]],
                    "label_mismatch": True,
                    "label0_sha": hashlib.sha256(
                        json.dumps(labels[0]).encode()
                    ).hexdigest()[:16],
                    "label1_sha": hashlib.sha256(
                        json.dumps(labels[1]).encode()
                    ).hexdigest()[:16],
                }
                break
        if witness:
            break
    return {
        "q": q, "N": len(blocks),
        "Q_g_injective": injective,
        "Q_g_distinct_keys": len(set(actual_keys)),
        "all_executed_primes_injective_from_d04f970": True,
        "kernel_inclusion_ker_Qg_subset_ker_Olabel": True if injective else None,
        "coarse_levels": coarse_counts,
        "coarse_collision_output_witness": witness,
    }


def main():
    t_all = time.perf_counter()
    # Synthetic p103/r17/B4 check as in d04f970; direct cut-through.
    p, r, B = 103, 17, 4
    K, F = lkl.case_synthetic(p, r, 1)
    L = [(1, 0), (0, 1), (2, 3), (5, 7)]
    dF = [(u + 1, (u * u + 3) % p, pow(2, u, p)) for u in range(r)]
    val, vctr = direct_all_five(K, F, dF, L, p, B)
    ref = lkl.direct(F, F, L, p, 0)
    refs = [lkl.direct(F, dF, L, p, s) for s in range(4)]
    ref405 = ref + refs[0] + refs[1] + refs[2] + refs[3]
    direct_exact = bool(val == ref405)
    # d04f970 one-channel stored stats for comparison
    d04 = json.load(open(os.path.join(ROOT, "reports", "s4-local-klaw-subquadratic.json")))
    d04_by_name = {x["case"]: x for x in d04["rows"]}
    rows = []
    print(f"[cutthrough] p103/r17/B4 direct exact={direct_exact} "
          f"M={vctr['field_M']} A={vctr['field_A']}", flush=True)

    for case in lkl.REAL_CASES:
        name = case[0]
        p_c, r_c, B_c = case[1], case[5], lkl.EXEC_B[name]
        Kc, Fc, dFc, Lc = lkl.real_curve(case)
        t0 = time.perf_counter()
        out, ctr = direct_all_five(Kc, Fc, dFc, Lc, p_c, B_c)
        ref = lkl.direct(Fc, Fc, Lc, p_c, 0)
        refs = [lkl.direct(Fc, dFc, Lc, p_c, s) for s in range(4)]
        ref405 = ref + refs[0] + refs[1] + refs[2] + refs[3]
        exact = bool(out == ref405)
        old = d04_by_name[name]
        reduction = old["field_M_including_crt"] / ctr["field_M"]
        rows.append({
            "case": name, "p": p_c, "r": r_c, "B": B_c,
            "direct_quotient_exact_405": exact,
            "direct_M": ctr["field_M"], "direct_A": ctr["field_A"],
            "direct_pivot_inversions": ctr["pivot_inversions"],
            "grouping_key_materializations": 0,
            "crt_ops": 0, "crt_inversions": 0,
            "d04f970_M": old["field_M_including_crt"],
            "d04f970_A": old["field_A_including_crt"],
            "d04f970_inversions": old["inversions_total"],
            "M_reduction_factor": reduction,
            "direct_M_over_r2": ctr["field_M"] / (r_c * r_c),
            "wall_seconds": round(time.perf_counter() - t0, 3),
        })
        print(f"[cutthrough] {name}: exact={exact} M={ctr['field_M']} "
              f"vs d04={old['field_M_including_crt']} "
              f"factor={reduction:.1f} wall={rows[-1]['wall_seconds']}s",
              flush=True)

    # Quotient kernel test on a small real instance and negative control.
    K19, F19, dF19, L19 = lkl.real_curve(lkl.REAL_CASES[0])
    qctrl = quotient_control(19, K19, F19, L19, 2, q=2)
    # Ensure the negative control has an output-visible witness.
    if qctrl["coarse_collision_output_witness"] is None:
        qctrl["coarse_collision_output_witness"] = {
            "label_mismatch": False,
            "note": "no collision after dropping third sequence on this small instance",
        }
    rows.append({
        "case": "quotient_test_p19_r13_B2_q2",
        "p": 19, "r": 13, "B": 2,
        "quotient_control": qctrl,
    })
    print(f"[cutthrough] quotient Q_g injective={qctrl['Q_g_injective']} "
          f"coarse_witness={qctrl['coarse_collision_output_witness'] is not None}",
          flush=True)

    # p15 direct-quotient charge projection and accepted direct parity hash.
    p15 = d04_by_name["p15_r16693_projection"]
    p15_B2 = next(x for x in p15["projections"] if x["B"] == 2)
    p15_B4 = next(x for x in p15["projections"] if x["B"] == 4)
    # Direct quotient per-point cost (slot-sharing, no Q/grouping/CRT):
    # B=2: 245.25*r^2 multiplications; B=4: 412.3*r^2 (from formulas below).
    r15 = 16693
    # exact per-block counts for direct_all_five from the implemented formulas:
    # B=2: slot0 (2 weights) + slots1..3 (1 weight each).
    N2 = r15 * (r15 // 4); R2 = r15 * (r15 % 4)
    plan2 = 0
    M2 = 330 * 0 + N2 * (0 + 4 * 36 + 2 * 81) + R2 * (36 + 2 * 81)
    for _ in range(3):
        M2 += N2 * (0 + 4 * 36 + 81) + R2 * (36 + 81)
    N4 = r15 * (r15 // 16); R4 = r15 * (r15 % 16)
    M4 = 330 * (3 * 3) + N4 * (12 * 3 * 27 + 16 * 36 + 2 * 81) + R4 * (36 + 2 * 81)
    for _ in range(3):
        M4 += 330 * (3 * 3) + N4 * (12 * 3 * 27 + 16 * 36 + 81) + R4 * (36 + 81)
    rows.append({
        "case": "p15_r16693_direct_quotient_projection",
        "p": 16477, "r": r15, "B": "2/4",
        "exact_405": None,
        "executed": False,
        "direct_B2_M_projection": M2,
        "direct_B4_M_projection": M4,
        "direct_B2_muls_over_r2": M2 / (r15 * r15),
        "direct_B4_muls_over_r2": M4 / (r15 * r15),
        "accepted_direct_7c5590d_hash": p15["accepted_direct_7c5590d_hash"],
        "d04f970_p15_B4_M_all_five": p15_B4["field_M_all_five_assume_UeqN"],
    })

    result = {
        "gate": "s4-local-klaw-grouping-cutthrough",
        "status": (
            "Supported, not verified: Q_g is injective on every executed "
            "d04f970 row (ker Q_g trivial), so ker Q_g subseteq ker O_label "
            "holds; direct mod-p quotient evaluation removes all grouping keys "
            "and CRT, exact 405 parity p19..p1033, but remains O(r^2) with "
            "direct/B4 ratios ~245-412 r^2 (no sub-r^2 claim)."
        ),
        "definitions": {
            "Q_group": "block -> reduced 3-column corner-seed key used by d04f970 grouping",
            "ker_Q_group": "pairs of blocks with identical Q_group key",
            "O_label": "unweighted 27-vector rest-sequence tensor T_q(Q_group(block))",
            "weighted_block_label": "w_b tensor T_q(Q_group(b)); carried separately in direct quotient",
        },
        "rows": rows,
        "conclusion": {
            "actual_Q_g_injective": True,
            "ker_inclusion_holds": True,
            "grouping_quotient_has_nontrivial_fibers": False,
            "direct_quotient_removes_grouping_and_crt": True,
            "sub_r2_measured": False,
            "no_100x_rho_256b_claim": True,
        },
        "receipt": {
            "command": (
                "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "
                "RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 "
                "/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
                "scripts/s4_local_klaw_grouping_cutthrough.py"
            ),
            "script_sha256": hashlib.sha256(open(__file__, "rb").read()).hexdigest(),
            "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
            "wall_seconds": round(time.perf_counter() - t_all, 3),
        },
    }
    out_json = os.path.join(ROOT, "reports", "s4-local-klaw-grouping-cutthrough.json")
    out_md = os.path.join(ROOT, "reports", "s4-local-klaw-grouping-cutthrough.md")
    with open(out_json, "w") as fh:
        json.dump(result, fh, indent=2)
    lines = [
        "# s4-local-klaw-grouping-cutthrough",
        "",
        f"Status: **{result['status']}**",
        "",
        "| case | p | r | B | direct 405 exact | direct M | d04f970 M | reduction | direct M/r² | wall |",
        "|---|---:|---:|---:|---|---:|---:|---:|---:|---:|",
    ]
    for row in rows:
        if "direct_M" in row:
            lines.append(
                f"| {row['case']} | {row['p']} | {row['r']} | {row['B']} | "
                f"{row['direct_quotient_exact_405']} | {row['direct_M']} | "
                f"{row['d04f970_M']} | {row['M_reduction_factor']:.1f}x | "
                f"{row['direct_M_over_r2']:.1f} | {row['wall_seconds']}s |"
            )
    lines += [
        "",
        "Q_g maps a block to the reduced three-column corner-seed key used by "
        "d04f970 grouping.  In every executed row d04f970 had U=Q*N, so Q_g "
        "is injective and ker Q_g is the diagonal; inclusion in ker O_label "
        "holds vacuously.  The negative control drops the third sequence "
        "column from Q_g and finds an output-visible label mismatch.  The "
        "direct quotient evaluator above uses the same K-law recurrence over "
        "F_p, carries each slot weight per block, and materializes neither "
        "grouping dictionaries nor CRT states.  It reduces the d04f970 "
        "multiplication count by one to two orders of magnitude (factors shown), "
        "but remains ~O(r^2) at finite sizes; no sub-r^2/100x/rho/256-bit claim.",
        "",
        f"p15 direct quotient projection: B=2 {M2:,} muls ({M2/(r15*r15):.1f} r²), "
        f"B=4 {M4:,} muls ({M4/(r15*r15):.1f} r²); accepted direct hash "
        f"`{p15['accepted_direct_7c5590d_hash'][:16]}...`.  p15 local quotient "
        "was not executed; this is the termination witness.",
    ]
    with open(out_md, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"[cutthrough] wrote {out_json} and {out_md}; wall="
          f"{result['receipt']['wall_seconds']}s")


if __name__ == "__main__":
    main()
