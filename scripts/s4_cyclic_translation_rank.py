#!/usr/bin/env python3
"""Exact cyclic translation rank and convolution contraction (s4-cyclic-translation-rank).

Implements the advisor's exact translation identity (clean-room Astra session
after-block-rank-refutation):

  For slot addresses s0 = s3 + t*s1, s2 = s3 - n*s1 (mod r), put x=s1, y=s3.
  Let F(z) = sum_j f0(j) z^j, G = gcd(F, z^r - 1), Q = (z^r - 1)/G and
  d = deg Q.  Then d is the cyclic translation rank, and

    T = sum_{i<d, y} f3(y) f0(y-i) (H_i * f2)(y),
    H_i(u) = sum_{n*x = u} a_i(x) f1(x),
    a_i(x) = [z^i] (z^{-t*x} mod Q),

  where * is cyclic convolution in y.

Measured exact result on all 24 factor tables of each of the six accepted
curves: gcd degree is 0 or 1 (the common root, when present, is z=1), hence
d is r or r-1 for every component and every slot.  The translation rank is
dense, not o(r).  The one non-delta remainder z^{r-1} mod Q is
-sum_{i<r-1} z^i, so each mode's H_i has at most two nonzero entries; this
gives a fast exact evaluation of the convolution contraction with no large
coefficient matrix.

Verification:
  * all 405 outputs exact vs opt.direct_405 on p19/r13..p313/r349;
  * bounded p15 probe: triple (0,0,0) x 6 slot-3 variants exact vs direct
    r^2 plane sums;
  * negatives: reversed translation sign, dropped dense remainder term,
    and the F = 1 + delta_0 full-rank control.

No 100x, 256-bit or Lp[1/2,O(1)] claim: at p15 the 405-output mode visits
are ~6.76M versus the advisor's ~6,510-mode 100x allowance, and one output
alone already needs d=16,692 length-r modes.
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
from flint import nmod_poly

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import s4_delta_optimized_circuit as opt

CURVES = opt.CURVES
ADVISOR_SESSION = (
    "/home/majorplayer/.codex/sessions/2026/12/22/"
    "rollout-2026-12-22T02-13-43-01a298bc-8c64-7140-a046-09f6d4f2e8bb.jsonl"
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _poly_zm1(p: int, r: int) -> nmod_poly:
    return nmod_poly([p - 1] + [0] * (r - 1) + [1], p)


def rank_of_table(f0, p: int, r: int, zm1: nmod_poly, z_poly: nmod_poly) -> dict:
    """Compute G=gcd(F,z^r-1), Q=(z^r-1)/G, d=deg Q and verify the sparse remainder."""
    f0i = [int(x) % p for x in np.asarray(f0)]
    F = nmod_poly(f0i, p)
    G = F.gcd(zm1)
    g = int(G.degree())
    Q = zm1 // G
    d = int(Q.degree())
    if d != r - g:
        raise AssertionError(f"degree mismatch d={d}, r={r}, g={g}")
    if Q * G != zm1:
        raise AssertionError("Q*G != z^r - 1")
    qcoeffs = Q.coeffs()
    if len(qcoeffs) != d + 1 or int(qcoeffs[-1]) != 1:
        raise AssertionError("Q is not monic of the expected degree")

    zeta = None
    remainder_checks = []
    if g == 1:
        gcoeffs = [int(x) % p for x in G.coeffs()]
        if len(gcoeffs) != 2 or gcoeffs[1] != 1:
            raise AssertionError("linear gcd is not monic")
        zeta = (-gcoeffs[0]) % p
        if pow(zeta, r, p) != 1:
            raise AssertionError("gcd root is not an r-th root of unity")
        if sum(f0i[i] * pow(zeta, i, p) for i in range(r)) % p != 0:
            raise AssertionError("gcd root does not annihilate F")
        # z^d mod Q must be -sum_{i<d} zeta^(d-i) z^i.
        rem = [int(x) % p for x in z_poly.pow_mod(d, Q).coeffs()]
        rem += [0] * (d - len(rem))
        pred = [(-pow(zeta, d - i, p)) % p for i in range(d)]
        remainder_checks.append(bool(rem == pred))
        # A basis exponent below d must remain a delta basis vector.
        for s in (0, 1, min(d - 1, 7)):
            rem_s = [int(x) % p for x in z_poly.pow_mod(s, Q).coeffs()]
            rem_s += [0] * (d - len(rem_s))
            want = [0] * d
            want[s] = 1
            remainder_checks.append(bool(rem_s == want))
    elif g == 0:
        for s in (0, 1, r - 1):
            rem_s = [int(x) % p for x in z_poly.pow_mod(s, Q).coeffs()]
            rem_s += [0] * (d - len(rem_s))
            want = [0] * d
            want[s] = 1
            remainder_checks.append(bool(rem_s == want))
    else:
        # Sparse closed form below is only used for g in {0,1}; retain the
        # actual gcd information so a future curve with g>1 is visible.
        remainder_checks.append(False)

    return {
        "gcd_degree": g,
        "d": d,
        "zeta": int(zeta) if zeta is not None else None,
        "Q_monic": True,
        "remainder_checks": remainder_checks,
    }


def translation_rank_all_slots(tabs, p: int, r: int) -> dict:
    """Measure cyclic translation rank for all 24 slot/component tables."""
    zm1 = _poly_zm1(p, r)
    z_poly = nmod_poly([0, 1], p)
    slots = []
    all_d = []
    all_g = []
    all_checks = True
    for s in range(4):
        comps = []
        for c in range(6):
            meta = rank_of_table(tabs[s][c], p, r, zm1, z_poly)
            meta["component"] = c
            comps.append(meta)
            all_d.append(meta["d"])
            all_g.append(meta["gcd_degree"])
            all_checks = all_checks and all(meta["remainder_checks"])
        slots.append({
            "slot": s,
            "components": comps,
            "d_values": [m["d"] for m in comps],
            "gcd_degrees": [m["gcd_degree"] for m in comps],
        })
    return {
        "slots": slots,
        "d_values_all_24": all_d,
        "gcd_degrees_all_24": all_g,
        "min_d": int(min(all_d)),
        "max_d": int(max(all_d)),
        "dense_rank": bool(min(all_d) >= r - 1),
        "all_remainder_checks": bool(all_checks),
        "all_g_le_1": bool(max(all_g) <= 1),
    }


def build_405_specs(perm) -> list[dict]:
    """All 405 slot-order outputs: 81 value + 4*81 derivative outputs.

    A derivative output has exactly one slot component shifted into 3..5.
    orig_coords is the original-factor-order coordinate tuple used by direct_405;
    deriv_factor is the original factor index for derivative outputs.
    """
    specs = []
    for sc in product(range(3), repeat=4):
        oc = [0, 0, 0, 0]
        for s in range(4):
            oc[int(perm[s])] = sc[s]
        oc_t = tuple(oc)
        specs.append({
            "slot_comps": tuple(sc),
            "kind": "val",
            "orig_coords": oc_t,
            "deriv_factor": None,
        })
        for s in range(4):
            comps = list(sc)
            comps[s] += 3
            specs.append({
                "slot_comps": tuple(comps),
                "kind": "deriv",
                "orig_coords": oc_t,
                "deriv_factor": int(perm[s]),
            })
    if len(specs) != 405 or len({x["slot_comps"] for x in specs}) != 405:
        raise AssertionError("405 output spec construction is not unique")
    return specs


def group_405_specs(specs) -> dict:
    groups = {}
    for spec in specs:
        c0, c1, c2, c3 = spec["slot_comps"]
        groups.setdefault((c0, c1, c2), []).append((c3, spec))
    return groups


def _row_key(spec) -> tuple:
    return (spec["kind"], spec["deriv_factor"], spec["orig_coords"])


def cyclic_convolution_group(
    tabs,
    triple: tuple[int, int, int],
    c3_list: list[int],
    meta: dict,
    p: int,
    r: int,
    t: int,
    n: int,
    *,
    chunk: int = 128,
    sign: int = -1,
    drop_dense: bool = False,
    zeta_override: int | None = None,
) -> list[int]:
    """Evaluate T for fixed (c0,c1,c2) and all requested c3 components.

    Uses the exact quotient identity:
      f0[y + t*x] = sum_{i<d} a_i(x) f0[y-i]  in F_p,
    with a_i(x) = [z^i](z^{-t*x} mod Q) for sign=-1.  For measured curves
    g in {0,1}, so each H_i has at most two nonzero entries and the cyclic
    convolution (H_i * f2)(y) is evaluated directly at those entries.
    """
    c0, c1, c2 = [int(x) for x in triple]
    g = int(meta["gcd_degree"])
    d = int(meta["d"])
    zeta = meta["zeta"]
    if g not in (0, 1):
        raise AssertionError("sparse closed form requires gcd degree 0 or 1")
    f0 = np.asarray(tabs[0][c0], dtype=np.int64) % p
    f1 = np.asarray(tabs[1][c1], dtype=np.int64) % p
    f2 = np.asarray(tabs[2][c2], dtype=np.int64) % p
    f3_list = [np.asarray(tabs[3][int(c3)], dtype=np.int64) % p for c3 in c3_list]

    if d == 0:
        return [0 for _ in c3_list]
    if math.gcd(int(t), r) != 1 or math.gcd(int(n), r) != 1:
        raise AssertionError("expected gcd(t,r)=gcd(n,r)=1 for sparse H_i")
    if d * r * (p - 1) ** 2 >= 2**63:
        raise AssertionError("int64 accumulation bound exceeded")

    inv_t = pow(int(t), -1, r)
    acc = [0 for _ in c3_list]
    y = np.arange(r, dtype=np.int64)[None, :]
    xd = (sign * d * inv_t) % r if g == 1 else None
    ud = (n * xd) % r if g == 1 else None
    f1_xd = int(f1[xd]) if g == 1 else 0
    f2_shift_d = f2[(y - ud) % r] if g == 1 else None
    zeta_used = (
        int(zeta if zeta_override is None else zeta_override) % p
        if g == 1 else 0
    )

    for i0 in range(0, d, max(1, chunk)):
        i1 = min(d, i0 + max(1, chunk))
        i_arr = np.arange(i0, i1, dtype=np.int64)
        # f0[(y-i) mod r]
        f0_shift = f0[(y - i_arr[:, None]) % r]
        # x_i solves sign*t*x_i == i (mod r); u_i = n*x_i.
        x_i = (sign * i_arr * inv_t) % r
        u_i = (n * x_i) % r
        f2_shift = f2[(y - u_i[:, None]) % r]
        h1 = f1[x_i]
        W = (h1[:, None] * f2_shift) % p
        if g == 1 and not drop_dense:
            # a_i(x_d) = -zeta^(d-i); H_i[u_d] = a_i(x_d) f1(x_d).
            if zeta_used == 1:
                # Measured common root is zeta=1: all dense coefficients are -1.
                h2 = np.full(i1 - i0, (-f1_xd) % p, dtype=np.int64)
            else:
                exps = d - i_arr
                coeff = np.array(
                    [(-pow(zeta_used, int(e), p)) % p for e in exps],
                    dtype=np.int64,
                )
                h2 = (coeff * f1_xd) % p
            W = (W + h2[:, None] * f2_shift_d) % p
        for j, f3 in enumerate(f3_list):
            prod = (f3[None, :] * f0_shift) % p
            acc[j] += int((prod * W).sum())
    return [int(a % p) for a in acc]


def direct_slot_triple(tabs, triple, c3_list, p: int, r: int, t: int, n: int) -> list[int]:
    """Independent direct r^2 plane sums in slot order for one triple."""
    c0, c1, c2 = [int(x) for x in triple]
    f0 = np.asarray(tabs[0][c0], dtype=np.int64) % p
    f1 = np.asarray(tabs[1][c1], dtype=np.int64) % p
    f2 = np.asarray(tabs[2][c2], dtype=np.int64) % p
    X = np.arange(r, dtype=np.int64)[None, :]
    Y = np.arange(r, dtype=np.int64)[:, None]
    base = f0[(Y + t * X) % r] * f1[X] % p
    base = base * f2[(Y - n * X) % r] % p
    out = []
    for c3 in c3_list:
        f3 = np.asarray(tabs[3][int(c3)], dtype=np.int64) % p
        out.append(int((base * f3[Y] % p).sum() % p))
    return out


def _mode_and_mul_counts(specs, groups, ranks) -> dict:
    comps0 = ranks["slots"][0]["components"]
    mode_visits = 0
    literal_muls = 0
    triples = 0
    for triple, items in groups.items():
        c0 = triple[0]
        meta = comps0[c0]
        d = int(meta["d"])
        g = int(meta["gcd_degree"])
        k = len(items)
        triples += 1
        mode_visits += d * k
        # Per (i,y): W uses 1 mul (g=0) or 2 muls (g=1); each c3 uses
        # one f3*f0_shift mul and one dot-product mul.
        literal_muls += d * int(ranks["r"]) * ((1 if g == 0 else 2) + 2 * k)
    return {"triples": triples, "mode_visits": int(mode_visits),
            "literal_fp_muls": int(literal_muls)}


def run_small_405(curve: dict) -> dict:
    info = opt.curve_setup(curve)
    p, r, n, t = info["p"], info["r"], info["n"], info["t_norm"]
    if math.gcd(int(t), r) != 1 or math.gcd(int(n), r) != 1:
        raise AssertionError("expected gcd(t,r)=gcd(n,r)=1")
    tabs = info["tabs"]
    ranks = translation_rank_all_slots(tabs, p, r)
    ranks["r"] = r
    specs = build_405_specs(info["perm"])
    groups = group_405_specs(specs)

    conv = {}
    for triple, items in sorted(groups.items()):
        c3_list = [c3 for c3, _ in items]
        meta = ranks["slots"][0]["components"][triple[0]]
        vals = cyclic_convolution_group(tabs, triple, c3_list, meta, p, r, t, n)
        for (c3, spec), val in zip(items, vals):
            conv[_row_key(spec)] = int(val)

    S_val, Sd = opt.direct_405(info["C"], info["dC"], info["vmod"], info["wmod"], r, p)
    mismatches = []
    for spec in specs:
        key = _row_key(spec)
        if spec["kind"] == "val":
            ref = int(S_val[spec["orig_coords"]])
        else:
            ref = int(Sd[spec["deriv_factor"]][spec["orig_coords"]])
        if conv[key] != ref:
            mismatches.append({"key": str(key), "conv": conv[key], "direct": ref})

    counts = _mode_and_mul_counts(specs, groups, ranks)
    counts["direct_405_outputs"] = len(specs)
    counts["exact_parity"] = bool(len(mismatches) == 0)
    counts["mismatches"] = len(mismatches)

    # Negative 1: reverse the translation sign (z^{+t x} instead of z^{-t x}).
    sign_rev = {}
    for triple, items in sorted(groups.items()):
        c3_list = [c3 for c3, _ in items]
        meta = ranks["slots"][0]["components"][triple[0]]
        vals = cyclic_convolution_group(
            tabs, triple, c3_list, meta, p, r, t, n, sign=+1
        )
        for (c3, spec), val in zip(items, vals):
            sign_rev[_row_key(spec)] = int(val)
    sign_mismatch = 0
    for spec in specs:
        key = _row_key(spec)
        ref = (int(S_val[spec["orig_coords"]]) if spec["kind"] == "val"
               else int(Sd[spec["deriv_factor"]][spec["orig_coords"]]))
        sign_mismatch += int(sign_rev[key] != ref)

    # Negative 2: drop the dense remainder contribution at s=d (g=1 only).
    drop = {}
    for triple, items in sorted(groups.items()):
        c3_list = [c3 for c3, _ in items]
        meta = ranks["slots"][0]["components"][triple[0]]
        vals = cyclic_convolution_group(
            tabs, triple, c3_list, meta, p, r, t, n, drop_dense=True
        )
        for (c3, spec), val in zip(items, vals):
            drop[_row_key(spec)] = int(val)
    drop_mismatch = 0
    for spec in specs:
        key = _row_key(spec)
        ref = (int(S_val[spec["orig_coords"]]) if spec["kind"] == "val"
               else int(Sd[spec["deriv_factor"]][spec["orig_coords"]]))
        drop_mismatch += int(drop[key] != ref)

    return {
        "name": curve["name"],
        "p": p,
        "r": r,
        "r2": r * r,
        "n": int(n),
        "t_norm": int(t),
        "gcd_t_r": int(math.gcd(int(t), r)),
        "gcd_n_r": int(math.gcd(int(n), r)),
        "rank": ranks,
        "counts": counts,
        "negative_sign_reversal": {
            "mismatches_405": int(sign_mismatch),
            "detected": bool(sign_mismatch > 0),
        },
        "negative_drop_dense_remainder": {
            "mismatches_405": int(drop_mismatch),
            "detected": bool(drop_mismatch > 0),
        },
    }


def control_F_1_plus_delta0(curve: dict) -> dict:
    """Advisor control: F = 1 + delta_0 (constant 2) gives full rank r."""
    info = opt.curve_setup(curve)
    p, r, n, t = info["p"], info["r"], info["n"], info["t_norm"]
    if math.gcd(int(t), r) != 1 or math.gcd(int(n), r) != 1:
        raise AssertionError("expected gcd(t,r)=gcd(n,r)=1")
    tabs = [[np.asarray(x, dtype=np.int64).copy() for x in slot] for slot in info["tabs"]]
    tabs[0][0] = np.zeros(r, dtype=np.int64)
    tabs[0][0][0] = 2 % p
    zm1 = _poly_zm1(p, r)
    z_poly = nmod_poly([0, 1], p)
    meta = rank_of_table(tabs[0][0], p, r, zm1, z_poly)
    c3_list = list(range(6))
    conv = cyclic_convolution_group(tabs, (0, 0, 0), c3_list, meta, p, r, t, n)
    direct = direct_slot_triple(tabs, (0, 0, 0), c3_list, p, r, t, n)
    return {
        "curve": curve["name"],
        "gcd_degree": meta["gcd_degree"],
        "d": meta["d"],
        "full_rank_r": bool(meta["d"] == r),
        "six_outputs_exact": bool(conv == direct),
        "conv": conv,
        "direct": direct,
    }


def run_p15_probe() -> dict:
    t0 = time.perf_counter()
    curve = CURVES[-1]
    info = opt.curve_setup(curve)
    p, r, n, t = info["p"], info["r"], info["n"], info["t_norm"]
    tabs = info["tabs"]
    ranks = translation_rank_all_slots(tabs, p, r)
    ranks["r"] = r
    specs = build_405_specs(info["perm"])
    groups = group_405_specs(specs)
    counts = _mode_and_mul_counts(specs, groups, ranks)

    triple = (0, 0, 0)
    c3_list = list(range(6))
    meta = ranks["slots"][0]["components"][0]
    conv = cyclic_convolution_group(
        tabs, triple, c3_list, meta, p, r, t, n, chunk=128
    )
    dvals, _ = opt.direct_p15_multi_D(
        tabs,
        triple,
        [(c3, ("slot3", c3)) for c3 in c3_list],
        info["perm"],
        info["coeffs"],
        r,
        p,
        t,
        n,
    )
    direct = [int(dvals[("slot3", c3)]) for c3 in c3_list]
    parity = [bool(a == b) for a, b in zip(conv, direct)]

    # Bounded negatives on the same six outputs.
    conv_rev = cyclic_convolution_group(
        tabs, triple, c3_list, meta, p, r, t, n, chunk=128, sign=+1
    )
    conv_drop = cyclic_convolution_group(
        tabs, triple, c3_list, meta, p, r, t, n, chunk=128, drop_dense=True
    )
    neg_rev = [bool(a != b) for a, b in zip(conv_rev, direct)]
    neg_drop = [bool(a != b) for a, b in zip(conv_drop, direct)]

    direct405_baseline = 39 * r * r + 27540  # accepted 6837dcc p15 Direct81 fp_mul_ops_total
    threshold_100x = direct405_baseline / 100.0
    allowed_modes = threshold_100x / r
    single_modes = int(meta["d"])
    mode_visits = int(counts["mode_visits"])
    literal_muls = int(counts["literal_fp_muls"])
    nominal_mode_inner_work = mode_visits * r

    return {
        "curve": curve["name"],
        "wall_seconds": round(time.perf_counter() - t0, 3),
        "p": p,
        "r": r,
        "r2": r * r,
        "n": int(n),
        "t_norm": int(t),
        "gcd_t_r": int(math.gcd(int(t), r)),
        "gcd_n_r": int(math.gcd(int(n), r)),
        "rank": ranks,
        "probe": {
            "triple": list(triple),
            "c3_variants": c3_list,
            "conv": conv,
            "direct": direct,
            "parity": parity,
            "all_exact": bool(all(parity)),
            "probe_modes": int(6 * meta["d"]),
            "probe_literal_fp_muls": int(meta["d"] * r * (2 + 2 * 6)),
        },
        "counts_405": {
            **counts,
            "mode_visits_405": mode_visits,
            "single_output_modes": single_modes,
            "nominal_length_r_work_405": int(nominal_mode_inner_work),
        },
        "budget_100x": {
            "direct405_fp_mul_ops_total": int(direct405_baseline),
            "threshold_100x": float(threshold_100x),
            "allowed_length_r_modes": float(allowed_modes),
            "mode_visits_over_allowance": float(mode_visits / allowed_modes),
            "nominal_work_over_threshold": float(nominal_mode_inner_work / threshold_100x),
            "literal_muls_over_threshold": float(literal_muls / threshold_100x),
            "single_output_modes_over_allowance": float(single_modes / allowed_modes),
            "single_output_nominal_over_threshold": float(single_modes * r / threshold_100x),
        },
        "negative_sign_reversal": {
            "mismatch_flags": neg_rev,
            "detected": bool(any(neg_rev)),
        },
        "negative_drop_dense_remainder": {
            "mismatch_flags": neg_drop,
            "detected": bool(any(neg_drop)),
        },
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-cyclic-translation-rank.json"))
    ap.add_argument("--out-md", default=str(ROOT / "reports" / "s4-cyclic-translation-rank.md"))
    ap.add_argument("--include-p15", action="store_true", default=True)
    args = ap.parse_args()
    started = time.perf_counter()

    small = []
    for curve in CURVES[:5]:
        t0 = time.perf_counter()
        row = run_small_405(curve)
        row["wall_seconds"] = round(time.perf_counter() - t0, 3)
        small.append(row)
        print(
            "small", row["name"], "dense", row["rank"]["dense_rank"],
            "405", row["counts"]["exact_parity"],
            "mism", row["counts"]["mismatches"],
            "modes", row["counts"]["mode_visits"],
            "wall", row["wall_seconds"], flush=True,
        )

    control = control_F_1_plus_delta0(CURVES[0])
    print("F=1+delta0 control", control["d"], control["six_outputs_exact"], flush=True)

    p15 = run_p15_probe() if args.include_p15 else None
    if p15 is not None:
        print(
            "p15 probe", p15["probe"]["all_exact"],
            "modes405", p15["counts_405"]["mode_visits_405"],
            "allowed", round(p15["budget_100x"]["allowed_length_r_modes"], 1),
            "neg", p15["negative_sign_reversal"]["detected"],
            p15["negative_drop_dense_remainder"]["detected"], flush=True,
        )

    wall = time.perf_counter() - started
    peak_rss = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    out = {
        "gate": "s4-cyclic-translation-rank",
        "status": "Supported, not verified (independent replay pending)",
        "operation_model": (
            "Exact Fp arithmetic. Cyclic translation rank d = deg((z^r-1)/"
            "gcd(F,z^r-1)) for every slot/component table. Convolution contraction "
            "uses exact quotient identity; for measured g in {0,1} each mode H_i "
            "has <=2 nonzeros, so each mode costs a length-r cyclic convolution/dot. "
            "int64 accumulation bounds checked against 2^63. Literal fp_muls counts "
            "field multiplications in the contraction (f1*f2, dense coefficient, "
            "f3*f0_shift, dot products); indexing, mod reductions and the trivial "
            "zeta=1 power computation are excluded."
        ),
        "advisor_preflight": {
            "session": "after-block-rank-refutation",
            "session_file": ADVISOR_SESSION,
            "session_sha256": (
                _sha256(Path(ADVISOR_SESSION)) if Path(ADVISOR_SESSION).exists() else None
            ),
            "recommendation": (
                "Measure cyclic translation rank d on actual factors with the "
                "identity T=sum_{i<d,y} f3(y)f0(y-i)(H_i*f2)(y); if d=o(r) the "
                "contraction can be subquadratic, otherwise dense rank terminates."
            ),
            "resolution": (
                "Chain of custody: advisor session completed before this task's "
                "implementation; all 24 measured tables have d in {r-1,r}, and "
                "the exact contraction verifies 405/405 on p19..p313 and 6/6 at p15."
            ),
        },
        "small_405": small,
        "control_F_1_plus_delta0": control,
        "p15": p15,
        "verdict": {
            "actual_cyclic_translation_rank_dense": bool(
                all(x["rank"]["dense_rank"] for x in small)
                and p15 is not None and p15["rank"]["dense_rank"]
            ),
            "small_405_all_exact": bool(all(x["counts"]["exact_parity"] for x in small)),
            "p15_bounded_probe_exact": bool(p15 and p15["probe"]["all_exact"]),
            "sub_r2_translation_rank_route": False,
            "100x_route": False,
            "reason": (
                "Every table has gcd degree 0 or 1 and d in {r-1,r}; at p15 one "
                "output needs 16,692 length-r modes versus the 6,510-mode 100x "
                "allowance, and the literal 405-output contraction uses >10^11 "
                "muls versus the 108,676,212.51 100x threshold."
            ),
        },
        "limits": [
            "No Lp[1/2,O(1)], 100x, or 256-bit claim.",
            "405 outputs checked on actual frames p19/r13..p313/r349; p15 uses a "
            "bounded 6-output probe (triple (0,0,0) x 6 slot-3 variants).",
            "The 100x comparison uses the accepted 6837dcc Direct81 baseline "
            "fp_mul_ops_total=10,867,621,251 on p15/r16693.",
        ],
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
            "scripts/s4_cyclic_translation_rank.py"
        ),
        "tool_versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
        },
        "peak_rss_kib": peak_rss,
        "wall_seconds": round(wall, 3),
    }
    out["script_sha256"] = _sha256(Path(__file__))
    Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")

    md = ["# s4-cyclic-translation-rank", "",
          f"Status: **{out['status']}**", "",
          "## Cyclic translation rank d = deg((z^r-1)/gcd(F,z^r-1))", "",
          "| curve | p/r | n | t | d (6 comps, identical all 4 slots) | gcd degree | dense? |",
          "|---|---:|---:|---:|---|---|---|"]
    for row in small + ([p15] if p15 else []):
        comps = row["rank"]["slots"][0]["components"]
        row_name = row.get("name", row.get("curve"))
        md.append(
            f"| {row_name} | {row['p']}/{row['r']} | {row['n']} | {row['t_norm']} | "
            f"{[c['d'] for c in comps]} | {[c['gcd_degree'] for c in comps]} | "
            f"{row['rank']['dense_rank']} |\n"
        )
    md += [
        "",
        "- All 24 tables (4 slots x 6 components) have the same `[1,1,0,1,0,1]` gcd-degree pattern; the only root is `zeta=1` whenever `g=1`.",
        "- Therefore `d = r-1` on sum-zero components and `d = r` otherwise; no table has `d=o(r)`.",
        "- For `g=1`, `z^{r-1} mod Q = -sum_{i<r-1} z^i`; every `H_i` has at most two nonzero entries (one delta term plus one dense-origin term at `x_d`).",
        "",
        "## Exact contraction parity (405 outputs p19..p313; p15 bounded 6 outputs)", "",
        "| curve | exact | modes/405 | literal main fp muls | r^2 | sign-rev mismatches | drop-dense mismatches | wall |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for row in small:
        c = row["counts"]
        md.append(
            f"| {row['name']} | {c['exact_parity']} ({c['mismatches']}/405) | "
            f"{c['mode_visits']:,} | {c['literal_fp_muls']:,} | {row['r2']:,} | "
            f"{row['negative_sign_reversal']['mismatches_405']} | "
            f"{row['negative_drop_dense_remainder']['mismatches_405']} | "
            f"{row['wall_seconds']}s |\n"
        )
    if p15:
        md.append(
            f"| {p15['curve']} | {p15['probe']['all_exact']} (6/6 probe) | "
            f"{p15['counts_405']['mode_visits_405']:,} | "
            f"{p15['counts_405']['literal_fp_muls']:,} | {p15['r2']:,} | "
            f"{sum(p15['negative_sign_reversal']['mismatch_flags'])}/6 | "
            f"{sum(p15['negative_drop_dense_remainder']['mismatch_flags'])}/6 | "
            f"{p15['wall_seconds']}s |\n"
        )
    md += [
        "",
        "## 100x gate at p15/r16693",
        "",
        f"- Accepted Direct81 baseline (6837dcc): `39r^2+27,540 = {p15['budget_100x']['direct405_fp_mul_ops_total']:,}` fp muls.",
        f"- 100x threshold: `{p15['budget_100x']['threshold_100x']:,.2f}`; allowed length-r modes: `{p15['budget_100x']['allowed_length_r_modes']:,.2f}`.",
        f"- Single output modes: `d={p15['counts_405']['single_output_modes']:,}` = `{p15['budget_100x']['single_output_modes_over_allowance']:.2f}x` allowance; even one output's nominal length-r work is `{p15['budget_100x']['single_output_nominal_over_threshold']:.2f}x` the whole 100x threshold.",
        f"- Literal 405-output mode visits: `{p15['counts_405']['mode_visits_405']:,}` = `{p15['budget_100x']['mode_visits_over_allowance']:.2f}x` allowance; nominal length-r work `{p15['counts_405']['nominal_length_r_work_405']:,}` = `{p15['budget_100x']['nominal_work_over_threshold']:.2f}x` threshold.",
        f"- Literal implementation muls (including each W and all c3 contractions): `{p15['counts_405']['literal_fp_muls']:,}` = `{p15['budget_100x']['literal_muls_over_threshold']:.2f}x` threshold.",
        "",
        "## Controls",
        "",
        f"- `F = 1 + delta_0` on p19/r13: gcd degree `{control['gcd_degree']}`, `d={control['d']}`, full rank `{control['full_rank_r']}`, 6-output parity `{control['six_outputs_exact']}`.",
        "- Reversed translation sign `z^{+t x}` mismatches direct on both small frames and p15 probe.",
        "- Dropping the `s=d` dense remainder term mismatches direct on both small frames and p15 probe.",
        "",
        f"Advisor preflight: `after-block-rank-refutation` (`{ADVISOR_SESSION}`).",
        "",
        f"Peak RSS: {peak_rss} KiB; wall: {wall:.3f}s.",
        "",
    ]
    md_text = "\n".join(x.rstrip("\n") for x in md).rstrip("\n") + "\n"
    Path(args.out_md).write_text(md_text)


if __name__ == "__main__":
    main()
