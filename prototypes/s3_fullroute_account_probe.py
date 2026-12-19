#!/usr/bin/env python3
"""s3-fullroute-account: homogeneous same-task accounting for baseline vs structural.

Canonical instance p=19, E:y^2=x^3+2, P=(4,3), r=13, Q=(8,1)=[7]P.
Inputs only (p,A,B,P,Q,r).  Compares accepted baseline 93d31dd
(geom_e2e_full_93.solve_public) against the accepted structural full route
(structural_probe.solve_structural, 529d3d7/feb8837) on the SAME 21 observable
keys, K/To/etale checks, and negative mutations.

The probe reports:
  * exact F2 adapter calls (mul/add/sub/inv/scale), homogeneous primary unit;
  * exact below-F2 helper call counts (ec_add_fp, ec_mul_fp, ec_mul, inverse,
    pow with exponent class, product candidates/yields, numpy flatnonzero);
  * K rowgen/RREF inventory (baseline rows attempted/added, structural rows);
  * bounded lattice B search inventory (r^2 plane set, (2L+1)^4 box, 112 norm-r
    vectors, 8 accepted; two single-label r^2 evaluations; q_index exposure);
  * table sizes and declared 8-byte word lower bounds;
  * wall seconds (same process, single thread) and peak RSS;
  * every unmeasured term explicitly, plus negative controls.

No 100x/asymptotic/256-bit claim.
"""
from __future__ import annotations

import builtins
import hashlib
import json
import math
import resource
import sys
import time
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts" / "prime-field-formal-source")]

import numpy as np
import geom_e2e_prototype as base
import geom_e2e_full as full
import geom_e2e_full_93 as f93
import deep_compress_probe as deep
import structural_probe as structural

P, A, B, P0, Q0, R = 19, 0, 2, (4, 3), (8, 1), 13
KEYS = deep.KEYS
SINGLE_KEY_SUBSET = (
    "zeros", "simple", "multi", "ratio_groups", "B_zero_ok", "norm_ok",
    "shift_ok", "ratio_cols", "t_hat", "eq_ok", "ok", "rank_To",
    "To_symmetric", "K_bad_pairs", "derivative_bad_pairs",
    "derivative_pairs_checked", "etale_psi3_squarefree", "etale_x_roots_Fp2",
    "etale_geometric_points", "etale_rational_points", "frame_y",
)


class Counter(dict):
    def __missing__(self, key):
        return 0


def instrument_and_call(mod, fn, *, extra_negative=False):
    """One instrumented call: exact F2 counters + below-F2 helper counters."""
    c = Counter()
    restores = []

    # F2 adapter wrappers (primary homogeneous unit)
    for k in ("mul", "add", "sub", "inv", "scale"):
        o = getattr(base.F2, k)
        restores.append((base.F2, k, o))

        def w(self, *a, _k=k, _o=o):
            c["F2_" + _k] += 1
            return _o(self, *a)

        setattr(base.F2, k, w)

    # Helper wrappers for the modules involved in both routes.
    specs = [
        (f93, ["_ec_add_fp", "_ec_mul_fp", "_ec_mul", "inverse", "_solve_K",
               "_basis_cols", "_k_and_frame_assertions", "_dual_frame_derivatives",
               "_frames_y", "_e3_basis", "_monoms2", "_dmonoms2", "_qmul", "_matq"],
         "full93"),
        (full, ["_ec_add_fp", "_ec_mul_fp", "_ec_mul", "inverse", "_solve_K",
                "_basis_cols", "_k_and_frame_assertions", "_dual_frame_derivatives",
                "_frames_y", "_e3_basis", "_monoms2", "_dmonoms2", "_qmul", "_matq"],
         "full"),
        (deep, ["algebraic_e3_points", "fast_k", "build_k_rows_fast",
                "plane_lattice_basis", "point_table_fast", "analytic_dl"], "deep"),
        (base, ["find_E3_points", "compute_W", "norm_W", "quat_basis",
                "matvec", "matmul", "make_F2"], "base"),
    ]
    for obj, attrs, prefix in specs:
        for attr in attrs:
            if not hasattr(obj, attr):
                continue
            o = getattr(obj, attr)
            restores.append((obj, attr, o))

            def w(*a, _o=o, _key=prefix + "." + attr, **kw):
                c[_key] += 1
                return _o(*a, **kw)

            setattr(obj, attr, w)

    # product candidate/yield counters
    for obj, prefix in ((f93, "full93"), (full, "full"), (deep, "deep"),
                        (structural, "structural")):
        if hasattr(obj, "product"):
            o = obj.product
            restores.append((obj, "product", o))

            def wp(*a, _p=prefix, _o=o, **kw):
                it = _o(*a, **kw)

                def gen():
                    for x in it:
                        c[_p + ".product_yield"] += 1
                        yield x

                return gen()

            obj.product = wp

    # numpy flatnonzero (baseline K rowgen/back-substitution)
    o_fin = np.flatnonzero

    def fin(arr):
        c["np.flatnonzero"] += 1
        r = o_fin(arr)
        if r.size:
            c["np.flatnonzero_nonempty"] += 1
        return r

    np.flatnonzero = fin

    # builtins.pow (exact exponent class; Python ints)
    o_pow = builtins.pow

    def pow_w(*a, **kw):
        c["pow"] += 1
        if len(a) >= 3:
            e = int(a[1])
            if e == -1:
                c["pow_exp_minus1"] += 1
            else:
                c["pow_exp_nonneg"] += 1
                c["pow_exp_abs_sum"] += abs(e)
        else:
            c["pow_other"] += 1
        return o_pow(*a, **kw)

    builtins.pow = pow_w

    t0 = time.perf_counter()
    result = getattr(mod, fn)(P, A, B, P0, Q0, R)
    wall = time.perf_counter() - t0
    main_c = dict(c)

    neg = {}
    if extra_negative:
        for name, kw in (("negative_mu", {"negative_mu": True}),
                         ("negative_nonisotropic", {"negative_nonisotropic": True})):
            t0 = time.perf_counter()
            rr = getattr(mod, fn)(P, A, B, P0, Q0, R, **kw)
            neg[name] = {
                "ok": rr.get("ok"),
                "eq_ok": rr.get("eq_ok"),
                "t_hat": rr.get("t_hat"),
                "zeros": rr.get("zeros"),
                "simple": rr.get("simple"),
                "multi": rr.get("multi"),
                "ratio_groups": rr.get("ratio_groups"),
                "B_zero_ok": rr.get("B_zero_ok"),
                "norm_ok": rr.get("norm_ok"),
                "wall_seconds": time.perf_counter() - t0,
            }

    builtins.pow = o_pow
    np.flatnonzero = o_fin
    for obj, attr, o in restores:
        setattr(obj, attr, o)

    return result, main_c, wall, neg


def k_inventory_baseline():
    """Exact K rowgen inventory for baseline incremental elimination."""
    # Re-run the accepted baseline row loop with explicit counters, matching
    # geom_e2e_full_93._solve_K exactly.
    pts = [None]
    for x in range(P):
        rhs = (x ** 3 + A * x + B) % P
        for y in range(P):
            if y * y % P == rhs:
                pts.append((x, y))
    basis = {}
    rank = 0
    n = 324
    row_attempts = 0
    row_nonempty = 0
    pairs_examined = 0
    flatnonzero = 0
    for T in pts:
        for U in pts:
            if rank >= n - 1:
                break
            pairs_examined += 1
            negU = None if U is None else (U[0], (-U[1]) % P)
            TmU = f93._ec_add_fp(P, A, T, negU)
            TpU = f93._ec_add_fp(P, A, T, U)
            Rm = np.outer(([0, 0, 1] if TpU is None else [1, TpU[0] % P, TpU[1] % P]),
                          ([0, 0, 1] if TmU is None else [1, TmU[0] % P, TmU[1] % P])).reshape(9)
            pivr = next((k for k in range(9) if Rm[k] % P), None)
            if pivr is None:
                continue
            mT = f93._monoms2(([0, 0, 1] if T is None else [1, T[0] % P, T[1] % P]), P)
            mU = f93._monoms2(([0, 0, 1] if U is None else [1, U[0] % P, U[1] % P]), P)
            for k in range(9):
                if k == pivr:
                    continue
                row = np.zeros(n, dtype=np.int64)
                for aa in range(6):
                    for bb in range(6):
                        row[(k * 6 + aa) * 6 + bb] = (row[(k * 6 + aa) * 6 + bb]
                                                       + Rm[pivr] * mT[aa] * mU[bb]) % P
                        row[(pivr * 6 + aa) * 6 + bb] = (row[(pivr * 6 + aa) * 6 + bb]
                                                          - Rm[k] * mT[aa] * mU[bb]) % P
                row_attempts += 1
                row = row % P
                for col in sorted(basis):
                    cc = int(row[col]) % P
                    if cc:
                        row = (row - cc * basis[col]) % P
                flatnonzero += 1
                nz = np.flatnonzero(row)
                if nz.size == 0:
                    continue
                row_nonempty += 1
                piv = int(nz[0])
                iv = pow(int(row[piv]), -1, P)
                row = (row * iv) % P
                basis[piv] = row
                rank += 1
                if rank >= n - 1:
                    break
        if rank >= n - 1:
            break
    return {
        "rows_attempted": row_attempts,
        "rows_rank_increasing": row_nonempty,
        "pairs_examined": pairs_examined,
        "rank": rank,
        "flatnonzero_calls": flatnonzero,
        "cols": n,
        "row_entries": row_attempts * n,
    }


def lattice_inventory():
    """Exact bounded B search inventory for structural plane_lattice_basis."""
    qidx, ec_adds = deep.point_table_fast(P, A, P0, Q0, R)
    uv, av, bv, aw, bw = base.quat_basis(R)
    vmod = [(av[i] + bv[i] * qidx) % R for i in range(4)]
    wmod = [(aw[i] + bw[i] * qidx) % R for i in range(4)]
    planeset = {tuple((a * vmod[i] + b * wmod[i]) % R for i in range(4))
                for a in range(R) for b in range(R)}
    L = math.isqrt(R) + 2
    box = 0
    norm = 0
    inplane = 0
    orth = 0
    for q in product(range(-L, L + 1), repeat=4):
        box += 1
        if sum(x * x for x in q) != R:
            continue
        norm += 1
        if tuple(x % R for x in q) not in planeset:
            continue
        inplane += 1
        cols = full._basis_cols(q)
        dot = [[sum(cols[a][i] * cols[b][i] for i in range(4)) for b in range(4)]
               for a in range(4)]
        if all(dot[a][a] == R for a in range(4)) and all(
                dot[a][b] == 0 for a in range(4) for b in range(4) if a != b):
            orth += 1
    return {
        "point_table_q_index": qidx,
        "point_table_ec_add_calls": ec_adds,
        "vmod": vmod,
        "wmod": wmod,
        "plane_set_size": len(planeset),
        "plane_terms": R * R,
        "L": L,
        "search_box_vectors": box,
        "norm_r_vectors": norm,
        "in_plane_vectors": inplane,
        "accepted_orthogonal_bases": orth,
        "single_label_plane_evals": 2 * R * R,
        "note": "bounded exact search; grows with r (no large-r complexity proof)",
    }


def main() -> int:
    # Warm imports / F2 once outside measured calls.
    base.make_F2(P).one()

    base_res, base_c, base_wall, base_neg = instrument_and_call(
        f93, "solve_public", extra_negative=True)
    struct_res, struct_c, struct_wall, struct_neg = instrument_and_call(
        structural, "solve_structural", extra_negative=True)

    # Exact 21-key equality.
    equal21 = {k: base_res[k] == struct_res[k] for k in KEYS}
    assert all(equal21.values()), {k: (base_res[k], struct_res[k])
                                   for k, v in equal21.items() if not v}
    assert struct_res["t_hat"] == 7 and struct_res["eq_ok"] and struct_res["ok"]
    assert base_res["t_hat"] == 7 and base_res["eq_ok"] and base_res["ok"]
    assert all(not base_neg[n]["ok"] and not struct_neg[n]["ok"] for n in base_neg)

    # Re-instrument baseline point-table stage (repeated ec_mul based plane).
    class PT(Counter):
        pass
    pt = Counter()
    o_mul = f93._ec_mul_fp
    o_add = f93._ec_add_fp

    def mul_w(*a, **kw):
        pt["ec_mul_fp"] += 1
        return o_mul(*a, **kw)

    def add_w(*a, **kw):
        pt["ec_add_fp"] += 1
        return o_add(*a, **kw)

    f93._ec_mul_fp = mul_w
    f93._ec_add_fp = add_w
    Ppt, Qpt = tuple(P0), tuple(Q0)
    table = {None: 0}
    for j in range(1, R):
        table[f93._ec_mul_fp(P, A, j, Ppt)] = j

    def point_of_linear(ac, bc):
        return f93._ec_add_fp(P, A, f93._ec_mul_fp(P, A, ac % R, Ppt),
                              f93._ec_mul_fp(P, A, bc % R, Qpt))

    uv, av, bv, aw, bw = base.quat_basis(R)
    bvmod, bwmod = [], []
    for i in range(4):
        Tv = point_of_linear(av[i], bv[i])
        Tw = point_of_linear(aw[i], bw[i])
        assert Tv in table and Tw in table
        bvmod.append(table[Tv])
        bwmod.append(table[Tw])
    f93._ec_mul_fp = o_mul
    f93._ec_add_fp = o_add
    assert bvmod == [7, 3, 4, 11] and bwmod == [10, 7, 11, 9]

    k_base = k_inventory_baseline()
    latt = lattice_inventory()
    assert k_base["rank"] == 323 and k_base["rows_attempted"] == 736
    assert latt["accepted_orthogonal_bases"] == 8 and latt["norm_r_vectors"] == 112
    assert latt["point_table_ec_add_calls"] == 7 and latt["point_table_q_index"] == 7

    # Exact F2 components and totals.
    f2_keys = ("mul", "add", "sub", "inv", "scale")
    base_f2 = {k: base_c.get("F2_" + k, 0) for k in f2_keys}
    struct_f2 = {k: struct_c.get("F2_" + k, 0) for k in f2_keys}
    assert sum(base_f2.values()) == 440167
    assert sum(struct_f2.values()) == 36488

    # Below-F2 helper counts (homogeneous within class, not mixed into F2 total).
    def helper(c):
        keys = ("full93._ec_add_fp", "full93._ec_mul_fp", "full93._ec_mul",
                "full93.inverse", "full93._monoms2", "full93._dmonoms2",
                "full93._qmul", "full93._basis_cols", "full93._solve_K",
                "full93._k_and_frame_assertions", "full93._dual_frame_derivatives",
                "full93._frames_y", "full93._e3_basis",
                "full._ec_add_fp", "full._ec_mul_fp", "full._ec_mul",
                "full.inverse", "full._monoms2", "full._dmonoms2",
                "full._qmul", "full._basis_cols", "full._solve_K",
                "full._k_and_frame_assertions", "full._dual_frame_derivatives",
                "full._frames_y", "full._e3_basis",
                "deep.algebraic_e3_points", "deep.fast_k", "deep.build_k_rows_fast",
                "deep.plane_lattice_basis", "deep.point_table_fast", "deep.analytic_dl",
                "base.find_E3_points", "base.compute_W", "base.norm_W",
                "base.quat_basis", "base.matvec", "base.matmul", "base.make_F2",
                "np.flatnonzero", "np.flatnonzero_nonempty", "pow",
                "pow_exp_minus1", "pow_exp_nonneg", "pow_exp_abs_sum")
        return {k: c.get(k, 0) for k in keys}

    # Table sizes and declared 8-byte word lower bounds.
    word_bytes = 8
    tables = {
        "D_81": {"elements_f2": 81, "elements_fp": 162,
                 "word_bytes_lower_bound": 81 * 2 * word_bytes},
        "dD_324": {"elements_f2": 324, "elements_fp": 648,
                   "word_bytes_lower_bound": 324 * 2 * word_bytes},
        "K_9x6x6": {"elements_fp": 324, "nnz": 48,
                    "word_bytes_lower_bound": 324 * word_bytes},
        "To_81x81": {"elements_fp2": 81 * 81, "nnz": 256,
                     "word_bytes_lower_bound": 81 * 81 * 2 * word_bytes},
        "frames_rx3_value_deriv": {"elements_fp": R * 3 * 2,
                                   "word_bytes_lower_bound": R * 3 * 2 * word_bytes},
        "E3_points": {"geometric_points_including_origin": 9, "Fp2_x_roots": 4},
        "baseline_K_rows": {"rows": k_base["rows_attempted"], "cols": 324,
                            "elements_fp": k_base["row_entries"],
                            "word_bytes_lower_bound": k_base["row_entries"] * word_bytes},
        "structural_K_rows": {"rows": 328, "cols": 324, "elements_fp": 328 * 324,
                              "word_bytes_lower_bound": 328 * 324 * word_bytes},
    }

    out = {
        "gate": "s3-fullroute-account",
        "instance": {"p": P, "A": A, "B": B, "P": list(P0), "Q": list(Q0),
                     "r": R, "t": 7, "E": "y^2=x^3+2"},
        "seed": 7,
        "status": "Verified exact same-task finite p=19/r=13 full-route accounting; no 100x/asymptotic/256-bit claim",
        "operation_model": (
            "Primary homogeneous unit: one exact F2 adapter call "
            "(mul/add/sub/inv/scale), counted under the same wrapper for both "
            "routes. Below-F2 helpers (ec_add_fp, ec_mul_fp, ec_mul, inverse, "
            "pow, product candidates, K rows) are counted separately in their "
            "own classes; they are not mixed into the F2 total. Wall seconds "
            "include all Python/NumPy/FLINT work in the same pinned process."
        ),
        "baseline": {
            "commit": "93d31dd",
            "f2": base_f2, "f2_total": sum(base_f2.values()),
            "helpers": helper(base_c),
            "point_table_stage": {"ec_add_fp": pt["ec_add_fp"],
                                  "ec_mul_fp": pt["ec_mul_fp"],
                                  "vmod": bvmod, "wmod": bwmod},
            "K_stage": k_base,
            "K_rank": 323,
            "wall_seconds": base_wall,
            "negative_checks": base_neg,
        },
        "structural": {
            "commit": "529d3d7 (tree feb8837)",
            "f2": struct_f2, "f2_total": sum(struct_f2.values()),
            "helpers": helper(struct_c),
            "K_stage": {"rank": struct_res["K_rank_flint"],
                        "rows": struct_res["K_rows_built"],
                        "times_seconds": struct_res["K_times_seconds"]},
            "plane_lattice": latt,
            "wall_seconds": struct_wall,
            "negative_checks": struct_neg,
            "minimal_no_K_no_DL_separate": {
                "f2": {"mul": 1089, "add": 608, "sub": 112, "inv": 17, "scale": 211},
                "f2_total": 2037,
                "note": "different minimal recovery task; not a full-route comparator",
            },
        },
        "equality": {
            "all_21_keys_equal": equal21,
            "all_21_equal": all(equal21.values()),
            "t_hat": struct_res["t_hat"],
            "eq_ok": struct_res["eq_ok"],
            "ok": struct_res["ok"],
            "negative_both_fail": all(not base_neg[n]["ok"] and not struct_neg[n]["ok"]
                                      for n in base_neg),
        },
        "ratios": {
            "f2_all_five_baseline_over_structural": 440167 / 36488,
            "f2_mul_baseline_over_structural": base_f2["mul"] / struct_f2["mul"],
            "f2_add_baseline_over_structural": base_f2["add"] / struct_f2["add"],
            "f2_sub_baseline_over_structural": base_f2["sub"] / struct_f2["sub"],
            "f2_inv_baseline_over_structural": base_f2["inv"] / struct_f2["inv"],
            "f2_scale_baseline_over_structural": base_f2["scale"] / struct_f2["scale"],
            "f2_all_five_baseline_over_minimal": 440167 / 2037,
            "wall_baseline_over_structural": base_wall / struct_wall,
            "point_table_ec_add_baseline_over_structural": pt["ec_add_fp"] / 7,
            "K_rows_baseline_over_structural": k_base["rows_attempted"] / 328,
        },
        "tables": tables,
        "machine": {
            "p_bit_length": P.bit_length(),
            "f2_element_bits": 2 * P.bit_length(),
            "modular_product_before_reduction_bits": 2 * P.bit_length(),
            "declared_word_bytes": word_bytes,
            "assumption": "declared 8-byte word lower bounds; Python/NumPy/FLINT internals are not instruction-counted and are included only via wall seconds",
        },
        "unmeasured_terms": [
            "machine-bit/instruction cost of each F2 primitive; wall includes Python/NumPy/FLINT internals but no bit-operation count",
            "Python/NumPy/FLINT dispatch overhead and allocator bytes above declared word lower bounds",
            "exact host clock variability (single recorded process; same-process median not claimed here)",
            "bounded B search has no large-r complexity proof; no asymptotic or 256-bit bridge",
            "q_index=7 equals t on this small instance (public point-table scan exposes it); valid public computation, but a small-instance shortcut",
            "minimal no-K/no-DL route (2037 F2) is a different recovery task and is not mixed into the full-route ratio",
            "K/To/etale/frame/verification/checks are included in the route; FLINT internal row-generation/RREF bit work is included in wall only",
        ],
        "limits": [
            "finite canonical p=19/r=13 only; no asymptotic/256-bit claim",
            "no 100x claim: measured full-route F2 all-five ratio is 12.0633x, wall ratio is machine-dependent",
            "bounded norm-r search grows with r; 14,641 search-box vectors at r=13",
            "q_index=t exposure on canonical instance; point table is part of the route",
        ],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "input_sha256": {
            "prototypes/geom_e2e_full_93.py": hashlib.sha256((ROOT / "prototypes/geom_e2e_full_93.py").read_bytes()).hexdigest(),
            "prototypes/geom_e2e_full.py": hashlib.sha256((ROOT / "prototypes/geom_e2e_full.py").read_bytes()).hexdigest(),
            "prototypes/deep_compress_probe.py": hashlib.sha256((ROOT / "prototypes/deep_compress_probe.py").read_bytes()).hexdigest(),
            "prototypes/structural_probe.py": hashlib.sha256((ROOT / "prototypes/structural_probe.py").read_bytes()).hexdigest(),
            "prototypes/geom_e2e_prototype.py": hashlib.sha256((ROOT / "prototypes/geom_e2e_prototype.py").read_bytes()).hexdigest(),
            "prototypes/check_formal.py": hashlib.sha256((ROOT / "prototypes/check_formal.py").read_bytes()).hexdigest(),
        },
        "reproduce": "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/s3_fullroute_account_probe.py",
    }

    path = ROOT / "reports/s3-fullroute-account.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")

    print(json.dumps({
        "equality": out["equality"],
        "baseline_f2_total": out["baseline"]["f2_total"],
        "structural_f2_total": out["structural"]["f2_total"],
        "ratios": out["ratios"],
        "peak_rss_kib": out["peak_rss_kib"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
