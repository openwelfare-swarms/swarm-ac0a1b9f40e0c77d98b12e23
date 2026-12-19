"""Homogeneous whole-route total-work model on canonical p=19/r=13.

Combines the accepted optimizations (sign-orbit D_L, algebraic E3, accepted
fast K rowgen/RREF 5839356e, sequential point-table 8f985a9) into one exact
route, verifies all 21 observable keys and both negative mutations against the
93d31dd baseline, and reports one homogeneous wall-time denominator plus
primitive counts, table sizes and explicit machine-bit/byte assumptions.
"""
from __future__ import annotations
import hashlib, importlib.util, json, os, random, resource, sys, tempfile, time
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
CAND = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT
sys.path[:0] = [str(CAND / "prototypes"), str(CAND / "artifacts" / "prime-field-formal-source")]
import geom_e2e_prototype as base
import geom_e2e_full_93 as full
import integrated_stack as integ

P, A, B, P0, Q0, R = 19, 0, 2, (4, 3), (8, 1), 13
KEYS = (
    "zeros", "simple", "multi", "ratio_groups", "B_zero_ok", "norm_ok",
    "shift_ok", "ratio_cols", "t_hat", "eq_ok", "ok", "rank_To",
    "To_symmetric", "K_bad_pairs", "derivative_bad_pairs",
    "derivative_pairs_checked", "etale_psi3_squarefree", "etale_x_roots_Fp2",
    "etale_geometric_points", "etale_rational_points", "frame_y",
)


def generate_unified() -> tuple[Any, dict]:
    """Patch accepted integrated_stack source with fast K and point table."""
    src = (CAND / "prototypes" / "integrated_stack.py").read_text()
    s0 = src.index("def solve_K_flint")
    s1 = src.index("\ndef k_and_frame_assertions_flint", s0)
    fast_k = '''def solve_K_flint(p, A, B, maxrows=328):
    """Fast exact K solve: seeded shuffled point pairs + FLINT RREF."""
    import random
    from flint import nmod_mat, fmpz_mod_mat, fmpz_mod_ctx
    pts = [None]
    for x in range(p):
        rhs = (x**3 + A*x + B) % p
        for y in range(p):
            if y*y % p == rhs:
                pts.append((x, y))
    def frame(T):
        return [0, 0, 1] if T is None else [1, T[0] % p, T[1] % p]
    pairs = [(T, U) for T in pts for U in pts]
    random.Random(7).shuffle(pairs)
    rows = []
    for T, U in pairs:
        if len(rows) >= maxrows:
            break
        negU = None if U is None else (U[0], (-U[1]) % p)
        TmU = full._ec_add_fp(p, A, T, negU)
        TpU = full._ec_add_fp(p, A, T, U)
        ft1, ft2 = frame(TpU), frame(TmU)
        RR = [ft1[i] * ft2[j] % p for i in range(3) for j in range(3)]
        pivr = next((k for k in range(9) if RR[k] % p), None)
        if pivr is None:
            continue
        mT = full._monoms2(frame(T), p); mU = full._monoms2(frame(U), p)
        for k in range(9):
            if k == pivr:
                continue
            row = [0] * 324
            for aa in range(6):
                for bb in range(6):
                    idx = (k*6 + aa)*6 + bb
                    row[idx] = (row[idx] + RR[pivr]*mT[aa]*mU[bb]) % p
                    idx = (pivr*6 + aa)*6 + bb
                    row[idx] = (row[idx] - RR[k]*mT[aa]*mU[bb]) % p
            rows.append(row)
            if len(rows) >= maxrows:
                break
    if p < (1 << 64):
        M = nmod_mat(rows, p)
    else:
        M = fmpz_mod_mat(rows, fmpz_mod_ctx(p))
    Rr, rank = M.rref()
    ncols = Rr.ncols(); pivs = []; used = set()
    for ri in range(rank):
        found = next((j for j in range(max(0, ri - 1), ncols) if Rr[ri, j] != 0), None)
        if found is None:
            raise ValueError("missing RREF pivot")
        used.add(found); pivs.append((ri, found))
    free = next(c for c in range(ncols) if c not in used)
    vec = [0] * ncols; vec[free] = 1
    for ri, piv in pivs:
        vec[piv] = (-int(Rr[ri, free])) % p
    import numpy as np
    K = np.array(vec, dtype=object).reshape(9, 6, 6)
    mO = full._monoms2([0, 0, 1], p)
    val = [sum(mO[aa] * int(K[k, aa, bb]) * mO[bb]
               for aa in range(6) for bb in range(6)) % p for k in range(9)]
    kk = next((k for k in range(9) if val[k] % p), None)
    if kk is None:
        raise ValueError("K normalization vanished")
    scale = pow(val[kk], -1, p) * (1 if kk == 8 else 0)
    K = np.array([[[(int(K[k, a, b]) * scale) % p for b in range(6)]
                   for a in range(6)] for k in range(9)], dtype=object)
    return K, rank, len(rows)
'''
    src = src[:s0] + fast_k + src[s1:]
    old = '''    point_to_idx = {None: 0}; Ppt = tuple(P); Qpt = tuple(Q)
    for j in range(1, r): point_to_idx[full._ec_mul(p, A, j, Ppt)] = j
    def point_of_linear(ac, bc):
        return full._ec_add_fp(p, A, full._ec_mul(p, A, ac % r, Ppt), full._ec_mul(p, A, bc % r, Qpt))
    uv, av, bv, aw, bw = base.quat_basis(r); vmod, wmod = [], []
    for i in range(4):
        Tv = point_of_linear(av[i], bv[i]); Tw = point_of_linear(aw[i], bw[i])
        if Tv not in point_to_idx or Tw not in point_to_idx: raise ValueError("plane outside subgroup")
        vmod.append(point_to_idx[Tv]); wmod.append(point_to_idx[Tw])
    if negative_nonisotropic: vmod = [(vmod[0] + 1) % r] + vmod[1:]'''
    new = '''    Ppt = tuple(P); Qpt = tuple(Q)
    cur = None; qidx = None; point_ec_add = 0
    for j in range(1, r):
        cur = full._ec_add_fp(p, A, cur, Ppt); point_ec_add += 1
        if cur == Qpt:
            qidx = j; break
    if qidx is None:
        raise ValueError("Q not in P-subgroup")
    uv, av, bv, aw, bw = base.quat_basis(r)
    vmod = [(av[i] + bv[i] * qidx) % r for i in range(4)]
    wmod = [(aw[i] + bw[i] * qidx) % r for i in range(4)]
    if negative_nonisotropic: vmod = [(vmod[0] + 1) % r] + vmod[1:]'''
    if old not in src:
        raise RuntimeError("point-table patch anchor missing")
    src = src.replace(old, new)
    src = src.replace('''    return {
        "p": p, "A": A, "B": B, "r": r, "P": list(P), "Q": list(Q),''','''    return {
        "point_table_ec_add_calls": point_ec_add, "point_table_q_index": qidx,
        "p": p, "A": A, "B": B, "r": r, "P": list(P), "Q": list(Q),''')
    td = tempfile.TemporaryDirectory(prefix="s2-unified-")
    path = Path(td.name) / "unified_route.py"
    path.write_text(src)
    spec = importlib.util.spec_from_file_location("unified_route", path)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod, {"path": str(path), "sha256": hashlib.sha256(src.encode()).hexdigest()}


def instrument_point_table(p, A, P, Q, r):
    """Directly count ec_add/ec_mul calls in the accepted baseline point-table path."""
    import geom_e2e_prototype as b
    Ppt = tuple(P); Qpt = tuple(Q)
    orig_mul = full._ec_mul_fp
    orig_add = full._ec_add_fp
    counts = {"ec_mul_fp": 0, "ec_add_fp": 0}
    def mul_w(*a, **kw):
        counts["ec_mul_fp"] += 1
        return orig_mul(*a, **kw)
    def add_w(*a, **kw):
        counts["ec_add_fp"] += 1
        return orig_add(*a, **kw)
    full._ec_mul_fp = mul_w; full._ec_add_fp = add_w
    try:
        point_to_idx = {None: 0}
        for j in range(1, r):
            point_to_idx[full._ec_mul_fp(p, A, j, Ppt)] = j
        def point_of_linear(ac, bc):
            return full._ec_add_fp(p, A, full._ec_mul_fp(p, A, ac % r, Ppt),
                                   full._ec_mul_fp(p, A, bc % r, Qpt))
        uv, av, bv, aw, bw = b.quat_basis(r)
        vmod = []; wmod = []
        for i in range(4):
            Tv = point_of_linear(av[i], bv[i]); Tw = point_of_linear(aw[i], bw[i])
            if Tv not in point_to_idx or Tw not in point_to_idx:
                raise ValueError("point outside subgroup")
            vmod.append(point_to_idx[Tv]); wmod.append(point_to_idx[Tw])
    finally:
        full._ec_mul_fp = orig_mul; full._ec_add_fp = orig_add
    return counts, vmod, wmod


def counted(fn, *args, **kwargs):
    counts = {k: 0 for k in ("mul", "add", "sub", "inv", "scale")}
    originals = {k: getattr(base.F2, k) for k in counts}
    for k, original in originals.items():
        def wrap(self, *a, _k=k, _o=original):
            counts[_k] += 1
            return _o(self, *a)
        setattr(base.F2, k, wrap)
    t0 = time.perf_counter(); result = fn(*args, **kwargs); wall = time.perf_counter() - t0
    for k, o in originals.items(): setattr(base.F2, k, o)
    return result, counts, wall


def main():
    raw_integrated = (CAND / "prototypes" / "integrated_stack.py").read_text()
    unified, unified_info = generate_unified()
    # Same-process baseline and final; neutralize numpy/FLINT imports outside timing.
    base.make_F2(P).one()
    args = (P, A, B, P0, Q0, R)
    base_res, base_counts, base_wall = counted(full.solve_public, *args)
    final_res, final_counts, final_wall = counted(unified.solve_integrated, *args)
    assert all(base_res[k] == final_res[k] for k in KEYS)
    assert final_res["t_hat"] == 7 and final_res["eq_ok"] and final_res["ok"]
    # Negative mutations must match baseline and fail cleanly.
    neg = {}
    for name, kw in (("negative_nonisotropic", {"negative_nonisotropic": True}),
                     ("negative_mu", {"negative_mu": True})):
        b, bc, bw = counted(full.solve_public, *args, **kw)
        f, fc, fw = counted(unified.solve_integrated, *args, **kw)
        assert all(b[k] == f[k] for k in KEYS), name
        assert b["ok"] is False and f["ok"] is False
        neg[name] = {"all_21_equal": True, "baseline_ok": b["ok"], "final_ok": f["ok"],
                     "baseline_counts": bc, "final_counts": fc}
    # Stage timings for final route (wrappers accumulate inclusive stage wall).
    stage = {}
    def timed_wrap(obj, attr, name):
        orig = getattr(obj, attr)
        def w(*a, **kw):
            t = time.perf_counter(); r = orig(*a, **kw)
            stage[name] = stage.get(name, 0.0) + (time.perf_counter() - t)
            return r
        setattr(obj, attr, w)
    timed_wrap(unified, "solve_K_flint", "K_solve")
    timed_wrap(unified, "algebraic_e3_points", "E3_algebraic")
    timed_wrap(unified.full, "_frames_y", "frames")
    timed_wrap(unified, "k_and_frame_assertions_flint", "K_checks_inclusive")
    t0 = time.perf_counter(); final_timed = unified.solve_integrated(*args); fin_stage_wall = time.perf_counter() - t0
    assert final_timed["ok"] and final_timed["eq_ok"] and final_timed["t_hat"] == 7
    k_solve = stage.get("K_solve", 0.0)
    k_checks = stage.get("K_checks_inclusive", 0.0) - k_solve
    e3 = stage.get("E3_algebraic", 0.0)
    frames_t = stage.get("frames", 0.0)
    residual = fin_stage_wall - k_solve - k_checks - e3 - frames_t
    # Baseline stage timings.
    bstage = {}
    def timed_wrap_base(obj, attr, name):
        orig = getattr(obj, attr)
        def w(*a, **kw):
            t = time.perf_counter(); r = orig(*a, **kw)
            bstage[name] = bstage.get(name, 0.0) + (time.perf_counter() - t)
            return r
        setattr(obj, attr, w)
    timed_wrap_base(full, "_solve_K", "K_solve")
    timed_wrap_base(base, "find_E3_points", "E3_brute")
    timed_wrap_base(full, "_frames_y", "frames")
    t0 = time.perf_counter(); base_timed = full.solve_public(*args); base_stage_wall = time.perf_counter() - t0
    assert base_timed["ok"] and base_timed["eq_ok"]
    # Point-table stage counts: fast sequential vs baseline repeated ec_mul.
    fast_point_ec = final_timed.get("point_table_ec_add_calls")
    base_pt_counts, base_vmod, base_wmod = instrument_point_table(P, A, P0, Q0, R)
    # Direct, re-instrumented baseline point-table calls (not hard-coded).
    base_point_ec = base_pt_counts["ec_add_fp"]
    # Table and byte accounting under an explicit word model.
    word_bytes = 8
    tables = {
        "D_81": {"elements_f2": 81, "elements_fp": 162, "word_bytes_lower_bound": 81 * 2 * word_bytes},
        "dD_324": {"elements_f2": 324, "elements_fp": 648, "word_bytes_lower_bound": 324 * 2 * word_bytes},
        "K_9x6x6": {"elements_fp": 324, "nnz": 48, "word_bytes_lower_bound": 324 * word_bytes},
        "T_o_81x81": {"elements_fp2": 81*81, "nnz": 256, "word_bytes_lower_bound": 81*81*2*word_bytes},
        "frames_rx3_value_deriv": {"elements_fp": R*3*2, "word_bytes_lower_bound": R*3*2*word_bytes},
        "E3_points": {"geometric_points_including_origin": 9, "Fp2_x_roots": 4},
        "K_rows_before_rref": {"rows": final_timed.get("K_rows_built"), "cols": 324,
                               "elements_fp": (final_timed.get("K_rows_built") or 0)*324,
                               "word_bytes_lower_bound": (final_timed.get("K_rows_built") or 0)*324*word_bytes},
    }
    baseline_tables = {
        "K_rows_before_rref": {"rows": 1352, "cols": 324, "elements_fp": 1352*324,
                               "word_bytes_lower_bound": 1352*324*word_bytes},
        "frames_rx3_value_deriv": {"elements_fp": R*3*2, "word_bytes_lower_bound": R*3*2*word_bytes},
    }
    machine = {
        "p_bit_length": P.bit_length(), "fp_modulus_bits": P.bit_length(),
        "f2_element_bits": 2 * P.bit_length(),
        "modular_product_before_reduction_bits": 2 * P.bit_length(),
        "declared_word_bytes": word_bytes,
        "assumption": "bit widths describe exact p=19 representation; Python/FLINT internal bit-operation counts and dispatch are measured only through the homogeneous wall clock, not by instruction count; no bit-cost claim is made.",
    }
    out = {
        "gate": "s2-homogeneous-total",
        "status": "Verified exact canonical finite instance; wall is the homogeneous denominator; no 100x/256-bit claim",
        "instance": {"p": P, "A": A, "B": B, "P": list(P0), "Q": list(Q0), "r": R, "t": 7},
        "seed": 20261218,
        "homogeneous_unit": "one wall-second in the same pinned single-thread process, inclusive of Python/NumPy/FLINT internals; primitive counts and word/bit tables are reported alongside as exact/declared components",
        "baseline_93d31dd": {
            "result": {k: base_res[k] for k in KEYS},
            "f2_counts": base_counts, "f2_total": sum(base_counts.values()),
            "wall_seconds": base_wall,
            "stage_seconds": {"K_solve": bstage.get("K_solve", 0.0), "E3_brute": bstage.get("E3_brute", 0.0),
                              "frames": bstage.get("frames", 0.0),
                              "residual_inclusive": base_stage_wall - sum(bstage.values())},
            "tables": baseline_tables,
            "point_table_stage": {"ec_add_calls": base_point_ec,
                                  "ec_mul_fp_calls": base_pt_counts["ec_mul_fp"],
                                  "vmod": base_vmod, "wmod": base_wmod},
        },
        "final_unified": {
            "result": {k: final_res[k] for k in KEYS},
            "f2_counts": final_counts, "f2_total": sum(final_counts.values()),
            "wall_seconds": final_wall,
            "exact_21_keys_equal": {k: base_res[k] == final_res[k] for k in KEYS},
            "all_21_equal": all(base_res[k] == final_res[k] for k in KEYS),
            "t_hat_P_eq_Q": final_res["t_hat"] == 7 and final_res["eq_ok"],
            "stage_seconds": {"K_solve_5839356": k_solve, "K_checks": k_checks,
                              "E3_algebraic": e3, "frames": frames_t,
                              "residual_inclusive": residual},
            "stage_wall_seconds_total": fin_stage_wall,
            "tables": tables,
            "point_table_stage": {"ec_add_calls": fast_point_ec, "q_index": final_timed.get("point_table_q_index")},
            "K_rows_built": final_timed.get("K_rows_built"),
        },
        "ratios": {
            "f2_all_five_baseline_over_final": sum(base_counts.values()) / sum(final_counts.values()),
            "f2_mul_baseline_over_final": base_counts["mul"] / final_counts["mul"],
            "wall_baseline_over_final": base_wall / final_wall,
            "stage_wall_baseline_over_final": base_stage_wall / fin_stage_wall,
            "K_wall_baseline_over_final": bstage.get("K_solve", 0.0) / k_solve if k_solve else None,
            "point_table_ec_add_baseline_over_final": base_point_ec / fast_point_ec if fast_point_ec else None,
        },
        "negative_mutations": neg,
        "machine_bit_table": machine,
        "unmeasured_terms": [
            "Python/NumPy/FLINT instruction-level bit costs (included in wall denominator, not separately counted)",
            "per-table allocator bytes beyond declared word lower bounds (peak process RSS recorded)",
            "host clock variability; ratio is one same-process run and stage times are inclusive",
            "no large-p/asymptotic/256-bit bridge from this p=19 instance",
        ],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "candidate_archive": str(CAND),
        "candidate_file_sha256": {
            "integrated_stack.py": hashlib.sha256(raw_integrated.encode()).hexdigest(),
            "unified_route.py": unified_info["sha256"],
        },
        "reproduce": "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s2_homogeneous_total.py /tmp/final231",
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
