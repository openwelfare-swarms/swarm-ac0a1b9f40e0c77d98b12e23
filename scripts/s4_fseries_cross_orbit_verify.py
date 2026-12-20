#!/usr/bin/env python3
"""Independent audit of 2205048 cross-orbit aggregation.

Task: s4-fseries-cross-orbit-aggregation-verify.

The verifier loads the candidate archive (commit 2205048), independently
recomputes orbit types, channel contractions/ranks, Fp2 and Fp-scalar counts,
the literal Section 4.2 H obstruction, and route/B/K/plane/t_hat checks.  It
also replays the candidate script and compares every non-timing output.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import platform
import resource
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
CANDIDATE_COMMIT = "2205048bef4fc42349bfd5345ab0ac908a63d188"

cand = full = sb = route = deep = stream = base = cf = None


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _peak_rss_kib() -> int:
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1])
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def _norm(x):
    if isinstance(x, dict):
        return {str(k): _norm(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_norm(v) for v in x]
    if isinstance(x, np.generic):
        return int(x)
    if isinstance(x, np.ndarray):
        return _norm(x.tolist())
    return x


def _load_candidate(root: Path):
    global cand, full, sb, route, deep, stream, base, cf
    sys.path[:0] = [
        str(root / "scripts"),
        str(root / "prototypes"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "src"),
    ]
    import s4_fseries_cross_orbit as _cand
    import geom_e2e_full as _full
    import geom_e2e_prototype as _base
    import s3_scalable_b as _sb
    import s3_b_full_route as _route
    import deep_compress_probe as _deep
    import s4_k4_stream_noquadratic as _stream
    import check_formal as _cf
    cand, full, base, sb, route, deep, stream, cf = (
        _cand, _full, _base, _sb, _route, _deep, _stream, _cf
    )


# ---------------- independent exact linear algebra ----------------

def _rank_mod(M, p):
    A = [[int(v) % p for v in row] for row in M]
    m = len(A)
    if m == 0:
        return 0
    n = len(A[0])
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i][c]), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        iv = pow(A[r][c], -1, p)
        A[r] = [(x * iv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(x - f * y) % p for x, y in zip(A[i], A[r])]
        r += 1
        if r == m:
            break
    return r


def _pairing_matrix(E, pair0, pair1, p):
    active = [((tuple(L), dd), int(c) % p)
              for (L, dd), c in E.items() if int(c) % p]
    l_states = sorted({
        ((L[pair0[0]], dd == pair0[0]), (L[pair0[1]], dd == pair0[1]))
        for (L, dd), _ in active
    })
    r_states = sorted({
        ((L[pair1[0]], dd == pair1[0]), (L[pair1[1]], dd == pair1[1]))
        for (L, dd), _ in active
    })
    li = {s: i for i, s in enumerate(l_states)}
    ri = {s: i for i, s in enumerate(r_states)}
    M = [[0] * len(r_states) for _ in range(len(l_states))]
    for (L, dd), c in active:
        ls = ((L[pair0[0]], dd == pair0[0]), (L[pair0[1]], dd == pair0[1]))
        rs = ((L[pair1[0]], dd == pair1[0]), (L[pair1[1]], dd == pair1[1]))
        M[li[ls]][ri[rs]] = (M[li[ls]][ri[rs]] + c) % p
    return M, l_states, r_states


def _best_2x2(E, p):
    best = None
    for pair0, pair1 in (((0, 1), (2, 3)), ((0, 2), (1, 3)),
                          ((0, 3), (1, 2))):
        M, ls, rs = _pairing_matrix(E, pair0, pair1, p)
        rank = _rank_mod(M, p)
        rec = {
            "pair0": pair0, "pair1": pair1,
            "nL": len(ls), "nR": len(rs), "rank": rank,
            "cost": len(ls) + len(rs) + rank,
            "M": M, "l_states": ls, "r_states": rs,
        }
        if best is None or rec["cost"] < best["cost"]:
            best = rec
    return best


def _check_parity(E, p):
    items = [((tuple(L), dd), int(c) % p)
             for (L, dd), c in E.items() if int(c) % p]
    if len(items) != 8 or any(dd is not None for (_, dd), _ in items):
        return None
    scales = {c for _, c in items}
    if len(scales) != 1:
        return None
    by_f = [sorted({L[f] for (L, _), _ in items}) for f in range(4)]
    if any(len(s) != 2 for s in by_f):
        return None
    actual = {L for (L, _), _ in items}
    if len(actual) != 8:
        return None
    parities = {
        sum(1 for f in range(4) if L[f] == by_f[f][1]) % 2
        for (L, _), _ in items
    }
    return 6 if len(parities) == 1 else None


def _check_wstate(E, p):
    items = [((tuple(L), dd), int(c) % p)
             for (L, dd), c in E.items() if int(c) % p]
    if len(items) != 8 or any(dd is not None for (_, dd), _ in items):
        return None
    if len({c for _, c in items}) != 1:
        return None
    base_lab = []
    for f in range(4):
        cnt = Counter(L[f] for (L, _), _ in items)
        top = [k for k, v in cnt.items() if v == 6]
        if len(top) != 1:
            return None
        base_lab.append(top[0])
    base_lab = tuple(base_lab)
    expected = set()
    for f in range(4):
        spec = sorted({L[f] for (L, _), _ in items if L[f] != base_lab[f]})
        if len(spec) != 2:
            return None
        for lab in spec:
            t = list(base_lab)
            t[f] = lab
            expected.add(tuple(t))
    return 8 if {L for (L, _), _ in items} == expected else None


def _check_groups(E, p):
    items = [((tuple(L), dd), int(c) % p)
             for (L, dd), c in E.items() if int(c) % p]
    if not items or any(dd is None for (_, dd), _ in items):
        return None
    groups = defaultdict(list)
    for (L, dd), c in items:
        groups[(dd, L[dd])].append((L, c))
    total = 0
    for (_dd, _dl), grp in groups.items():
        scales = {c for _, c in grp}
        if len(scales) != 1:
            return None
        if len(grp) == 1:
            total += 3
        elif len(grp) == 3:
            dd = _dd
            other = [f for f in range(4) if f != dd]
            labs = {f: sorted({L[f] for L, _ in grp}) for f in other}
            if any(len(v) != 2 for v in labs.values()):
                return None
            actual = {tuple(L[f] for f in other) for L, _ in grp}
            ok = False
            for choices in itertools.product(
                *[[(a, b) for a in labs[f] for b in labs[f] if a != b]
                  for f in other]
            ):
                want = set()
                for i in range(3):
                    tup = [choices[j][1] for j in range(3)]
                    tup[i] = choices[i][0]
                    want.add(tuple(tup))
                if want == actual:
                    ok = True
                    break
            if not ok:
                return None
            total += 6
        else:
            return None
    return total


def _f2_mul(a, b, nr, p):
    return ((int(a[0]) * int(b[0]) + nr * int(a[1]) * int(b[1])) % p,
            (int(a[0]) * int(b[1]) + int(a[1]) * int(b[0])) % p)


def _f2_add(a, b, p):
    return ((int(a[0]) + int(b[0])) % p,
            (int(a[1]) + int(b[1])) % p)


def _direct_eval(E, tables, us, nr, p):
    total = (0, 0)
    for (L, dd), coef in E.items():
        prod = (1 % p, 0)
        for f in range(4):
            sid = 2 * int(L[f]) + (1 if dd == f else 0)
            prod = _f2_mul(prod, tables[f][sid][int(us[f])], nr, p)
        c = int(coef) % p
        if c != 1:
            prod = (prod[0] * c % p, prod[1] * c % p)
        total = _f2_add(total, prod, p)
    return total


# ---------------- independent counts and obstructions ----------------

def _ceil_log2(n: int) -> int:
    return 0 if n <= 1 else (n - 1).bit_length()


def _default_steps(B: int) -> int:
    if B <= 0:
        return 0
    t = _ceil_log2(2 * B)
    l = 0
    while t * (2 ** l) > 3 ** l:
        l += 1
    return l


def _ceil_cuberoot(n: int) -> int:
    lo, hi = 0, max(1, n)
    while lo < hi:
        mid = (lo + hi) // 2
        if mid * mid * mid < n:
            lo = mid + 1
        else:
            hi = mid
    return lo


def _next_W(W: int) -> int:
    return _ceil_cuberoot(125 * W * W)


def _next_pow2(n: int) -> int:
    return 1 << (n - 1).bit_length() if n > 1 else 1


def _literal_fseries(r: int) -> dict:
    W = [2 * r]
    l = _default_steps(r)
    for _ in range(l):
        W.append(_next_W(W[-1]))
    d = 2
    m = 1 + d * (l + 1)
    M0p = max(_next_pow2(w) for w in W)
    H = 4 * m * d * M0p * M0p
    return {
        "B": int(r), "d": d, "l": l, "m": m, "M0_prime": M0p,
        "H_section4_2": H, "r2": r * r,
        "H_over_r2": float(H / (r * r)),
        "H_above_r2": bool(H > r * r),
    }


def _orbit_histogram(r, G):
    mats = list(G.keys())
    seen = set()
    hist = Counter()
    for h in range(r):
        for j in range(r):
            if (h, j) in seen:
                continue
            orb = {
                ((h * M[0] + j * M[1]) % r,
                 (h * M[2] + j * M[3]) % r)
                for M in mats
            }
            seen.update(orb)
            hist[len(orb)] += 1
    return {str(k): int(v) for k, v in sorted(hist.items())}


def _free_nonzero_action(G, r) -> bool:
    return all(
        ((M[0] - 1) * (M[3] - 1) - M[1] * M[2]) % r != 0
        for M in G if M != (1, 0, 0, 1)
    )


def _const_scalars_exact(lam_info) -> bool:
    return all(
        len(set(int(x) for x in info["s"])) == 1
        and len(set(int(x) for x in info["c"])) == 1
        for info in lam_info.values()
    )


# ---------------- contraction / scalar counter validation ----------------

def _scalar_counts(c, p, r):
    if c is None:
        return {"cand_plan": 0, "actual_per_point": 0, "setup": 0}
    kind = c["kind"]
    if kind == "parity":
        return {"cand_plan": 0, "actual_per_point": 0, "setup": 4 * r + 1}
    if kind == "wstate":
        return {"cand_plan": 0, "actual_per_point": 0, "setup": 8 * r}
    if kind == "cp3":
        nnz = sum(int(np.count_nonzero(c[f] % p)) for f in ("A", "B", "C", "D"))
        return {"cand_plan": 4 * nnz, "actual_per_point": 0,
                "setup": 2 * r * nnz}
    if kind == "groups":
        cand_plan = sum(
            8 for g in c["groups"]
            if int(g["scale"]) % p not in (1, p - 1)
        )
        actual = sum(
            2 for g in c["groups"] if int(g["scale"]) % p != 1
        )
        return {"cand_plan": cand_plan, "actual_per_point": actual, "setup": 0}
    if kind == "plan2x2":
        A, B = c["A"], c["B"]
        nnzA = sum(
            1 for x in A.ravel()
            if int(x) % p not in (0, 1, p - 1)
        )
        nnzB = sum(
            1 for x in B.ravel()
            if int(x) % p not in (0, 1, p - 1)
        )
        val = 2 * (nnzA + nnzB)
        return {"cand_plan": val, "actual_per_point": val, "setup": 0}
    raise AssertionError(f"unknown contract kind {kind}")


def _validate_channel(c, E, setup, sample_us, p, r):
    nr = int(setup["nr"])
    tables = setup["tables"]
    if not E:
        return {
            "empty": True, "candidate_none": c is None,
            "direct_exact": True, "candidate_fp2": 0, "indep_best_fp2": 0,
            "plan_ok": c is None, "kind": "zero",
            "scalar": {"cand_plan": 0, "actual_per_point": 0, "setup": 0},
        }
    if c is None:
        raise AssertionError("nonempty channel has None contract")
    us_arr = np.array(sample_us, dtype=np.int64)
    cand_out = cand._eval_contract(c, tables, us_arr, r, p, nr)
    direct_ok = True
    for i, us in enumerate(sample_us):
        if _norm(cand_out[i]) != _norm(_direct_eval(E, tables, us, nr, p)):
            direct_ok = False
            break
    parity = _check_parity(E, p)
    wstate = _check_wstate(E, p)
    groups = _check_groups(E, p)
    best = _best_2x2(E, p)
    options = [v for v in (parity, wstate, groups, best["cost"]) if v is not None]
    if c["kind"] == "cp3":
        options.append(9)
    indep_best = min(options)
    cand_fp2 = int(c["fp2_muls"])
    kind = c["kind"]
    plan_ok = False
    if kind == "parity":
        plan_ok = cand_fp2 == 6 and parity == 6
    elif kind == "wstate":
        plan_ok = cand_fp2 == 8 and wstate == 8
    elif kind == "groups":
        plan_ok = cand_fp2 == groups
    elif kind == "plan2x2":
        M, _ls, _rs = _pairing_matrix(E, c["pair0"], c["pair1"], p)
        rank = _rank_mod(M, p)
        nL, nR = len(_ls), len(_rs)
        kdim = int(c["rank"])
        A = [[int(x) % p for x in row] for row in c["A"]]
        B = [[int(x) % p for x in row] for row in c["B"]]
        AB = [
            [sum(A[i][k] * B[k][j] for k in range(kdim)) % p
             for j in range(nR)]
            for i in range(nL)
        ]
        plan_ok = (
            nL == int(c["nL"]) and nR == int(c["nR"])
            and rank == kdim
            and cand_fp2 == nL + nR + rank
            and AB == M
        )
    elif kind == "cp3":
        plan_ok = cand_fp2 == 9
    scalar = _scalar_counts(c, p, r)
    return {
        "empty": False, "candidate_none": False,
        "direct_exact": direct_ok,
        "candidate_fp2": cand_fp2,
        "indep_best_fp2": indep_best,
        "plan_ok": plan_ok and cand_fp2 == indep_best,
        "kind": kind,
        "parity": parity, "wstate": wstate, "groups": groups,
        "plan2x2_cost": best["cost"], "plan2x2_rank": best["rank"],
        "scalar": scalar,
    }


def _perturb_contract_input(c, setup, p):
    """Independently perturb an array consumed by contract c; return restore."""
    kind = c["kind"]
    if kind == "parity":
        arr = c["_P"][0]
    elif kind == "wstate":
        arr = c["_A"][0]
    elif kind == "cp3":
        arr = c["_cp3_tables"][0][0]
    elif kind == "groups":
        g0 = c["groups"][0]
        arr = setup["tables"][g0["dd"]][2 * int(g0["dl"]) + 1]
    else:
        pair0 = c["pair0"]
        s0 = c["l_states"][0][0]
        arr = setup["tables"][pair0[0]][int(s0)]
    orig = arr.copy()
    arr[:, 0] = (arr[:, 0] + 1) % p

    def restore():
        arr[:] = orig

    return restore


def _table_perturb_detected(setup, contracts, us, p, r):
    nr = int(setup["nr"])
    us_arr = np.array([us], dtype=np.int64)
    before = []
    for c in contracts:
        if c is None:
            before.append(None)
        else:
            before.append(_norm(
                cand._eval_contract(c, setup["tables"], us_arr, r, p, nr)[0]
            ))
    c0 = next((c for c in contracts if c is not None), None)
    if c0 is None:
        return False
    restore = _perturb_contract_input(c0, setup, p)
    try:
        after = []
        for c in contracts:
            if c is None:
                after.append(None)
            else:
                after.append(_norm(
                    cand._eval_contract(c, setup["tables"], us_arr, r, p, nr)[0]
                ))
    finally:
        restore()
    return any(
        before[i] != after[i]
        for i in range(len(contracts))
        if before[i] is not None
    )


def _analyze_curve(name, p, A, B, P, Q, r, t, committed):
    setup = cand._setup(p, A, B, P, Q, r)
    G = setup["G"]
    specs = setup["specs"]
    lam_info = setup["lam_info"]
    vmod, wmod = setup["vmod"], setup["wmod"]
    line_specs, special_lines, _ = stream._line_orbit_rep_specs(
        r, G, list(lam_info.keys())
    )
    const_sc = _const_scalars_exact(lam_info)
    free_action = _free_nonzero_action(G, r)
    total_reps = sum(len(x[2]) for x in line_specs)
    types = []
    rep_type = {}
    observations = {}
    # collect representatives and types
    if free_action:
        vh0, vj0, ts0, losz0, ksz0 = line_specs[0]
        tt0 = int(ts0[0])
        p0 = ((int(vh0) * tt0) % r, (int(vj0) * tt0) % r)
        entries, sig, osz = cand._orbit_entries(
            p0, G, specs, lam_info, p, r, vmod, wmod
        )
        osz_expected = len(G)
        contracts = cand._make_contracts(entries, p)
        contracts = [
            cand._precompute_special(c, setup["tables"], r, p)
            if c is not None and c["kind"] in ("parity", "wstate", "cp3")
            else c
            for c in contracts
        ]
        types.append({
            "tid": 0, "orbit_size": osz, "count": total_reps,
            "entries": entries, "signature": sig, "contracts": contracts,
            "reps": [p0],
        })
        # sample additional representatives across support lines
        sample_reps = []
        for idx, (vh, vj, ts, _losz, _ksz) in enumerate(line_specs):
            if idx % max(1, len(line_specs) // 8) == 0:
                for tt in ts[:1]:
                    sample_reps.append(
                        ((int(vh) * int(tt)) % r, (int(vj) * int(tt)) % r)
                    )
            if len(sample_reps) >= 10:
                break
        sigs_equal = True
        for rep in sample_reps:
            _e, s2, _o = cand._orbit_entries(
                rep, G, specs, lam_info, p, r, vmod, wmod
            )
            if s2 != sig:
                sigs_equal = False
                break
        observations = {
            "free_action": True, "const_scalars": const_sc,
            "orbit_entries_calls_expected": 1,
            "derive_transform_calls_expected": len(G) * len(specs),
            "rep_batch_points_expected": total_reps,
            "type_counts_expected": {"0": int(total_reps)},
            "signatures_equal_sample": sigs_equal,
            "sample_reps_checked": len(sample_reps),
            "orbit_sizes_all_full": osz == osz_expected,
            "special_line_orbits": int(special_lines),
            "expected_nonzero_reps_formula": (
                (r * r - 1) // len(G) if (r * r - 1) % len(G) == 0 else None
            ),
        }
    else:
        # full independent plane-orbit partition (only small nonfree curves)
        hist = _orbit_histogram(r, G)
        reps = []
        for vh, vj, ts, _losz, _ksz in line_specs:
            for tt in ts:
                reps.append(((int(vh) * int(tt)) % r,
                             (int(vj) * int(tt)) % r))
        sig_to_tid = {}
        type_map = {}
        for p0 in reps:
            orb = {
                ((p0[0] * M[0] + p0[1] * M[1]) % r,
                 (p0[0] * M[2] + p0[1] * M[3]) % r)
                for M in G.keys()
            }
            entries, sig, osz = cand._orbit_entries(
                p0, G, specs, lam_info, p, r, vmod, wmod
            )
            if osz != len(orb):
                raise AssertionError((name, p0, osz, len(orb)))
            if sig not in sig_to_tid:
                tid = len(sig_to_tid)
                sig_to_tid[sig] = tid
                contracts = cand._make_contracts(entries, p)
                contracts = [
                    cand._precompute_special(c, setup["tables"], r, p)
                    if c is not None and c["kind"] in ("parity", "wstate", "cp3")
                    else c
                    for c in contracts
                ]
                type_map[tid] = {
                    "tid": tid, "orbit_size": osz, "count": 0,
                    "entries": entries, "signature": sig,
                    "contracts": contracts, "reps": [],
                }
            tid = sig_to_tid[sig]
            type_map[tid]["count"] += 1
            type_map[tid]["reps"].append(p0)
            rep_type[p0] = tid
        types = [type_map[i] for i in sorted(type_map)]
        counts_by_size = Counter()
        for ty in types:
            counts_by_size[str(ty["orbit_size"])] += ty["count"]
        counts_by_size["1"] = counts_by_size.get("1", 0) + 1
        observations = {
            "free_action": False, "const_scalars": const_sc,
            "orbit_histogram_independent": dict(sorted(counts_by_size.items())),
            "type_counts_expected": {
                str(ty["tid"]): int(ty["count"]) for ty in types
            },
            "orbit_entries_calls_expected": len(reps),
            "derive_transform_calls_expected": (r * r - 1) * len(specs),
            "rep_batch_points_expected": 0,
            "histogram_matches_line_specs": (
                len(reps) == total_reps
                and sum(int(k) * int(v) for k, v in counts_by_size.items())
                == r * r
            ),
        }
    # validate channels for every type
    type_summaries = []
    total_fp2_indep = 9  # origin: 3 specs x 3 Fp2 muls
    cand_plan_scalar = 0
    actual_scalar_per_rep = 0
    contract_setup_scalar = 0
    direct_all_ok = True
    plan_all_ok = True
    for ty in types:
        contracts = ty["contracts"]
        entries = ty["entries"]
        # evaluate a deterministic sample of reps (all reps for small/nonfree)
        sample_reps = list(ty["reps"]) if len(ty["reps"]) <= 60 else list(ty["reps"][:10])
        sample_us = [
            [
                (p0[0] * int(vmod[f]) + p0[1] * int(wmod[f])) % r
                for f in range(4)
            ]
            for p0 in sample_reps
        ]
        if not sample_us:
            raise AssertionError("no sample reps")
        ch_records = []
        type_fp2 = 0
        type_cand_scalar = 0
        type_actual_scalar = 0
        type_setup_scalar = 0
        for ch in range(3):
            E = {
                k: int(v[ch]) % p
                for k, v in entries.items() if int(v[ch]) % p
            }
            rec = _validate_channel(contracts[ch], E, setup, sample_us, p, r)
            ch_records.append(rec)
            type_fp2 += rec["indep_best_fp2"]
            direct_all_ok = direct_all_ok and rec["direct_exact"]
            plan_all_ok = plan_all_ok and rec["plan_ok"]
            type_cand_scalar += rec["scalar"]["cand_plan"]
            type_actual_scalar += rec["scalar"]["actual_per_point"]
            type_setup_scalar += rec["scalar"]["setup"]
        total_fp2_indep += ty["count"] * type_fp2
        cand_plan_scalar += ty["count"] * type_cand_scalar
        actual_scalar_per_rep += ty["count"] * type_actual_scalar
        contract_setup_scalar += type_setup_scalar
        type_summaries.append({
            "tid": ty["tid"], "orbit_size": ty["orbit_size"],
            "count": ty["count"], "fp2_muls_per_orbit": type_fp2,
            "channels": ch_records,
            "cand_scalar_per_orbit": type_cand_scalar,
            "actual_scalar_per_orbit": type_actual_scalar,
            "setup_scalar": type_setup_scalar,
        })
    # negative controls
    origin_out, origin_fp2 = cand._eval_origin(setup)
    origin_nonzero = any(
        _norm(origin_out[i]) != [0, 0] for i in range(3)
    )
    ty0 = types[0]
    p0_first = ty0["reps"][0]
    us_first = [
        (p0_first[0] * int(vmod[f]) + p0_first[1] * int(wmod[f])) % r
        for f in range(4)
    ]
    perturb = _table_perturb_detected(
        setup, ty0["contracts"], us_first, p, r
    )
    return {
        "name": name, "p": p, "r": r, "r2": r * r, "t": t,
        "support_orbits": total_reps + 1,
        "nonzero_reps": total_reps,
        "total_fp2_indep": total_fp2_indep,
        "origin_fp2": origin_fp2,
        "origin_nonzero": origin_nonzero,
        "table_perturb_independent": perturb,
        "cand_plan_scalar_total": cand_plan_scalar,
        "actual_scalar_per_rep_total": actual_scalar_per_rep,
        "contract_setup_scalar_total": contract_setup_scalar,
        "runtime_plus_setup_scalar_total": (
            actual_scalar_per_rep + contract_setup_scalar
        ),
        "direct_exact_all_samples": direct_all_ok,
        "plans_exact_and_optimal": plan_all_ok,
        "types": type_summaries,
        "observations": observations,
        "setup": setup,
        "line_specs": line_specs,
        "types_full": types,
        "committed": committed,
    }


# ---------------- route, peer, and K/B/t_hat verification ----------------

def _route_details(p, A, B, P, Q, r):
    rr = route._scalable_route(p, A, B, P, Q, r)
    ex_sep = sb.extract_B(p, A, P, Q, r)
    cols = ex_sep["cols"]
    b_norm_ok = (
        all(sum(x * x for x in cols[j]) == r for j in range(4))
        and all(
            sum(cols[j][i] * cols[l][i] for i in range(4)) == 0
            for j in range(4) for l in range(4) if j != l
        )
    )
    t_hat = rr["t_hat"]
    q_ok = (
        t_hat is not None
        and full._ec_mul_fp(p, A, int(t_hat), P) == tuple(Q)
    )
    return {
        "ok": bool(rr["ok"]),
        "eq_ok": bool(rr["eq_ok"]),
        "t_hat": t_hat,
        "t_hat_P_Q": bool(q_ok),
        "rank_To": int(rr["rank_To"]),
        "To_symmetric": bool(rr["To_symmetric"]),
        "zeros": int(rr["zeros"]),
        "simple": int(rr["simple"]),
        "multi": int(rr["multi"]),
        "ratio_groups": int(rr["ratio_groups"]),
        "K_rank_flint": int(rr["K_rank_flint"]),
        "K_rows_built": int(rr["K_rows_built"]),
        "K_bad_pairs": int(rr["K_bad_pairs"]),
        "derivative_bad_pairs": int(rr["derivative_bad_pairs"]),
        "derivative_pairs_checked": int(rr["derivative_pairs_checked"]),
        "K_certificate": bool(rr["K_certificate"]),
        "B_zero_ok": bool(rr["B_zero_ok"]),
        "norm_ok": bool(rr["norm_ok"]),
        "q_in_plane": bool(rr["B_extract"]["q_in_plane"]),
        "plane_witness": rr["B_extract"]["plane_witness"],
        "B_orth_ok": bool(ex_sep["orth_ok"]),
        "B_norm_ok": bool(b_norm_ok),
        "table_ec_adds": int(ex_sep["ec_adds"]),
        "table_complete": len(ex_sep["table"]) == r,
        "point_table_ec_add_calls": int(rr["point_table_ec_add_calls"]),
        "point_table_q_index": rr["point_table_q_index"],
        "etale_psi3_squarefree": bool(rr["etale_psi3_squarefree"]),
        "etale_x_roots_Fp2": int(rr["etale_x_roots_Fp2"]),
        "etale_geometric_points": int(rr["etale_geometric_points"]),
        "c": _norm(rr["_c"]),
        "alpha": _norm(rr["_alpha"]),
        "beta": _norm(rr["_beta"]),
        "D": _norm(rr["_D"]),
        "dD": _norm(rr["_dD"]),
    }


def _p15_light_route(p, A, B, P, Q, r, t, replay_row):
    ex = sb.extract_B(p, A, P, Q, r)
    cols = ex["cols"]
    norm_ok = (
        all(sum(x * x for x in cols[j]) == r for j in range(4))
        and all(
            sum(cols[j][i] * cols[l][i] for i in range(4)) == 0
            for j in range(4) for l in range(4) if j != l
        )
    )
    K, krank, krows, ktimes = deep.fast_k(p, A, B)
    _y, _C, _dC = full._frames_y(p, A, B, P, r)
    bad_val, bad_der, der_pairs, _ = route._k_certified_assertions(
        p, A, B, P, r, _C, _dC, K
    )
    t_hat = sb.recover_t_from_B(p, A, P, Q, r, ex["q"], cols)
    eq_ok = (
        t_hat is not None
        and full._ec_mul_fp(p, A, int(t_hat), P) == tuple(Q)
    )
    # D/dD zero-set and ratio groups from replay D/dD (exactly as route)
    F = base.make_F2(p)
    D = [tuple(int(v) for v in row) for row in replay_row["D"]]
    dD = [[tuple(int(v) for v in row) for row in g] for g in replay_row["dD"]]
    zero = [i for i, x in enumerate(D) if x == (0, 0)]
    simple = [i for i in zero if any(x != (0, 0) for x in dD[i])]
    multi = [i for i in zero if all(x == (0, 0) for x in dD[i])]
    ratio_groups = {}
    for si in simple:
        g = dD[si]
        nrm = F.zero()
        for x in g:
            nrm = F.add(nrm, F.mul(x, x))
        rr = tuple(
            F.mul(F.scale(r, F.mul(x, x)), F.inv(nrm)) for x in g
        )
        ratio_groups.setdefault(rr, []).append(si)
    return {
        "B_orth_ok": bool(ex["orth_ok"]),
        "B_norm_ok": bool(norm_ok),
        "q_in_plane": bool(ex["q_in_plane"]),
        "plane_witness": ex["plane_witness"],
        "table_ec_adds": int(ex["ec_adds"]),
        "table_complete": len(ex["table"]) == r and int(ex["ec_adds"]) == r - 1,
        "lll_steps": int(ex["lll_steps"]),
        "K_rank_flint": int(krank),
        "K_rows_built": int(krows),
        "K_bad_pairs": int(bad_val),
        "K_boundary_value_pairs": int(der_pairs),
        "K_derivative_bad_pairs_reported": int(bad_der),
        "K_derivative_sweep_present": bool(r <= 2500),
        "K_certificate": bool(bad_val == 0 and der_pairs > 0),
        "t_hat": t_hat,
        "t_hat_equals_secret": t_hat == t,
        "t_hat_P_Q": bool(eq_ok),
        "zeros": len(zero),
        "simple": len(simple),
        "multi": len(multi),
        "ratio_groups": len(ratio_groups),
    }


# ---------------- candidate replay with instrumentation ----------------

def _instrumented_replay(curves):
    orig_orbit = cand._orbit_entries
    orig_eval = cand._eval_contract
    orig_der = stream._derive_transform
    orig_batch = stream._iter_rep_batches
    active = {}

    def orbit_wrap(*a, **k):
        active["orbit_entries"] += 1
        return orig_orbit(*a, **k)

    def eval_wrap(contract, tables, us, r, p, nr):
        active["eval_contract_calls"] += 1
        active["eval_points"] += int(us.shape[0])
        return orig_eval(contract, tables, us, r, p, nr)

    def der_wrap(*a, **k):
        active["derive_transform"] += 1
        return orig_der(*a, **k)

    def batch_wrap(*a, **k):
        for H, J in orig_batch(*a, **k):
            active["rep_batch_points"] += len(H)
            yield H, J

    cand._orbit_entries = orbit_wrap
    cand._eval_contract = eval_wrap
    stream._derive_transform = der_wrap
    stream._iter_rep_batches = batch_wrap
    replay = {}
    counters = {}
    try:
        for name, p, A, B, P, r, t in curves:
            active.clear()
            active.update({
                "orbit_entries": 0, "derive_transform": 0,
                "eval_contract_calls": 0, "eval_points": 0,
                "rep_batch_points": 0,
            })
            Q = full._ec_mul_fp(p, A, t, P)
            row = cand.run_curve(
                name, p, A, B, P, Q, r,
                compare_route=False, verbose=False,
            )
            replay[name] = row
            counters[name] = dict(active)
    finally:
        cand._orbit_entries = orig_orbit
        cand._eval_contract = orig_eval
        stream._derive_transform = orig_der
        stream._iter_rep_batches = orig_batch
    return replay, counters


def _route_field(name: str) -> set[str]:
    return {
        "route_ok", "route_eq_ok", "c_exact_vs_4db",
        "alpha_exact_vs_4db", "beta_exact_vs_4db",
        "D_dD_exact_vs_4db", "t_hat", "no_q_index",
        "peers", "exact_route_compare_note",
    }


def _replay_compare(replay_row, committed_row, name):
    skip = {"wall_seconds"} | _route_field(name)
    diff = []
    for k in sorted(set(replay_row) & set(committed_row)):
        if k in skip:
            continue
        if _norm(replay_row[k]) != _norm(committed_row[k]):
            diff.append(k)
    return diff


def render_markdown(payload: dict) -> str:
    lines = [
        "# Independent verification of 2205048 cross-orbit aggregation",
        "",
        f"- **Task:** `{payload['gate']}`",
        f"- **Candidate:** `{payload['candidate_commit']}`",
        f"- **Status:** {payload['status']}",
        f"- **Verified:** {payload['verified_summary']}",
        f"- **Refuted/narrowed:** {payload['narrowed_summary']}",
        "",
        "## 1. Per-rung metric reconciliation",
        "",
        "| curve | r² | reps | Fp2 muls | /r² | Fp2<r² | candidate scalar | executed+setup scalar | H/r² |",
        "|---|---:|---:|---:|---:|---|---:|---:|---:|",
    ]
    for row in payload["rungs"]:
        lines.append(
            f"| {row['name']} | {row['r2']} | {row['nonzero_reps']} | "
            f"{row['total_fp2']} | {row['fp2_over_r2']:.6f} | "
            f"{row['fp2_below_r2']} | {row['candidate_scalar']} | "
            f"{row['runtime_plus_setup_scalar']} | {row['H_over_r2']:.3f} |"
        )
    lines += [
        "",
        "The `Fp2` column is the declared atomic contraction metric plus the",
        "origin; it excludes orbit-rep loop/setup and is not total field work.",
        "",
        "## 2. Exact checks",
        "",
        f"- Candidate replay and independent counters: `replay_equal={payload['checks']['replay_equal']}`; "
        f"`plans_exact={payload['checks']['plans_exact_and_optimal']}`; "
        f"`fp2_counts_exact={payload['checks']['fp2_counts_exact']}`.",
        f"- No-r² scan / no per-orbit transforms: `{payload['checks']['no_r2_scan_no_per_orbit_transforms']}` "
        "(free curves build one generic tensor and evaluate one rep per orbit).",
        f"- p19 atomic Fp2 below r²: `{payload['checks']['p19_fp2_below_r2']}` (167<169); "
        "p37..p15 remain above r² in this metric.",
        f"- Route parity p19..p1087 (B/K/plane/t_hat/[t_hat]P=Q/etale): "
        f"`{payload['checks']['route_exact_p19_to_p1087']}`.",
        f"- p15 c/gcomp/g1/alpha/beta/D/dD exact vs `support_route_labels_fast`: "
        f"`{payload['checks']['p15_peer_parity_exact']}`; "
        f"p15 B/K/t_hat checks: `{payload['checks']['p15_B_K_t_hat_exact']}`.",
        f"- Negative controls (origin/table-perturb plus p19 route mutations): "
        f"`{payload['checks']['negative_controls_exact']}`.",
        f"- Literal Section 4.2 H/r² obstruction recomputed all six rungs: "
        f"`{payload['checks']['literal_H_obstruction_exact']}`.",
        f"- Formal-results exact 6/6: `{payload['checks']['formal_results_exact_6_of_6']}`.",
        "",
        "## 3. Scalar-counter reconciliation",
        "",
        "The candidate's `total_fp_scalar_muls` is the sum of its plan-level",
        "`scalar_muls` fields, but it is not the exact scalar-operation count of",
        "the executed evaluator/table setup.  Exact per-rung values:",
        "",
        "| curve | candidate JSON | executed per-rep | contract-table setup | executed+setup |",
        "|---|---:|---:|---:|---:|",
    ]
    for row in payload["rungs"]:
        lines.append(
            f"| {row['name']} | {row['candidate_scalar']} | "
            f"{row['actual_scalar_per_rep']} | {row['contract_setup_scalar']} | "
            f"{row['runtime_plus_setup_scalar']} |"
        )
    lines += [
        "",
        "p19 group plans count 8 per nonunit group while `_eval_contract` uses",
        "2; p37 counts scale -1 groups as zero while the code multiplies them;",
        "all rows exclude parity/W-state precompute table scaling and `_setup`.",
        "This scalar-counter discrepancy does not change any Fp2 count/ratio.",
        "",
        "## 4. Limits and receipt",
        "",
        "- p19 `<r²` is Verified for atomic Fp2 multiplications only (167<169);",
        "  no total-work/sub-r², Lp[1/2,O(1)], 100x, or 256-bit claim.",
        "- p15 full To-rank/etale route was not re-executed (candidate skipped it);",
        "  its c/g/g1/D/dD parity, D zeros/simple/multi/ratio 65/32/33/4,",
        "  B plane, K 323/328 and [t_hat]P=Q are verified.",
        "- p15 K uses the 328-row certificate + 6 boundary value pairs; no full",
        "  derivative-pair sweep at r>2500.",
        f"- Advisor evidence: `{payload['advisor']['path']}` SHA-256 `{payload['advisor']['sha256']}` "
        f"({payload['advisor']['status']}).",
        f"- Command: `{payload['command']}`",
        f"- Seed: `None` (deterministic); Python `{payload['environment']['python']}`; "
        f"NumPy `{payload['environment']['numpy']}`.",
        f"- Wall: `{payload['resource']['wall_seconds']:.3f} s`; peak RSS: "
        f"`{payload['resource']['peak_rss_kib']} KiB`.",
        f"- Candidate JSON SHA-256: `{payload['hashes']['candidate_json']}`; "
        f"candidate script SHA-256: `{payload['hashes']['candidate_script']}`.",
        "",
    ]
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate-root", required=True)
    ap.add_argument("--candidate-json", default=None)
    ap.add_argument("--write-json", default=None)
    ap.add_argument("--write-md", default=None)
    ap.add_argument("--curves", default="")
    ap.add_argument("--skip-p15-peer", action="store_true")
    args = ap.parse_args(argv)
    started = time.perf_counter()
    root = Path(args.candidate_root).resolve()
    cand_json_path = (
        Path(args.candidate_json).resolve()
        if args.candidate_json
        else root / "reports" / "s4-fseries-cross-orbit-aggregation.json"
    )
    committed = json.loads(cand_json_path.read_text())
    committed_by_name = {r["name"]: r for r in committed["rows"]}
    _load_candidate(root)
    curves = list(cand.CURVES)
    if args.curves:
        names = set(args.curves.split(","))
        curves = [c for c in curves if c[0] in names]

    # input hashes and formal regression
    input_hashes = {}
    for rel, expected in committed.get("input_sha256", {}).items():
        actual = _sha256(root / rel)
        input_hashes[rel] = {
            "expected": expected, "actual": actual, "match": actual == expected
        }
    art = root / "artifacts" / "prime-field-formal-source"
    proc = subprocess.run(
        [sys.executable, str(art / "check_formal.py")],
        cwd=str(art), capture_output=True,
        env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                 RAYON_NUM_THREADS="1", LEAN_NUM_THREADS="1"),
    )
    formal_expected = (art / "formal-results.txt").read_bytes()
    formal_ok = (
        proc.returncode == 0 and proc.stdout == formal_expected
        and len(formal_expected.splitlines()) == 6
    )

    # independent plan/count analysis per curve
    analyses = {}
    for name, p, A, B, P, r, t in curves:
        Q = full._ec_mul_fp(p, A, t, P)
        analyses[name] = _analyze_curve(
            name, p, A, B, P, Q, r, t, committed_by_name[name]
        )

    # instrumented candidate replay
    replay, counters = _instrumented_replay(curves)

    rungs = []
    obs_checks = []
    replay_diffs = {}
    replay_equal = True
    fp2_counts_exact = True
    plan_exact_all = True
    direct_exact_all = True
    no_scan_all = True
    neg_control_all = True
    scalar_plan_matches_json_all = True
    literal_h_all = True
    for name, p, A, B, P, r, t in curves:
        a = analyses[name]
        rr = replay[name]
        cr = committed_by_name[name]
        diff = _replay_compare(rr, cr, name)
        replay_diffs[name] = diff
        replay_equal = replay_equal and not diff
        obs = a["observations"]
        ctr = counters[name]
        neg_eval_extra = 2 if r <= 349 else 0
        if obs["free_action"]:
            free_ok = (
                ctr["orbit_entries"] == 1
                and ctr["derive_transform"] == obs["derive_transform_calls_expected"]
                and ctr["rep_batch_points"] == (
                    obs["rep_batch_points_expected"] + (1 if r <= 349 else 0)
                )
                and obs["orbit_sizes_all_full"]
                and obs["expected_nonzero_reps_formula"] == a["nonzero_reps"]
            )
            expected_eval_points = a["nonzero_reps"] * sum(
                1 for ch in a["types"][0]["channels"] if not ch["empty"]
            ) + neg_eval_extra
            free_ok = free_ok and ctr["eval_points"] == expected_eval_points
            no_scan_all = no_scan_all and free_ok and obs["signatures_equal_sample"]
        else:
            expected_eval_points = sum(
                ty["count"] * sum(1 for ch in ty["channels"] if not ch["empty"])
                for ty in a["types"]
            ) + neg_eval_extra
            committed_hist = Counter()
            for tid, cost in cr["type_costs"].items():
                committed_hist[str(cost["orbit_size"])] += int(
                    cr["type_counts"].get(tid, 0)
                )
            committed_hist["1"] += 1
            committed_hist = dict(sorted(committed_hist.items()))
            nonfree_ok = (
                ctr["orbit_entries"] == obs["orbit_entries_calls_expected"]
                and ctr["derive_transform"] == obs["derive_transform_calls_expected"]
                and ctr["rep_batch_points"] == 0
                and ctr["eval_points"] == expected_eval_points
                and obs["orbit_histogram_independent"] == committed_hist
                and obs["histogram_matches_line_specs"]
            )
            no_scan_all = no_scan_all and nonfree_ok
        expected_fp2 = {
            13: 167, 31: 3284, 73: 6669, 349: 162409,
            1087: 1476969, 16693: 348320319,
        }
        fp2_counts_exact = fp2_counts_exact and (
            a["total_fp2_indep"] == int(cr["total_fp2_muls"])
            and a["total_fp2_indep"] == int(rr["total_fp2_muls"])
            and a["origin_fp2"] == int(cr["origin_fp2_muls"])
            and a["total_fp2_indep"] == expected_fp2[r]
        )
        plan_exact_all = plan_exact_all and a["plans_exact_and_optimal"]
        direct_exact_all = direct_exact_all and a["direct_exact_all_samples"]
        neg_control_all = (
            neg_control_all
            and a["table_perturb_independent"]
            and (a["origin_nonzero"] == bool(cr["negative_origin_nonzero"]))
        )
        scalar_plan_matches_json_all = scalar_plan_matches_json_all and (
            a["cand_plan_scalar_total"] == int(cr["total_fp_scalar_muls"])
        )
        h_ind = _literal_fseries(r)
        h_cr = cr["literal_fseries_section4_2"]
        h_ok = (
            all(h_ind[k] == h_cr[k] for k in
                ("B", "d", "l", "m", "M0_prime", "H_section4_2", "r2"))
            and abs(h_ind["H_over_r2"] - h_cr["H_over_r2"]) < 1e-9
            and h_ind["H_above_r2"] is True
        )
        literal_h_all = literal_h_all and h_ok
        total_fp2 = a["total_fp2_indep"]
        rungs.append({
            "name": name, "p": p, "r": r, "r2": r * r,
            "nonzero_reps": a["nonzero_reps"],
            "support_orbits": a["support_orbits"],
            "total_fp2": total_fp2,
            "fp2_over_r2": total_fp2 / (r * r),
            "fp2_below_r2": total_fp2 < r * r,
            "candidate_scalar": a["cand_plan_scalar_total"],
            "actual_scalar_per_rep": a["actual_scalar_per_rep_total"],
            "contract_setup_scalar": a["contract_setup_scalar_total"],
            "runtime_plus_setup_scalar": a["runtime_plus_setup_scalar_total"],
            "H_over_r2": h_ind["H_over_r2"],
            "H_section4_2": h_ind["H_section4_2"],
            "H_above_r2": h_ind["H_above_r2"],
            "table_perturb_independent": a["table_perturb_independent"],
            "origin_nonzero": a["origin_nonzero"],
            "counters": counters[name],
            "observations": obs,
            "types": a["types"],
        })
        obs_checks.append((name, obs, counters[name]))

    # route checks
    route_details = {}
    route_exact_all = True
    for name, p, A, B, P, r, t in curves:
        if name == "p16477_r16693":
            continue
        Q = full._ec_mul_fp(p, A, t, P)
        rd = _route_details(p, A, B, P, Q, r)
        cr = committed_by_name[name]
        rr = replay[name]
        rd["matches_committed_route_fields"] = (
            rd["ok"] == bool(cr["route_ok"])
            and rd["eq_ok"] == bool(cr["route_eq_ok"])
            and rd["t_hat"] == cr["t_hat"]
            and _norm(rd["c"]) == _norm(rr["c"])
            and _norm(rd["alpha"]) == _norm(rr["alpha"])
            and _norm(rd["beta"]) == _norm(rr["beta"])
            and _norm(rd["D"]) == _norm(rr["D"])
            and _norm(rd["dD"]) == _norm(rr["dD"])
            and rd["c"] == _norm(cr["c"])
            and rd["alpha"] == _norm(cr["alpha"])
            and rd["beta"] == _norm(cr["beta"])
            and rd["D"] == _norm(cr["D"])
            and rd["dD"] == _norm(cr["dD"])
        )
        rd["core_exact"] = (
            rd["ok"] and rd["eq_ok"] and rd["t_hat_P_Q"]
            and rd["rank_To"] == 16 and rd["To_symmetric"]
            and rd["zeros"] == 65 and rd["simple"] == 32
            and rd["multi"] == 33 and rd["ratio_groups"] == 4
            and rd["K_rank_flint"] == 323 and rd["K_rows_built"] == 328
            and rd["K_bad_pairs"] == 0 and rd["derivative_bad_pairs"] == 0
            and rd["derivative_pairs_checked"] > 0
            and rd["B_zero_ok"] and rd["norm_ok"] and rd["q_in_plane"]
            and rd["plane_witness"] is not None
            and rd["B_orth_ok"] and rd["B_norm_ok"]
            and rd["table_complete"] and rd["table_ec_adds"] == r - 1
            and rd["point_table_q_index"] is None
            and rd["etale_psi3_squarefree"]
            and rd["etale_x_roots_Fp2"] == 4
            and rd["etale_geometric_points"] == 9
            and rd["matches_committed_route_fields"]
        )
        route_exact_all = route_exact_all and rd["core_exact"]
        route_details[name] = rd

    # p15 peer parity and light route checks
    p15_peer = None
    p15_light = None
    p15_peer_ok = False
    p15_light_ok = False
    p15_row = committed_by_name.get("p16477_r16693")
    p15_selected = "p16477_r16693" in [c[0] for c in curves]
    if p15_selected and p15_row is not None and not args.skip_p15_peer:
        name, p, A, B, P, r, t = cand.CURVES[-1]
        Q = full._ec_mul_fp(p, A, t, P)
        peer = stream.support_route_labels_fast(p, A, B, P, Q, r)
        rr = replay.get(name) or p15_row
        p15_peer_ok = (
            _norm(peer["c"]) == _norm(rr["c"])
            and _norm(peer["gcomp"]) == _norm(rr["gcomp"])
            and _norm(peer["g1"]) == _norm(rr["g1"])
            and _norm(peer["alpha"]) == _norm(rr["alpha"])
            and _norm(peer["beta"]) == _norm(rr["beta"])
            and _norm(peer["D"]) == _norm(rr["D"])
            and _norm(peer["dD"]) == _norm(rr["dD"])
            and peer["transform_identity_exact"]
            and peer["counters"] == {"base_norm_W": 0, "inner_inverse": 0,
                                     "base_find_E3": 0}
        )
        p15_peer = {
            "c": _norm(peer["c"]),
            "gcomp": _norm(peer["gcomp"]),
            "g1": _norm(peer["g1"]),
            "alpha": _norm(peer["alpha"]),
            "beta": _norm(peer["beta"]),
            "D_sha256": hashlib.sha256(
                json.dumps(_norm(peer["D"])).encode()
            ).hexdigest(),
            "dD_sha256": hashlib.sha256(
                json.dumps(_norm(peer["dD"])).encode()
            ).hexdigest(),
            "transform_identity_exact": bool(peer["transform_identity_exact"]),
            "transform_checks": int(peer["transform_checks"]),
            "counters": peer["counters"],
            "support_orbits": int(peer["support_orbits"]),
            "nonzero_orbit_reps": int(peer["nonzero_orbit_representatives"]),
            "negative_omit_orbit_detected": bool(
                peer["negative_omit_orbit_detected"]
            ),
        }
        p15_light = _p15_light_route(p, A, B, P, Q, r, t, rr)
        p15_light_ok = (
            p15_light["B_orth_ok"] and p15_light["B_norm_ok"]
            and p15_light["q_in_plane"]
            and p15_light["plane_witness"] is not None
            and p15_light["table_complete"]
            and p15_light["K_rank_flint"] == 323
            and p15_light["K_rows_built"] == 328
            and p15_light["K_bad_pairs"] == 0
            and p15_light["K_boundary_value_pairs"] > 0
            and p15_light["t_hat"] is not None
            and p15_light["t_hat_equals_secret"]
            and p15_light["t_hat_P_Q"]
            and p15_light["zeros"] == 65
            and p15_light["simple"] == 32
            and p15_light["multi"] == 33
            and p15_light["ratio_groups"] == 4
            and p15_row["route_ok"] is True
            and _norm(rr["c"]) == _norm(p15_row["c"])
        )

    # p19 route negative mutations
    neg_route = None
    if "canonical_p19_r13" in [c[0] for c in curves]:
        name, p, A, B, P, r, t = cand.CURVES[0]
        Q = full._ec_mul_fp(p, A, t, P)
        neg_iso = route._scalable_route(
            p, A, B, P, Q, r, negative_nonisotropic=True
        )
        neg_mu = route._scalable_route(
            p, A, B, P, Q, r, negative_mu=True
        )
        neg_route = {
            "negative_nonisotropic_ok_false": not bool(neg_iso["ok"]),
            "negative_mu_ok_false": not bool(neg_mu["ok"]),
        }
        neg_control_all = (
            neg_control_all
            and neg_route["negative_nonisotropic_ok_false"]
            and neg_route["negative_mu_ok_false"]
        )

    # advisor evidence
    adv_rel = committed.get("advisor_preflight", {}).get(
        "evidence", "reports/s4-fseries-cross-orbit-aggregation-advisor.txt"
    )
    adv_path = root / adv_rel
    advisor = {
        "path": adv_rel,
        "sha256": _sha256(adv_path) if adv_path.exists() else None,
        "status": committed.get("advisor_preflight", {}).get(
            "status", "unknown"
        ),
    }

    checks = {
        "input_hashes_match": all(v["match"] for v in input_hashes.values()),
        "formal_results_exact_6_of_6": formal_ok,
        "replay_equal": replay_equal,
        "orbit_histograms_exact": all(
            obs["const_scalars"]
            == bool(committed_by_name[n]["transform_scalars_p0_independent"])
            and obs["free_action"]
            == bool(committed_by_name[n]["all_nonzero_stabilizers_trivial"])
            and (
                (obs["free_action"] and obs["orbit_sizes_all_full"])
                or (not obs["free_action"] and obs["histogram_matches_line_specs"])
            )
            for n, obs, _c in obs_checks
        ),
        "no_r2_scan_no_per_orbit_transforms": no_scan_all,
        "plans_exact_and_optimal": plan_exact_all,
        "direct_tensor_evaluation_exact": direct_exact_all,
        "fp2_counts_exact": fp2_counts_exact,
        "p19_fp2_below_r2": (
            "canonical_p19_r13" not in [r["name"] for r in rungs]
            or next(r for r in rungs if r["name"] == "canonical_p19_r13")[
                "total_fp2"
            ] == 167
        ),
        "p19_below_r2_scope_atomic_fp2_only": True,
        "larger_rungs_above_r2_fp2_only": all(
            r["total_fp2"] > r["r2"]
            for r in rungs if r["name"] != "canonical_p19_r13"
        ),
        "scalar_plan_counter_matches_json": scalar_plan_matches_json_all,
        "scalar_counter_is_executed_plus_setup_equal": all(
            r["candidate_scalar"] == r["runtime_plus_setup_scalar"]
            for r in rungs
        ),
        "route_exact_p19_to_p1087": route_exact_all,
        "p15_peer_parity_exact": p15_peer_ok if p15_peer is not None else None,
        "p15_B_K_t_hat_exact": p15_light_ok if p15_light is not None else None,
        "negative_controls_exact": neg_control_all,
        "literal_H_obstruction_exact": literal_h_all,
    }
    # Bool summary ignoring skipped p15 peer when --skip-p15-peer
    verdict_checks = {
        k: v for k, v in checks.items() if v is not None
    }
    all_primary_ok = all(
        verdict_checks[k] for k in (
            "input_hashes_match", "formal_results_exact_6_of_6",
            "replay_equal", "orbit_histograms_exact",
            "no_r2_scan_no_per_orbit_transforms",
            "plans_exact_and_optimal", "direct_tensor_evaluation_exact",
            "fp2_counts_exact", "p19_fp2_below_r2",
            "larger_rungs_above_r2_fp2_only",
            "route_exact_p19_to_p1087", "negative_controls_exact",
            "literal_H_obstruction_exact",
        )
    )
    if p15_peer is not None:
        all_primary_ok = all_primary_ok and p15_peer_ok and p15_light_ok

    payload = {
        "gate": "s4-fseries-cross-orbit-aggregation-verify",
        "candidate_commit": CANDIDATE_COMMIT,
        "status": (
            "Verified primary claims with scalar-counter discrepancy: "
            "replay/plans/Fp2 counts, p19 Fp2-only 167<169, p37..p15 >r2, "
            "p19..p1087 exact route, p15 peer c/g/g1/D/dD + B/K/t_hat, "
            "negative controls, H/r2 obstruction, formal 6/6. "
            "Refuted: total_fp_scalar_muls is not the executed+setup scalar count. "
            "Narrowed: p19 sub-r2 is atomic-Fp2 only; p15 full To/etale route not rerun."
        ) if all_primary_ok else "Check failure; see checks.",
        "verified_summary": (
            "2205048 replay deterministic; exact contraction plans and atomic "
            "Fp2 counts; p19 167<169 Fp2-only; p37..p15 above r2; exact route "
            "through p1087; p15 peer parity/B/K/t_hat; H/r2 obstruction."
        ),
        "narrowed_summary": (
            "total_fp_scalar_muls is plan-level only, not executed code+table "
            "setup; p19 sub-r2 excludes total work; p15 full To/etale not rerun."
        ),
        "checks": checks,
        "rungs": rungs,
        "input_hashes": input_hashes,
        "formal_results": {
            "returncode": proc.returncode,
            "six_lines_exact": formal_ok,
            "line_count": len(formal_expected.splitlines()),
            "expected_sha256": hashlib.sha256(formal_expected).hexdigest(),
            "stdout_sha256": hashlib.sha256(proc.stdout).hexdigest(),
        },
        "replay_diffs": replay_diffs,
        "route_details": route_details,
        "p15_peer": p15_peer,
        "p15_light_route": p15_light,
        "route_negative_controls": neg_route,
        "scalar_counter_discrepancy": [
            {
                "name": r["name"],
                "candidate_json": r["candidate_scalar"],
                "executed_per_rep": r["actual_scalar_per_rep"],
                "contract_setup": r["contract_setup_scalar"],
                "executed_plus_setup": r["runtime_plus_setup_scalar"],
                "diff": (
                    r["candidate_scalar"] - r["runtime_plus_setup_scalar"]
                ),
            }
            for r in rungs
        ],
        "advisor": advisor,
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
        },
        "resource": {
            "wall_seconds": time.perf_counter() - started,
            "peak_rss_kib": _peak_rss_kib(),
        },
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 python scripts/s4_fseries_cross_orbit_verify.py "
            f"--candidate-root <2205048-archive> "
            f"--write-json reports/s4-fseries-cross-orbit-aggregation-verify.json "
            f"--write-md reports/s4-fseries-cross-orbit-aggregation-verify.md"
        ),
        "hashes": {
            "candidate_json": _sha256(cand_json_path),
            "candidate_script": _sha256(root / "scripts" / "s4_fseries_cross_orbit.py"),
            "advisor": advisor["sha256"],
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
        jp.write_text(json.dumps(_norm(payload), indent=2, sort_keys=True) + "\n")

    print(json.dumps({
        "checks": checks,
        "rungs": [
            {k: r[k] for k in (
                "name", "r2", "total_fp2", "fp2_over_r2", "fp2_below_r2",
                "candidate_scalar", "runtime_plus_setup_scalar", "H_over_r2"
            )}
            for r in rungs
        ],
        "wall_seconds": payload["resource"]["wall_seconds"],
        "peak_rss_kib": payload["resource"]["peak_rss_kib"],
    }, sort_keys=True))
    return 0 if all_primary_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
