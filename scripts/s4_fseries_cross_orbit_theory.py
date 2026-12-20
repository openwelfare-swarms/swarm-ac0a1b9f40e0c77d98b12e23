#!/usr/bin/env python3
"""Exact shared-linear-map/rank conditions for Fseries cross-orbit aggregation.

Task: s4-fseries-cross-orbit-theory.

All tests use exact integer arithmetic over F_p or dual numbers F_p[eps]/eps^2.
The receipt states the orbit-sum linearization theorem, the shared-T
factorization condition, dense/CP merge and rank bounds, the advisor cost
formula, and exact negative controls.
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
from pathlib import Path

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

ROOT = Path(__file__).resolve().parent.parent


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


def _perms4() -> list[tuple[int, int, int, int]]:
    return list(itertools.permutations(range(4)))


def _outer(vs, p):
    out = [1]
    for v in vs:
        out = [(x * y) % p for x in out for y in v]
    return out


def _perm_index(idx, perm, dim):
    rest = idx
    digits = [0] * 4
    for k in range(3, -1, -1):
        digits[k] = rest % dim
        rest //= dim
    old = [digits[perm[f]] for f in range(4)]
    return ((old[0] * dim + old[1]) * dim + old[2]) * dim + old[3]


def _apply_perm_tensor(x, perm, dim, p):
    """Linear action on a 4-factor tensor of shape (dim, dim, dim, dim)."""
    out = [0] * (dim ** 4)
    for idx in range(len(out)):
        out[idx] = x[_perm_index(idx, perm, dim)] % p
    return out


def _matvec(A, x, p):
    return [sum(a * b for a, b in zip(row, x)) % p for row in A]


def _orbit_sum_4(x, dim, p):
    out = [0] * len(x)
    for perm in _perms4():
        gx = _apply_perm_tensor(x, perm, dim, p)
        out = [(a + b) % p for a, b in zip(out, gx)]
    return out


def _T_map(L, x, dim, p):
    """T(x)=sum_{g in S4} L(A_g x)."""
    out = [0] * len(L)
    for perm in _perms4():
        gx = _apply_perm_tensor(x, perm, dim, p)
        y = _matvec(L, gx, p)
        out = [(a + b) % p for a, b in zip(out, y)]
    return out


def test_shared_T_identity(p: int) -> dict:
    # The geometric j=0 label tensor has four ternary factors (D=3^4=81).
    dim = 3
    D = dim ** 4
    q = 3
    xs = [
        _outer(
            [[1 % p, 1 % p, 0], [1 % p, 0, 1 % p],
             [0, 1 % p, 1 % p], [1 % p, 1 % p, 0]],
            p,
        ),
        _outer(
            [[0, 1 % p, 1 % p], [1 % p, 0, 1 % p],
             [1 % p, 1 % p, 0], [0, 1 % p, 1 % p]],
            p,
        ),
    ]
    sum_x = [sum(x[j] for x in xs) % p for j in range(D)]
    sym_sum = _orbit_sum_4(sum_x, dim, p)
    if not any(sym_sum):
        # Add a deterministic basis vector whose orbit sum cannot cancel out.
        for i in range(D):
            basis = [0] * D
            basis[i] = 1 % p
            trial_sum = [(a + b) % p for a, b in zip(sum_x, basis)]
            trial_sym = _orbit_sum_4(trial_sum, dim, p)
            if any(trial_sym):
                xs.append(basis)
                sum_x = trial_sum
                sym_sum = trial_sym
                break
        else:
            raise AssertionError(f"could not find nonvacuous tensor for p={p}")
    j = next(i for i, v in enumerate(sym_sum) if v)
    L = [[1 if k == j else 0 for k in range(D)]]
    for row in range(1, q):
        L.append([
            ((row + 1) * (k + 1) + row * 3 + k * (k + 1)) % p
            for k in range(D)
        ])
    via_sum = _T_map(L, sum_x, dim, p)
    if not any(v % p for v in via_sum):
        # Row 0 is an exact coordinate extraction, so this is impossible.
        raise AssertionError(f"vacuous shared-T test for p={p}")
    direct = [0] * q
    for x in xs:
        y = _T_map(L, x, dim, p)
        direct = [(a + b) % p for a, b in zip(direct, y)]
    return {
        "p": p,
        "dim_per_factor": dim,
        "D": D,
        "q": q,
        "linearity_equal": direct == via_sum,
        "nonvacuous": any(v % p for v in via_sum),
        "direct_T_sum": direct,
        "T_of_sum": via_sum,
        "checked_permutations": len(_perms4()),
    }


def test_non_shared_T_fails(p: int) -> dict:
    dim = 3
    D = dim ** 4
    q = 2
    idx_a = ((0 * dim + 1) * dim + 2) * dim + 0
    idx_b = ((1 * dim + 0) * dim + 2) * dim + 0
    x1 = [0] * D
    x2 = [0] * D
    x1[idx_a] = 1 % p
    x2[idx_b] = 1 % p
    sum_x = [(a + b) % p for a, b in zip(x1, x2)]
    T1 = [[1 if k == idx_a else 0 for k in range(D)]]
    T1.append([0] * D)
    T2 = [[0] * D]
    T2.append([1 if k == idx_b else 0 for k in range(D)])
    mixed = [
        (a + b) % p
        for a, b in zip(
            _T_map(T1, x1, dim, p),
            _T_map(T2, x2, dim, p),
        )
    ]
    one_T = _T_map(T1, sum_x, dim, p)
    return {
        "p": p,
        "mixed_operator_sum": mixed,
        "single_operator_on_sum": one_T,
        "different_T_requires_separate_types": mixed != one_T,
    }


def test_nonfree_coset(p: int) -> dict:
    # Factors [v,v,w,z] give a stabilizer H of order 2; distinct orbit size 12.
    dim = 2
    x = _outer([(1, 0), (1, 0), (0, 1), (1, 1)], p)
    distinct = {}
    full_sum = [0] * 16
    for perm in _perms4():
        gx = tuple(_apply_perm_tensor(x, perm, dim, p))
        distinct.setdefault(gx, 0)
        distinct[gx] += 1
        full_sum = [(a + b) % p for a, b in zip(full_sum, gx)]
    sum_distinct = [
        sum(v[i] for v in distinct.keys()) % p for i in range(16)
    ]
    nonzero_idx = next((i for i, v in enumerate(sum_distinct) if v % p), None)
    if nonzero_idx is None:
        raise AssertionError(f"distinct orbit sum zero for p={p}")
    L = [[1 if j == nonzero_idx else 0 for j in range(16)]]
    full_L = full_sum[nonzero_idx] % p
    distinct_L = sum_distinct[nonzero_idx] % p
    distinct_counts_exact = (
        len(distinct) == 12 and all(c == 2 for c in distinct.values())
    )
    full_vector_relation = (
        full_sum == [(2 * v) % p for v in sum_distinct]
    )
    relation = distinct_counts_exact and full_vector_relation
    inv2_ok = False
    if p != 2:
        inv2 = pow(2, -1, p)
        inv2_ok = (full_L * inv2) % p == distinct_L
    return {
        "p": p,
        "orbit_size": len(distinct),
        "stabilizer_order": 2,
        "distinct_counts_all_two": distinct_counts_exact,
        "full_vector_equals_stabilizer_times_distinct": full_vector_relation,
        "distinct_point_sum": distinct_L,
        "full_group_sum": full_L,
        "full_equals_stabilizer_times_distinct": relation,
        "division_by_stabilizer_valid": p != 2,
        "coset_recovery_valid": inv2_ok if p != 2 else True,
        "p2_full_zero_but_distinct_nonzero": (
            p == 2 and full_L == 0 and distinct_L != 0
        ),
    }


def test_factor_pooling() -> dict:
    p = 3
    a = [1, 1, 0, 0]
    b = [0, 0, 1, 1]
    dot = sum(x * y for x, y in zip(a, b)) % p
    sum_a = sum(a) % p
    sum_b = sum(b) % p
    product_of_sums = (sum_a * sum_b) % p
    X1 = _outer([a, a, a, a], p)
    X2 = _outer([b, b, b, b], p)
    true_sum = [(x + y) % p for x, y in zip(X1, X2)]
    pooled = _outer(
        [[(a[i] + b[i]) % p for i in range(4)]] * 4, p
    )
    spurious_indices = [
        i for i, (t, pl) in enumerate(zip(true_sum, pooled))
        if t != pl
    ]
    # Index with first factor in a-support and remaining factors in b-support.
    # Flat-order bits: a-support 0/1, b-support 2/3.
    sample = 0 * 64 + 2 * 16 + 2 * 4 + 2
    sample_true = true_sum[sample] % p
    sample_pooled = pooled[sample] % p
    return {
        "p": p,
        "complementary_dot": dot,
        "product_of_sums": product_of_sums,
        "scalar_control_matches": dot == 0 and product_of_sums == 1,
        "tensor_true_equals_pooled": true_sum == pooled,
        "spurious_index_count": len(spurious_indices),
        "sample_index": sample,
        "sample_true": sample_true,
        "sample_pooled": sample_pooled,
        "spurious_sample": sample_true == 0 and sample_pooled != 0,
    }


def _dual_mul(a, b, p):
    return ((a[0] * b[0]) % p, (a[0] * b[1] + a[1] * b[0]) % p)


def test_zero_value_unit_derivative() -> dict:
    p = 5
    eps = (0, 1)
    one = (1, 0)
    zero = (0, 0)
    prod = one
    for f in (eps, one, one, one):
        prod = _dual_mul(prod, f, p)
    kept = prod != zero and prod[0] == 0 and prod[1] == 1
    dropped = zero
    sum_true = ((prod[0] + one[0]) % p, (prod[1] + one[1]) % p)
    sum_wrong = ((dropped[0] + one[0]) % p, (dropped[1] + one[1]) % p)
    return {
        "p": p,
        "product": prod,
        "value_zero_derivative_one": kept,
        "true_sum": sum_true,
        "zero_value_pruned_sum": sum_wrong,
        "pruning_loses_derivative": sum_true != sum_wrong,
    }


def _outer_count_dims(dims):
    mults = 0
    size = 1
    for d in dims:
        if size == 1:
            size = d
        else:
            mults += size * d
            size *= d
    return mults, size


def _mat_rank_mod(A, p):
    M = [[int(x) % p for x in row] for row in A]
    rank = 0
    if not M:
        return 0
    for col in range(len(M[0])):
        piv = next((i for i in range(rank, len(M)) if M[i][col]), None)
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        iv = pow(M[rank][col], -1, p)
        M[rank] = [(x * iv) % p for x in M[rank]]
        for i in range(len(M)):
            if i != rank and M[i][col]:
                fac = M[i][col]
                M[i] = [
                    (a - fac * b) % p
                    for a, b in zip(M[i], M[rank])
                ]
        rank += 1
    return rank


def test_cost_formula() -> dict:
    p = 7
    dims = [2, 2, 2, 2]
    D = 16
    q = 3
    k = 2
    m = 3
    left_mults, left_size = _outer_count_dims(dims)
    # Concrete left-associated outer products.
    factors = [[1, i + 1] for i in range(4)]
    acc = factors[0]
    for v in factors[1:]:
        acc = [(x * y) % p for x in acc for y in v]
    direct = _outer(factors, p)
    setup_adds = (24 - 1) * q * D
    dense_merge_adds = (m - 1) * D
    dense_T_muls = q * D
    dense_T_adds = q * (D - 1)
    type_combine_adds = (k - 1) * q
    # Concrete dense merge of m vectors in D dimensions.
    vectors = [
        [(i + j + 1) % p for j in range(D)]
        for i in range(m)
    ]
    merged = vectors[0][:]
    merge_adds_actual = 0
    for vec in vectors[1:]:
        merged = [(a + b) % p for a, b in zip(merged, vec)]
        merge_adds_actual += D
    exact_merged = [sum(v[j] for v in vectors) % p for j in range(D)]
    dense_merge_exact = (
        merged == exact_merged and merge_adds_actual == dense_merge_adds
    )
    # Concrete T = sum_g L A_g precomputation and one dense application.
    L = [
        [((r + 1) * (j + 1) + r) % p for j in range(D)]
        for r in range(q)
    ]
    T_dense = [[0] * D for _ in range(q)]
    precomp_adds_actual = 0
    for gi, perm in enumerate(_perms4()):
        LA = [[0] * D for _ in range(q)]
        for idx in range(D):
            j = _perm_index(idx, perm, dims[0])
            for r in range(q):
                LA[r][j] = L[r][idx]
        if gi == 0:
            T_dense = [row[:] for row in LA]
        else:
            for r in range(q):
                for j in range(D):
                    T_dense[r][j] = (T_dense[r][j] + LA[r][j]) % p
                    precomp_adds_actual += 1
    x = [(j + 2) % p for j in range(D)]
    out_dense = []
    apply_muls_actual = 0
    apply_adds_actual = 0
    for r in range(q):
        acc_r = 0
        for j in range(D):
            acc_r = (acc_r + T_dense[r][j] * x[j]) % p
            apply_muls_actual += 1
            if j:
                apply_adds_actual += 1
        out_dense.append(acc_r)
    out_map = _T_map(L, x, dims[0], p)
    dense_T_precompute_apply_exact = (
        precomp_adds_actual == setup_adds
        and apply_muls_actual == dense_T_muls
        and apply_adds_actual == dense_T_adds
        and out_dense == out_map
    )
    # CP rank subadditivity and equality example in 2x2 matrices.
    X1 = [[1, 0], [0, 0]]
    X2 = [[0, 0], [0, 1]]
    S = [[(a + b) % p for a, b in zip(r1, r2)]
         for r1, r2 in zip(X1, X2)]
    rank_bound = 2
    actual_rank = _mat_rank_mod(S, p)
    # Shared common factor collapses to rank 1.
    Xc1 = [[1, 0], [1, 0]]
    Xc2 = [[0, 1], [0, 1]]
    Sc = [[(a + b) % p for a, b in zip(r1, r2)]
          for r1, r2 in zip(Xc1, Xc2)]
    common_rank = _mat_rank_mod(Sc, p)
    # Concrete combination of k output vectors costs (k-1)q additions.
    type_outputs = [
        [(i + j + 1) % p for j in range(q)]
        for i in range(k)
    ]
    combined = type_outputs[0][:]
    type_adds_actual = 0
    for out in type_outputs[1:]:
        combined = [(a + b) % p for a, b in zip(combined, out)]
        type_adds_actual += q
    exact_type_sum = [sum(out[j] for out in type_outputs) % p for j in range(q)]
    type_combine_exact = (
        combined == exact_type_sum and type_adds_actual == type_combine_adds
    )
    # Break-even examples (advisor route-call units).
    break_even_true = (20 + 10) < (24 * 2 + 1)
    break_even_false = (45 + 10) < (24 * 2 + 1)
    return {
        "left_outer_mults": left_mults,
        "left_outer_formula": dims[0] * dims[1]
        + dims[0] * dims[1] * dims[2] + D,
        "left_outer_size": left_size,
        "left_outer_exact": left_mults == 28 and acc == direct,
        "setup_adds_24_matrices": setup_adds,
        "setup_adds_actual": precomp_adds_actual,
        "dense_merge_adds": dense_merge_adds,
        "dense_merge_adds_actual": merge_adds_actual,
        "dense_merge_exact": dense_merge_exact,
        "dense_T_muls": dense_T_muls,
        "dense_T_adds": dense_T_adds,
        "dense_T_muls_actual": apply_muls_actual,
        "dense_T_adds_actual": apply_adds_actual,
        "dense_T_precompute_apply_exact": dense_T_precompute_apply_exact,
        "type_combine_adds": type_combine_adds,
        "type_combine_adds_actual": type_adds_actual,
        "type_combine_exact": type_combine_exact,
        "cp_rank_bound": rank_bound,
        "cp_sum_actual_rank": actual_rank,
        "cp_rank_subadditivity_exact": actual_rank <= rank_bound,
        "cp_independent_sum_retains_rank2": actual_rank == 2,
        "common_factor_sum_rank": common_rank,
        "common_factor_collapses": common_rank == 1,
        "break_even_true_example": break_even_true,
        "break_even_false_example": break_even_false,
        "break_even_true_case": {"B": 20, "E": 10, "m": 2, "threshold": 49},
        "break_even_false_case": {"B": 45, "E": 10, "m": 2, "threshold": 49},
    }


def reconcile_actual_counts() -> dict:
    rows = []
    for r in (73, 349, 1087, 16693):
        r2 = r * r
        A = (r2 + 23) // 24
        m = A - 1
        required_entries = 24 * m + 3
        # Generic free j0: req=24, |G|=24, origin=3.
        current_fp = 874 * m + 45
        # Shared T makes the 21|G| transform-scalar charge O(1), but the
        # ebdde44 feeder still pays 15 Fp muls per required tensor entry.
        entry_formation_muls = 15 * required_entries
        # One precomputed dense map on the 81-coordinate four-ternary-factor
        # tensor with q=3 route outputs is O(1) in r.
        D81 = 3 ** 4
        q = 3
        shared_T_setup_adds = (24 - 1) * q * D81
        shared_T_apply_muls = q * D81
        shared_T_apply_adds = q * (D81 - 1)
        # Sparse merge of each orbit's 24 required entries, and dense merge
        # of all five channels (D=5*81=405).
        sparse_merge_adds = 24 * (m - 1)
        # Full 81*5 dense vector merge alternative.
        five_channel_D = 5 * D81
        five_channel_merge_adds = five_channel_D * (m - 1)
        rows.append({
            "r": r, "r2": r2, "A": A, "m": m,
            "required_entries": required_entries,
            "required_entries_equal_r2_plus_2": required_entries == r2 + 2,
            "current_ebdde_fp_muls": current_fp,
            "shared_T_entry_formation_fp_muls": entry_formation_muls,
            "shared_T_entry_formation_over_r2": entry_formation_muls / r2,
            "shared_T_setup_adds": shared_T_setup_adds,
            "shared_T_apply_muls": shared_T_apply_muls,
            "shared_T_apply_adds": shared_T_apply_adds,
            "shared_T_merge_adds_sparse": sparse_merge_adds,
            "shared_T_merge_adds_dense_5channel": five_channel_merge_adds,
            "still_above_r2": entry_formation_muls > r2,
        })
    return {
        "rows": rows,
        "all_required_entries_equal_r2_plus_2": all(
            x["required_entries_equal_r2_plus_2"] for x in rows
        ),
        "all_still_above_r2": all(x["still_above_r2"] for x in rows),
        "explanation": (
            "Shared T reduces 21|G| transform-scalar cost from 21r^2 to O(1), "
            "but the ebdde44 feeder still forms 24m+3=r^2+2 required entries at "
            "15 Fp muls each: 15(r^2+2)=15r^2+30 Fp muls, already above r^2. "
            "Sparse merge is 24(m-1) adds and dense five-channel merge is "
            "405(m-1) adds.  Shared T is necessary for exact aggregation but "
            "insufficient for sub-r^2 total work."
        ),
    }


def exceptional_cases() -> dict:
    """p19/p37 nonfree orbit counts from independent verification 782cb79."""
    source = [
        {
            "name": "canonical_p19_r13",
            "p": 19,
            "r": 13,
            "group_order": 72,
            "nonzero_histogram": {72: 1, 24: 4},
            "origin_orbits": 1,
            "evaluated_entries": 283,
            "minimal_entries": 155,
            "prior_fp_muls": 11855,
        },
        {
            "name": "larger_p37_r31",
            "p": 37,
            "r": 31,
            "group_order": 24,
            "nonzero_histogram": {24: 35, 8: 15},
            "origin_orbits": 1,
            "evaluated_entries": 2003,
            "minimal_entries": 1673,
            "prior_fp_muls": 55745,
        },
    ]
    rows = []
    for item in source:
        r2 = item["r"] ** 2
        hist = item["nonzero_histogram"]
        nonzero_points = sum(size * count for size, count in hist.items())
        total_points = nonzero_points + item["origin_orbits"]
        support_orbits = sum(hist.values()) + item["origin_orbits"]
        nonfree_hist = {
            str(size): count
            for size, count in hist.items()
            if size < item["group_order"]
        }
        stabilizers = {
            str(item["group_order"] // size): count
            for size, count in hist.items()
            if size < item["group_order"]
        }
        exact = (
            total_points == r2
            and all(item["group_order"] % size == 0 for size in hist)
            and all(
                item["p"] % (item["group_order"] // size) != 0
                for size in hist
                if size < item["group_order"]
            )
        )
        rows.append({
            "name": item["name"],
            "p": item["p"],
            "r": item["r"],
            "r2": r2,
            "group_order": item["group_order"],
            "nonzero_histogram": {str(k): v for k, v in sorted(hist.items())},
            "origin_orbits": item["origin_orbits"],
            "support_orbits": support_orbits,
            "nonzero_points": nonzero_points,
            "total_points": total_points,
            "total_equals_r2": total_points == r2,
            "nonfree_histogram": nonfree_hist,
            "stabilizer_order_histogram": stabilizers,
            "count_and_stabilizer_arithmetic_exact": exact,
            "generic_free_j0": False,
            "evaluated_entries_782cb79": item["evaluated_entries"],
            "minimal_entries_782cb79": item["minimal_entries"],
            "prior_fp_muls_782cb79": item["prior_fp_muls"],
        })
    return {
        "source": (
            "p19/p37 true orbit histograms independently verified in 782cb79 "
            "(reports/s4-symbolic-orbit-generation-verify.json)"
        ),
        "rows": rows,
        "all_arithmetic_exact": all(
            row["total_equals_r2"]
            and row["count_and_stabilizer_arithmetic_exact"]
            for row in rows
        ),
    }


def _check_formal_results() -> dict:
    art = ROOT / "artifacts" / "prime-field-formal-source"
    expected = art / "formal-results.txt"
    check = art / "check_formal.py"
    proc = subprocess.run(
        [sys.executable, str(check)], cwd=str(art), capture_output=True,
        env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                 RAYON_NUM_THREADS="1", LEAN_NUM_THREADS="1"),
    )
    exp_bytes = expected.read_bytes()
    return {
        "returncode": proc.returncode,
        "six_lines_exact": (
            proc.returncode == 0 and proc.stdout == exp_bytes
            and len(exp_bytes.splitlines()) == 6
        ),
        "line_count": len(exp_bytes.splitlines()),
        "expected_sha256": hashlib.sha256(exp_bytes).hexdigest(),
        "stdout_sha256": hashlib.sha256(proc.stdout).hexdigest(),
    }


def render_markdown(payload: dict) -> str:
    lines = [
        "# Fseries cross-orbit aggregation: shared T, rank, and cost theorem",
        "",
        f"- **Task:** `{payload['gate']}`",
        f"- **Status:** {payload['status']}",
        f"- **Answer:** {payload['answer_in_one_line']}",
        "",
        "## 1. Exact shared-linear-map condition",
        "",
        "Let a finite group `G` act linearly on a common vector space `W` by",
        "`A_g`, and let `L: W -> Y` be a linear route functional.  For a free",
        "orbit `Gx`, with representative `x`, define",
        "",
        "```",
        "T = sum_{g in G} L o A_g",
        "Y_{Gx} = sum_{g in G} L(A_g x) = T(x)",
        "```",
        "",
        "Linearity immediately gives",
        "`sum_a T(x_a) = T(sum_a x_a)`.  Thus complete tensors may be",
        "summed before applying one shared `T`; `T` must be the same linear",
        "operator for all orbits in the type.  If per-orbit operators differ,",
        "group by operator type and use separate `T_t`; the most general",
        "single-T condition on the relevant spans is `T_a = T o D_a` for",
        "known linear maps `D_a` applied before the sum.",
        "",
        "For a nonfree orbit with stabilizer `H`, the full `G`-sum counts",
        "each distinct orbit point `|H|` times.  The exact distinct-point sum",
        "is over cosets `G/H`: `T_{G/H}(x)=sum_{g in G/H} L(A_g x)`.",
        "Division by `|H|` is allowed only when `|H|` is invertible in the",
        "field; the origin and nonfree types are exceptional and must be",
        "handled separately (p19/p37 have such types).",
        "",
        "## 2. Rank and merge condition",
        "",
        "For complete tensors `S=sum_a X_a`:",
        "- Dense merge costs `(m_t-1)D` additions for `m_t` vectors",
        "  in a common `D`-dimensional space; applying `T` once costs `qD`",
        "  multiplications and `q(D-1)` additions for `q=dim Y`.",
        "- In CP form, concatenation has zero field cost and retains",
        "  `R_t=sum_a r_a` terms; `0 <= rank_CP(S) <= R_t`.  Rank need not",
        "  collapse, and compression costs extra.  A common factor can reduce",
        "  rank (tested rank 2 -> 1), but independent factors retain rank 2.",
        "- Independent factor pooling is not a linear operation on the",
        "  complete tensor: `otimes_f(sum_a v_{a,f})` creates all cross-orbit",
        "  terms, not `sum_a otimes_f v_{a,f}`.",
        "",
        "## 3. General cost formula (advisor #6238)",
        "",
        "```",
        "C = C_setup",
        "  + sum_t [ sum_{a in t} F_a + M_t + C_{T_t}(S_t) ]",
        "  + (k-1) q",
        "```",
        "",
        "`k` is the number of operator types; `C_setup` includes building the",
        "24 precomposed matrices and costs at least `23*q*D` additions",
        "(excluding composition);",
        "left-associated rank-one formation costs `d1*d2 + d1*d2*d3 + D`",
        "multiplications; dense merge/application costs are above; CP merge",
        "keeps `R_t=sum r_a` terms.  In equivalent route-call units for `m`",
        "free orbits plus origin, the break-even inequality is",
        "`B+E < 24m+1`, i.e. `E < 24m+1-B`.  In exact entry units the",
        "generic j0 origin contributes 3 entries, so the charge is `24m+3`",
        "with origin kept exceptional.  In the geometric j0 tensor, each of",
        "the four ternary factors gives `D=3^4=81` coordinates and `q=3`",
        "route outputs; keeping all five channels makes `D=5*81=405`.",
        "",
        "**Actual-count reconciliation:** shared `T` reduces the",
        "`21|G|m=21r²` transform-scalar part to `O(1)`, but the current",
        "fast evaluator still forms `24m+3 = r²+2` required entries at `15`",
        "Fp multiplications per entry: `15(r²+2) = 15r²+30`, plus merge.",
        "Therefore shared-`T` aggregation alone is still above `r²`;",
        "cross-orbit formation of `S=sum X_a` (Fseries/K4 recurrence) is",
        "required.  The table's entry-formation column is a component lower",
        "bound of the current feeder, before setup, merge, or the residual",
        "`10`-per-orbit term.",
        "",
        "| r | r² | m=(r²-1)/24 | current ebdde44 Fp muls | entry formation only | /r² |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for x in payload["actual_reconciliation"]["rows"]:
        lines.append(
            f"| {x['r']} | {x['r2']} | {x['m']} | "
            f"{x['current_ebdde_fp_muls']} | "
            f"{x['shared_T_entry_formation_fp_muls']} | "
            f"{x['shared_T_entry_formation_over_r2']:.3f} |"
        )
    lines += [
        "",
        "**Exceptional p19/p37 cases (histograms independently verified in",
        "782cb79; arithmetic rechecked here):** these are not covered by the",
        "generic free-j0 table.  p19/r13 has one free orbit of size 72 and four",
        "nonfree orbits of size 24 (stabilizer 3); p37/r31 has 35 free orbits of",
        "size 24 and 15 nonfree orbits of size 8 (stabilizer 3).  Including the",
        "origin, both partition `r²` points.  They require explicit coset sums or",
        "separate `T_t` types and belong in `E` of `B+E < 24m+1`; division by 3",
        "is valid over F19/F37, but the p2 control shows why the field must be",
        "checked.  782cb79 recorded raw evaluator entries 283/2003 vs minimal",
        "155/1673; neither is the generic free-j0 `r²+2` formula.  No executed",
        "aggregation on p19/p37 is claimed here.",
        "",
        "| case | p | r² | |G| | nonzero histogram | support orbits | nonfree (stabilizer) |",
        "|---|---:|---:|---:|---|---:|---|",
    ]
    for x in payload["exceptional_cases"]["rows"]:
        lines.append(
            f"| {x['name']} | {x['p']} | {x['r2']} | {x['group_order']} | "
            f"`{x['nonzero_histogram']}` | {x['support_orbits']} | "
            f"`{x['nonfree_histogram']}` (`{x['stabilizer_order_histogram']}`) |"
        )
    lines += [
        "",
        "## 4. Exact tests and negative controls",
        "",
        "- Shared `T` linearity checks on the exact `3^4=81`-coordinate",
        "  four-ternary-factor tensor over F3/F5/F7: all equal and nonvacuous",
        "  (`direct=via_sum`; all 24 permutations checked).  A separate",
        "  negative control confirms that two different `T` operators cannot",
        "  be combined into one shared application.",
        "- Nonfree stabilizer/coset control: p2 has orbit 12 (every distinct",
        "  point occurs twice), and full tensor = `2*distinct` in all 16",
        f"  coordinates; distinct sum `{payload['nonfree_cosets'][2]['distinct_point_sum']}`,",
        f"  full sum `{payload['nonfree_cosets'][2]['full_group_sum']}`; division by",
        "  2 fails mod 2; p3/p5 recover the coset sum and satisfy",
        "  `full = 2*distinct`.",
        "- Complementary-factor pooling over F3: dot `0`, product-of-sums `1`;",
        f"  true vs pooled tensor differ at {payload['factor_pooling']['spurious_index_count']}",
        f"  indices (sample index {payload['factor_pooling']['sample_index']}:",
        f"  true={payload['factor_pooling']['sample_true']}, pooled={payload['factor_pooling']['sample_pooled']}).",
        f"- Zero-value/unit-derivative control: product `{payload['dual_control']['product']}`;",
        "  pruning the zero value loses derivative (`true_sum` vs pruned differ).",
        f"- Rank/merge/cost tests: left-outer mults `{payload['cost_formula']['left_outer_mults']}`;",
        f"  concrete dense merge `{payload['cost_formula']['dense_merge_adds_actual']}` adds;",
        f"  precomputed `T=sum_g L A_g` setup",
        f"  `{payload['cost_formula']['setup_adds_actual']}` adds and one dense",
        f"  application `{payload['cost_formula']['dense_T_muls_actual']}` mult /",
        f"  `{payload['cost_formula']['dense_T_adds_actual']}` add (both equal the direct map);",
        f"  output-type combine `{payload['cost_formula']['type_combine_adds_actual']}` adds;",
        f"  independent CP terms retain rank `{payload['cost_formula']['cp_sum_actual_rank']}`, and a",
        f"  common factor collapses rank to `{payload['cost_formula']['common_factor_sum_rank']}`.",
        "- Break-even cases `(B,E,m)=(20,10,2)` (pass) and `(45,10,2)` (fail)",
        "  behave as required.",
        f"- p19/p37 exceptional partition arithmetic: "
        f"`{payload['exceptional_cases']['all_arithmetic_exact']}` (from",
        "  782cb79 histograms; no generic free-j0 claim for these curves).",
        f"- Formal-results exact: `{payload['formal_results']['six_lines_exact']}` "
        f"({payload['formal_results']['line_count']}/6 lines).",
        "",
        "## 5. Interface/test list for Brine",
        "",
        "1. Group orbits by identical linear operator `T_t`; one `T_t` call",
        "   per type, never per representative.",
        "2. Verify `sum_t T_t(x_a) == T_t(sum_a x_a)` on every aggregated",
        "   type before contracting; keep origin/nonfree types explicit.",
        "3. Either materialize dense `S_t` or retain CP terms and report",
        "   `R_t=sum r_a` and any extra compression cost; use actual",
        "   `rank_CP(S_t)`, not an assumed rank one.",
        "4. Charge setup + formation + merge/rank-growth + one `T_t` +",
        "   exceptional types, with the `B+E < 24m+1` (or exact `24m+3`)",
        "   gate.",
        "5. Include both negative controls before routing: complementary",
        "   factors `(1,1,0,0)/(0,0,1,1)` and zero-value/unit-derivative.",
        "6. Do not claim sub-r² until `(setup + sum F_a + merge + T)` is",
        "   actually measured below `r²`; shared `T` alone leaves",
        "   `15(r²+2)` entry-formation Fp muls and at least `24(m-1)`",
        "   sparse merge additions in the current feeder.",
        "",
        "## 6. Advisor and receipt",
        "",
        f"- Advisor response: `{payload['advisor']['evidence_path']}` "
        f"SHA-256 `{payload['advisor']['evidence_sha256']}`.",
        f"- Script: `{payload['verification_script']}`",
        f"- Command: `{payload['command']}`",
        f"- Seed: `{payload['seed']}` (deterministic); skips: `0`.",
        f"- Tool versions: Python `{payload['environment']['python']}`; "
        f"platform `{payload['environment']['platform']}`.",
        f"- Checks: `{payload['checks_summary']['passed']}/"
        f"{payload['checks_summary']['total']}` passed, "
        f"`{payload['checks_summary']['failed']}` failed, "
        f"`{payload['checks_summary']['skipped']}` skipped.",
        f"- Wall: `{payload['resource']['wall_seconds']:.3f} s`; peak RSS: "
        f"`{payload['resource']['peak_rss_kib']} KiB`.",
        f"- Formal-results SHA-256: `{payload['formal_results']['expected_sha256']}` "
        f"(stdout `{payload['formal_results']['stdout_sha256']}`).",
        "- No sub-r², Lp[1/2,O(1)], 100x, or 256-bit claim without executed",
        "  aggregation.",
        "",
    ]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write-json", default=None)
    ap.add_argument("--write-md", default=None)
    args = ap.parse_args(argv)
    started = time.perf_counter()

    shared = {p: test_shared_T_identity(p) for p in (3, 5, 7)}
    non_shared = {p: test_non_shared_T_fails(p) for p in (3, 5, 7)}
    nonfree = {p: test_nonfree_coset(p) for p in (2, 3, 5)}
    pooling = test_factor_pooling()
    dual = test_zero_value_unit_derivative()
    cost = test_cost_formula()
    reconcile = reconcile_actual_counts()
    exceptions = exceptional_cases()
    formal = _check_formal_results()

    checks = {
        "shared_T_linearity_all_fields": all(
            x["linearity_equal"] and x["nonvacuous"]
            for x in shared.values()
        ),
        "shared_T_necessary_negative_control": all(
            x["different_T_requires_separate_types"]
            for x in non_shared.values()
        ),
        "nonfree_coset_relation_all_fields": all(
            x["full_equals_stabilizer_times_distinct"]
            for x in nonfree.values()
        ),
        "p2_stabilizer_division_fails": nonfree[2][
            "p2_full_zero_but_distinct_nonzero"
        ],
        "complementary_factor_control": pooling["scalar_control_matches"]
        and not pooling["tensor_true_equals_pooled"]
        and pooling["spurious_sample"],
        "zero_value_unit_derivative_control": dual["value_zero_derivative_one"]
        and dual["pruning_loses_derivative"],
        "rank_merge_cost_formula": cost["left_outer_exact"]
        and cost["dense_merge_exact"]
        and cost["dense_T_precompute_apply_exact"]
        and cost["type_combine_exact"]
        and cost["cp_rank_subadditivity_exact"]
        and cost["cp_independent_sum_retains_rank2"]
        and cost["common_factor_collapses"]
        and cost["break_even_true_example"]
        and not cost["break_even_false_example"],
        "actual_shared_T_still_above_r2": (
            reconcile["all_required_entries_equal_r2_plus_2"]
            and reconcile["all_still_above_r2"]
        ),
        "exceptional_p19_p37_partition_exact": (
            exceptions["all_arithmetic_exact"]
            and all(not row["generic_free_j0"] for row in exceptions["rows"])
        ),
        "formal_results_exact_6_of_6": formal["six_lines_exact"],
    }
    if not all(checks.values()):
        raise AssertionError(f"check failed: {checks}")

    adv_path = ROOT / "reports" / "s4_fseries_cross_orbit_theory_advisor.txt"
    advisor = {
        "evidence_path": "reports/s4_fseries_cross_orbit_theory_advisor.txt",
        "evidence_sha256": _sha256(adv_path),
        "status": "returned_technical_recommendation",
        "summary": (
            "Advisor verified shared-T linearity, nonfree coset requirement, "
            "dense/CP cost and rank bounds, break-even B+E<24m+1, and both "
            "negative controls."
        ),
    }
    answer = (
        "A shared linear T=sum_g L A_g gives exact cross-orbit aggregation "
        "when one T is common to each orbit type (otherwise split T_t); "
        "dense merge leaves (m-1)D adds and CP rank <=sum r_a. "
        "It is needed for single-application aggregation but not sufficient "
        "for sub-r^2: forming 24m+3=r^2+2 entries costs 15(r^2+2)=15r^2+30 "
        "Fp muls in the current feeder; next target is cross-orbit Fseries/K4 "
        "formation of S=sum X_a."
    )
    payload = {
        "gate": "s4-fseries-cross-orbit-theory",
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 python scripts/s4_fseries_cross_orbit_theory.py "
            "--write-json reports/s4-fseries-cross-orbit-theory.json "
            "--write-md reports/s4_fseries_cross_orbit_theory.md"
        ),
        "seed": None,
        "deterministic": True,
        "skips": [],
        "status": (
            "Verified exact shared-T linearity on the 3^4=81-coordinate tensor, "
            "coset/stabilizer and rank/cost conditions over small fields, and "
            "p19/p37 exceptional partition arithmetic from 782cb79; Supported "
            "cost reconciliation with ebdde44/2a32939; shared T alone remains "
            "above r^2."
        ),
        "answer_in_one_line": answer,
        "checks": checks,
        "checks_summary": {
            "passed": sum(1 for v in checks.values() if v),
            "failed": sum(1 for v in checks.values() if not v),
            "total": len(checks),
            "skipped": 0,
        },
        "shared_t_identity": shared,
        "non_shared_t_control": non_shared,
        "nonfree_cosets": nonfree,
        "factor_pooling": pooling,
        "dual_control": dual,
        "cost_formula": cost,
        "actual_reconciliation": reconcile,
        "exceptional_cases": exceptions,
        "formal_results": formal,
        "advisor": advisor,
        "verification_script": "scripts/s4_fseries_cross_orbit_theory.py",
        "baseline_commits": {
            "ebdde44": "ebdde445f7dda3229ab8ede4b59abc657a0cc385",
            "2a32939": "2a3293991e44569ab78782120775f92a108a9d2f",
            "prior_independent_verify": "782cb796c1738937c53dc32f077f97a8ec3de5af",
        },
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
        },
        "resource": {
            "wall_seconds": time.perf_counter() - started,
            "peak_rss_kib": _peak_rss_kib(),
        },
        "hashes": {
            "script": _sha256(Path(__file__)),
            "advisor": _sha256(adv_path),
            "formal_results": formal["expected_sha256"],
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
        "wall_seconds": payload["resource"]["wall_seconds"],
        "peak_rss_kib": payload["resource"]["peak_rss_kib"],
        "actual_shared_T_over_r2": {
            str(x["r"]): x["shared_T_entry_formation_over_r2"]
            for x in reconcile["rows"]
        },
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
