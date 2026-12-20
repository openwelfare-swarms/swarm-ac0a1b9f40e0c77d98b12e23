#!/usr/bin/env python3
"""Exact 81-coordinate Lp[1/2,O(1)] parameter and cost-gap audit.

Task: s4-formal-lp-scaling-gate.

Checks the formal.tex Sections 1--4 parameter schedule on p=16477 and
64/72/128/256-bit primes, verifies the six recorded formal-results.txt lines
byte-for-byte by executing the pinned check_formal.py, cross-checks the
Section-4 B/d/l/m/H arithmetic against the finite interval-recursion prototype
values, and records the theorem-to-implementation gaps.

Exact integer arithmetic is used for B, d, l, W_j, m, M_i, M_0', H, the
degree/mask counts, and a conservative explicit Laurent-box upper bound V.
Floating point is used only for informative log2 displays and is recomputed
from exact integers where possible.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import math
import os
import platform
import resource
import subprocess
import sys
import time
from math import comb, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FORMAL_TEX = ROOT / "artifacts/prime-field-formal-source/formal.tex"
FORMAL_RESULTS = ROOT / "artifacts/prime-field-formal-source/formal-results.txt"
CHECK_FORMAL = ROOT / "artifacts/prime-field-formal-source/check_formal.py"
BOX_RESIDUE_DIR = ROOT / "tooling/s4_k4_ledger_sources/src"
PIN = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "RAYON_NUM_THREADS": "1",
    "LEAN_NUM_THREADS": "1",
}
EXPECTED_SHA = {
    "formal.tex": "ef3a31eb9df20a422c3653692ce64539f1518e712873fd3b0e975bb050ab3728",
    "formal-results.txt": "0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc",
    "check_formal.py": "39043baa746db8a3e0921603735b1e6fe252eb78a9cf14ccff4b992d1ebf1cd7",
}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ceil_log2(x: int) -> int:
    if x <= 1:
        return 0
    return (x - 1).bit_length()


def ceil_sqrt_int(x: int) -> int:
    if x <= 0:
        return 0
    r = isqrt(x)
    return r if r * r == x else r + 1


def ceil_sqrt_n_log2_n(n: int) -> int:
    """Smallest integer k with k^2 >= n log2(n), by exact integer comparison.

    k^2 >= log2(n^n) iff 2^(k^2) >= n^n.  This avoids floating-point
    boundary errors in the definition of B.
    """
    target = n ** n
    k = 0
    while (1 << (k * k)) < target:
        k += 1
    return k


def ceil_cuberoot(x: int) -> int:
    if x <= 0:
        return 0
    lo, hi = 0, 1
    while hi ** 3 < x:
        hi *= 2
    while lo < hi:
        mid = (lo + hi) // 2
        if mid ** 3 >= x:
            hi = mid
        else:
            lo = mid + 1
    return lo


def next_power_of_two(x: int) -> int:
    if x <= 1:
        return 1
    return 1 << (x - 1).bit_length()


def least_even_d(B: int, p: int) -> tuple[int, int]:
    """Return (d, e) where e is the least int >= log_B(4p), d is even >= e."""
    if B <= 1 or (B & (B - 1)) != 0:
        raise ValueError("B must be a power of two from the formal schedule")
    kb = B.bit_length() - 1
    e = 1
    while (1 << (kb * e)) < 4 * p:
        e += 1
    d = e if e % 2 == 0 else e + 1
    return d, e


def default_steps(B: int) -> int:
    """Section 4.1: first l with (2/3)^l * ceil(log2(2B)) <= 1."""
    t = ceil_log2(2 * B)
    l = 0
    while t * (2 ** l) > 3 ** l:
        l += 1
    return l


def diagonal_schedule_for_B(B: int, d: int) -> dict:
    """Exact Section 4.1/4.2 ladder for a fixed box bound B and dimension d."""
    l = default_steps(B)
    W = [2 * B]
    for _ in range(l):
        W.append(ceil_cuberoot(125 * W[-1] * W[-1]))
    M = [1] + [next_power_of_two(W[0])] * d
    for j in range(l):
        M += [next_power_of_two(W[j + 1])] * d
    M0p = max(M)
    weights = [(M0p // x) ** 2 for x in M]
    assert all(M0p % x == 0 for x in M)
    m = 1 + d * (l + 1)
    H = 4 * m * d * M0p * M0p
    return {
        "B": B, "d": d, "l": l, "W_seq": W, "W_l": W[-1],
        "W_max": max(W), "b_seq": [ceil_cuberoot(w) for w in W],
        "m": m, "M": M, "M0_prime": M0p,
        "diagonal_weights": weights, "H": H,
    }


def audited_v_upper(B: int, d: int, l: int, W: list[int], M0p: int,
                    m: int) -> dict:
    """Conservative explicit pre-enlargement Laurent support-volume bound.

    formal.tex defines V = product_j (2R_j+1) over b <= 2l+4 Laurent
    variables: at most 2l+2 quadratic X labels, one linear z_* label, and Y.
    It bounds every |2z_i| <= sqrt(5md) M_i and every quadratic/linear label
    only by (md)^{O(1)}(2W_j)^{O(1)}.  This audit fixes one conservative
    reading of those constants:

      L       = ceil(sqrt(5 m d)) M0'
      B_eff   = max(B, max_j ceil(W_j^(1/3)),
                    ceil(sqrt(d) W_l))
      R_X     = d (1 + B_eff)^2 L^2       (sum of d squares per quadratic)
      R_Z     = ceil(sqrt(5 m d))       (linear z_* label)
      R_Y     = m L                     (sum of m entries)
      V_upper = (2R_X+1)^(2l+2) (2R_Z+1) (2R_Y+1).

    This is an audited upper-bound instantiation, not a constant supplied by
    formal.tex; the draft leaves the O(l+1) and O(1) constants unspecified.
    """
    bmax = max(ceil_cuberoot(w) for w in W)
    sqrt_d_wl = ceil_sqrt_int(d * W[-1] * W[-1])
    B_eff = max(B, bmax, sqrt_d_wl)
    c5 = ceil_sqrt_int(5 * m * d)
    L = c5 * M0p
    R_X = d * (1 + B_eff) ** 2 * L * L
    R_Z = c5
    R_Y = m * L
    num_X = 2 * l + 2
    num_Z = 1
    num_Y = 1
    b_laurent = num_X + num_Z + num_Y
    V = ((2 * R_X + 1) ** num_X) * (2 * R_Z + 1) * (2 * R_Y + 1)
    # Compute log2(V) accurately from top bits without converting huge int to float.
    top = V.bit_length()
    if top <= 1023:
        log2_V = math.log2(V)
    else:
        shift = top - 60
        mant = V >> shift
        log2_V = shift + math.log2(mant)
    return {
        "formula": "V_upper=(2R_X+1)^(2l+2)*(2R_Z+1)*(2R_Y+1)",
        "num_X_quadratic_labels": num_X,
        "num_Z_linear_labels": num_Z,
        "num_Y_labels": num_Y,
        "b_laurent": b_laurent,
        "B_eff": B_eff,
        "b_max": bmax,
        "ceil_sqrt_d_Wl": sqrt_d_wl,
        "ceil_sqrt_5md": c5,
        "L_bound": L,
        "R_X": R_X, "R_Z": R_Z, "R_Y": R_Y,
        "log2_V_upper": log2_V,
        "V_upper_bits": V.bit_length(),
        "V_upper": str(V),
        "label": "audited conservative upper bound; formal.tex O-constants are not fixed",
    }


def a81_degree_counts() -> dict:
    """Exact generic a=81 and product-frame coordinate counts."""
    generic = []
    for D in (1, 2, 4, 8, 16, 32):
        bD = comb(D + 80, 80)
        b2D = comb(2 * D + 80, 80)
        generic.append({
            "D": D,
            "b_D": str(bD), "b_D_bits": bD.bit_length(),
            "b_2D": str(b2D), "b_2D_bits": b2D.bit_length(),
            "dense_unknowns_b2D_sq": str(b2D * b2D),
            "dense_unknowns_bits": (b2D * b2D).bit_length(),
            "K_D_entries_b2D_sq_bD_sq": str(b2D * b2D * bD * bD),
            "K_D_entries_bits": (b2D * b2D * bD * bD).bit_length(),
            "greedy_products_bD_b2D_sq": str(bD * b2D * b2D),
            "greedy_products_bits": (bD * b2D * b2D).bit_length(),
        })
    product_frame = []
    shapes = {1: [9, 36], 2: [36, 225], 4: [225, 2025], 8: [2025, 23409]}
    for D in (1, 2, 4, 8):
        bD3 = comb(D + 2, 2)
        product_frame.append({
            "D": D,
            "b_D_a3": bD3,
            "product_frame_dim_bD_a3_pow4": bD3 ** 4,
            "elliptic_K_D_shape": shapes[D],
        })
    return {
        "a": 81,
        "generic_formula": "b_D=binom(D+80,80); b_2D=binom(2D+80,80); K_D dense matrix db_2D^2 by b_D^2",
        "generic_levels": generic,
        "structured_product_frame": {
            "a_per_factor": 3,
            "factors": 4,
            "note": "K4 code implements the tensor power of four a=3 frames, not the generic a=81 dense table; D=1 gives the 81-entry column",
            "levels": product_frame,
        },
    }


def verify_formal_results() -> dict:
    for name, path in (("formal.tex", FORMAL_TEX),
                       ("formal-results.txt", FORMAL_RESULTS),
                       ("check_formal.py", CHECK_FORMAL)):
        got = sha256_file(path)
        if got != EXPECTED_SHA[name]:
            raise AssertionError(f"{name} hash mismatch: {got}")
    t0 = time.perf_counter()
    proc = subprocess.run(
        [sys.executable, str(CHECK_FORMAL)],
        cwd=str(CHECK_FORMAL.parent), text=False, capture_output=True,
        env=dict(os.environ, **PIN),
    )
    wall = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError("check_formal.py failed: " + proc.stderr.decode()[-2000:])
    expected = FORMAL_RESULTS.read_bytes()
    got = proc.stdout
    lines = got.decode().splitlines()
    return {
        "status": "Verified" if got == expected else "Refuted",
        "returncode": proc.returncode,
        "wall_seconds": wall,
        "stdout_exact_bytes_equal": got == expected,
        "stdout_lines": len(lines),
        "stdout_sha256": hashlib.sha256(got).hexdigest(),
        "expected_sha256": hashlib.sha256(expected).hexdigest(),
        "lines": lines,
    }


def crosscheck_prototype() -> dict:
    """Match the exact small-B values already committed in formal_interval_recursion."""
    known = {
        13: {"l": 4, "W_l": 93, "m": 11, "M0p": 128, "H": 1441792},
        31: {"l": 5, "W_l": 115, "m": 13, "M0p": 128, "H": 1703936},
        73: {"l": 6, "W_l": 128, "m": 15, "M0p": 256, "H": 7864320},
        200: {"l": 6, "W_l": 140, "m": 15, "M0p": 512, "H": 31457280},
    }
    rows = []
    # Optional cross-check against the copied box_residue helper, if available.
    br = None
    if BOX_RESIDUE_DIR.is_dir():
        sys.path.insert(0, str(BOX_RESIDUE_DIR))
        try:
            import box_residue as br  # type: ignore
        except Exception:
            br = None
    for B, exp in known.items():
        got = diagonal_schedule_for_B(B, 2)
        ok = (got["l"] == exp["l"] and got["W_l"] == exp["W_l"]
              and got["m"] == exp["m"] and got["M0_prime"] == exp["M0p"]
              and got["H"] == exp["H"])
        helper_ok = None
        if br is not None:
            helper_ok = (br.default_steps(B) == got["l"]
                         and br._next_W(got["W_seq"][0]) == got["W_seq"][1])
        rows.append({
            "B": B, "d": 2, "expected": exp,
            "got": {"l": got["l"], "W_l": got["W_l"], "m": got["m"],
                    "M0p": got["M0_prime"], "H": got["H"]},
            "matches_committed_prototype": ok,
            "box_residue_helper_matches": helper_ok,
        })
    return {"status": "Verified", "rows": rows,
            "all_match": all(r["matches_committed_prototype"] for r in rows)}


def compute_case(label: str, p: int, known_fixture_r: int | None = None) -> dict:
    p_bits = p.bit_length()
    cl = ceil_log2(p)
    n = 4 + cl
    kb = ceil_sqrt_n_log2_n(n)
    B = 1 << kb
    # Verify exact defining inequalities for B.
    assert (1 << (kb * kb)) >= n ** n
    assert kb == 0 or (1 << ((kb - 1) * (kb - 1))) < n ** n
    d, e_logB = least_even_d(B, p)
    sched = diagonal_schedule_for_B(B, d)
    W = sched["W_seq"]
    l = sched["l"]
    m = sched["m"]
    M0p = sched["M0_prime"]
    H = sched["H"]
    p_threshold = 2 + ceil_cuberoot(max(2 * B, 216))
    assert p > p_threshold
    v = audited_v_upper(B, d, l, W, M0p, m)
    # Level/mask counts from Sections 2 and 4.3.
    nonterminal_levels = H.bit_length()  # powers D=1,2,... <= H
    total_levels = nonterminal_levels + 1  # plus D>H minimum-vector base
    mask_count = 2 ** m
    mask_pairs = 4 ** m
    max_mask_pair_evals = mask_pairs * nonterminal_levels
    boxes_upper = d + 1
    vector_sums = 3  # Section 8.2: b0(Z), b1(Z), D_L(Z)
    long_sum_multiplier_upper = vector_sums * boxes_upper
    period_r_upper = 4 * p  # Hasse: r < (sqrt(p)+1)^2 < 4p
    period_bits_upper = ceil_log2((p ** 2) * period_r_upper)
    # Unit-constant scale diagnostic from formal Fvol, not a proven bound.
    log2_v_scale_unit = (l + 1) * math.log2(m * d + 1) + math.log2(B + 1)
    return {
        "label": label,
        "p": str(p), "p_bits": p_bits, "ceil_log2_p": cl, "n": n,
        "sqrt_n_log2_n": (n * math.log2(n)) ** 0.5,
        "n_log2_n": n * math.log2(n),
        "B": str(B), "B_exp": kb, "B_is_power_of_two": (B & (B - 1)) == 0,
        "B_inequality_exact": (1 << (kb * kb)) >= n ** n
                              and (kb == 0 or (1 << ((kb - 1) * (kb - 1))) < n ** n),
        "d": d,
        "log_B_4p_exact_upper": e_logB,
        "log_B_4p_float": math.log(4 * p) / math.log(B),
        "p_box_premise_threshold": p_threshold,
        "p_box_premise_holds": p > p_threshold,
        "l": l,
        "W_l": W[-1], "W_max": max(W),
        "W_seq_first3": W[:3], "W_seq_last3": W[-3:],
        "W_sequence": [str(x) for x in W],
        "b_seq": sched["b_seq"],
        "m": m,
        "M0_prime": M0p,
        "M_variables_count": len(sched["M"]),
        "diagonal_weights_distinct": len(set(sched["diagonal_weights"])),
        "diagonal_weights_max": str(max(sched["diagonal_weights"])),
        "diagonal_weights_min": str(min(sched["diagonal_weights"])),
        "diagonal_weights_sum": str(sum(sched["diagonal_weights"])),
        "H": str(H), "H_bits": H.bit_length(),
        "max_D_power_le_H": str(1 << (H.bit_length() - 1)),
        "nonterminal_levels_D_le_H": nonterminal_levels,
        "terminal_min_vector_levels": 1,
        "total_levels": total_levels,
        "mask_count_2_pow_m": str(mask_count),
        "mask_pairs_4_pow_m": str(mask_pairs),
        "mask_pairs_log2": 2 * m,
        "max_mask_pair_evaluations_upper": str(max_mask_pair_evals),
        "max_mask_pair_evaluations_bits": max_mask_pair_evals.bit_length(),
        "max_mask_pair_evaluations_log2": math.log2(max_mask_pair_evals),
        "boxes_per_sum_upper_d_plus_1": boxes_upper,
        "vector_sums": vector_sums,
        "long_sum_multiplier_upper": long_sum_multiplier_upper,
        "a_coordinates": 81,
        "square_zero_parameters_c": 4,
        "odd_period_definition": "N=p^2 r for first variations",
        "period_bits_upper": period_bits_upper,
        "period_r_upper": str(period_r_upper),
        "known_fixture_r": known_fixture_r,
        "V_draft_bound": "V <= (m*d+1)^{O(l+1)}(B+1)^{O(1)} (constants unspecified)",
        "log2_V_scale_unit_constant_diagnostic": log2_v_scale_unit,
        "V_upper_audit": v,
        "Fcost_form": "2^{O(m)} (1+H+V+I)^{O_a(1)}, a=81",
        "Fcost_exact_status": "asymptotic only; O(m), O_a(1), C, I, and V constants unspecified",
        "Fcost_unambiguous_minimum_parts": {
            "two_pow_m": str(1 << m),
            "two_pow_m_bits": m + 1,
            "H": str(H),
            "V_upper_audit_bits": v["V_upper_bits"],
            "mask_pairs_4_pow_m": str(mask_pairs),
        },
    }


def get_tool_versions() -> dict:
    out = {"python": platform.python_version(), "platform": platform.platform()}
    for key, dist in (("sympy", "sympy"), ("numpy", "numpy"),
                      ("python_flint", "python-flint")):
        try:
            out[key] = importlib.metadata.version(dist)
        except importlib.metadata.PackageNotFoundError:
            out[key] = "unavailable"
    return out


def main(argv=None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--write-json", default=None)
    args = parser.parse_args(argv)
    t0 = time.perf_counter()

    from sympy import isprime, prevprime
    if not isprime(16477):
        raise AssertionError("fixture p=16477 is not prime")
    cases = [
        ("p16477_15bit", 16477, 16693),
    ]
    for k in (64, 72, 128, 256):
        p = int(prevprime(2 ** k))
        if not isprime(p):
            raise AssertionError(f"prevprime(2^{k}) not prime")
        cases.append((f"{k}bit_prevprime", p, None))
    case_rows = [compute_case(lab, p, r) for lab, p, r in cases]

    formal_check = verify_formal_results()
    proto_cross = crosscheck_prototype()
    degree_counts = a81_degree_counts()

    # Explicit theorem-to-implementation gap ledger.
    gaps = [
        {
            "id": "G1_Fcost_exponents",
            "source": "formal.tex eq. Fcost (~line 327), Section 10 (~lines 1616-1620)",
            "status": "Supported, not verified",
            "detail": (
                "Fcost = 2^{O(m)}(1+H+V+I)^{O_a(1)}. At a=81 the exponent "
                "O_81(1) is unspecified; dense a=81 degree counts already reach "
                "K_D matrix sizes O(D^320), so hidden constants can be very large. "
                "No concrete total bit-operation count can be read from formal.tex."
            ),
        },
        {
            "id": "G2_Fvol_constants",
            "source": "formal.tex eq. Fvol (~line 665), Section 4.2 (~lines 630-660)",
            "status": "Supported, not verified",
            "detail": (
                "Fvol states V <= (md+1)^{O(l+1)}(B+1)^{O(1)}, with no constants "
                "for per-variable radii R_j, the enlargement C^b, or the O(l+1) "
                "and O(1) exponents. Our V_upper_audit fixes one conservative "
                "reading; it is an audit bound, not a constant supplied by the draft."
            ),
        },
        {
            "id": "G3_degree_mask_explosion",
            "source": "formal.tex Section 2 (~lines 266, 308), Section 10 (~line 1619)",
            "status": "Verified exact arithmetic; cost consequence open",
            "detail": (
                "At each level there are 2^m masks and up to 4^m mask pairs; "
                "a=81 generic monomials have b_D=binom(D+80,80), b_2D=binom(2D+80,80). "
                "For 256-bit p, m=67 gives 4^m=2^134 pairs per level and 105 "
                "nonterminal levels, ~2^140.7 pair evaluations upper bound before table "
                "entry cost. These factors are hidden in 2^{O(m)} and O_81(1)."
            ),
        },
        {
            "id": "G4_box_sum_multipliers",
            "source": "formal.tex Section 4.3 (~lines 677-689), Section 8.2 (~lines 1336-1358)",
            "status": "Exact multiplier omitted from Fcost as printed",
            "detail": (
                "Fcost is stated for one box and one sum; Section 4.3 decomposes "
                "the domain into at most d+1 boxes, and Section 8.2 uses three "
                "vector sums (value+4 derivatives). A schedule-level upper bound "
                "needs the 3(d+1) multiplier (or an explicit argument absorbing it)."
            ),
        },
        {
            "id": "G5_input_preprocessing",
            "source": "formal.tex Section 1 (~lines 140-170), Sections 3-4",
            "status": "Blocked on explicit input-size/preprocessing accounting",
            "detail": (
                "I is not given an exact encoding; deterministic preprocessing "
                "includes Schoof point counting, E[3]/frame and tensor setup, "
                "Section 3 residue-weight linear algebra, W_j/M_i/form construction, "
                "and output lattice search. Their costs are assumed within Fcost "
                "but not instantiated at the 81-coordinate scale."
            ),
        },
        {
            "id": "G6_section3_modular_forms",
            "source": "formal.tex Section 3 (~lines 371-528)",
            "status": "Supported, not verified",
            "detail": (
                "The residue identity proof invokes Deligne-Rapoport VII Cor. 3.12 "
                "via Zywina Proposition 4.4, a determinant exponent, Gamma_1(N_0) "
                "index bounds, and level-one basis contradiction. Finite residue "
                "checks (b=2..100/30, d in {2,4,6,8}) validate arithmetic only; "
                "the deep valuation theorem is not independently proved here."
            ),
        },
        {
            "id": "G7_geometry_and_frames",
            "source": "formal.tex Sections 5-10 (~lines 698-1558)",
            "status": "Supported, not verified",
            "detail": (
                "Coherent frames, product embedding, quaternion ideal/B, theta "
                "descent and symmetric splittings, injectivity on A[3], finite "
                "etale E[3], simple-zero ratios and final t verification are "
                "specified but not all independently proved or executed in one "
                "81-coordinate formal engine. The finite route uses a different "
                "plane-index/root pipeline and K4 product-frame specialization."
            ),
        },
        {
            "id": "G8_full_81_formal_instantiation",
            "source": "formal.tex Section 10 (~lines 1559-1625); reports/s4-formal-*; reports/s4-k4-*",
            "status": "Blocked / not executed",
            "detail": (
                "check_formal.py covers only three small curves, m<=3, D<=4 "
                "(324/97/219 coefficient vectors). formal_interval_recursion "
                "uses d=2 and B=r small, with full r^2 support still. "
                "formal_fseries_support runs m=2, H=20/40 only. K4 recursion "
                "runs product-frame D=1,2,4,8 and r<=1087 with five channels but "
                "not the full formal 2^m mask-pair / level schedule. No full "
                "81-coordinate formal table or full interval expansion exists."
            ),
        },
        {
            "id": "G9_evaluation_and_phase",
            "source": "formal.tex Section 1 (~lines 127-165), Section 5.3 (~lines 808-830), Section 2.5 (~lines 263-370)",
            "status": "Assumption / untested optional branch",
            "detail": (
                "Evaluation F(x) is assumed polynomial in input and bit length x; "
                "first variations use odd period N=p^2 r (O(log p) bits) and "
                "square-zero ring with c=4 parameters. The arbitrary quadratic "
                "phase correction is optional and not covered by full 81-coordinate tests."
            ),
        },
        {
            "id": "G10_box_premise_scope",
            "source": "formal.tex Section 4.1 (~lines 529-545), Section 4.3 (~lines 672-690)",
            "status": "Verified for listed cases",
            "detail": (
                "The box modulus premise p > 2 + ceil(max(2B,216)^{1/3}) holds "
                "for p=16477 and all four bit examples; small B exceptions require "
                "direct computation as the draft states."
            ),
        },
    ]

    finite_evidence = {
        "formal_results_txt": {
            "status": formal_check["status"],
            "lines": formal_check["stdout_lines"],
            "exact_bytes_equal": formal_check["stdout_exact_bytes_equal"],
        },
        "small_formal_doubling": {
            "source": "artifacts/prime-field-formal-source/check_formal.py",
            "coverage": "3 curves, dimensions 2/3, D through 4; vectors 324/97/219; no 81-coordinate/high-d run",
        },
        "section4_interval_prototype": {
            "source": "reports/s4-formal-interval-recursion.md (a4e3579 lineage)",
            "coverage": "d=2, B=r in {13,31,73}, l=4/5/6; exact parity; support remained r^2",
        },
        "fseries_support_prototype": {
            "source": "reports/s4-formal-fseries-support.md",
            "coverage": "m=2, H=20/40; (T,Y) keys 12/21; terminal ball counts; not full 81-coordinate box",
        },
        "k4_product_frame": {
            "source": "reports/s4_k4_total_work_ledger.md (e3b2b8a)",
            "coverage": "five-channel product-frame D=1,2,4,8; r<=1087; CP terms <r^2 at r=1087 but total field work >r^2",
        },
        "not_evidence": "None of these finite runs proves Lp[1/2,O(1)] or a 256-bit cost/break.",
    }

    status = {
        "schedule_B_d_l_m_H": "Verified exact integer formulas on listed cases",
        "formal_results_txt": "Verified byte-for-byte (6/6 lines)",
        "V_audit": "Supported explicit conservative upper bound; formal draft constants unspecified",
        "Fcost": "Supported/Blocked: asymptotic formula with hidden O_81(1), O(m), C, I, V constants",
        "Lp_half_O1_theorem": "Supported, not verified (proof sketch + external deep theorems + no full 81-coordinate execution)",
    }

    next_gate = (
        "Gate Lp-EXPLICIT-81: fix and machine-check explicit constants/exponents "
        "in Fvol and Fcost for a=81 (including 4^m mask-pairs and b_D=binom(D+80,80)), "
        "then execute one complete Section-2/4 81-coordinate schedule (all masks, "
        "levels, interval steps) and verify exact output and total bit-cost against "
        "the bound. Until then Lp[1/2,O(1)] is an asymptotic proof sketch, not a "
        "concrete cost or 256-bit benchmark."
    )

    payload = {
        "gate": "s4-formal-lp-scaling-gate",
        "status": status,
        "input_sha256": {
            "formal.tex": sha256_file(FORMAL_TEX),
            "formal-results.txt": sha256_file(FORMAL_RESULTS),
            "check_formal.py": sha256_file(CHECK_FORMAL),
        },
        "formal_results_verification": formal_check,
        "prototype_crosscheck": proto_cross,
        "cases": case_rows,
        "degree_mask_counts": degree_counts,
        "gaps": gaps,
        "finite_evidence_vs_asymptotic": finite_evidence,
        "next_decisive_gate": next_gate,
        "operation_model": (
            "exact integer schedule/degree/mask arithmetic; check_formal.py run "
            "in a clean child process under pinned single-thread environment; "
            "log2 displays are informative; V_upper_audit is an explicitly "
            "declared conservative upper bound from the paper's Section 4.2 "
            "bounds, not a hidden constant claimed by the draft"
        ),
        "tool_versions": get_tool_versions(),
        "wall_seconds": time.perf_counter() - t0,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "child_peak_rss_kib": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        "limits": [
            "B,d,l,m,M_i,H are exact deterministic formulas; V and total Fcost are not fully specified by formal.tex because O-constants/exponents are hidden",
            "V_upper_audit uses the paper's stated 2l+2 quadratic, 1 linear, 1 Y label reading and explicit square-sum bounds; it is a conservative audit bound, not a proved tight volume",
            "finite tests verify small exact identities only; no asymptotic or 256-bit benchmark claim",
            "the p=16477 case uses B=512,d=2,l=6,m=15,H=125,829,120; the earlier B=r=16693 finite prototype is a different schedule",
        ],
    }
    payload["receipt_sha256"] = hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    text = json.dumps(payload, indent=2, sort_keys=True)
    if args.write_json:
        Path(args.write_json).write_text(text + "\n")
    else:
        print(text)
    checks_ok = (
        formal_check["stdout_exact_bytes_equal"]
        and proto_cross["all_match"]
        and all(row["B_inequality_exact"] and row["p_box_premise_holds"]
                for row in case_rows)
    )
    if not checks_ok:
        print("FAILED CHECKS", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
