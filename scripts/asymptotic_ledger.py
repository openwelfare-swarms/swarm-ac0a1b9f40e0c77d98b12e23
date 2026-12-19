#!/usr/bin/env python3
"""Section 3 + Fcost/Fvol assumption and exponent ledger (exact arithmetic)."""
from __future__ import annotations
import hashlib, json, platform, resource, sys, time
from pathlib import Path
from fractions import Fraction
from math import comb, gcd

ROOT = Path(__file__).resolve().parent.parent


def prime_factors(n: int) -> list[int]:
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def phi(n: int) -> int:
    out = n
    for p in prime_factors(n):
        out = out // p * (p - 1)
    return out


def sl2_mod_size(N: int) -> int:
    size = N**3
    for p in prime_factors(N):
        size = size * (p * p - 1) // (p * p)
    return size


def index_gamma0_cap_gamma1(b: int) -> int:
    N = 4 * b * b
    # In SL2(Z/N): c=0, a=d=1 mod b, ad=1 mod N => a=d^-1, d=1 mod b.
    n_d = sum(1 for d in range(N) if gcd(d, N) == 1 and d % b == 1)
    return sl2_mod_size(N) // (n_d * N)


def index_bound_rhs(b: int) -> Fraction:
    N = 4 * b * b
    prod_term = Fraction(1)
    for p in prime_factors(N):
        prod_term *= Fraction(p + 1, p)
    return Fraction(N) * prod_term * phi(b)


def main() -> int:
    start = time.perf_counter()
    # Section 3 arithmetic: exact finite checks only.
    b_table = []
    for b in range(2, 101):
        idx = index_gamma0_cap_gamma1(b)
        rhs = index_bound_rhs(b)
        assert idx <= rhs and rhs <= 6 * b**3
        if b <= 10:
            b_table.append({"b": b, "index": idx, "rhs": str(rhs), "six_b3": 6 * b**3})
    for b in range(2, 31):
        N0 = 4 * b * b
        for d in (2, 4, 6, 8):
            H = d * N0 * N0 // 24
            I0 = N0 * N0
            assert H + 1 > Fraction((d // 2) * I0, 12)

    # a=81 concrete dense/greedy counts; no asymptotic claim.
    levels = []
    for D in (1, 2, 4, 8, 16, 32):
        bD = comb(D + 80, 80)
        b2D = comb(2 * D + 80, 80)
        levels.append({
            "D": D, "b_D": str(bD), "b_2D": str(b2D),
            "dense_unknowns": str(b2D * b2D),
            "dense_unknowns_bits": (b2D * b2D).bit_length(),
            "greedy_pivot_products": str(bD * b2D * b2D),
            "greedy_pivot_products_bits": (bD * b2D * b2D).bit_length(),
        })

    report = {
        "seed": 20261218,
        "input_sha256": {
            "formal.tex": hashlib.sha256((ROOT/"artifacts/prime-field-formal-source/formal.tex").read_bytes()).hexdigest(),
            "formal-results.txt": hashlib.sha256((ROOT/"artifacts/prime-field-formal-source/formal-results.txt").read_bytes()).hexdigest(),
        },
        "section3": {
            "status": "Supported, not verified",
            "draft_claim": "theta column on Gamma1(N0); u=12*N0*|D|; I0<=N0^2; H_b=floor(d*N0^2/24)",
            "exact_derived": {
                "N0": "4 b^2",
                "discriminant_group_size": "|D|=(2b^2)^d",
                "u": "12*N0*|D| = 48 b^2 (2 b^2)^d",
                "weight": "h*u = 6*d*N0*|D|",
                "index_bound": "I0 <= N0^2 = 16 b^4 (bottom row mod N0)",
                "cutoff": "H_b = floor((2/3) d b^4)",
                "valuation_implication": "H_b+1 > h I0/12 <= H_b for I0<=N0^2 and H_b=floor((2/3)d b^4)",
            },
            "b_index_checks": b_table,
            "checks": "b=2..100: Gamma0(4b^2) cap Gamma1(b) exact index <= 4b^2 prod(1+1/p) phi(b) <= 6 b^3",
            "cutoff_checks": "b=2..30, d in {2,4,6,8}: H_b+1 > h*I0/12",
            "proved_locally": ["index formula for Gamma0(4b^2) cap Gamma1(b)", "cutoff/index arithmetic"],
            "unproved": [
                "transformation-law determinant exponent u in the draft",
                "Deligne-Rapoport VII Cor. 3.12 valuation invariance (external theorem)",
                "level-one basis/order-at-infinity contradiction mechanics",
                "Zywina Proposition 4.4 URL currently HTTP 404",
            ],
        },
        "fcost_fvol": {
            "status": "Supported, not verified",
            "Fcost_form": "2^{O(m)} (1+H+V+I)^{O_a(1)} bit operations",
            "Fcost_missing": "no explicit O_a(1) exponent, constants C/H/V/I, or per-bit operation model",
            "a81": {
                "a": 81,
                "b_D_formula": "binom(D+80,80) = O(D^80)",
                "b_2D_formula": "binom(2D+80,80) = O(D^80)",
                "dense_linear_unknowns_formula": "binom(2D+80,80)^2 = O(D^160)",
                "tensor_map_size_formula": "b_2D^2 * b_D^2 = O(D^320)",
                "greedy_laurent_formula": "b_D * b_2D^2 = O(D^240)",
                "small_level_table": levels,
            },
            "Fvol": {
                "formula": "V <= (m*d+1)^{O(l+1)} (B+1)^{O(1)}",
                "Fnorm": "w_i=(M0'/M_i)^2, H=4*m*d*(M0')^2",
                "half_lattice": "|2 z_i| <= sqrt(5*m*d)*M_i",
                "missing": [
                    "explicit constants in O(l+1) and O(1)",
                    "explicit R_j and b bounds",
                    "explicit C^b V substitution across all steps",
                ],
            },
            "Fcost_assumptions": [
                "m fixed/bounded by 1+d(l+1) in outer application",
                "fixed number of square-zero parameters c",
                "fixed polynomial evaluation cost in I+m",
                "common residue weights and input bounds R_j computable in stated cost",
                "ordinary dense arithmetic; constants C and volume factors not explicit",
            ],
        },
        "missing_tools_hypotheses": {
            "installed": ["Python 3.14.10", "python-flint 0.9.0", "SymPy 1.14.0", "Z3 5.5.0", "SageMath 10.10 CLI", "Lean 4.37.0 CLI"],
            "missing": ["Mathlib4", "nanoda_lib", "lean4export", "lean4checker"],
            "external_blocker": "Zywina URL HTTP 404; Deligne-Rapoport VII Cor. 3.12 unformalized",
        },
        "tool_versions": {"python": sys.version.split()[0], "platform": platform.platform()},
    }
    try:
        import sympy
        report["tool_versions"]["sympy"] = sympy.__version__
    except Exception:
        pass
    report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    report["wall_seconds"] = round(time.perf_counter() - start, 3)
    (ROOT / "reports/s2-asymptotic-ledger.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report["section3"]["exact_derived"], indent=2, sort_keys=True))
    print("wall_seconds", report["wall_seconds"], "peak_rss_kib", report["peak_rss_kib"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
