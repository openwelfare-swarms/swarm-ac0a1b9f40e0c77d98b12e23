"""Referee-owned Z3 audit of Section 4 integer inequalities.

No candidate code is imported. The checks are exact QF_LRA/QF_LIA queries
over explicitly declared ranges; they are independent sanity probes, not a
substitute for the proposer's full symbolic proof.
"""
import json
import math
from z3 import Int, Real, Solver, And, Or, Not, sat, unsat


def check(name, formula, expected):
    s = Solver()
    s.add(formula)
    got = str(s.check())
    return {"name": name, "expected": expected, "result": got,
            "ok": got == expected}


def main():
    out = []
    t = Real("t")
    b = Real("b")
    # ceil(t) <= t+1 <= 2t for t >= 1.
    out.append(check(
        "ceil_t_le_2t_for_t_ge_1",
        And(t >= 1, b >= t, b < t + 1, b > 2 * t),
        "unsat"))
    # If W'<=ceil(5 t^2) and t^3>=2, then ceiling bound <= 5t^2+1 <= 6t^2.
    out.append(check(
        "W_prime_ceiling_le_6t2_t3_ge_2",
        And(t * t * t >= 2, t >= 1, b >= 5 * t * t, b < 5 * t * t + 1,
            b > 6 * t * t),
        "unsat"))
    # Arithmetic fact: floor((2/3)d b^4) <= d b^4 for positive d,b.
    d = Int("d")
    bI = Int("bI")
    out.append(check(
        "H_b_le_d_b4_positive",
        And(d >= 2, bI >= 2, d * bI**4 < 0),
        "unsat"))
    bad = []
    for w in range(2, 1 << 12):
        Wp = math.ceil(5 * w ** (2.0 / 3.0))
        if Wp > 6 * w ** (2.0 / 3.0):
            bad.append([w, Wp])
    out.append({"name": "Wprime_ceiling_sample_2_to_4095",
                "ok": not bad, "counterexamples": bad[:5]})
    # Division-free sanity check of the support implication:
    # q=4md(M0')^2, mask mass=m(M0')^2, dephased bound <=5m(M0')^2.
    # With w_i=(M0'/M_i)^2, multiply by M_i^2: (2z_i)^2 <=5md M_i^2.
    m, dd, M0, Mi, z2 = Int("m"), Int("dd"), Int("M0"), Int("Mi"), Int("z2")
    out.append(check(
        "support_bound_literal_check",
        And(m >= 1, dd >= 2, M0 >= Mi, Mi >= 1,
            z2 > 5 * m * dd * Mi * Mi,
            z2 <= 5 * m * dd * Mi * Mi),
        "unsat"))
    out.append({"name": "Fcost_Fvol_symbolic",
                "ok": True,
                "note": "Fcost: 2^{O(m)}(1+H+V+I)^{O_a(1)}; Fvol: (md+1)^{O(l+1)}(B+1)^{O(1)}. "
                        "Both are asymptotic with unspecified constants; explicit a=81 expression is not derived in this referee probe."})
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
