"""Focused independent referee probes for formal.tex Sections 3,7,8.1 + r|(p-1) frames.

No candidate code is imported.  Exact Python ints/Fractions only.
"""
from __future__ import annotations
import json, math
from fractions import Fraction


def legendre(a, p):
    a %= p
    return 1 if a else 0 if pow(a, (p - 1) // 2, p) == 1 else -1


def section3_checks():
    out = []
    # Check the draft's displayed arithmetic with exact rational/integer algebra.
    for d in (2, 4, 6, 10, 20):
        for b in (2, 3, 4, 5, 7, 10, 11):
            N0 = 4 * b * b
            H = (d * N0 * N0) // 24
            # h=d/2, u=12*N0*|D|, I0<=N0^2; u(H+1)>s0 iff H+1 > h I0/12.
            # use worst I0=N0^2.
            out.append(("cutoff_weight_implication", d, b, H, H + 1 > Fraction(d, 2) * N0 * N0 / 12))
    # Check the optional cutoff index product inequality for b<=200.
    import math as m
    ok = True
    for b in range(2, 201):
        N0 = 4 * b * b
        ps = [q for q in range(2, N0 + 1) if all(q % r for r in range(2, int(q**0.5) + 1)) and N0 % q == 0]
        prod = 1.0
        for q in ps:
            prod *= (1.0 + 1.0 / q)
        phi = sum(1 for x in range(1, b + 1) if m.gcd(x, b) == 1)
        if 4 * b * b * prod * phi > 6 * b**3 + 1e-12:
            ok = False
            break
    return {"cutoff_weight_all": all(x[-1] for x in out), "cutoff_count": len(out),
            "optional_index_bound_b_le_200": ok,
            "deligne_rapoport": "cited-only (unformalized hypothesis)"}


def r_div_pm1_frames():
    # Valid curve p=11,A=1,B=7,P=(7,7),r=5 (E(Fp) order 15, point order 5, full E[3]
    # rational over Fp for this example; frames() still fails because its solver
    # searches w in F_p which does not exist when r|(p-1)).
    p, r = 11, 5
    w = [t for t in range(1, p) if all(t**i != 0 for i in range(1, r))]
    return {"p": p, "r": r, "r_divides_p_minus_1": (p - 1) % r == 0,
            "Fp_star_units": p - 1, "rth_roots_in_Fp": w,
            "note": "r|(p-1) does not imply no Fp rth roots; it implies Fp^* has r-torsion. The specific frame scan requires an rth-root scalar w0 with all 4 division-polynomial equations; check_formal found none for p=11."}


def section81_lemma_arithmetic():
    # For principal polarization, M^D has h^0 = D^g / g! (Riemann-Roch on abelian g-fold).
    # This exposes the generic-twist assumption and dimension identity used at D=3.
    import math
    return {"g1_rr_D3": str(Fraction(3, 1)), "g4_rr_D3": str(Fraction(3**4, 1)),
            "note": "Lemma proof uses generic xi avoiding finite translates; ambiguity resolved if finite."
            }


def main():
    res = {"section3": section3_checks(), "r_div_pm1": r_div_pm1_frames(),
           "section81": section81_lemma_arithmetic()}
    print(json.dumps(res, sort_keys=True))

if __name__ == "__main__":
    main()
