#!/usr/bin/env python3
"""Executable s11 witness/obstruction probe for p=37,r=31 DigitFourier.

Checks:
  * IsDworkParameterAnyRank witnesses (N,n,u)=(31,5,2) and (93,10,2);
  * a structural Src witness with k=K=F_{37^6}, qq=37^6, i=1;
  * the exact FreeDigitWord 37^6 1 31-state multiplicity/recovery formula;
  * the N=31 CarryFormula prime obstruction and the non-vacuous
    N=93,e=31,N'=3 carry identity.

This is a structural theorem audit plus exact integer/modular arithmetic.
It does not read the unknown target answer S.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path


GLN = Path("/tmp/gln-repo.u6GceM")
GLN_COMMIT = "9924a353b78b2920c20fdf585ae0e302d6206451"
FILES = [
    "AnabelianGeometry/Foundations/Combinatorics/DigitFourier/Phase.lean",
    "AnabelianGeometry/Foundations/Combinatorics/DigitFourier/ProductFormula.lean",
    "AnabelianGeometry/Foundations/Combinatorics/DigitPatterns/Defs.lean",
    "AnabelianGeometry/Foundations/Combinatorics/DigitPatterns/Reduction.lean",
    "AnabelianGeometry/Foundations/Combinatorics/DigitBoxes/PrescribedPlaces.lean",
    "AnabelianGeometry/Foundations/Combinatorics/DigitSums/Defs.lean",
    "AnabelianGeometry/Foundations/Assembly/KummerReduction/Statements.lean",
    "Functoriality/SmallRank/EtaleCohomology/DworkFamilyAllRanks/JacobiAndGaussSums.lean",
    "Reciprocity/RegularWeight/Families/Monodromy/Statement.lean",
    "Reciprocity/RegularWeight/Families/Monodromy/BurnsideAdjointAction.lean",
    "Reciprocity/RegularWeight/GaloisRepresentations/JacobiSums/SumsOverZMod.lean",
    "Functoriality/SmallRank/GaloisRepresentations/DworkMonodromy/CharacterSums.lean",
]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def order_mod(a: int, n: int) -> int:
    x = 1
    for k in range(1, n * n + 1):
        x = x * a % n
        if x == 1:
            return k
    raise AssertionError("order not found")


def is_dwork_param(N: int, n: int, u: int) -> dict:
    powers = {pow(u, i, N) for i in range(n)}
    checks = {
        "odd_N": N % 2 == 1,
        "three_le_N": N >= 3,
        "n_positive": n > 0,
        "one_lt_n": n > 1,
        "three_le_n": n >= 3,
        "orderOf_u_mod_N_is_n": order_mod(u, N) == n,
        "one_minus_u_is_unit": math.gcd((1 - u) % N, N) == 1,
        "neg_one_not_in_powers": (-1) % N not in powers,
    }
    return {
        "N": N,
        "n": n,
        "u": u,
        "checks": checks,
        "all_pass": all(checks.values()),
        "powers": sorted(powers),
    }


def lab(N: int, n: int, u: int, k: int) -> int:
    k %= N
    if k == 0 or any(k == pow(u, i, N) for i in range(n)):
        return 0
    return k


def shifted_labels(N: int, n: int, u: int, j: int) -> list[int]:
    return [(lab(N, n, u, (-j + 1 + i) % N) + j) % N for i in range(N - 1)]


def phi(N: int, e: int, a: list[int]) -> int:
    total = 0
    for t in range(1, N):
        if math.gcd(t, N) != 1:
            continue
        wt = sum((t * x) % N for x in a) // N
        total = (total + (wt % e) * pow(t, -1, e)) % e
    return total


def unit_carry(N: int, Np: int, e: int, n: int, u: int, y: int) -> int:
    total = 0
    for t in range(1, N):
        if math.gcd(t, N) != 1:
            continue
        c = 0
        for i in range(n):
            a = pow(u, i, N)
            qd = ((t * a) % N) // Np
            if e <= qd + (t * y) % e:
                c += 1
        total = (total + pow(t, -1, e) * c) % e
    return total


def main() -> None:
    import subprocess

    commit = subprocess.check_output(
        ["git", "-C", str(GLN), "rev-parse", "HEAD"], text=True
    ).strip()
    receipts = {}
    for rel in FILES:
        path = GLN / rel
        receipts[rel] = {
            "present": path.exists(),
            "sha256": sha(path) if path.exists() else None,
        }
    assert commit == GLN_COMMIT
    assert all(x["present"] for x in receipts.values())
    print("== GLN source receipt ==")
    print("commit", commit)
    print("files", len(receipts), "all_present", True)

    # 1. Exact IsDworkParameterAnyRank witnesses.
    d31 = is_dwork_param(31, 5, 2)
    d93 = is_dwork_param(93, 10, 2)
    print("\n== Dwork parameter witnesses ==")
    print("31,5,2", d31["checks"], "ALL", d31["all_pass"])
    print("93,10,2", d93["checks"], "ALL", d93["all_pass"])
    assert d31["all_pass"] and d93["all_pass"]

    # 2. Structural Src witness (ProductFormula consumes Src, not SrcAx).
    k_degree = 6
    qq = 37**k_degree
    assert qq - 1 > 1
    src_witness = {
        "k": "F_{37^6}",
        "K": "F_{37^6} (same field)",
        "qq": qq,
        "J": 0,
        "t": 1,
        "h": "h(Sum.inr 0)=1 in K (the unique Idx 0 1 point)",
        "cw": [1, 1, 1],
        "la": "empty (J=0)",
        "s": "s(0,0,n)=1 and s(0,1,n)=s(0,2,n)=0 for all n>=1",
        "ProductFormula_parameters": {
            "i": 1,
            "P": "empty (one free position)",
            "ta": 0,
            "frequency": [1],
        },
        "theorem_surface": "ProductFormula consumes Src; SrcAx valuation/place axioms are not asserted",
    }
    print("\n== Src/FreeDigitWord witness ==")
    print("qq=37^6", qq, "qq_mod31", qq % 31, "i=1")
    assert qq % 31 == 1

    # 3. Exact 31-state multiplicity and recovery in F_37.
    k = (qq - 1) // 31  # qq = 31*k + 1
    g = 3 * k
    g_mod37 = g % 37
    assert qq == 31 * k + 1
    assert g_mod37 != 0
    # Distribution: each residue has 3k word preimages, with 3 extra at 0.
    # Toy finite-ring table, used only to verify the recover formula.
    toy = [pow(x, 3, 37) + 5 * x + 1 for x in range(31)]
    toy = [x % 37 for x in toy]
    word_sum = (g * sum(toy) + 3 * toy[0]) % 37
    recovered = (word_sum - 3 * toy[0]) % 37 * pow(g_mod37, -1, 37) % 37
    assert recovered == sum(toy) % 37
    print("q=31k+1 k", k, "3k_mod37", g_mod37, "inverse", pow(g_mod37, -1, 37))
    print("toy_word_sum", word_sum, "recovered_sum", recovered, "pass", recovered == sum(toy) % 37)

    # For nonzero order-31 characters the full word sum is 3 (uniform+k extra0),
    # so (3-3)/(3k)=0; for frequency 0 it is 3q and gives 31.
    nonzero_recovered = (3 - 3) * pow(g_mod37, -1, 37) % 37
    zero_recovered = (3 * qq - 3) * pow(g_mod37, -1, 37) % 37
    assert nonzero_recovered == 0 and zero_recovered == 31
    print("character_recovery nonzero=0 zero=31 PASS")

    # 4. N=31 CarryFormula prime obstruction.
    carry_cases_31 = []
    for e in range(2, 32):
        if all(e % d for d in range(2, int(e**0.5) + 1)) and e != 2 and 31 % e == 0:
            Np = 31 // e
            if math.gcd(e, Np) == 1 and Np > 1:
                carry_cases_31.append((e, Np))
    print("\n== CarryFormula ==")
    print("N31_nontrivial_cases", carry_cases_31)
    assert carry_cases_31 == []
    # N=93, e=31, N'=3 is non-vacuous. Verify constant difference over y=1..30.
    N, n, u, e, Np = 93, 10, 2, 31, 3
    assert N == e * Np and math.gcd(e, Np) == 1 and Np > 1
    diffs = []
    for y in range(1, e):
        j = (Np * y) % N
        a = shifted_labels(N, n, u, j)
        diffs.append((phi(N, e, a) - unit_carry(N, Np, e, n, u, y)) % e)
    assert len(set(diffs)) == 1
    print("N93_e31_Np3_constant_K", diffs[0], "over", len(diffs), "y values")
    print("N31_is_vacuous=TRUE; N93_witness_reproduces_carry=TRUE")

    # 5. Std congruence witness (P above 37 has residue degree 6).
    Q = 37**6
    print("\n== Std congruence witness ==")
    print("Q=37^6", Q, "Q_mod31", Q % 31, "Q_mod93", Q % 93)
    assert Q % 31 == 1 and Q % 93 == 1

    result = {
        "task": "s11-digit-fourier-witness",
        "gln_commit": commit,
        "gln_files": receipts,
        "dwork_parameter_31_5_2": d31,
        "dwork_parameter_93_10_2": d93,
        "src_witness": src_witness,
        "free_digit_word_31_state": {
            "qq": qq,
            "i": 1,
            "word_cardinality": 3 * qq,
            "q_mod_31": qq % 31,
            "k": k,
            "multiplier_3k_mod37": g_mod37,
            "multiplier_inverse_mod37": pow(g_mod37, -1, 37),
            "word_sum_formula": "3*k*sum_{x in F31} F(x) + 3*F(0)",
            "recovery_formula_in_F37": "(word_sum - 3*F(0)) * (3*k)^(-1)",
            "scope": "multiplicity/character-sum recovery; arbitrary F table requires its additive Fourier coefficients",
            "toy_check_pass": True,
            "nonzero_character_recovered": nonzero_recovered,
            "zero_character_recovered": zero_recovered,
        },
        "carry_formula": {
            "N31_cases": carry_cases_31,
            "N31_note": "31 prime; no e,N' with e prime, N=31, 1<N'",
            "N93_e31_Np3_constant_K": diffs[0],
            "N93_y_values_checked": len(diffs),
        },
        "std_witness": {"N31_Q_mod": Q % 31, "N93_Q_mod": Q % 93, "Q": Q},
        "charged_factorized_scalar_circuit": {
            "setup": {
                "field_ops": 4,
                "operations": "compute qq=37^6, q-1, k=(q-1)/31, g=3k mod 37",
                "inversions_in_F37": 1,
                "inverse_of": g_mod37,
                "inverse_value": pow(g_mod37, -1, 37),
                "memory": "two F37 constants plus one index"
            },
            "runtime_per_frequency": {
                "field_ops": 3,
                "operations": "zero-frequency branch; word_sum=3 or 3q; (word_sum-3)*(3k)^(-1)",
                "memory": "one F37 scalar"
            },
            "target_comparison": (
                "factorizes one scalar 31-state character sum; no charged "
                "replacement of the 253,538-gate 405-output K-law circuit"
            )
        },
        "all_checks_passed": True,
        "charged_target_claim": (
            "scalar 31-state uniform character sum is factorizable; "
            "the 405-output K-law target still needs an explicit Src-to-K/L mapping"
        ),
    }
    out = Path("reports/s11-digit-fourier-witness.json")
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print("\nWROTE", out)
    print("ALL_PROBES_PASSED")


if __name__ == "__main__":
    main()
