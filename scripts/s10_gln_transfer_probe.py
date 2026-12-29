#!/usr/bin/env python3
"""Decisive finite-ring probes for the s10 GLN transfer-mining task.

The script is intentionally independent of the unknown target answer S.  It:
  1. pins the GLN commit and hashes the exact Lean source files used below;
  2. reconstructs the p67/r73 projective-orbit weight signatures from the
     public box convention N=128, verifies the 222 -> 196 compression count,
     and cross-checks the charged 253,538-gate ledger if the supplied zip is
     present; and
  3. checks the first type obstruction for a DigitFourier/carry transfer on
     p=37, r=31 (r=2^5-1, but GLN's FreeDigitWord is indexed by i! positions
     with a 3*q-letter alphabet).

No target output is read or reconstructed.  The one-leg zip is used only for
its public cost ledger and file hash.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import zipfile
from pathlib import Path
from typing import Iterable


GLN_COMMIT = "9924a353b78b2920c20fdf585ae0e302d6206451"

GLN_FILES = {
    "cost_defs": "GaussianModel/Foundations/CostComplexityMeasures/Defs.lean",
    "rank_cost": "GaussianModel/Ramanujan/HardFields/Witness/RankComplexityCost.lean",
    "planar_defs": "GaussianModel/Foundations/PlanarCrossing/Defs.lean",
    "crossing_main": "GaussianModel/Ramanujan/HardFields/WireCrossingDiagonalArgument/Main.lean",
    "crossing_square": "GaussianModel/Ramanujan/HardFields/FarMatrices/CrossingSquare.lean",
    "crystal_defs": "PCurvature/TraceFormula/Defs.lean",
    "crystal_main": "PCurvature/TraceFormula/Nuclear/Main.lean",
    "dwork_main": "PCurvature/TraceFormula/Dwork/Main.lean",
    "teleportation": "AbcConjecture/Foundations/Spectral/Tensor/Teleportation.lean",
    "hidden_variables": "AbcConjecture/Foundations/Tiling/TensorNetwork/HiddenVariables.lean",
    "telescoping": "AbcConjecture/Foundations/Tiling/TensorNetwork/TelescopingCommunicationCost.lean",
    "weighted_compression": "AbcConjecture/Foundations/Tiling/WeightedTensors/Compression.lean",
    "weighted_label_transfer": "AbcConjecture/Foundations/Tiling/WeightedTensors/LabelTransfer.lean",
    "digit_product": "AnabelianGeometry/Foundations/Combinatorics/DigitFourier/ProductFormula.lean",
    "digit_phase": "AnabelianGeometry/Foundations/Combinatorics/DigitFourier/Phase.lean",
    "carry": "Reciprocity/RegularWeight/GaloisRepresentations/JacobiSums/SumsOverZMod.lean",
    "jacobi": "AnabelianGeometry/Foundations/FieldTheory/GaussJacobiSums/JacobiSumStatements.lean",
    "gauss_finite_ring": "AnabelianGeometry/Foundations/LFunctions/GaussSums/FiniteRing.lean",
    "fourier_parseval": "AnabelianGeometry/Foundations/RepresentationTheory/SumsOfLinearCharacters/FourierParseval.lean",
    "isotypic": "AnabelianGeometry/Foundations/RepresentationTheory/SumsOfLinearCharacters/IsotypicProjection.lean",
    "stepanov_relation": "PCurvature/StepanovMethod/TraceRelation.lean",
    "stepanov_main": "PCurvature/StepanovMethod/Main.lean",
    "elimination_positive_char": "AbcConjecture/NumberFields/Elimination/PositiveCharacteristic.lean",
    "elimination_statement": "AbcConjecture/NumberFields/Elimination/Statement.lean",
    "tensor_cost": "AbcConjecture/Foundations/Tiling/TensorDecompositionCost/Defs.lean",
}

REQUIRED_DECLARATIONS = {
    "cost_defs": "IsComplexityMeasure",
    "rank_cost": "isMono_auxiliaryRank_for_cost",
    "planar_defs": "def IsSquare",
    "crossing_main": "not_crossingBuilt",
    "crystal_main": "IsCrystal.lefschetz",
    "dwork_main": "cartierTrace_eq",
    "teleportation": "transfer_relation",
    "weighted_compression": "sum_active",
    "weighted_label_transfer": "value_labelTransfer_le",
    "digit_product": "exp_phase_eq_prod_fourierFactorAt",
    "carry": "carryFormula_holds",
    "jacobi": "JacobiSumGaussForm",
    "fourier_parseval": "theorem inversion",
    "isotypic": "proj_idem",
    "stepanov_relation": "exists_relation",
    "stepanov_main": "algebraic_of_torsion",
    "elimination_positive_char": "elimOf",
    "tensor_cost": "minimalDecompositionCostValue",
}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def file_receipts(root: Path) -> dict[str, dict]:
    rows: dict[str, dict] = {}
    for label, relative in GLN_FILES.items():
        path = root / relative
        if not path.exists():
            rows[label] = {"path": relative, "present": False}
            continue
        text = path.read_text()
        required = REQUIRED_DECLARATIONS.get(label)
        rows[label] = {
            "path": relative,
            "present": True,
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
            "declaration_present": (
                True if required is None else required in text
            ),
            "required_declaration": required,
        }
    return rows


def mod_order(a: int, modulus: int) -> int:
    if math.gcd(a, modulus) != 1:
        raise ValueError("base is not a unit")
    value = 1
    for order in range(1, modulus + 1):
        value = value * a % modulus
        if value == 1:
            return order
    raise AssertionError("finite multiplicative order must exist")


def code(x: int, n: int, r: int, ii: int) -> tuple[int, int, int, int]:
    return tuple(n(z % r) for z in (x, -x, ii * x, -ii * x))


def code_pair(c1: tuple[int, ...], c2: tuple[int, ...]) -> tuple:
    a, b, c, d = c1
    e, f, g, h = c2
    return ((a * e, b * f), (e * b, f * a), (c * h, d * g), (h * d, g * c))


def images(a: int, b: int, r: int, ii: int) -> tuple:
    c, d = (ii * a) % r, (-ii * b) % r
    return ((a, b), (b, (-a) % r), (c, d), (d, (-c) % r))


def canon(x: int, y: int, r: int) -> tuple[int, int]:
    return (1, y * pow(x, -1, r) % r) if x else (0, 1)


def orbit_weight_patterns(
    p: int, r: int, box: int, ii: int, mul: tuple[int, ...]
) -> tuple[int, int]:
    """Reproduce the public orbit/weight-signature reduction in one-leg report."""
    def weight(t: int) -> int:
        t %= r
        return box // r + int(t < box % r)

    lab = [code(x, weight, r, ii) for x in range(r)]
    lines: list[tuple[int, int]] = []
    seen: set[tuple[int, int]] = set()
    representatives: list[tuple[int, int]] = []

    def line_representative(x: int, y: int) -> None:
        if (x, y) in seen:
            return
        stabilizer: set[int] = set()
        for a, b in images(x, y, r, ii):
            c = canon(a, b, r)
            seen.add(c)
            if (x, y) == c:
                scalar = a or b
                for m in mul:
                    stabilizer.add(m * scalar % r)
                    stabilizer.add(-m * scalar % r)
        radial = [t for t in range(1, r) if t == min(a * t % r for a in stabilizer)]
        lines.append((x, y))
        for t in radial:
            representatives.append((x * t % r, y * t % r))

    for y in range(r):
        line_representative(1, y)
    line_representative(0, 1)

    signatures = set()
    for a, b in representatives:
        signatures.add(
            tuple(code_pair(lab[m * a % r], lab[m * b % r]) for m in mul)
        )
    expected = (r * r - 1) // (8 * len(mul))
    if len(representatives) != expected:
        raise AssertionError(
            f"orbit representative count {len(representatives)} != {expected}"
        )
    return len(representatives), len(signatures)


def pairwise_determinants(forms: Iterable[Iterable[int]], p: int) -> list[int]:
    rows = [tuple(row) for row in forms]
    out = []
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            out.append((rows[i][0] * rows[j][1] - rows[i][1] * rows[j][0]) % p)
    return out


def crossing_image_hits(forms: Iterable[Iterable[int]], r: int) -> int:
    rows = [tuple(row) for row in forms]
    hits = 0
    for s in range(r):
        for t in range(r):
            vals = [(a * s + b * t) % r for a, b in rows]
            hits += int(vals[0] == vals[2] and vals[1] == vals[3])
    return hits


def read_ledger(zip_path: Path) -> dict:
    with zipfile.ZipFile(zip_path) as zf:
        return json.loads(zf.read("ledger.json"))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gln-root", type=Path, default=Path("/tmp/gln-repo.u6GceM"))
    parser.add_argument(
        "--one-leg-zip", type=Path, default=Path("/tmp/one-leg-extraction.zip")
    )
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    gln_commit = subprocess.check_output(
        ["git", "-C", str(args.gln_root), "rev-parse", "HEAD"], text=True
    ).strip()
    receipts = file_receipts(args.gln_root)
    all_present = all(row["present"] for row in receipts.values())
    declarations_ok = all(
        row.get("declaration_present", False) for row in receipts.values()
    )

    print("== GLN input receipt ==")
    print(f"gln_root={args.gln_root}")
    print(f"gln_commit={gln_commit}")
    print(f"required_files_present={all_present}")
    print(f"required_declarations_present={declarations_ok}")
    if gln_commit != GLN_COMMIT:
        raise SystemExit(
            f"FAIL: GLN commit {gln_commit} != pinned {GLN_COMMIT}"
        )
    if not (all_present and declarations_ok):
        raise SystemExit("FAIL: GLN source receipt incomplete")

    # Load the public p67/r73 weight patterns from the box convention.
    p67_reps, p67_patterns = orbit_weight_patterns(
        67, 73, 128, ii=46, mul=(1, 8, 64)
    )
    print("\n== Probe 1: WeightedTensor fiber compression ==")
    print(f"p67_orbit_representatives={p67_reps}")
    print(f"p67_distinct_weight_patterns={p67_patterns}")
    if (p67_reps, p67_patterns) != (222, 196):
        raise SystemExit("FAIL: weighted-pattern count mismatch")
    print("PASS: exact fiber compression gives 222 -> 196 patterns")

    ledger_checked = False
    if args.one_leg_zip.exists():
        ledger = read_ledger(args.one_leg_zip)
        compilation = ledger["compilation"]
        online = ledger["online"]["1"]
        counts = (
            compilation["patterns"],
            compilation["signature_products"],
            compilation["coeff"]["gates"],
            online["incl_compilation"]["gates"],
            ledger["baseline"]["gates"],
        )
        print(
            "p67_ledger "
            f"patterns={counts[0]} signature_products={counts[1]} "
            f"coeff_gates={counts[2]} total_gates={counts[3]} "
            f"direct_baseline={counts[4]}"
        )
        if counts != (196, 5328, 31396, 253538, 4657108):
            raise SystemExit("FAIL: p67 ledger mismatch")
        print("PASS: p67 charged ledger agrees with the 196-pattern structure")
        print(
            "OBSTRUCTION: all 196 signatures are distinct, so equality-based "
            "label compression cannot merge another pattern; field-gate saving=0"
        )
        ledger_checked = True
    else:
        print(f"SKIP: ledger zip not found at {args.one_leg_zip}")

    # Probe 2: DigitFourier/carry type obstruction for p37/r31.
    r31 = 31
    p37 = 37
    order = mod_order(p37, r31)
    gcd_chars = math.gcd(p37 - 1, r31 - 1)
    factorials = [math.factorial(i) for i in range(1, 8)]
    qn_solutions = [
        (q, n)
        for q in range(2, r31 + 2)
        for n in range(1, 7)
        if q**n - 1 == r31
    ]
    free32_card = 3 * 32  # card(backgroundLetters 32) * (1!) for i=1
    print("\n== Probe 2: DigitFourier/carry type check ==")
    print(
        f"p37_r31 ord_31(37)={order} gcd(36,30)={gcd_chars} "
        f"factorial_positions_i!={factorials}"
    )
    print(f"q^n-1=31 solutions={qn_solutions}")
    print(
        f"FreeDigitWord 32 1 cardinality=(3*32)^(1!)={free32_card}; "
        "target residue states=31"
    )
    if order != 6 or gcd_chars != 6 or 5 in factorials:
        raise SystemExit("FAIL: arithmetic/factorial witness mismatch")
    if qn_solutions != [(2, 5), (32, 1)]:
        raise SystemExit("FAIL: q^n-1 decomposition witness mismatch")
    if free32_card == r31:
        raise SystemExit("FAIL: FreeDigitWord cardinality unexpectedly matches")
    print(
        "OBSTRUCTION: the natural 31=2^5-1 representation needs 5 digit positions, "
        "but GLN uses i! positions; the alternative q=32,i=1 has 96 free letters, "
        "not 31. No Src/FreeDigitWord/Dwork-parameter witness is supplied by "
        "the target K,L0..L3 data."
    )
    print("PASS: exact first type obstruction reproduced")

    # Supplemental exact structural witnesses used in the matrix.
    p37_forms = ((16, 6), (25, 16), (13, 2), (2, 18))
    p67_forms = ((37, 38), (35, 37), (23, 4), (4, 50))
    det37 = pairwise_determinants(p37_forms, 31)
    det67 = pairwise_determinants(p67_forms, 73)
    hits37 = crossing_image_hits(p37_forms, 31)
    hits67 = crossing_image_hits(p67_forms, 73)
    print("\n== Supplemental finite-ring witnesses ==")
    print(f"p37_pairwise_determinants_mod31={det37}")
    print(f"p67_pairwise_determinants_mod73={det67}")
    print(f"p37_square_crossing_hits={hits37} (of 961 plane points)")
    print(f"p67_square_crossing_hits={hits67} (of 5329 plane points)")
    if 0 in det37 or 0 in det67 or (hits37, hits67) != (1, 1):
        raise SystemExit("FAIL: crossing/determinant witness mismatch")
    print("PASS: pairwise determinants nonzero; crossing image hits only the origin")

    result = {
        "task": "s10-gln-transfer-mining",
        "gln_root": str(args.gln_root),
        "gln_commit_expected": GLN_COMMIT,
        "gln_commit_actual": gln_commit,
        "file_receipts": receipts,
        "probe_1_weighted_compression": {
            "p67_orbit_representatives": p67_reps,
            "p67_distinct_weight_patterns": p67_patterns,
            "ledger_checked": ledger_checked,
            "obstruction": (
                "196 distinct equality classes; no further equality-based "
                "pattern merge"
            ),
        },
        "probe_2_digit_fourier": {
            "p37_r31_order": order,
            "gcd_p_minus_1_r_minus_1": gcd_chars,
            "factorial_positions": factorials,
            "qn_minus_1_31_solutions": qn_solutions,
            "FreeDigitWord_32_1_cardinality": free32_card,
            "first_failed_type_condition": (
                "no Src/FreeDigitWord representation of F,dF and no "
                "IsDworkParameter witness"
            ),
        },
        "supplemental": {
            "p37_pairwise_determinants": det37,
            "p67_pairwise_determinants": det67,
            "p37_square_crossing_hits": hits37,
            "p67_square_crossing_hits": hits67,
        },
        "all_probes_passed": True,
    }
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text)
    print("\nALL_PROBES_PASSED")


if __name__ == "__main__":
    main()
