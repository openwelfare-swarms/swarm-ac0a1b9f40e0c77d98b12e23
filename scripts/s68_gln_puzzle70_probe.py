#!/usr/bin/env python3
"""s68: GLN -> real secp256k1 Puzzle #70 transfer probe.

Exact-arithmetic probe for the real Bitcoin Puzzle #70 instance
(secp256k1, scalar interval [2^69, 2^70)).  It tests the GLN mechanisms
that could plausibly supply a sublinear H0 aggregator or a character /
K-law transition, and records exact obstructions and controls.

No upstream snapshot is modified.  All modular arithmetic uses Python
arbitrary-precision ints.  The known scalar is used only for the public
[ t ]G = Q control, never as a solver input.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# secp256k1 public data
P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
R = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
A = 0
B = 7
G = (
    0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
    0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8,
)
Q = (
    0x90E6900A58D33393BC1097B5AED31F2E4E7CBD3E5466AF958665BC0121248483,
    0xD7319F127105F492FD15E009B103B4A83295722F28F07C95F9A5443EF8E77CE0,
)
T_HEX = "0x349b84b6431a6c4ef1"
T = int(T_HEX, 16)
RANGE = (1 << 69, 1 << 70)

# secp256k1 GLV endomorphism eigenvalue (root of x^2+x+1 mod R)
LAMBDA = 0x5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72

# Known complete factorization of R-1 (verified by multiplication + primality)
R_MINUS_1_FACTORS = [
    2**6,
    3,
    149,
    631,
    107361793816595537,
    174723607534414371449,
    341948486974166000522343609283189,
]
R_MINUS_1_PRIMES = [2, 3, 149, 631, 107361793816595537, 174723607534414371449, 341948486974166000522343609283189]

# p64 control fixture
P64 = 9223372037854778803
R64 = 9223372043186831161
P64_K_SEED = ROOT / "artifacts/pipeline-handoff/advisor/s15-p64-K-seed.json"
P64_ALIGNMENT = ROOT / "reports/s15-64bit-alignment.json"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inv(a: int, mod: int = P) -> int:
    return pow(a % mod, -1, mod)


def ec_add(Pt, Qt, p: int = P, a: int = A):
    if Pt is None:
        return Qt
    if Qt is None:
        return Pt
    x1, y1 = Pt
    x2, y2 = Qt
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if Pt == Qt:
        lam = (3 * x1 * x1 + a) * inv(2 * y1, p) % p
    else:
        lam = (y2 - y1) * inv(x2 - x1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k: int, Pt, p: int = P, a: int = A, r: int = R):
    k %= r
    out = None
    base = Pt
    while k:
        if k & 1:
            out = ec_add(out, base, p, a)
        base = ec_add(base, base, p, a)
        k >>= 1
    return out


def on_curve(Pt, p: int = P, a: int = A, b: int = B) -> bool:
    if Pt is None:
        return True
    x, y = Pt
    return (y * y - (x * x * x + a * x + b)) % p == 0


def factor_check():
    prod = 1
    for f in R_MINUS_1_FACTORS:
        prod *= f
    primes_ok = None
    sympy_version = None
    try:
        import sympy  # type: ignore

        sympy_version = sympy.__version__
        primes_ok = all(bool(sympy.isprime(q)) for q in R_MINUS_1_PRIMES)
    except Exception:
        pass
    return {
        "r_minus_1_equals_product": prod == R - 1,
        "r_minus_1": str(R - 1),
        "factors": [str(f) for f in R_MINUS_1_FACTORS],
        "prime_factors": [str(q) for q in R_MINUS_1_PRIMES],
        "sympy_version": sympy_version,
        "all_prime_factors_prime": primes_ok,
    }


def ord_r_p():
    ordv = R - 1
    for ell in R_MINUS_1_PRIMES:
        while ordv % ell == 0 and pow(P, ordv // ell, R) == 1:
            ordv //= ell
    checks = {
        "pow_p_ord_eq_1": pow(P, ordv, R) == 1,
        "no_prime_divisor_reduces": all(
            pow(P, ordv // ell, R) != 1 for ell in R_MINUS_1_PRIMES if ordv % ell == 0
        ),
        "equals_(r-1)/6": ordv == (R - 1) // 6,
    }
    return ordv, checks


def interval_order():
    """ord_{2^69}(P) for the 70-bit interval length 2^69."""
    N = 1 << 69
    # v2(P+1)=4 and P mod 32 = 15 => ord_{2^k}(P)=2^(k-4) for k>=5.
    v2_p_plus_1 = 0
    x = P + 1
    while x % 2 == 0:
        x //= 2
        v2_p_plus_1 += 1
    cand = 1 << (69 - 4)
    checks = {
        "v2_p_plus_1": v2_p_plus_1,
        "p_mod_32": P % 32,
        "pow_p_2^65_mod_2^69_eq_1": pow(P, 1 << 65, N) == 1,
        "pow_p_2^64_mod_2^69_ne_1": pow(P, 1 << 64, N) != 1,
    }
    return cand, checks


def carry_checks(ordv: int):
    out = {}
    try:
        import sympy  # type: ignore

        out["r_is_prime"] = bool(sympy.isprime(R))
        out["2^69_is_prime"] = bool(sympy.isprime(1 << 69))
    except Exception:
        out["r_is_prime"] = None
        out["2^69_is_prime"] = None
    out["r_odd"] = R % 2 == 1
    out["2^69_odd"] = (1 << 69) % 2 == 1
    out["r_prime_implies_N_prime_factor_only_itself"] = out["r_is_prime"]
    out["nonvacuous_carry_requires_1_lt_Nprime_lt_N"] = True
    out["carry_vacuous_at_N_eq_r"] = out["r_is_prime"] is True
    out["carry_even_N_eq_2^69_fails_odd_N"] = True
    # Dwork parameter with u = P mod R: ord is even, so -1 is a power of u.
    out["u_eq_p_mod_r_ord"] = str(ordv)
    out["u_ord_even"] = ordv % 2 == 0
    out["minus_one_is_power_of_u"] = pow(P, ordv // 2, R) == R - 1
    out["dwork_parameter_fails_for_u_eq_p"] = out["minus_one_is_power_of_u"]
    return out


def selector_checks():
    # p64 control
    B64 = 64**11 - 7 * R64
    Delta64 = R64 - B64
    digits64 = []
    x = Delta64
    while x:
        digits64.append(x % 64)
        x //= 64
    p64 = {
        "B": str(B64),
        "Delta": str(Delta64),
        "Delta_over_r": Delta64 / R64,
        "Delta_bits": Delta64.bit_length(),
        "base64_digits_lsd_first": digits64,
        "digit_count": len(digits64),
    }
    # secp256k1: search bases b^m mod R close to R (short strip selector)
    best = None
    for base in [2, 3, 4, 5, 6, 7, 8, 16, 32, 64]:
        for m in range(1, 257):
            rem = pow(base, m, R)
            if rem > R // 2:
                delta = R - rem
                ratio = delta / R
                if best is None or ratio < best[0]:
                    best = (ratio, base, m, delta, delta.bit_length())
    secp = {
        "best_near_r_ratio": best[0] if best else None,
        "best_near_r_base": best[1] if best else None,
        "best_near_r_exponent": best[2] if best else None,
        "best_near_r_delta_bits": best[4] if best else None,
        "search_bases": [2, 3, 4, 5, 6, 7, 8, 16, 32, 64],
        "search_exponents": "1..256",
    }
    interval = {
        "interval_size": 1 << 69,
        "r": str(R),
        "interval_over_r": (1 << 69) / R,
        "log2_interval_over_r": math.log2((1 << 69) / R),
        "2^69_mod_r": str((1 << 69) % R),
        "r_mod_2^69": str(R % (1 << 69)),
    }
    return p64, secp, interval


def weighted_tensor_checks():
    # p64 selector n(s)n(h) = 64 - 8 I(s) - 8 I(h) + I(s)I(h)
    p64_weights = sorted({64 - 8 * a - 8 * b + a * b for a in (0, 1) for b in (0, 1)})
    # secp256k1 interval indicator 1_{[2^69,2^70)}
    secp_weights = [0, 1]
    return {
        "p64_selector_weights": p64_weights,
        "p64_distinct_weights": len(p64_weights),
        "secp_interval_weights": secp_weights,
        "secp_distinct_weights": len(secp_weights),
        "new_equality_merge_beyond_weights": 0,
        "note": "WeightedTensor Comp.sum_eq merges equal weight signatures only; it does not sum E(s,h) over a root cell.",
    }


def p64_klaw_control():
    if not P64_K_SEED.exists():
        return {"available": False}
    d = json.loads(P64_K_SEED.read_text())
    p = int(d["p"])
    K = d["K"]
    F1 = [int(x) for x in d["F_seed"]]
    pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]

    def v2(f):
        return [f[i] * f[j] % p for i, j in pairs]

    def Kfull(a, b):
        out = [[0] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                tot = 0
                for m in range(6):
                    for n in range(6):
                        c = K[i][j][m][n]
                        if c:
                            tot += c * a[m] * b[n]
                out[i][j] = tot % p
        return out

    F0 = [0, 0, 1]
    M01 = Kfull(v2(F0), v2(F1))
    Fneg1 = [M01[0][j] * inv(F1[0], p) % p for j in range(3)]
    M11 = Kfull(v2(F1), v2(F1))
    F2 = [M11[i][2] for i in range(3)]
    M21 = Kfull(v2(F2), v2(F1))
    F3 = [M21[i][2] * inv(F1[2], p) % p for i in range(3)]
    M12 = Kfull(v2(F1), v2(F2))
    ok1 = all(M11[i][j] == F2[i] * F0[j] % p for i in range(3) for j in range(3))
    ok2 = all(M12[i][j] == F3[i] * Fneg1[j] % p for i in range(3) for j in range(3))
    return {
        "available": True,
        "p": str(p),
        "K_shape": [len(K), len(K[0]), len(K[0][0]), len(K[0][0][0])],
        "nonzeros": sum(1 for a in K for b in a for c in b for x in c if x % p),
        "K_F1_F1_eq_F2_tensor_F0": ok1,
        "K_F1_F2_eq_F3_tensor_Fneg1": ok2,
    }


def secp_affine_klaw():
    """Solve for a bilinear K on V(x,y,1) over secp256k1."""
    pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]

    def v2(f):
        return [f[i] * f[j] % P for i, j in pairs]

    def kron(a, b):
        return [x * y % P for x in a for y in b]

    def F(Pt):
        if Pt is None:
            return [0, 0, 1]
        return [Pt[0], Pt[1], 1]

    # deterministic samples
    import random

    rng = random.Random(68)
    M = []
    samples = 40
    for _ in range(samples):
        a = rng.randrange(1, R)
        b = rng.randrange(1, R)
        A_pt = ec_mul(a, G)
        B_pt = ec_mul(b, G)
        C_pt = ec_mul(a + b, G)
        D_pt = ec_mul(a - b, G)
        x = kron(v2(F(A_pt)), v2(F(B_pt)))
        y = [F(C_pt)[i] * F(D_pt)[j] % P for i in range(3) for j in range(3)]
        M.append(x + y)
    ncol = 36
    nrhs = 9
    row = 0
    pivots = []
    for col in range(ncol):
        piv = None
        for i in range(row, len(M)):
            if M[i][col] % P:
                piv = i
                break
        if piv is None:
            continue
        M[row], M[piv] = M[piv], M[row]
        invp = inv(M[row][col], P)
        M[row] = [(v * invp) % P for v in M[row]]
        for i in range(len(M)):
            if i != row and M[i][col] % P:
                f = M[i][col] % P
                M[i] = [(M[i][j] - f * M[row][j]) % P for j in range(ncol + nrhs)]
        pivots.append(col)
        row += 1
        if row == len(M):
            break
    inconsistent = False
    for i in range(row, len(M)):
        if any(M[i][j] % P for j in range(ncol)) and any(M[i][ncol + j] % P for j in range(nrhs)):
            inconsistent = True
            break
    # Also detect inconsistency in any row with zero x-part but nonzero y-part
    zero_x_nonzero_y = sum(
        1
        for i in range(len(M))
        if all(M[i][j] % P == 0 for j in range(ncol))
        and any(M[i][ncol + j] % P for j in range(nrhs))
    )
    return {
        "samples": samples,
        "equations": samples * 9,
        "unknowns": 9 * 36,
        "rank_per_rhs": len(pivots),
        "consistent": not inconsistent and zero_x_nonzero_y == 0,
        "zero_x_nonzero_y_rows": zero_x_nonzero_y,
        "note": "Affine F=(x,y,1) Veronese admits no constant bilinear K-law on secp256k1; the p64 normalized forms are required.",
    }


def endomorphism_checks():
    lam_ok = (LAMBDA * LAMBDA + LAMBDA + 1) % R == 0
    rows = {}
    for name, t in [("2^69", 1 << 69), ("2^70", 1 << 70), ("t", T)]:
        lt = LAMBDA * t % R
        rows[name] = {
            "lambda_t_hex": hex(lt),
            "in_interval": RANGE[0] <= lt < RANGE[1],
        }
    neg = R - T
    return {
        "lambda_satisfies_x2_plus_x_plus_1": lam_ok,
        "lambda_hex": hex(LAMBDA),
        "lambda_actions": rows,
        "negation_of_t_in_interval": RANGE[0] <= neg < RANGE[1],
        "orbit_preserves_interval": False,
    }


def gln_source_receipt():
    files_json = ROOT / "artifacts/pipeline-handoff/gln/source/FILES.json"
    if not files_json.exists():
        return {"available": False}
    d = json.loads(files_json.read_text())
    return {
        "available": True,
        "commit": d.get("commit"),
        "files_count": len(d.get("files", [])),
        "files_json_sha256": sha256_file(files_json),
        "commit_matches": d.get("commit") == "9924a353b78b2920c20fdf585ae0e302d6206451",
    }


def main() -> int:
    out = {}
    out["gln_source"] = gln_source_receipt()
    out["instance"] = {
        "p": str(P),
        "p_hex": hex(P),
        "r": str(R),
        "r_hex": hex(R),
        "a": A,
        "b": B,
        "G": [hex(G[0]), hex(G[1])],
        "Q": [hex(Q[0]), hex(Q[1])],
        "t_hex": T_HEX,
        "range": [hex(RANGE[0]), hex(RANGE[1])],
        "p_bits": P.bit_length(),
        "r_bits": R.bit_length(),
        "p_mod_4": P % 4,
        "r_mod_4": R % 4,
        "p_mod_3": P % 3,
        "r_mod_3": R % 3,
        "v2_p_minus_1": (P - 1 & -(P - 1)).bit_length() - 1,
        "v2_p_plus_1": ((P + 1) & -(P + 1)).bit_length() - 1,
        "v2_r_minus_1": ((R - 1) & -(R - 1)).bit_length() - 1,
        "gcd_p_minus_1_r": math.gcd(P - 1, R),
        "p_mod_r_hex": hex(P % R),
    }
    # public control
    tG = ec_mul(T, G)
    tp1G = ec_mul(T + 1, G)
    rG = ec_mul(R, G)
    out["public_control"] = {
        "G_on_curve": on_curve(G),
        "Q_on_curve": on_curve(Q),
        "tG_eq_Q": tG == Q,
        "t_in_range": RANGE[0] <= T < RANGE[1],
        "t_plus_1_G_ne_Q": tp1G != Q,
        "rG_is_infinity": rG is None,
    }

    out["factor_r_minus_1"] = factor_check()
    ordv, ord_checks = ord_r_p()
    out["ord_r_p"] = {
        "ord": str(ordv),
        "ord_hex": hex(ordv),
        "ord_bits": ordv.bit_length(),
        "equals_(r-1)/6": ordv == (R - 1) // 6,
        "checks": ord_checks,
        "min_qqn_bits_lower_bound": 256 * ordv,
        "min_qqn_bits_lower_bound_bit_length": (256 * ordv).bit_length(),
        "note": "For GLN Src with k=F_{p^e} and depth n, r | qq^n-1 requires ord_r(p) | e*n, so e*n >= ord_r(p).",
    }
    cand, int_checks = interval_order()
    out["interval_order"] = {
        "interval_size": 1 << 69,
        "ord_2_69_p": str(cand),
        "ord_2_69_p_hex": hex(cand),
        "ord_2_69_p_bits": cand.bit_length(),
        "checks": int_checks,
        "min_qqn_bits_lower_bound": 256 * cand,
        "min_qqn_bits_lower_bound_bit_length": (256 * cand).bit_length(),
        "note": "For a 2^69-state digit/character sum, ord_{2^69}(p)=2^65 forces e*n >= 2^65.",
    }
    out["carry"] = carry_checks(ordv)
    p64, secp, interval = selector_checks()
    out["selector"] = {"p64_control": p64, "secp256k1": secp, "interval": interval}
    out["weighted_tensor"] = weighted_tensor_checks()
    out["p64_klaw_control"] = p64_klaw_control()
    out["secp_affine_klaw"] = secp_affine_klaw()
    out["endomorphism"] = endomorphism_checks()

    # verdicts
    out["verdicts"] = {
        "gln_digit_fourier_carry": {
            "status": "Refuted for direct transfer at secp256k1",
            "reason": "r | qq^n-1 forces e*n >= ord_r(p) = (r-1)/6 ~ 2^253.4; interval forces e*n >= 2^65. Both exceed the 2^34.3 rho budget.",
        },
        "gln_gauss_jacobi_characters": {
            "status": "Refuted as speedup",
            "reason": "Splitting degree ord_r(p)=(r-1)/6; (r-1)^3 character terms; gcd(p-1,r)=1 so F_p^* characters cannot detect Z_r indices.",
        },
        "gln_weighted_tensor": {
            "status": "Exact but no new win",
            "reason": "p64 selector has 3 distinct weights; secp256k1 interval indicator has 2; no equality merge beyond weights; H0 cell sum remains.",
        },
        "gln_dwork_lefschetz": {
            "status": "Blocked",
            "reason": "No p-adic lift, B0/B1 matrices, q,Q or rank witness supplied by public secp256k1 data.",
        },
        "gln_carry_formula": {
            "status": "Refuted/vacuous at N=r",
            "reason": "r prime => only N'=1, so non-vacuous carry (1<N'<N) impossible; N=2^69 even fails odd-N hypothesis; u=p has even order so -1 is a power of u.",
        },
        "gln_teleportation": {
            "status": "Reject",
            "reason": "Target selector flattening ranks > 1 (p67 (3,5)/(3,4)); rank-one hidden-label theorem does not apply.",
        },
        "gln_planar_crossing": {
            "status": "Reject",
            "reason": "Lower bound in a thin planar four-corner model only; no construction or gate count.",
        },
        "gln_steanov_p_curvature": {
            "status": "Blocked",
            "reason": "No differential module / Obeys witness for the K-law forms.",
        },
        "gln_tensor_decomposition_cost": {
            "status": "Reject",
            "reason": "Real-valued logarithmic cost, not exact field gates.",
        },
        "gln_auxiliary_rank_cost": {
            "status": "Reject",
            "reason": "Rank-only accounting; ignores scalar multiplication, table formation and contractions.",
        },
        "p64_selector_transfer": {
            "status": "Refuted",
            "reason": "p64 Delta/r=5.49e-9 (36 bits, 6 base-64 digits); secp256k1 best near-r residue has Delta/r=1.36e-3 (247 bits); interval is 2^-187 of period.",
        },
        "affine_klaw_transfer": {
            "status": "Refuted",
            "reason": "Affine F=(x,y,1) Veronese system is inconsistent on secp256k1; normalized forms/alignment required.",
        },
        "endomorphism_interval_reduction": {
            "status": "Refuted",
            "reason": "lambda*t mod r leaves [2^69,2^70); negation also leaves it.",
        },
        "k_law_frame_lift_positive": {
            "status": "Supported (pipeline-heron s67)",
            "reason": "secp256k1 K6 exists with 48 nonzeros (16 per slice) and K-law/dual controls true; this is the positive base, not a GLN win.",
        },
    }
    out["summary"] = {
        "baseline_updates": 20958540544,
        "baseline_wall_seconds": 735.098,
        "baseline_updates_log2": math.log2(20958540544),
        "rho_budget_field_ops": 20958540544,
        "gln_fourier_interval_min_extension_degree": 1 << 65,
        "gln_fourier_group_min_extension_degree": ordv,
        "no_inspected_gln_mechanism_beats_baseline": True,
    }
    return out


if __name__ == "__main__":
    result = main()
    text = json.dumps(result, indent=2, sort_keys=True)
    print(text)
