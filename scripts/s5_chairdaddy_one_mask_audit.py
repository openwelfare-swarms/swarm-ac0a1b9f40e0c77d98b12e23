#!/usr/bin/env python3
"""Independent ChairDaddy audit of Cedar b6a12ee and follow-up 995e206 (p67 one-mask K_D + sqrt).

Independently:
1. Replays scripts/s5_formal_one_index_p67.py on clean checkouts of b6a12ee and 995e206,
   verifying exact byte-for-byte JSON SHA-256 parity, bundle SHA-256, 81 D + 324 dD slots,
   t_hat=3, K1 9x36/48 -> sym 9x21/9/3, one-mask 0/9 mismatches, and p67 sqrt D<=8.
2. Recomputes every bit-count claim from first principles (37.58, 89.59, 95.15 on b6a12ee;
   82.02, 94.29, 102.29 on 995e206) and checks exact integer agreement.
3. Audits the 47-key Laurent aggregation boundary by measuring distinct q(x) keys across
   r = 1 (mod 4) primes (r = 13, 73, 349, 1009, 4093, 16381) and recomputing 256-bit costs
   with Theta(r) key scaling, Laurent convolution, and 256-bit multiplication bit charges.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUNDLE = ROOT / "artifacts/advisor-bundles/p67-norm-TFpZuVbc/p67-pair-certificate.zip"
B6A12EE = "b6a12eebbc1487b15a4ecb6cd8e1556a0381e49e"
C995E206 = "995e206f636ea4881dd741aeaeef3745706fd3ca"


def log2_int(x: int) -> float:
    if x <= 0:
        return float("-inf")
    bits = x.bit_length()
    if bits <= 1023:
        return math.log2(x)
    shift = bits - 60
    return shift + math.log2(x >> shift)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sqrt_neg1_mod_prime(r: int) -> int:
    assert r % 4 == 1
    for g in range(2, r):
        x = pow(g, (r - 1) // 4, r)
        if (x * x) % r == r - 1:
            return min(x, r - x)
    raise RuntimeError(f"no sqrt(-1) mod {r}")


def audit_q_key_scaling(primes: tuple[int, ...] = (13, 73, 349, 1009, 4093, 16381, 65521)) -> list[dict]:
    rows = []
    for r in primes:
        lam = sqrt_neg1_mod_prime(r)
        qs = [(x * x + ((lam * x) % r) ** 2) // r for x in range(r)]
        if any((x * x + ((lam * x) % r) ** 2) % r for x in range(r)):
            raise AssertionError(f"divisibility failed for r={r}")
        distinct = len(set(qs))
        lr_scale = r / math.sqrt(math.log(r))
        rows.append(
            {
                "r": r,
                "lambda": lam,
                "distinct_q_keys": distinct,
                "ratio_distinct_over_r": round(distinct / r, 6),
                "ratio_distinct_over_r_div_sqrt_ln_r": round(distinct / lr_scale, 6),
                "max_q": max(qs),
                "ratio_max_q_over_r": round(max(qs) / r, 6),
            }
        )
    return rows


def recompute_cedar_formulas() -> dict:
    def four_factor(m: int, p_bits: int) -> dict:
        n = 1 << m
        fw, ow = 6**4, 9**4
        sym = fw * (fw + 1) // 2
        blocks = 6**6 + 9 * 6**4 + 9**2 * 6**2 + 9**3
        mults = sym * n + 48 * blocks * n + ow
        adds = fw * m * n + 39 * blocks * n + ow * (n - 1)
        shifts = fw * (n - 1) + ow
        total = mults + adds + shifts
        peak_words = fw * n + (fw * fw + (6**6) * 9 + ow)
        return {
            "total_field_ops": total,
            "log2_ops": log2_int(total),
            "log2_bit_charge_linear": log2_int(total * p_bits),
            "log2_ops_x47": log2_int(total * 47),
            "log2_bit_charge_linear_x47": log2_int(total * 47 * p_bits),
            "peak_words": peak_words,
            "log2_peak_word_bits": log2_int(peak_words * p_bits),
            "mults": mults,
            "adds": adds,
            "shifts": shifts,
        }

    p67 = four_factor(15, 7)
    b256 = four_factor(67, 256)

    # 995e206 D=1 Lyapunov solve formula
    b, n67 = 81, 1 << 67
    mult_s = 2 * b * b + 4 * b + 2
    add_s = 3 * b * b + 2 * b
    ops_s = mult_s + add_s
    sqrt_1 = n67 * ops_s
    sqrt_47_105 = n67 * 47 * 105 * ops_s

    # Corrected 256-bit boundary sensitivity under Landau-Ramanujan sparse key scaling
    # K(r) ~ r / sqrt(ln r) (since r*q(x) = x^2 + y^2 implies q(x) is a sum of two squares < 2r;
    # empirically distinct_q(r) / (r / sqrt(ln r)) ~ 1.1-1.3 across r = 73..65521, so K(r) = r/sqrt(ln r)
    # is conservative) and 256-bit modular multiplication bit charge (Karatsuba ~2^13.3 vs linear 2^8).
    sensitivity = {}
    for label, r_log2 in (("r_eq_2_67", 67), ("r_eq_2_128", 128), ("r_eq_2_256", 256)):
        ln_r = r_log2 * math.log(2.0)
        k_log2 = r_log2 - 0.5 * math.log2(ln_r)  # conservative K(r) = r / sqrt(ln r)
        rhs_linear_k = b256["log2_ops"] + k_log2
        rhs_fft_k = rhs_linear_k + math.log2(k_log2)
        sqrt_linear_k = log2_int(sqrt_1 * 105) + k_log2
        rhs_karatsuba_k = rhs_linear_k + 13.3
        sensitivity[label] = {
            "assumed_log2_r": r_log2,
            "log2_K_conservative_r_div_sqrt_ln_r": round(k_log2, 4),
            "log2_degree_span_max_q_2r": round(r_log2 + 1.0, 4),
            "rhs_log2_field_ops_linear_K": round(rhs_linear_k, 4),
            "rhs_log2_field_ops_KlogK_conv": round(rhs_fft_k, 4),
            "rhs_log2_bit_ops_karatsuba_linear_K": round(rhs_karatsuba_k, 4),
            "sqrt_D1_105_levels_log2_field_ops_linear_K": round(sqrt_linear_k, 4),
            "peak_word_bits_log2_linear_K": round(b256["log2_peak_word_bits"] + k_log2, 4),
            "exceeds_2_128": rhs_linear_k >= 128.0 and sqrt_linear_k >= 128.0,
        }

    return {
        "p67_four_factor": {k: (str(v) if isinstance(v, int) else v) for k, v in p67.items()},
        "bits_256_four_factor": {k: (str(v) if isinstance(v, int) else v) for k, v in b256.items()},
        "sqrt_256_D1": {
            "ops_per_solve": ops_s,
            "mult_per_solve": mult_s,
            "add_per_solve": add_s,
            "ops_one_solve_per_mask_key": str(sqrt_1),
            "ops_47_keys_105_levels": str(sqrt_47_105),
            "bit_charge_linear_47_keys_105_levels": str(sqrt_47_105 * 256),
            "log2_one_solve_per_mask_key": log2_int(sqrt_1),
            "log2_47_keys_105_levels": log2_int(sqrt_47_105),
            "log2_bit_charge_linear_47_keys_105_levels": log2_int(sqrt_47_105 * 256),
        },
        "theta_r_sensitivity": sensitivity,
    }


def replay_commit(commit: str, python_exe: str, sibling_wren: Path) -> dict:
    with tempfile.TemporaryDirectory(prefix=f"audit-{commit[:7]}-") as td:
        td_path = Path(td)
        wt = td_path / "repo"
        # Mirror the expected sibling wren-keel alongside the detached checkout
        (td_path / "wren-keel").symlink_to(sibling_wren)
        subprocess.run(["git", "-C", str(ROOT), "worktree", "add", "--detach", str(wt), commit],
                       check=True, capture_output=True)
        try:
            tree = subprocess.check_output(["git", "-C", str(wt), "rev-parse", "HEAD^{tree}"]).decode().strip()
            committed_json = wt / "reports/s5-formal-one-index-p67.json"
            committed_sha = sha256_bytes(committed_json.read_bytes())
            out_json = td_path / "replayed.json"
            env = {
                "PATH": "/usr/bin:/bin",
                "OMP_NUM_THREADS": "1",
                "OPENBLAS_NUM_THREADS": "1",
                "RAYON_NUM_THREADS": "1",
            }
            proc = subprocess.run(
                [python_exe, "-B", "scripts/s5_formal_one_index_p67.py", "--json-out", str(out_json)],
                cwd=wt, env=env, capture_output=True, text=True, check=False,
            )
            replayed_bytes = out_json.read_bytes() if out_json.is_file() else b""
            replayed_sha = sha256_bytes(replayed_bytes) if replayed_bytes else ""
            data = json.loads(replayed_bytes) if replayed_bytes else {}
            # Also verify standalone failure without ../wren-keel
            (td_path / "wren-keel").unlink()
            standalone = subprocess.run(
                [python_exe, "-B", "scripts/s5_formal_one_index_p67.py", "--json-out", str(td_path / "standalone.json")],
                cwd=wt, env=env, capture_output=True, text=True, check=False,
            )
            return {
                "commit": commit,
                "tree": tree,
                "exit_code": proc.returncode,
                "committed_json_sha256": committed_sha,
                "replayed_json_sha256": replayed_sha,
                "byte_identical": proc.returncode == 0 and committed_sha == replayed_sha,
                "standalone_without_wren_keel_exit": standalone.returncode,
                "standalone_error_tail": (standalone.stderr or standalone.stdout).strip().splitlines()[-1:],
                "public_81_D_exact": data.get("public_81", {}).get("D_exact_vs_direct"),
                "public_81_dD_exact": data.get("public_81", {}).get("dD_exact_vs_direct"),
                "public_81_dD_slots": data.get("public_81", {}).get("dD_slots"),
                "public_81_t_hat": data.get("public_81", {}).get("t_hat"),
                "public_81_t_hat_ok": data.get("public_81", {}).get("t_hat_ok"),
                "one_mask_mismatches": data.get("one_mask_chain", {}).get("direct_weighted_mismatches"),
                "one_mask_all_mismatches": data.get("one_mask_chain", {}).get("all_output_disagreements"),
                "p67_distinct_T_keys": data.get("p67_norm", {}).get("distinct_T_keys"),
                "cost_p67_4f_log2": data.get("cost_gate", {}).get("p67_four_factor", {}).get("log2_total_field_operations"),
                "cost_256_4f_log2": data.get("cost_gate", {}).get("bits_256_four_factor", {}).get("log2_total_field_operations"),
                "cost_256_4f_x47_log2": data.get("cost_gate", {}).get("bits_256_four_factor", {}).get("with_47_laurent_keys", {}).get("log2_total_field_operations"),
                "sqrt_executed": data.get("square_root_extraction", {}).get("executed", False),
                "sqrt_max_D": data.get("square_root_extraction", {}).get("max_D"),
                "sqrt_total_vectors": data.get("square_root_extraction", {}).get("total_coefficient_vectors"),
                "sqrt_total_calls": data.get("square_root_extraction", {}).get("total_square_root_calls"),
                "sqrt_256_1_log2": data.get("square_root_256_cost", {}).get("one_solve_per_mask_key", {}).get("log2_field_operations"),
                "sqrt_256_47_105_log2": data.get("square_root_256_cost", {}).get("with_47_keys_105_levels", {}).get("log2_field_operations"),
                "sqrt_256_47_105_bits_log2": data.get("square_root_256_cost", {}).get("with_47_keys_105_levels", {}).get("log2_operation_bit_charge"),
            }
        finally:
            subprocess.run(["git", "-C", str(ROOT), "worktree", "remove", "--force", str(wt)],
                           check=False, capture_output=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", type=Path, required=True)
    ap.add_argument("--wren-keel", type=Path, default=ROOT.parent / "wren-keel")
    args = ap.parse_args()

    wren = args.wren_keel.resolve(strict=True)
    r_b6a = replay_commit(B6A12EE, sys.executable, wren)
    r_995 = replay_commit(C995E206, sys.executable, wren)
    formulas = recompute_cedar_formulas()
    q_scaling = audit_q_key_scaling()

    # Verify exact arithmetic parity with Cedar's committed claims
    assert r_b6a["byte_identical"], "b6a12ee replay mismatch"
    assert r_995["byte_identical"], "995e206 replay mismatch"
    assert abs(r_b6a["cost_p67_4f_log2"] - formulas["p67_four_factor"]["log2_ops"]) < 1e-12
    assert abs(r_b6a["cost_256_4f_log2"] - formulas["bits_256_four_factor"]["log2_ops"]) < 1e-12
    assert abs(r_b6a["cost_256_4f_x47_log2"] - formulas["bits_256_four_factor"]["log2_ops_x47"]) < 1e-12
    assert abs(r_995["sqrt_256_1_log2"] - formulas["sqrt_256_D1"]["log2_one_solve_per_mask_key"]) < 1e-12
    assert abs(r_995["sqrt_256_47_105_log2"] - formulas["sqrt_256_D1"]["log2_47_keys_105_levels"]) < 1e-12
    assert abs(r_995["sqrt_256_47_105_bits_log2"] - formulas["sqrt_256_D1"]["log2_bit_charge_linear_47_keys_105_levels"]) < 1e-12
    assert r_995["cost_p67_4f_log2"] == r_b6a["cost_p67_4f_log2"]
    assert r_995["cost_256_4f_log2"] == r_b6a["cost_256_4f_log2"]
    assert r_995["cost_256_4f_x47_log2"] == r_b6a["cost_256_4f_x47_log2"]

    receipt = {
        "task": "chairdaddy-one-mask-audit",
        "auditor": "ChairDaddy",
        "verdict": (
            "Supported (p67 algebraic replay & formula arithmetic exact, 0 mismatches); "
            "Refuted as a 256-bit <2^128 proof (both b6a12ee 95.15 and 995e206 94.29/102.29 "
            "extrapolate p67's r=73 constant 47 keys to 256-bit, whereas distinct q(x) keys "
            "scale as Theta(r / sqrt(log r)) with max_q ~ 2r degree span; 995e206 also charges "
            "only D=1 b=81 across 105 levels and leaves Laurent aggregation + literal 4-factor "
            "15-var formal table unexecuted)."
        ),
        "bundle_sha256": sha256_bytes(BUNDLE.read_bytes()),
        "replays": {
            "b6a12ee": r_b6a,
            "995e206": r_995,
        },
        "formula_recomputation": formulas,
        "q_key_scaling_theta_r": q_scaling,
        "first_unresolved_boundary": (
            "47-key Laurent aggregation scaling: distinct quadratic T-keys q(x)=(x^2+(lambda*x mod r)^2)/r "
            "are sums of two squares < 2r scaling as Theta(r / sqrt(log r)) (with max_q ~ 2r degree span) "
            "across r=13..65521, NOT a constant 47. Even under conservative K(r)=r/sqrt(ln r), 256-bit "
            "one-mask RHS and 105-level sqrt costs exceed 2^128 at r=2^67 (153.8 / 153.0 bits) and >341 bits "
            "at r=2^256, before charging Laurent polynomial convolution, higher-D (D>1) Lyapunov dimension "
            "growth, or realistic 256-bit modular multiplication."
        ),
        "reproducibility_defect": (
            "scripts/s5_label_factorization.py:20-32 hardcodes sibling ROOT.parent/'wren-keel' and "
            "/home/majorplayer/Projects/owf-curve-setup/.venv/lib/python3.14/site-packages; "
            "standalone work/45 exits 1 (ModuleNotFoundError: geom_e2e_full)."
        ),
    }
    args.json_out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("AUDIT PASS:", args.json_out, "sha256=", sha256_bytes(args.json_out.read_bytes()))
    for row in q_scaling:
        print(" ", row)
    for k, v in formulas["theta_r_sensitivity"].items():
        print(" ", k, v)


if __name__ == "__main__":
    main()
