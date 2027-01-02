#!/usr/bin/env python3
"""Explicit public-input pipeline for Puzzle #70 and the p64 finite-ring path.

The orchestrator is deliberately a thin composition layer.  Each heavy stage
runs in its own process and returns a JSON receipt; the verifier receives only
public curve data, the public interval and the recovered scalar.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
VERIFY = SCRIPTS / "verify_public_scalar.py"
INTERVAL_SOURCE = SCRIPTS / "s24_puzzle70_interval.c"
ORBIT_ENDPOINT_SOURCE = SCRIPTS / "pipeline_orbit_endpoint_interval.c"
ORBIT_FULL_SOURCE = SCRIPTS / "pipeline_orbit_interval.c"
PLAIN_AFFINE_SOURCE = SCRIPTS / "pipeline_plain_affine_interval.c"
S60_WRAPPER = SCRIPTS / "s60_quad_endomorphism_orbit_rho.py"
P64_BACKEND = SCRIPTS / "p64_finite_ring_backend.py"
S67_BACKEND = SCRIPTS / "s67_secp256k1_algebraic.py"
S67_VERIFIER = SCRIPTS / "verify_s67_405.py"

# secp256k1 public data; the scalar is intentionally absent from this module.
SECP_P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
SECP_A = 0
SECP_B = 7
SECP_R = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
SECP_G = (
    0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
    0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8,
)
SECP_Q = (
    0x90E6900A58D33393BC1097B5AED31F2E4E7CBD3E5466AF958665BC0121248483,
    0xD7319F127105F492FD15E009B103B4A83295722F28F07C95F9A5443EF8E77CE0,
)
SECP_RANGE = (1 << 69, 1 << 70)

P64_P = 9223372037854778803
P64_R = 9223372043186831161
P64_POINT = (2956600822393573338, 6122711628536858124)
P64_RHO_BASELINE = {
    "name": "matched plain 64-bit rho reference",
    "steps": 1_138_695_161,
    "wall_seconds": 193.7089865,
}


def digest_json(value) -> str:
    payload = json.dumps(
        value, sort_keys=True, separators=(",", ":"), default=str
    ).encode()
    return hashlib.sha256(payload).hexdigest()


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_child(command: list[str], timeout: float | None = None) -> dict:
    started = time.perf_counter()
    proc = subprocess.run(
        command,
        capture_output=True,
        text=True,
        timeout=timeout,
        cwd=ROOT,
        env={
            **os.environ,
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "RAYON_NUM_THREADS": "1",
            "LEAN_NUM_THREADS": "1",
        },
    )
    wall = time.perf_counter() - started
    return {
        "command": command,
        "returncode": proc.returncode,
        "stdout": proc.stdout,
        "stderr": proc.stderr,
        "wall_seconds": wall,
    }


def compile_interval(backend: str, dpbits: int) -> Path:
    out = ROOT / ".run"
    out.mkdir(exist_ok=True)
    if backend == "plain-s24":
        source = INTERVAL_SOURCE
        binary = out / f"s24_puzzle70_interval_dp{dpbits}"
        defines = [f"-DDPBITS={dpbits}"]
    elif backend == "orbit-endpoint":
        source = ORBIT_ENDPOINT_SOURCE
        binary = out / "pipeline_orbit_endpoint_interval"
        defines = []
    elif backend == "orbit-full":
        source = ORBIT_FULL_SOURCE
        binary = out / "pipeline_orbit_interval"
        defines = []
    elif backend == "plain-affine":
        source = PLAIN_AFFINE_SOURCE
        binary = out / "pipeline_plain_affine_interval"
        defines = []
    else:
        raise ValueError(("unknown interval backend", backend))
    if (
        not binary.exists()
        or binary.stat().st_mtime < source.stat().st_mtime
    ):
        run = run_child(
            [
                "cc",
                "-O3",
                "-march=native",
                "-pthread",
                *defines,
                str(source),
                "-o",
                str(binary),
            ],
            timeout=30,
        )
        if run["returncode"]:
            raise RuntimeError(run["stderr"])
    return binary


def run_interval(timeout: float, dpbits: int, backend: str) -> dict:
    public = {
        "p": hex(SECP_P),
        "a": SECP_A,
        "b": SECP_B,
        "G": [hex(SECP_G[0]), hex(SECP_G[1])],
        "Q": [hex(SECP_Q[0]), hex(SECP_Q[1])],
        "range": [hex(SECP_RANGE[0]), hex(SECP_RANGE[1])],
        "dpbits": 16 if backend != "plain-s24" else dpbits,
        "backend": backend,
        "known_scalar_passed_to_solver": False,
    }
    binary = compile_interval(backend, dpbits)
    child = run_child([str(binary), str(timeout)], timeout=timeout + 30)
    fields = {}
    for token in child["stdout"].split():
        if "=" in token:
            key, value = token.split("=", 1)
            fields[key] = value
    found = fields.get("found") == "1"
    t_hat = int(fields["hex"], 16) if found else None
    if t_hat is None and fields.get("t_hex"):
        t_hat = int(fields["t_hex"], 16)
    updates = int(fields.get("updates", "0"))
    dps = int(fields.get("dps", "0"))
    orbit_group_adds = 3 * dps if backend != "plain-s24" else 0
    return {
        "stage": "collision_backend",
        "method": {
            "plain-s24": "plain diagnosed-point interval collision walk",
            "orbit-endpoint": (
                "interval walk with 24-element endomorphism-orbit "
                "canonicalization at distinguished endpoints"
            ),
            "orbit-full": (
                "interval walk with 24-element endomorphism-orbit "
                "canonicalization at every state"
            ),
            "plain-affine": (
                "plain affine interval walk matched to the endpoint-orbit "
                "backend parameters"
            ),
        }[backend],
        "public_inputs": public,
        "public_input_sha256": digest_json(public),
        "binary_sha256": sha256_file(binary),
        "backend": backend,
        "dpbits": 16 if backend != "plain-s24" else dpbits,
        "found": found,
        "t_hat": t_hat,
        "t_hat_hex": hex(t_hat) if t_hat is not None else None,
        "updates": updates,
        "updates_per_second": float(
            fields.get(
                "updates_per_second",
                updates / max(child["wall_seconds"], 1e-9),
            )
        ),
        "dps": dps,
        "orbit_hits": int(fields.get("orbit_hits", "0")),
        "rejected_hits": int(fields.get("rejected", "0")),
        "extra_orbit_group_adds_at_dp": orbit_group_adds,
        "group_add_charge": updates + orbit_group_adds,
        "wall_seconds": float(fields.get("wall", child["wall_seconds"])),
        "process_wall_seconds": child["wall_seconds"],
        "stdout": child["stdout"].strip(),
        "stderr": child["stderr"].strip(),
        "returncode": child["returncode"],
    }


def verify_secp(t_hat: int) -> dict:
    public = {
        "p": SECP_P,
        "a": SECP_A,
        "b": SECP_B,
        "gx": SECP_G[0],
        "gy": SECP_G[1],
        "qx": SECP_Q[0],
        "qy": SECP_Q[1],
        "lo": SECP_RANGE[0],
        "hi": SECP_RANGE[1],
        "r": SECP_R,
    }
    tmp = ROOT / ".run" / "puzzle70_public.json"
    tmp.parent.mkdir(exist_ok=True)
    tmp.write_text(json.dumps(public, sort_keys=True, indent=2) + "\n")
    child = run_child(
        [
            sys.executable,
            "-B",
            str(VERIFY),
            "--public-json",
            str(tmp),
            "--t",
            str(t_hat),
        ],
        timeout=30,
    )
    if child["returncode"] not in (0, 1) or not child["stdout"].strip():
        raise RuntimeError(child["stderr"])
    result = json.loads(child["stdout"])
    result["process_wall_seconds"] = child["wall_seconds"]
    result["public_json_path"] = str(tmp)
    result["public_json_sha256"] = sha256_file(tmp)
    return result


def run_fresh64(seed: int, max_steps: int, timeout: float) -> dict:
    child = run_child(
        [
            sys.executable,
            "-B",
            str(S60_WRAPPER),
            "--seed",
            str(seed),
            "--max-steps",
            str(max_steps),
            "--timeout",
            str(timeout),
        ],
        timeout=timeout + 30,
    )
    if child["returncode"]:
        raise RuntimeError(child["stderr"])
    result = json.loads(child["stdout"])
    result["process_wall_seconds"] = child["wall_seconds"]
    if result.get("found"):
        public_input = result["public_input"]
        tmp = ROOT / ".run" / f"fresh64_public_seed{seed}.json"
        tmp.parent.mkdir(exist_ok=True)
        tmp.write_text(
            json.dumps(public_input, sort_keys=True, indent=2) + "\n"
        )
        verified = run_child(
            [
                sys.executable,
                "-B",
                str(VERIFY),
                "--p",
                str(public_input["p"]),
                "--a",
                "0",
                "--b",
                "2",
                "--gx",
                str(public_input["P"][0]),
                "--gy",
                str(public_input["P"][1]),
                "--qx",
                str(public_input["Q"][0]),
                "--qy",
                str(public_input["Q"][1]),
                "--lo",
                "0",
                "--hi",
                str(P64_R),
                "--r",
                str(public_input["r"]),
                "--t",
                str(result["t_hat"]),
            ],
            timeout=30,
        )
        if verified["returncode"] not in (0, 1) or not verified["stdout"].strip():
            raise RuntimeError(verified["stderr"])
        result["independent_verifier"] = json.loads(verified["stdout"])
        result["independent_verifier"]["public_json_path"] = str(tmp)
        result["independent_verifier"]["public_json_sha256"] = sha256_file(tmp)
    return result


def run_p64_backend(timeout: float) -> dict:
    child = run_child(
        [
            sys.executable,
            "-B",
            str(P64_BACKEND),
            "--run-p67-control",
        ],
        timeout=timeout,
    )
    if child["returncode"]:
        raise RuntimeError(child["stderr"])
    result = json.loads(child["stdout"])
    result["process_wall_seconds"] = child["wall_seconds"]
    return result


def run_s67_backend(timeout: float) -> dict:
    """Run the public secp256k1 algebraic diagnosis in its own process."""
    tmp_json = ROOT / ".run" / "s67-secp256k1-algebraic-stage.json"
    child = run_child(
        [
            sys.executable,
            "-B",
            str(S67_BACKEND),
            "--json-out",
            str(tmp_json),
        ],
        timeout=timeout,
    )
    if child["returncode"]:
        raise RuntimeError(child["stderr"] or child["stdout"])
    result = json.loads(tmp_json.read_text())
    result["process_wall_seconds"] = child["wall_seconds"]
    verifier_input = {
        "public_inputs": result["public_inputs"],
        "plane_coordinates": result["public_plane_point_405"]["plane_coordinates"],
        "claimed_outputs": result["public_plane_point_405"]["outputs"],
    }
    verifier_input_path = ROOT / ".run" / "s67-public-405-verifier-input.json"
    verifier_input_path.write_text(
        json.dumps(verifier_input, sort_keys=True, indent=2) + "\n"
    )
    verified = run_child(
        [
            sys.executable,
            "-B",
            str(S67_VERIFIER),
            "--input-json",
            str(verifier_input_path),
        ],
        timeout=30,
    )
    if verified["returncode"] not in (0, 1) or not verified["stdout"].strip():
        raise RuntimeError(verified["stderr"])
    result["public_405_verifier"] = json.loads(verified["stdout"])
    result["public_405_verifier"]["input_path"] = str(verifier_input_path)
    result["public_405_verifier"]["input_sha256"] = sha256_file(
        verifier_input_path
    )
    return result


def stage_ledger(
    collision: dict | None,
    fresh64: dict | None,
    p64: dict | None,
    s67: dict | None = None,
) -> list:
    stages = [
        {
            "name": "public_instance_load",
            "active": True,
            "inputs": {
                "curve": "secp256k1",
                "range": [hex(x) for x in SECP_RANGE],
                "known_scalar_passed_to_solver": False,
            },
        },
        {
            "name": "frame_row_provider",
            "active": bool(p64),
            "provider": "p64 finite-ring K-law frame/tangent Lucas recurrence" if p64 else "collision backend does not use it",
            "charge": (
                p64.get("public_point_405", {}).get("frame_provider_charge")
                if p64
                else None
            ),
        },
        {
            "name": "collision_backend",
            "active": collision is not None,
            "result": collision,
        },
        {
            "name": "algebraic_backend",
            "active": p64 is not None,
            "components": p64.get("components") if p64 else [],
            "result": p64,
        },
        {
            "name": "secp256k1_algebraic_backend",
            "active": s67 is not None,
            "task": "s67-puzzle70-secp256k1-algebraic",
            "public_405_verified": (
                bool(
                    s67.get("public_405_verifier", {}).get("passed")
                )
                if s67
                else False
            ),
            "scalar_recovery_claimed": (
                bool(s67.get("scalar_recovery", {}).get("found"))
                if s67
                else False
            ),
            "result": s67,
        },
        {
            "name": "readout",
            "active": True,
            "collision_scalar": collision.get("t_hat_hex") if collision else None,
            "finite_ring_405": (
                p64.get("public_point_405", {}).get("outputs")
                if p64
                else None
            ),
            "p64_charged_ledger": (
                p64.get("p64_ledger") if p64 else None
            ),
            "secp256k1_algebraic_405_sha256": (
                s67.get("public_plane_point_405", {}).get("output_sha256")
                if s67
                else None
            ),
        },
        {
            "name": "independent_verifier",
            "active": collision is not None,
            "fresh64_verifier": fresh64,
        },
        {
            "name": "ledger_receipt",
            "active": True,
        },
    ]
    return stages


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--collision-timeout", type=float, default=7200.0)
    parser.add_argument("--dpbits", type=int, default=16)
    parser.add_argument(
        "--backend",
        choices=(
            "orbit-endpoint",
            "orbit-full",
            "plain-affine",
            "plain-s24",
        ),
        default="plain-affine",
    )
    parser.add_argument("--skip-collision", action="store_true")
    parser.add_argument("--collision-json", type=Path)
    parser.add_argument("--fresh64-seed", type=int)
    parser.add_argument("--fresh64-max-steps", type=int, default=556_003)
    parser.add_argument("--fresh64-timeout", type=float, default=90.0)
    parser.add_argument("--run-p64", action="store_true")
    parser.add_argument("--p64-timeout", type=float, default=600.0)
    parser.add_argument("--run-s67", action="store_true")
    parser.add_argument("--s67-timeout", type=float, default=120.0)
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    collision = None
    if args.collision_json:
        collision = json.loads(args.collision_json.read_text())
    elif not args.skip_collision:
        collision = run_interval(
            args.collision_timeout, args.dpbits, args.backend
        )

    verification = None
    if collision and collision.get("found"):
        verification = verify_secp(int(collision["t_hat"]))
        collision["verified"] = verification["passed"]

    fresh64 = None
    if args.fresh64_seed is not None:
        fresh64 = run_fresh64(
            args.fresh64_seed,
            args.fresh64_max_steps,
            args.fresh64_timeout,
        )

    p64 = None
    if args.run_p64:
        p64 = run_p64_backend(args.p64_timeout)

    s67 = None
    if args.run_s67:
        s67 = run_s67_backend(args.s67_timeout)

    receipt = {
        "task": "s66-pipeline-break-rho",
        "worker": "pipeline-heron",
        "run": 8,
        "created_unix": time.time(),
        "public_contract": {
            "secp256k1": {
                "p": hex(SECP_P),
                "a": SECP_A,
                "b": SECP_B,
                "G": [hex(x) for x in SECP_G],
                "Q": [hex(x) for x in SECP_Q],
                "range": [hex(x) for x in SECP_RANGE],
                "known_scalar_in_orchestrator": False,
            },
            "p64_finite_ring": {
                "p": P64_P,
                "r": P64_R,
                "point": list(P64_POINT),
            },
        },
        "public_input_sha256": digest_json(
            {
                "secp_p": SECP_P,
                "secp_g": SECP_G,
                "secp_q": SECP_Q,
                "secp_range": SECP_RANGE,
                "p64_p": P64_P,
                "p64_r": P64_R,
                "p64_point": P64_POINT,
            }
        ),
        "stages": stage_ledger(collision, fresh64, p64, s67),
        "collision_backend": collision,
        "independent_verifier": verification,
        "fresh64_backend": fresh64,
        "p64_backend": p64,
        "secp256k1_algebraic_backend": s67,
        "baselines": {
            "plain_rho_64bit": P64_RHO_BASELINE,
            "scaled_puzzle70_budget_estimate": {
                "steps": 8 * P64_RHO_BASELINE["steps"],
                "wall_seconds": 8 * P64_RHO_BASELINE["wall_seconds"],
                "scope": "8x scale estimate only, not a matched mean",
            },
            "strongest_measured_64bit_comparator": {
                "method": "24-element endomorphism-orbit rho",
                "best_updates": 379_447_552,
                "best_wall_seconds": 21.78,
                "hits_below_old_cap": "4/14",
                "source": "reports/s60-quad-endomorphism-orbit-rho.json",
            },
            "matched_interval_plain_affine": {
                "method": "plain-affine DP16, 256 walks/thread x 8, 1024 dirs",
                "updates": 20_958_540_544,
                "wall_seconds": 735.098,
                "peak_rss_kib": 281_324,
                "hits": "1/1",
                "source": "reports/s66-plain-affine-recovery.json",
            },
            "matched_interval_orbit_endpoint": {
                "method": "24-orbit canonicalization at DPs, same walk parameters",
                "updates": 21_145_439_232,
                "wall_seconds": 835.119,
                "dps": 322_902,
                "extra_orbit_group_adds": 968_706,
                "hits": "1/1",
                "source": "reports/s66-puzzle70-collision.json",
            },
            "matched_comparison": {
                "winner": "plain-affine",
                "plain_affine_updates_advantage": 186_898_688,
                "plain_affine_wall_advantage_seconds": 100.021,
                "plain_affine_rate_advantage": 0.0168939888299702,
                "interval_lambda_mu_invariant": False,
                "scaled_8x_rho_wall_seconds": 1_549.671892,
                "scope": (
                    "The 8x scaled old 64-bit rho number is only a "
                    "historical reference, not a matched mean. The matched "
                    "interval baseline is plain-affine DP16; the orbit "
                    "backend does not beat it."
                ),
            },
        },
        "success": bool(
            collision
            and collision.get("found")
            and verification
            and verification.get("passed")
            and (p64 is None or p64.get("success"))
            and (s67 is None or (
                s67.get("public_405_verifier", {}).get("passed")
            ))
        ),
    }
    text = json.dumps(receipt, indent=2) + "\n"
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text)
    print(text)
    raise SystemExit(0 if receipt["success"] else 1)


if __name__ == "__main__":
    main()
