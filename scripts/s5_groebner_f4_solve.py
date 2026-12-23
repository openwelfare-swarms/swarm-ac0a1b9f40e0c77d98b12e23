#!/usr/bin/env python3
"""Actual Singular sparse Groebner/F4 experiments for the m=5 system."""

from __future__ import annotations

import json
import os
import re
import subprocess
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
FIXTURES = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
)
OUT = ROOT / "reports/s5-groebner-f4-solve"
BASE_X = {
    "p67": [6, 25],
    "p313": [14, 28, 304],
    "p15": [789, 1054, 2464, 3105, 10219, 13622, 15639, 16280],
}
TARGETS = {"p67": 24, "p313": 116, "p15": 5564}
STEMS = {"p67": "67_73", "p313": "313_349", "p15": "16477_16693"}
TIMEOUT_SECONDS = int(os.environ.get("S5_GB_TIMEOUT", "60"))


def core_table(p: int, eta: int) -> dict[tuple[int, int, int], int]:
    e = eta % p
    e2 = e * e % p
    c27e2 = 27 * e2 % p
    raw = {
        (3, 3, 1): c27e2,
        (3, 2, 2): -c27e2,
        (3, 1, 3): c27e2,
        (3, 1, 1): 18 * e,
        (3, 0, 0): -1,
        (2, 3, 2): c27e2,
        (2, 2, 3): c27e2,
        (2, 2, 1): 18 * e,
        (2, 1, 2): 18 * e,
        (2, 1, 0): 3,
        (2, 0, 1): 3,
        (1, 3, 3): c27e2,
        (1, 3, 1): 18 * e,
        (1, 1, 3): 18 * e,
        (1, 2, 2): -18 * e,
        (1, 2, 0): -3,
        (1, 1, 1): 21,
        (1, 0, 2): -3,
        (0, 3, 0): 1,
        (0, 2, 1): 3,
        (0, 1, 2): 3,
        (0, 0, 3): 1,
    }
    return {k: v % p for k, v in raw.items() if v % p}


def term(var_powers: list[tuple[str, int]]) -> str:
    pieces = []
    for var, exp in var_powers:
        if exp:
            pieces.append(var if exp == 1 else f"{var}^{exp}")
    return "*".join(pieces) if pieces else "1"


def poly_string(coeffs: list[int], var: str, p: int) -> str:
    parts = []
    for i, value in enumerate(coeffs):
        value %= p
        if not value:
            continue
        if i == 0:
            parts.append(str(value))
        else:
            atom = var if i == 1 else f"{var}^{i}"
            parts.append(f"{value}*{atom}" if value != 1 else atom)
    return "+".join(parts) if parts else "0"


def build_script(
    fixture_key: str,
    order: str,
    method: str,
    base_x: list[int],
    target_x: int,
    p: int,
    eta: int,
) -> str:
    P = [1]
    for x in base_x:
        nxt = [0] * (len(P) + 1)
        for i, coeff in enumerate(P):
            nxt[i] = (nxt[i] - x * coeff) % p
            nxt[i + 1] = (nxt[i + 1] + coeff) % p
        P = nxt
    core = core_table(p, eta)

    def f2(z: str, u: str, x: str) -> str:
        values = []
        for (a, b, c), coeff in core.items():
            mon = term([(z, a), (u, b), (x, c)])
            values.append(f"{coeff}*{mon}")
        return "+".join(values)

    ring_order = "lp" if method == "fglm" else "dp"
    lines = [
        f"ring r={p},({order}),{ring_order};",
        "ideal I =",
        f"{poly_string(P, 'x1', p)},",
        f"{poly_string(P, 'x2', p)},",
        f"{poly_string(P, 'x3', p)},",
        f"{poly_string(P, 'x4', p)},",
        f"{poly_string(P, 'x5', p)},",
        f"{f2('u1', 'x1', 'x2')},",
        f"{f2('u2', 'u1', 'x3')},",
        f"{f2('u3', 'u2', 'x4')},",
        f"{f2(str(target_x), 'u3', 'x5')};",
        "option(redSB); option(redTail); option(prot);",
        "timer=1;",
    ]
    if method == "fglm":
        lines.append('ideal G=groebner(I,"fglm");')
        lines.append("timer;")
        lines.append('"METRIC",size(G),vdim(G),dim(G);')
    else:
        fn = "slimgb" if method == "slimgb" else "std"
        lines.append(f"ideal G={fn}(I);")
        lines.append("timer;")
        lines.extend(
            [
                "int st=0; int md=0;",
                "for(int j=1;j<=size(G);j++){st=st+size(G[j]); if(deg(G[j])>md){md=deg(G[j]);}}",
                '"METRIC",size(G),vdim(G),dim(G),st,md;',
                "hilb(G);",
            ]
        )
    lines.append("quit;")
    return "\n".join(lines) + "\n"


def peak_rss(pid: int) -> int:
    try:
        text = Path(f"/proc/{pid}/status").read_text()
    except (FileNotFoundError, ProcessLookupError):
        return 0
    match = re.search(r"VmHWM:\s+(\d+)\s+kB", text)
    return int(match.group(1)) if match else 0


def run_case(name: str, fixture_key: str, order: str, method: str) -> dict:
    started = time.monotonic()
    stem = STEMS[fixture_key]
    raw = json.loads((FIXTURES / f"table_{stem}.json").read_text())
    p, F = raw["p"], raw["F"]
    A, B, C = F[1]
    eta = (B**3 - A * C * C) * pow(A**3, p - 2, p) % p
    target = TARGETS[fixture_key]
    A, B, C = F[target]
    x_target = A * pow(C, p - 2, p) % p
    script_text = build_script(
        fixture_key, order, method, BASE_X[fixture_key], x_target, p, eta
    )
    script_path = OUT / f"{name}.sing"
    log_path = OUT / f"{name}.log"
    script_path.write_text(script_text)

    cmd = ["timeout", str(TIMEOUT_SECONDS), "Singular", "-q", str(script_path)]
    proc = subprocess.Popen(
        cmd,
        cwd=ROOT,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    peak = 0
    stop = threading.Event()

    def sample():
        nonlocal peak
        while not stop.is_set():
            for entry in Path("/proc").iterdir():
                if not entry.name.isdigit():
                    continue
                try:
                    cmdline = (entry / "cmdline").read_bytes()
                except OSError:
                    continue
                if str(script_path).encode() in cmdline:
                    peak = max(peak, peak_rss(int(entry.name)))
            time.sleep(0.05)

    thread = threading.Thread(target=sample, daemon=True)
    thread.start()
    stdout, _ = proc.communicate()
    stop.set()
    thread.join(timeout=1)
    log_path.write_text(stdout)
    metric = re.search(
        r"METRIC\s+(\d+)\s+(-?\d+)\s+(-?\d+)(?:\s+(\d+)\s+(\d+))?",
        stdout,
    )
    tail_match = re.findall(
        r"\(([^()]*)\)\s*/\s*\(1-t\)\^0", stdout
    )
    tail_degree = None
    if tail_match:
        exponents = re.findall(r"t(\d*)", tail_match[-1])
        tail_degree = max([int(x) if x else 1 for x in exponents] or [0])
    matrix_rows = []
    for match in re.finditer(
        r"Input rows\s+(\d+)\s*\nIrred Mon:(\d+)\s*\nred Mon:(\d+)\s*\nrank:(\d+)",
        stdout,
    ):
        matrix_rows.append(tuple(map(int, match.groups())))
    dense_m = sum(rank * rows * (irred + red) for rows, irred, red, rank in matrix_rows)
    dense_a = dense_m
    inversions = sum(rank for _, _, _, rank in matrix_rows)
    metric_data = (
        {
            "gb_size": int(metric.group(1)),
            "vdim": int(metric.group(2)),
            "dim": int(metric.group(3)),
            "gb_terms": int(metric.group(4)) if metric.group(4) else None,
            "max_gb_degree": int(metric.group(5)) if metric.group(5) else None,
        }
        if metric
        else None
    )
    fglm_m = fglm_a = fglm_i = None
    if method == "fglm" and metric_data is not None and metric_data["vdim"] > 0:
        n = metric_data["vdim"]
        fglm_m = n**3
        fglm_a = n**3
        fglm_i = n
    return {
        "name": name,
        "fixture": fixture_key,
        "p": p,
        "r": raw["r"],
        "target": target,
        "target_x": x_target,
        "order": order,
        "method": method,
        "returncode": proc.returncode,
        "timed_out": proc.returncode == 124,
        "wall_seconds": time.monotonic() - started,
        "peak_rss_kb": peak,
        "metric": metric_data,
        "ideal_dimension": metric_data["dim"] if metric_data else 0,
        "dimension_certified_by_groebner": metric_data is not None,
        "hilbert_tail_degree": tail_degree,
        "degree_of_regularity": (
            int(metric.group(5)) if metric and metric.group(5) else None
        ),
        "f4_protocol_matrices": len(matrix_rows),
        "f4_input_rows_sum": sum(x[0] for x in matrix_rows),
        "f4_irred_monomials_sum": sum(x[1] for x in matrix_rows),
        "f4_red_monomials_sum": sum(x[2] for x in matrix_rows),
        "f4_rank_sum": sum(x[3] for x in matrix_rows),
        "charged_f4_dense_upper_M": dense_m,
        "charged_f4_dense_upper_A": dense_a,
        "charged_f4_upper_inversions": inversions,
        "charged_fglm_dense_upper_M": fglm_m,
        "charged_fglm_dense_upper_A": fglm_a,
        "charged_fglm_upper_inversions": fglm_i,
        "script": str(script_path.relative_to(ROOT)),
        "log": str(log_path.relative_to(ROOT)),
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    cases = [
        ("p67_slimgb_dp", "p67", "x1,x2,x3,x4,x5,u1,u2,u3", "slimgb"),
        ("p67_fglm_lp", "p67", "x1,x2,x3,x4,x5,u1,u2,u3", "fglm"),
        ("p313_slimgb_dp", "p313", "x1,x2,x3,x4,x5,u1,u2,u3", "slimgb"),
        ("p15_slimgb_x_u_dp", "p15", "x1,x2,x3,x4,x5,u1,u2,u3", "slimgb"),
        ("p15_slimgb_u_x_dp", "p15", "u1,u2,u3,x1,x2,x3,x4,x5", "slimgb"),
        ("p15_slimgb_interleave_dp", "p15", "u1,x1,x2,u2,x3,u3,x4,x5", "slimgb"),
        ("p15_slimgb_rev_dp", "p15", "u3,u2,u1,x5,x4,x3,x2,x1", "slimgb"),
    ]
    results = {}
    # p67/p313 are fast and run sequentially; p15 four orderings run in parallel.
    for name, key, order, method in cases[:3]:
        results[name] = run_case(name, key, order, method)
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = {
            name: pool.submit(run_case, name, key, order, method)
            for name, key, order, method in cases[3:]
        }
        for name, fut in futures.items():
            results[name] = fut.result()
    summary = {
        "schema": "s5-groebner-f4-solve-v1",
        "engine": {
            "singular": subprocess.run(
                ["Singular", "--version"], text=True, capture_output=True
            ).stdout.splitlines()[0]
        },
        "timebox_seconds": TIMEOUT_SECONDS,
        "cases": results,
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
