#!/usr/bin/env python3
"""Warm in-process amortized ECDLP benchmark on matched small p/r instances.

Parent creates fresh public Q=[t]P outside each timed solver call.  The timed
call receives only public (p,A,B,P,Q,r); t is retained by the parent for the
independent equality check.  The benchmark reports exact per-call wall times
over N fresh instances, median/p50/p95/p99/mean throughput, plus RSS and a
separate cold-CLI measurement for the same public instances.
"""
from __future__ import annotations
import argparse, hashlib, json, math, os, random, resource, statistics, subprocess, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PYTHON_DEFAULT = "/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python"

FIXTURES = [
    {"name": "p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13},
    {"name": "p31_r37", "p": 31, "A": 3, "B": 11, "P": (2, 5), "r": 37},
    {"name": "p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31},
]

def ec_add(p, A, X, Y):
    if X is None: return Y
    if Y is None: return X
    x, y = X; u, v = Y
    if x == u:
        if (y + v) % p == 0: return None
        m = (3*x*x + A) * pow(2*y, -1, p) % p
    else:
        m = (v-y) * pow(u-x, -1, p) % p
    z = (m*m - x - u) % p
    return z, (m*(x-z) - y) % p

def ec_mul(p, A, k, X):
    out = None; q = X
    while k:
        if k & 1: out = ec_add(p, A, out, q)
        q = ec_add(p, A, q, q); k >>= 1
    return out

def load(root):
    sys.path[:0] = [str(root/"prototypes"), str(root/"artifacts"/"prime-field-formal-source")]
    import geom_e2e_full as full
    import structural_probe as sp
    import ladder_route as lr
    return full, sp, lr

def pcts(xs):
    xs = sorted(xs); n = len(xs)
    def pct(q):
        return xs[min(n-1, max(0, math.ceil(q*n)-1))]
    return {"n": n, "mean_s": sum(xs)/n, "median_s": statistics.median(xs),
            "p50_s": pct(.50), "p95_s": pct(.95), "p99_s": pct(.99),
            "min_s": xs[0], "max_s": xs[-1]}

def run_route(fn, p, A, B, P, Q, r):
    t0 = time.perf_counter()
    out = fn(p, A, B, P, Q, r)
    return time.perf_counter()-t0, out

def verify(p, A, t, Q, out):
    th = out.get("t_hat")
    return bool(out.get("ok") and out.get("eq_ok") and th is not None
                and th == t and ec_mul(p, A, th, P0_global) == Q)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT))
    ap.add_argument("--samples", type=int, default=10000)
    ap.add_argument("--compare-samples", type=int, default=100)
    ap.add_argument("--seed", type=int, default=20261219)
    ap.add_argument("--cold-samples", type=int, default=3)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    root = Path(a.root).resolve()
    full, sp, lr = load(root)
    rng = random.Random(a.seed)
    result = {"gate": "s3-amortized-benchmark", "seed": a.seed,
              "solver": "prototypes/structural_probe.py:minimal_plane_lattice_route",
              "operation_model": "one solver call in warm process; elapsed wall includes Python/FLINT/NumPy internals; public tuple only; parent verifies [t_hat]P=Q",
              "samples_per_rung": a.samples, "compare_samples_per_rung": a.compare_samples,
              "fixtures": [], "cold_cli": []}
    for fix in FIXTURES:
        p, A, B, P, r = fix["p"], fix["A"], fix["B"], tuple(fix["P"]), fix["r"]
        # warm import/function and one warm call, not included in samples
        Qw = ec_mul(p, A, 1, P)
        sp.minimal_plane_lattice_route(p, A, B, P, Qw, r)
        instances = []
        for i in range(a.samples):
            t = rng.randrange(1, r)
            Q = ec_mul(p, A, t, P)
            instances.append((t, Q))
        walls = []; ok = 0; fails = []
        for i, (t, Q) in enumerate(instances):
            w, out = run_route(sp.minimal_plane_lattice_route, p, A, B, P, Q, r)
            walls.append(w)
            good = out.get("eq_ok") and out.get("t_hat") is not None and out.get("t_hat") == t and ec_mul(p, A, out.get("t_hat"), P) == Q
            if not (out.get("eq_ok") and out.get("t_hat") is not None and out.get("t_hat") == t
                    and out.get("shift_ok") == [True, True, True]):
                good = False
            if good:
                ok += 1
            else:
                fails.append({"i": i, "t": t, "out": out})
        # comparison full structural/baseline on a smaller fresh sample; same instances for both
        comp = {}
        for label, fn in [("structural_full", lambda p,A,B,P,Q,r: sp.solve_structural(p,A,B,P,Q,r,fit_beta=True)),
                          ("baseline_full", full.solve_public),
                          ("ladder_full", lr.solve_public_ladder)]:
            ws = []; oks = 0
            # use fresh comparison instances generated outside solver
            for i in range(a.compare_samples):
                t = rng.randrange(1, r); Q = ec_mul(p, A, t, P)
                w, o = run_route(fn, p, A, B, P, Q, r); ws.append(w)
                if o.get("t_hat") == t and o.get("ok") and o.get("eq_ok") and ec_mul(p, A, o.get("t_hat"), P) == Q: oks += 1
            comp[label] = {"stats": pcts(ws), "ok": oks, "total": a.compare_samples, "same_instances": True}
        rec = {"name": fix["name"], "p": p, "p_bits": p.bit_length(), "r": r,
               "r_bits": r.bit_length(), "key_bits_ceil": r.bit_length(),
               "log2_r": math.log2(r), "sqrt_r": math.sqrt(r),
               "log2_sqrt_r": math.log2(math.sqrt(r)),
               "minimal": {"stats": pcts(walls), "ok": ok, "total": a.samples,
                           "fails": fails[:5], "throughput_per_s": a.samples/sum(walls)},
               "comparison": comp}
        result["fixtures"].append(rec)
        print(fix["name"], "minimal_ok", ok, a.samples, "mean", rec["minimal"]["stats"]["mean_s"], file=sys.stderr)
        # cold CLI: same public tuple style; Q for t=1 calculated outside; subprocess includes startup
        Q1 = ec_mul(p, A, 1, P)
        for ci in range(a.cold_samples):
            cmd = [PYTHON_DEFAULT, str(root/"prototypes"/"structure_solver.py"),
                   "--p", str(p), "--A", str(A), "--B", str(B),
                   "--P", str(P[0]), str(P[1]), "--Q", str(Q1[0]), str(Q1[1]), "--r", str(r)]
            env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", RAYON_NUM_THREADS="1", LEAN_NUM_THREADS="1")
            t0 = time.perf_counter()
            pr = subprocess.run(cmd, text=True, capture_output=True, env=env, timeout=60)
            w = time.perf_counter()-t0
            result["cold_cli"].append({"fixture": fix["name"], "sample": ci, "rc": pr.returncode,
                                       "wall_s": w, "stdout_sha256": hashlib.sha256(pr.stdout.encode()).hexdigest(),
                                       "cmd": cmd})
    result["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    result["max_verified_order_bits"] = max(f["r_bits"] for f in result["fixtures"])
    result["max_verified_field_bits"] = max(f["p_bits"] for f in result["fixtures"])
    result["cold_cli_mean_s"] = sum(x["wall_s"] for x in result["cold_cli"]) / len(result["cold_cli"])
    result["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    text = json.dumps(result, indent=2, sort_keys=True)
    if a.out: Path(a.out).write_text(text+"\n")
    print(text)

if __name__ == "__main__":
    main()
