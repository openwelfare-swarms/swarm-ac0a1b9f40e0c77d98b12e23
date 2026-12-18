"""Exact FLINT K-solve attack on p=19/r=13.

Compares the numpy.int64 incremental elimination in 9a6d318/gorge on the same
curve points with an exact FLINT fmpz_mod_mat RREF over F_p and checks exact
K equality, rank=323, K normalization, and all p=19/31/37 fixtures.  Also runs
large-prime overflow-safe synthetic K-system probes at p=2^61-1 and 2^127-1
using Python-int row construction and FLINT RREF (no int64 truncation).
"""
from __future__ import annotations
import json, random, resource, sys, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CAND = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/tmp/brine-9a6d318")
sys.path[:0] = [str(CAND / "prototypes"), str(CAND / "artifacts" / "prime-field-formal-source")]
import geom_e2e_full_93 as full
from flint import fmpz_mod_mat, fmpz_mod_ctx


def frame(T, p):
    return [0, 0, 1] if T is None else [1, T[0] % p, T[1] % p]


def build_rows(p, A, B, maxrows=8000):
    pts = [None]
    for x in range(p):
        rhs = (x**3 + A*x + B) % p
        for y in range(p):
            if y*y % p == rhs:
                pts.append((x, y))
    rows = []
    for T in pts:
        for U in pts:
            if len(rows) >= maxrows:
                break
            negU = None if U is None else (U[0], (-U[1]) % p)
            TmU = full._ec_add_fp(p, A, T, negU)
            TpU = full._ec_add_fp(p, A, T, U)
            R = np.outer(frame(TpU, p), frame(TmU, p)).reshape(9)
            pivr = next((k for k in range(9) if int(R[k]) % p), None)
            if pivr is None:
                continue
            mT = full._monoms2(frame(T, p), p)
            mU = full._monoms2(frame(U, p), p)
            for k in range(9):
                if k == pivr:
                    continue
                row = [0] * 324
                for aa in range(6):
                    for bb in range(6):
                        idx = (k*6 + aa)*6 + bb
                        row[idx] = (row[idx] + int(R[pivr]) * int(mT[aa]) * int(mU[bb])) % p
                        idx = (pivr*6 + aa)*6 + bb
                        row[idx] = (row[idx] - int(R[k]) * int(mT[aa]) * int(mU[bb])) % p
                rows.append(row)
                if len(rows) >= maxrows:
                    break
        if len(rows) >= maxrows:
            break
    return rows


def solve_flint(p, A, B, maxrows=8000):
    rows = build_rows(p, A, B, maxrows)
    ctx = fmpz_mod_ctx(p)
    M = fmpz_mod_mat(rows, ctx)
    Rr, rank = M.rref()
    rr = [[int(x) for x in row] for row in Rr.tolist()]
    pivots = []
    for ri, row in enumerate(rr):
        piv = next((j for j, v in enumerate(row) if v % p), None)
        if piv is not None:
            pivots.append((ri, piv))
    free = next(c for c in range(324) if c not in {pv for _, pv in pivots})
    vec = [0] * 324
    vec[free] = 1
    for ri, piv in pivots:
        vec[piv] = (-rr[ri][free]) % p
    K = np.array(vec, dtype=object).reshape(9, 6, 6)
    mO = full._monoms2(frame(None, p), p)
    val = [sum(int(mO[aa]) * int(K[k, aa, bb]) * int(mO[bb])
               for aa in range(6) for bb in range(6)) % p for k in range(9)]
    kk = next((k for k in range(9) if val[k] % p), None)
    if kk is None:
        raise ValueError("K normalization vanished")
    scale = pow(int(val[kk]), -1, p) * (1 if kk == 8 else 0)
    return (K * scale) % p, rank, len(rows)


def synthetic_overflow_probe(p, seed=123):
    """Square 324x324 sparse K-like system with Python/FLINT exact entries."""
    rng = random.Random(seed)
    rows = []
    # Sparse rows with values near p in Python ints: no int64 multiplication.
    for i in range(324):
        row = [0] * 324
        row[i] = rng.randrange(1, p)
        for _ in range(20):
            j = rng.randrange(0, 324)
            row[j] = (row[j] + rng.randrange(1, p)) % p
        rows.append(row)
    ctx = fmpz_mod_ctx(p)
    M = fmpz_mod_mat(rows, ctx)
    _, rank = M.rref()
    # Deterministic integer checksum of all rows (independent of int64).
    checksum = sum((i + 1) * v for i, row in enumerate(rows) for v in row) % p
    return {"p": p, "matrix_dimension": [324, 324], "rank": rank,
            "row_checksum_mod_p": str(checksum),
            "row_construction": "Python int -> FLINT fmpz_mod_mat; no numpy.int64 product"}


def main():
    results = {}
    for p, A, B, maxrows in ((19, 0, 2, 800), (31, 3, 11, 3000), (37, 5, 11, 3000)):
        t0 = time.perf_counter()
        base = full._solve_K(p, A, B)
        t_base = time.perf_counter() - t0
        t0 = time.perf_counter()
        mine, rank, nrows = solve_flint(p, A, B, maxrows)
        t_flint = time.perf_counter() - t0
        equal = np.array_equal(base % p, mine.astype(int) % p)
        results[str(p)] = {
            "equal": bool(equal), "rank": rank, "rows_built": nrows,
            "baseline_wall_seconds": t_base, "flint_wall_seconds": t_flint,
            "wall_ratio": t_base / t_flint,
            "baseline_nnz": int((base % p != 0).sum()),
            "flint_nnz": int((mine % p != 0).sum()),
        }
        assert equal and rank == 323
    large = [synthetic_overflow_probe(p) for p in (2**61 - 1, 2**127 - 1)]
    assert all(x["rank"] == 324 for x in large)
    out = {
        "status": "Verified exact K equality on p=19/31/37; large-prime overflow-safe RREF probes; no 256-bit extrapolation",
        "instance": {"p": 19, "A": 0, "B": 2, "r": 13},
        "operation_model": "K row construction exact Python ints; elimination via FLINT fmpz_mod_mat RREF; wall seconds on this host",
        "fixtures": results,
        "large_prime_checks": large,
        "overflow_note": "baseline _solve_K uses numpy.int64 for row arithmetic (safe at p<=229 in the gate); new row construction uses Python int and FLINT arbitrary precision; p=2^61-1 and 2^127-1 probes verify FLINT exact RREF without int64 products",
        "unmeasured": ["K row-generation wall is included in flint_wall_seconds but not separately timed",
                        "F2 wrapper calls are unchanged by K elimination", "memory beyond process RSS"],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
