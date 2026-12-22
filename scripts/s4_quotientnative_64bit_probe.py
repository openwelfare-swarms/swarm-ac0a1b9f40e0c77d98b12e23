#!/usr/bin/env python3
"""Clean-process 64-bit lift feasibility probe for quotient-native F_Q."""
from __future__ import annotations

import json
import math
import os
import resource
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS", "LEAN_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

import numpy as np
import s4_quotientnative_lift as qlift
import s4_quotientnative_state_provider as state_provider


def _proc_hwm_kib():
    try:
        for line in open("/proc/self/status"):
            if line.startswith("VmHWM:"):
                return int(line.split()[1])
    except OSError:
        pass
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def main():
    # Public tuple from kappa-quill/reports/s3-64bit-attack.json (no secret passed).
    p = 9223372037854778803
    A = 0
    B = 2
    P = (2956600822393573338, 6122711628536858124)
    Q = (4020367408607334044, 2958899958361699228)
    r = 9223372043186831161
    t0 = time.perf_counter()
    lift = qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
    init_wall = time.perf_counter() - t0
    rP_is_O = qlift.ec_mul(p, A, r, P) is None
    P_on_curve = (P[1] * P[1] - (P[0] ** 3 + A * P[0] + B)) % p == 0
    Q_on_curve = (Q[1] * Q[1] - (Q[0] ** 3 + A * Q[0] + B)) % p == 0
    k_lift_1_shape = tuple(np.asarray(lift.k_lift(1), dtype=object).shape)
    levels = {}
    for H, R in ((16, 2), (40, 3)):
        t1 = time.perf_counter()
        pairs = 0
        points = 0
        for h in range(-R, R + 1):
            for j in range(-R, R + 1):
                if 4 * (h * h + j * j) > H:
                    continue
                points += 1
                for pair in lift.plane_idx(2 * h, 2 * j):
                    pairs += 1
                    for D in (1, 2, 4, 8):
                        v, d = lift.frame_monomials(D, pair)
                        assert all(0 <= int(x) < p for x in np.asarray(v, dtype=object).reshape(-1))
                        assert all(0 <= int(x) < p for x in np.asarray(d, dtype=object).reshape(-1))
        levels[f"H{H}"] = {
            "points": int(points),
            "plane_pairs": int(pairs),
            "monomial_calls": int(lift.monomial_calls),
            "recursive_evals": int(lift.recursive_evals),
            "cache_entries": int(len(lift._fdual_cache)),
            "wall_seconds": round(time.perf_counter() - t1, 6),
        }
    ball = {}
    for H in (16, 40):
        tb = time.perf_counter()
        prov = state_provider.quotient_native_F_Q(p, A, B, P, Q, r, H)
        ball[f"H{H}"] = {
            "bucket_count": int(prov["bucket_count"]),
            "merge_count": int(prov["merge_count"]),
            "W_count": int(prov["W_count"]),
            "total_width": int(prov["total_width"]),
            "payload_sha256": prov["payload_sha256"],
            "cf_frames_calls": int(prov["scaffold_counters"]["cf_frames_calls"]),
            "plane_vmod_wmod_calls": int(prov["scaffold_counters"]["plane_vmod_wmod_calls"]),
            "o_r_frame_scaffold": bool(prov["scaffold_counters"]["o_r_frame_scaffold"]),
            "wall_seconds": round(time.perf_counter() - tb, 6),
        }
    out = {
        "p": p,
        "A": A,
        "B": B,
        "P": list(P),
        "Q": list(Q),
        "r": r,
        "p_bits": int(p.bit_length()),
        "r_bits": int(r.bit_length()),
        "gcd_r_pminus1": int(math.gcd(r, p - 1)),
        "fixture_source": "public tuple from kappa-quill/reports/s3-64bit-attack.json",
        "clean_process": True,
        "init_wall_seconds": round(init_wall, 6),
        "rP_is_O": bool(rP_is_O),
        "P_on_curve": bool(P_on_curve),
        "Q_on_curve": bool(Q_on_curve),
        "k6_indices": [int(x) for x in lift.k6_indices],
        "k6_nonzeros": int(len(lift.k_nz)),
        "k6_k_law_controls": bool(lift.k6_k_law_controls),
        "dual_k_law_controls": bool(lift.dual_k_law_controls),
        "k_lift_1_shape": list(k_lift_1_shape),
        "q_index_used": False,
        "cf_frames_calls": 0,
        "plane_vmod_wmod_calls": 0,
        "o_r_frame_scaffold": False,
        "o_r_plane_lookup_scaffold": False,
        "levels": levels,
        "ball64": ball,
        "peak_rss_kib": int(_proc_hwm_kib()),
        "scope": "lift-only feasibility (base frames, K6, H16/H40 D=1..8 frame monomials); full 405 object-dtype recurrence not run in this probe",
    }
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
