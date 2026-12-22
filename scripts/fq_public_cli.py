#!/usr/bin/env python3
"""Public-input CLI for quotient_native_F_Q (no secret, q_index, or oracle fields).

Input keys accepted by --public-json: p, A, B, P, Q, r, H.  P and Q are [x, y].
Individual flags are also accepted: --p --A --B --P "x,y" --Q "x,y" --r --H.
The emitted JSON is quotientnative.F_Q.v1 with quotient states/payload/hashes,
counters (including explicit O(r) scaffold counts) and resources.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import resource
import sys
from pathlib import Path

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS", "LEAN_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

_PROVIDER_PATH = Path(__file__).resolve().parent / "s4_quotientnative_state_provider.py"
_SPEC = importlib.util.spec_from_file_location("s4_quotientnative_state_provider", _PROVIDER_PATH)
_MOD = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(_MOD)


def _parse_point(text):
    if isinstance(text, (list, tuple)):
        vals = text
    else:
        s = str(text).strip()
        vals = json.loads(s) if s.startswith("[") else s.split(",")
    if len(vals) != 2:
        raise SystemExit(f"point must have two coordinates, got {text!r}")
    return tuple(int(x) for x in vals)


def _load_public_input(args):
    if args.public_json is not None:
        raw = args.public_json
        if raw == "-":
            raw = sys.stdin.read()
        elif raw.startswith("@"):
            raw = Path(raw[1:]).read_text()
        data = json.loads(raw)
    else:
        data = {}
        for key in ("p", "A", "B", "P", "Q", "r", "H"):
            val = getattr(args, key)
            if val is None:
                raise SystemExit(f"missing --{key} (or use --public-json)")
            data[key] = val
    p = int(data["p"])
    A = int(data["A"])
    B = int(data["B"])
    P = _parse_point(data["P"])
    Q = _parse_point(data["Q"])
    r = int(data["r"])
    H = int(data["H"])
    return {"p": p, "A": A, "B": B, "P": list(P), "Q": list(Q), "r": r, "H": H}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--public-json", help="JSON object/string, @file, or - for stdin")
    ap.add_argument("--p", type=int)
    ap.add_argument("--A", type=int)
    ap.add_argument("--B", type=int)
    ap.add_argument("--P")
    ap.add_argument("--Q")
    ap.add_argument("--r", type=int)
    ap.add_argument("--H", type=int)
    args = ap.parse_args(argv)
    inp = _load_public_input(args)
    prov = _MOD.quotient_native_F_Q(
        inp["p"], inp["A"], inp["B"], tuple(inp["P"]), tuple(inp["Q"]), inp["r"], inp["H"]
    )
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    out = _MOD.public_manifest(prov, peak_rss_kib=rss)
    out["input"] = inp
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
