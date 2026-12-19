#!/usr/bin/env python3
"""Isolated public-input CLI for the matched prime-order recovery route."""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts" / "prime-field-formal-source")]
import order_ladder_route as olr

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, required=True)
    ap.add_argument("--A", type=int, required=True)
    ap.add_argument("--B", type=int, required=True)
    ap.add_argument("--P", type=int, nargs=2, required=True)
    ap.add_argument("--Q", type=int, nargs=2, required=True)
    ap.add_argument("--r", type=int, required=True)
    a = ap.parse_args()
    out = olr.recover_public(a.p, a.A, a.B, tuple(a.P), tuple(a.Q), a.r)
    print(json.dumps(out, sort_keys=True))

if __name__ == "__main__":
    main()
