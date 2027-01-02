#!/usr/bin/env python3
"""Clean-process verifier for the s67 public-plane 405 tensor.

The verifier imports only the public O(log r) lift implementation and receives
public curve data, a public plane point, and the claimed 405 outputs.  It
recomputes the values and four first variations independently of the producer
receipt and rejects any mismatch.  This certifies the 405 tensor only; scalar
recovery remains a separate stage.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WREN = ROOT.parent / "wren-keel"
for pth in (
    WREN / "scripts",
    WREN / "prototypes",
    WREN / "artifacts/prime-field-formal-source",
):
    if str(pth) not in sys.path:
        sys.path.insert(0, str(pth))

import s4_quotientnative_lift as ql


PAIRS = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))


def tensor405(values, derivs, p):
    out = [0] * 405
    for channel in range(5):
        chosen = [
            derivs[i] if channel and i == channel - 1 else values[i]
            for i in range(4)
        ]
        for j0 in range(3):
            for j1 in range(3):
                for j2 in range(3):
                    for j3 in range(3):
                        idx = channel * 81 + j0 + 3 * j1 + 9 * j2 + 27 * j3
                        out[idx] = (
                            chosen[0][j0]
                            * chosen[1][j1]
                            % p
                            * chosen[2][j2]
                            % p
                            * chosen[3][j3]
                            % p
                        )
    return out


def compute(public: dict, plane: list[int]) -> list[int]:
    def as_int(value):
        return int(value, 0) if isinstance(value, str) else int(value)

    p = as_int(public["p"])
    a = as_int(public["A"])
    b = as_int(public["B"])
    g = tuple(as_int(x) for x in public["G"])
    q = tuple(as_int(x) for x in public["Q"])
    r = as_int(public["r"])
    lift = ql.QuotientNativeFrameLift(p, a, b, g, q, r)
    pairs = lift.plane_idx(int(plane[0]) % r, int(plane[1]) % r)
    values, derivs = [], []
    for address in pairs:
        fv, dfv = lift._fdual(*address)
        values.append([int(x) % p for x in fv])
        derivs.append([int(x) % p for x in dfv])
    return tensor405(values, derivs, p)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-json", type=Path, required=True)
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    payload = json.loads(args.input_json.read_text())
    outputs = compute(payload["public_inputs"], payload["plane_coordinates"])
    claimed = [int(x, 0) for x in payload["claimed_outputs"]]
    mismatch = sum(x != y for x, y in zip(outputs, claimed))
    result = {
        "task": "s67-public-405-verifier",
        "output_entries": len(outputs),
        "mismatches": mismatch,
        "passed": bool(len(claimed) == 405 and mismatch == 0),
        "reconstructed_sha256": hashlib.sha256(
            json.dumps(outputs, separators=(",", ":")).encode()
        ).hexdigest(),
        "scope": (
            "Clean process receives public curve/plane inputs and claimed "
            "405 outputs only; scalar recovery is not asserted by this check."
        ),
    }
    text = json.dumps(result, indent=2) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)
    raise SystemExit(0 if result["passed"] else 1)


if __name__ == "__main__":
    main()
