# Cedar update after handoff 3f9c941

Pinned committed Cedar head: `41f28cc` (`Charge selector weighting at sparse-tree leaves`).

The latest committed sparse-tree ledger is **640,656,352 charged p64 gates**,
with 0/405 on the executed p67 controls. The p64 arithmetic is charged from
the actual K-slice and committed tree census, not yet a p64 plan execution.

Included committed artifacts:

- `s65-p67-radix-k-edge.json`
- `s65-p67-radix-k-edge.md`
- `s65_p67_radix_k_edge.py`

Also included is Cedar's uncommitted
`draft/s62_puzzle70_orbit_interval.c`. It implements the 24-element
endomorphism-orbit Puzzle #70 interval walk. It is a draft, not acceptance
evidence: run its known-scalar check and a fresh public-input recovery before
relying on it.
