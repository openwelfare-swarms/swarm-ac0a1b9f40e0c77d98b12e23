# Independent replay: s3-plane-index-scaling + s3-nongeneric-structure-attack

- **Status:** `Verified` for fresh-archive replay and exact arithmetic claims; `Supported, not verified` for the generic-model scope statement outside the black-box group model; no 100x/asymptotic/256-bit claim.
- **Replayed commits:** `46cb259` and `a1dff8e` from fresh `git archive` exports in `/tmp/replay46` and `/tmp/replaya1`.
- **Commands:** `.venv/bin/python /tmp/replay46/prototypes/plane_index_scaling.py` and `.venv/bin/python /tmp/replaya1/prototypes/nongeneric_structure_probe.py`; both rc=0.
- **Output SHA-256:** `46cb259` output `8f2b8f257cd5fa27cca167e1e6389f45141d33576ede72c116788b376b006825`; `a1dff8e` output `30abf13483e67fba68630e78e6f846b474d25495ef4195d2eeb6ca5a33e741e8`.
- **Peak RSS / wall:** `97,256 KiB / 0.053 s` (affine) and `79,716 KiB / 0.059 s` (CM).

## Per-claim verdicts

| Claim | Verdict |
|---|---|
| Affine plane indices `v=av+bv t`, `w=aw+bw t`; nonconstant coordinate recovers `t`; injective checks on three curves | **PASS** (fresh replay; exact coordinates and negative perturbation controls) |
| Affine negative controls (perturbed index/wrong plane vector fail) | **PASS** (`true/true`) |
| `j=0` CM `φ(x,y)=(ωx,y)`, `λ²+λ+1=0 mod r`, `φ(P)=λP`, `φ(Q)=λQ` on four curves | **PASS** (fresh replay) |
| `λ`/public curve algebra independent of sampled fresh `t`, only constant `√3` rho speedup | **PASS** (replayed samples) |
| MOV embedding degrees `12,12,8337,>200k` | **PASS within the declared ≤200k search**; the 64-bit `>200k` is a search bound, not proof of infinite `k` |
| No sub-`√r` exact plane-index formula / generic-model `Ω(√r)` scope | **Supported, not verified** outside black-box generic group model; does not rule out curve-specific non-black-box index calculus |

No overclaim beyond the stated generic-model scope; no 100x/256-bit claim.
