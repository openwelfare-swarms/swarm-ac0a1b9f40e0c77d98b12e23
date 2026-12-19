# S3 upstream equivalence and claim ledger (`s3-upstream-equivalence-audit`)

**Pinned upstream:** `DavidBurkett/clanker-vs-the-curve` commit
`0b7fffa1c49b961a9c1b328b8a5c92d3425865b440ce9e628eafc12ed1e8726b`.
**Accepted candidate head audited:** `4db063b` (tree `3503d067...`), descending
from swarm main `ee65077d` and including `87f1183`, `834c398`, receipt fixes,
and the independent `s3-r2-bottleneck` replay receipt.
**Verdict in one sentence:** the six formal-results lines reproduce verbatim
and candidate ECDLP results are exact finite candidate-internal results, but
pinned upstream has no ECDLP recovery solver; therefore `100x` and `256-bit`
comparisons against David upstream are **Blocked/absent**, not established.

## 1. Pinned upstream and exact baseline reproduction

| item | value |
|---|---|
| pinned upstream commit | `0b7fffa1c49b961a9c1b328b8a5c92d3425865b440ce9e628eafc12ed1e8726b` |
| upstream `formal-results.txt` SHA-256 | `0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc` |
| upstream `check_formal.py` SHA-256 | `39043baa746db8a3e0921603735b1e6fe252eb78a9cf14ccff4b992d1ebf1cd7` |
| 4db `check_formal.py` SHA-256 | same `39043baa...` |
| 4db `formal-results.txt` SHA-256 | same `0eb51e23...` |

Direct fresh runs from the pinned upstream directory and from a fresh
`git archive 4db063b` both emit the six lines byte-for-byte
(`stdout SHA-256 0eb51e23...`; upstream wall `0.691 s`, 4db script `0.597 s`):

```
p=19 r=13 dimension=3 levels through D=4 coefficient vectors=324 vanishing unmarked minima=0
p=31 r=37 dimension=2 levels through D=4 coefficient vectors=97 vanishing unmarked minima=0
p=37 r=31 dimension=3 levels through D=4 coefficient vectors=219 vanishing unmarked minima=1
p=19 modulus=3 residue classes=9 rank=3 sign pairs=841
p=31 modulus=4 residue classes=16 rank=6 sign pairs=2809
p=37 modulus=5 residue classes=25 rank=6 sign pairs=5929
```

**Status: `Verified`** for exact six-line reproduction. The candidate carries
the same validation script; it has not merely copied four lines out of context.

## 2. Same-task FormalDoubler parity vs upstream

`scripts/s2_upstream_parity.py` runs identical formal check and residue
instances on pinned upstream `check_formal.py` and candidate pure-Python
`ExactRing`/`FormalDoubler` (source at `8ead4ec`). Fresh run:

- `same_output_lines=true`; all six lines exact-equal;
- upstream wall `0.487 s`, candidate wall `7.047 s` → candidate is
  **14.46× slower** in this run (committed report records upstream `0.487 s`
  vs candidate `6.444 s`, `13.24×` slower);
- peak RSS both about `54,000 KiB`;
- status: output parity **Verified**; primitive-normalized ratio
  **Supported, not verified** (upstream NumPy int64 vectorized vs candidate
  pure Python; dispatch/bit costs unmeasured).

This is **not** an optimization win over David; it is a correctness/parity
comparison for the formal verification task.

## 3. What candidate ECDLP results do and do not compare to upstream

Pinned upstream `check_formal.py` validates formal tables on E[3] frames and
does **not** receive `Q` or recover `t`. Its own docstring notes no unknown
discrete logarithm is used. The candidate ECDLP solver is therefore a
different task; all candidate ECDLP ratios are against candidate baseline
`93d31dd`, not against upstream.

- **Canonical `p=19/r=13` (4db063b):** exact 21/21 keys, D/dD/K exact vs deep,
  `t_hat=7`, `[t_hat]P=Q`, `no_q_index=true`, both negatives fail. F2 adapter
  calls `440,167 → 27,702` = **`15.889x`** (`mul 16.097x`, `add 38.593x`,
  `scale 52.986x`). This is a candidate-internal finite F2 count, not a
  David-upstream ratio and not 100x.
- **Finite 60 s full-route ladder (4db063b):** 15/15 pass in committed
  `21.60 s` (fresh replay `13.84 s`; host-dependent), max order `r=1087`
  (11 bits, `p=1033`), peak child RSS ~`156,800 KiB`; every row verifies
  `[t_hat]P=Q` and `point_table_q_index=null`. This is finite-order evidence,
  not an asymptotic or 256-bit claim.
- **Separate swarm evidence (not in 4db tree):**
  - `d80a332` exact 64-bit plane-target Pollard-rho on Sage-validated
    `p=9223372037854778803`, `r=9223372043186831161` (64/64 bits): `1,138,695,161`
    steps, ~188.8–194.5 s, `t_hat=1234567`, O(1)-memory C solver; this is
    generic `sqrt r` plane-target DLP, not full 21-key/D_L/K recovery. The
    report's `2.6e8 steps/s` claim was found erroneous; actual is `6.00e6/s`.
  - `0bdadde` budgeted generic plane-target ladder: 60 s ceiling `52` bits;
    300 s ceiling `56` bits in fresh seed (prior `d80a332` 64-bit at 189.7 s
    shows stochastic variance); no full-route claim.
  - `46cb259`/`a1dff8e` barrier: nonconstant plane index is affine-equivalent
    to `Q=[t]P`; generic-group lower bound is `Omega(sqrt r)`. j=0 CM gives
    only a constant `sqrt(3)` speedup, not sub-`sqrt r`. Thus 256-bit generic
    DLP still implies about `2^128` group operations.

## 4. Operation-model mapping and every unmeasured term

| term | upstream | candidate 4db063b / swarm | comparison status |
|---|---|---|---|
| formal-line task | NumPy int64 `check_formal.py`, wall time | same script hash / candidate `FormalDoubler` | six lines exact; wall ratio host-dependent |
| ECDLP recovery | no ECDLP solver at pinned commit | exact structural/scalable-B route | **no apples-to-apples upstream ratio** |
| canonical F2 counts | not reported by upstream | baseline 440,167 → 27,702 (15.889x) | candidate-internal only |
| 60 s full route | n/a | 15/15, max `r=1087` (11 bits) | finite; no upstream/256-bit |
| 64-bit plane target | n/a | 1.138b rho steps, ~189 s | separate finite generic rho; not full route |
| 100 s/300 s budget | n/a | 52/56-bit generic rho ceiling | finite, stochastic; no 256-bit |
| memory/table | RSS + NumPy arrays | O(r) public P table; RSS ~156 MiB | O(r) table not sublinear |
| asymptotic | no ECDLP claim | O(r) table + Theta(r^2) label/K work | generic Omega(sqrt r) barrier remains |

Explicit unmeasured terms: per-primitive machine-bit cost for both stacks;
Python/NumPy/FLINT dispatch; exact per-table byte allocations (RSS only);
`Theta(r^2)` label/K work and O(p) E3/point preprocessing; host clock
variability; stochastic 64-bit rho steps and variance; full-route costs beyond
the finite ladder; smooth/exceptional curve advantages; 256-bit field/order
behavior; signature hash/encoding and Pollard-rho crossover constants.

## 5. 100x / 256-bit verdict and status ledger

| claim | verdict | reason |
|---|---|---|
| pinned six `formal-results` lines reproduced verbatim | **Verified** | direct upstream and 4db runs both match hash `0eb51e23...` |
| same-task FormalDoubler output parity | **Verified** output; Supported runtime | six lines equal; candidate ~13–14x slower in wall |
| canonical ECDLP F2 improvement `15.889x` | **Verified**, finite candidate-internal | 4db063b account; not upstream and <100x |
| finite 11-bit full-route 60 s ladder | **Verified**, finite | 4db063b 15/15, max `r=1087` |
| 64-bit plane-target rho | **Verified** standalone finite, not full route | `d80a332`/`72a3c69`; no full 21-key 64-bit |
| 100x total work vs upstream | **Blocked/absent** | no upstream ECDLP solver; finite F2 15.889x < 100x |
| 256-bit ECDLP recovery | **Blocked/absent** | no 256-bit run; generic sqrt-r barrier, O(r)/Theta(r^2) costs remain |
| asymptotic improvement | **Supported, not verified** | finite rungs only; no sub-sqrt formula |

**Bottom line:** the accepted candidate is a verified finite exact structural
route and a verified six-line formal baseline match; it does **not** establish
a 100x or 256-bit reduction versus David Burkett's pinned upstream, nor a
sub-`sqrt r` ECDLP algorithm. No upstream push or external contact was made.

Artifacts: `reports/s3-upstream-equivalence-audit.json` and this markdown;
commands and hashes are recorded in the JSON. No overclaim.
