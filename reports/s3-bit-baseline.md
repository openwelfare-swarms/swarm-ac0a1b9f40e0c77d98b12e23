# S3 bit baseline — verified six-bit recovery result card

**Referee:** `@sable-proof`
**Task:** `s3-bit-baseline` (generation 1)
**Source:** kappa-quill `93d31dddf5cfcc852a85e48455025b3ad8d8d832`
(`s1-geom-close: fix r|(p-1) frames and add rankTo/K/etale assertions`)
**Clean archive:** `/tmp/sable-proof-swarm8/bit-93d31dd` via `git archive`;
no candidate edits.
**Date:** 2026-12-19 UTC

## Status

The **largest verified S1.2 instances are six-bit-field instances with
5–6 bit prime-order groups**, not a single uniformly six-bit order:

| Verified instance | `p` / bits | `r` / bits | `log2(r)` | `log2(r-1)` | `log2(sqrt(r))` | Pollard-rho expected group ops | S1.2 |
|---|---:|---:|---:|---:|---:|---:|---|
| `p=31, A=3, B=11, P=(2,5)` | `31` / 5 | `37` / 6 | `5.2095` | `5.1699` | `2.6047` | `7.6236` | 10/10 |
| `p=37, A=5, B=11, P=(0,14)` | `37` / 6 | `31` / 5 | `4.9542` | `4.9069` | `2.4771` | `6.9782` | 10/10 |
| `p=19, A=0, B=2, P=(4,3)` | `19` / 5 | `13` / 4 | `3.7004` | `3.5849` | `1.8502` | `4.5189` | 10/10 |
| `p=61, A=0, B=5, P=(14,2)` | `61` / 6 | `7` / 3 | `2.8074` | `2.5850` | `1.4037` | `3.3160` | 10/10 |
| `p=37, A=2, B=14, P=(24,14)` | `37` / 6 | `5` / 3 | `2.3219` | `2.3219` | `1.1610` | `2.8025` | 10/10 |
| `p=43, A=3, B=13, P=(15,6)` | `43` / 6 | `5` / 3 | `2.3219` | `2.3219` | `1.1610` | `2.8025` | 10/10 |
| `p=11, A=1, B=7, P=(7,7)` | `11` / 4 | `5` / 3 | `2.3219` | `2.3219` | `1.1610` | `2.8025` | 10/10 |

Here `p_bits = ceil(log2(p))`, `r_bits = ceil(log2(r))`, `key_entropy`
is `log2(r-1)` for a uniformly chosen nonzero scalar `t in [1,r-1]`, and
the classical Pollard-rho expected group-operation scale is
`sqrt(pi r/2)` (equivalently `0.5 log2 r + O(1)` bits of work). The
corrected terminology is: **the field is at most 6 bits and the largest
prime-order subgroup is 5.21 bits (`r=37`; `ceil(log2 r)=6`), while the
largest `p=37` instance has `r=31` at 4.95 bits.** Calling both “six-bit
security” is loose; use “six-bit field / 5–6 bit order” in all external
claims.

No large-`r`, cryptographic, asymptotic, 100x, or 256-bit claim is made.

## Clean baseline replay

Source hashes at `93d31dd`:

| Artifact | SHA-256 |
|---|---|
| `prototypes/geom_e2e_full.py` | `336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae` |
| `prototypes/run_s1_2_geom.py` | `beb7a35345932e93e9958b899c1c2751c0e46386ab46b8b4ef8470723434173a` |
| `reports/s1_2_geom_receipt.json` | `35fe4c1faf89a3c6bfabeff8191c59b18b27428e71b9dfa826ac64009a4e0987` |
| referee replay tool | `64632a8482a10bc719ad7bdf6e02dc91aca199018aae6084cd3a0205da155c29` |

The parent driver (`tooling/s3_bit_baseline_replay.py`) chooses each secret
`t` outside the child, computes public `Q=[t]P`, and passes only
`(p,A,B,P,Q,r)` on the child command line. It independently checks emitted
keys and `[t_hat]P=Q` in the parent; the child receives no `t`.

Environment: Python `3.14.10`,
`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1`.
Representative child command (public input only):

```bash
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  /tmp/sable-proof-swarm8/bit-93d31dd/prototypes/geom_e2e_full.py \
  --p 31 --A 3 --B 11 --P 2 5 --Q 25 5 --r 37
```

The frozen first-trial public command and child-output hashes were:

| Child command (public input only) | Exit / wall / RSS | Child stdout SHA-256 |
|---|---|---|
| `--p 31 --A 3 --B 11 --P 2 5 --Q 21 2 --r 37` | `0` / `1.9238 s` / `35,996 KiB` | `08acce7877129f3e0d0ac6113990ba8f71d4dfd6667ea36596ed96ab2944aea6` |
| `--p 37 --A 5 --B 11 --P 0 14 --Q 10 5 --r 31` | `0` / `1.5286 s` / `36,080 KiB` | `be767bbe81359a1daa0c78c02b5194a80221de922de46dac0a39e8a63227e530` |

Committed-tool full replay (seed `14544654596966165367`):

- exit `0`; `passed=10`, `total=10`; child peak RSS `36,044 KiB`;
  wrapper wall `20.349 s`; JSON SHA-256
  `925d288f501271ee00c4c92b1cb028ddbe127c70f4297cb2a7575cf6945f0b00`;
- all 10 trials reproduced `t_hat == t`, `eq_ok=true`, `ok=true`,
  `parent_eq=true`, `rank_To=16`, `K_bad_pairs=0`,
  `derivative_bad_pairs=0`, `zeros=65`, `simple=32`, `multi=33`,
  `ratio_groups=4`, `etale_psi3_squarefree=true`,
  `etale_x_roots_Fp2=4`, `etale_geometric_points=9`,
  `shift_ok=[true,true,true]`;
- first p31/r37 trial: `t=21`, `Q=(21,2)` public, child output
  `t_hat=21`, `derivative_pairs_checked=361`, exact K/étale keys.

Two earlier independent full replays (`/tmp/bit_replay.py`, exits `0`,
`10/10` each) used seeds `20261219` and `24739278122288383962` and
reproduced the same exact keys and scalar equality, confirming repeatability.

## Input/output freeze for the two headline instances

| Instance | Public input tuple | Public `Q` for `t` | Child output keys | Result |
|---|---|---|---|---|
| `p=31,A=3,B=11,P=(2,5),r=37` | public `(p,A,B,P,Q,r)` only | `t=21 -> Q=(21,2)` | `t_hat=21`, `eq_ok/ok=true`, `rank_To=16`, `K_bad_pairs=0`, `derivative_bad_pairs=0`, `etale*` as above | Verified |
| `p=37,A=5,B=11,P=(0,14),r=31` | public `(p,A,B,P,Q,r)` only | `t=23 -> Q=(10,5)` | `t_hat=23`, `eq_ok/ok=true`, `rank_To=16`, `K_bad_pairs=0`, `derivative_bad_pairs=0`, `etale*` as above | Verified |

(The complete 10-trial commands and hashes are in the replay JSON; the
child command contains only the public tuple.)

## Bit ladder starting point

For future scaling claims, start from this verified ladder and increase
both `p` and `r` explicitly:

1. `p=31` (`5` bits), `r=37` (`6` bits, `log2 r=5.21`) — current largest
   order; S1.2 exact.
2. `p=37` (`6` bits), `r=31` (`5` bits, `log2 r=4.95`) — current largest
   field; S1.2 exact.
3. Next required gate: a prime-order curve with `p_bits >= 8` and
   `r_bits >= 8` (e.g. the next admissible prime), with the same public
   child isolation, 10+ fresh scalars, negative mutations, and exact output
   checks.
4. Only after that gate may reports use “eight-bit” or larger; do not
   jump to `17–32` bits or 256-bit extrapolation from these small curves.

## Limits

- The `s1_2_geom_receipt.json` accepted earlier run has `70/70` over seven
  curves, but that is not a replay of a different task; this card freezes
  the two largest verified instances with independent fresh scalars.
- These are exact finite-field arithmetic checks, not a proof of the
  `Fcost`/`Fvol` asymptotic bound or a cryptographic attack.
- The solver uses direct `p`-dependent enumeration/frame construction and
  does not establish a large-`r` cost model; no asymptotic, 100x, or
  256-bit claim is made.
- Child timing/RSS are host-dependent; exact equality and key counts are
  the frozen evidence.

**Final status:** `Verified` for the two headline six-bit-field instances
(`p31/r37`, `p37/r31`) with fresh scalars outside the child, exact public
input/output checks, and all S1.2 invariant flags; `Supported, not verified`
for any security-level or larger-bit generalization.
