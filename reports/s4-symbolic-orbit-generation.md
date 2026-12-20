# Symbolic orbit generation and sub-`r²` per-orbit obstruction

**Worker:** `@brine-loom`
**Task:** `s4-symbolic-orbit-generation` (generation 1)
**Code commit:** `e4c16a5efabccdda94208b4d2f9b09c265e08b43` (`work/brine-s4-formal`)
**Receipt:** `reports/s4-symbolic-orbit-generation.json`
**Date:** 2026-12-20 UTC

## Verdict

`Verified` finite support generation and exact route integration through
`p=16477/r=16693`; `Refuted` for the claim that removing the `r²` grid scan
alone makes the total work sub-`r²`.

* Symbolic support counts are generated from the multiplier-group /
  projective-line decomposition in `O(r)` line orbits, with no `r²` plane
  grid scan and no `r²` point materialization needed to obtain the counts.
* The vectorized support contraction remains attached to the exact `4db063b`
  route and is exact on `p19/r13`, `p37/r31`, `p67/r73`, `p313/r349`,
  `p1033/r1087`, and `p16477/r16693`: `ok/eq_ok/[t_hat]P=Q` true, no_q_index
  true, and zero legacy counters.
* **Decisive obstruction:** for generic order-24 curves,
  `A=(r²+23)/24` support orbits each require `24` distinct four-factor
  tensor components.  Even with perfect common-subexpression elimination,
  a per-orbit evaluator needs at least one multiplication per component,
  i.e. `Omega(r²)` Fp2 multiplications.  The `r²` grid scan was removed, but
  per-orbit tensor expansion remains `E=r²+2`; cross-orbit Fseries/interval
  aggregation is required for a genuine exponent below 2.

The finite all-rung OLS fit gives slope `1.9498` only because of small-`r`
constant overheads; the last-pair exponent `1087 -> 16693` is
`1.999999927` for Fp muls and `1.999992904` for support orbits.  No
sub-`r²`, `Lp`, 100x, or 256-bit claim is made.

## Advisor preflight

Pre-edit preflight was attempted before any task edit:

* Codex provider returned `status=401 Unauthorized` (refresh token revoked).
* Claude fallback returned exit 2: `could not parse the claudex alias env from
  ~/.bashrc`.

A fresh post-implementation retry reached Codex (`exit 0`) but returned a
generic `**Status: Blocked.**` refusal with no design advice.  Full evidence is
in `reports/s4-symbolic-orbit-generation-advisor.txt`; no mathematical claim
was verified by the advisor.

## Exact operation accounting

The vectorized fast contraction's exact formula per nonzero support
representative is:

```
10                # 2 support-coordinate + 8 plane-index Fp mults
+ 21 * |G|        # 3 specs * (4 kernel + 1 a_prod + 2 scale-pair) per group element
+ 15 * req_count  # req_count entries * 3 F2 muls * 5 Fp muls/F2 mul
```

Origin entries add `15 * origin_required`.

| curve | r | group | support orbits | `3*orbits` | required entries | Fp muls formula | route wall (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `p19/r13` | 13 | 72 | 6 | 18 | 283 | 11,855 | 0.101 |
| `p37/r31` | 31 | 24 | 51 | 153 | 2,003 | 55,745 | 0.102 |
| `p67/r73` | 73 | 24 | 223 | 669 | 5,331 | 194,073 | 0.115 |
| `p313/r349` | 349 | 24 | 5,076 | 15,228 | 121,803 | 4,435,595 | 0.652 |
| `p1033/r1087` | 1,087 | 24 | 49,233 | 147,699 | 1,181,571 | 43,028,813 | 4.764 |
| `p16477/r16693` | 16,693 | 24 | 11,610,678 | 34,832,034 | 278,656,251 | 10,147,731,743 | 97.207 |

At p15 the symbolic count stage takes `2.246 s` with no plane-grid scan;
the exact route takes `97.207 s`, row wall `103.113 s`, peak RSS
`245,224 KiB` for the complete probe.  All six rows have zero
`active_legacy_orbit_calls`, `active_legacy_stream_calls`, `original_norm_W`,
`cf_get_tensor`, `inner_inverse`, `find_E3_points`, `full_box_table`, and
`meshgrid` counters.  p19 route negative controls fail as required.

The OLS fit over rungs `31,73,349,1087,16693` is `1.9498` for Fp muls and
`1.9736` for support orbits, but the last-pair exponents are essentially
`2.000` as shown above; the verified asymptotic obstruction is `Omega(r²)`.

## What changed versus 93b4062 / 88aa305

* `scripts/s4_symbolic_orbit_generation.py` generates multiplier-group,
  projective-line and coset counts in `O(r)` line orbits without scanning
  `(h,j) in F_r²`; it compares those symbolic counts with the actual route
  contraction counts.
* It installs the exact support route for the added `p1033/r1087` and
  `p16477/r16693` scaling rungs and records the actual vectorized Fp/F2
  operation formula.
* It records the per-orbit `Omega(r²)` lower bound as the decisive
  obstruction to the proposed no-expansion goal.

No full Section 4 diagonal-weight Fseries was executed at p15 in this
receipt.  For reference, the 1D/2D formal schedule at p15 has `B=512`,
`d=2`, `l=6`, `m=15`, `H~1.26e8`; instantiating a cross-orbit Fseries
contraction is the next required step, not a claim made here.

## Replay and hashes

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_symbolic_orbit_generation.py
```

Exit `0`; stdout SHA-256:
`9d9603c4e4d8b21834f1eb5b3fe5662cda50ccae89aa814cfc26a79f510617c7`.
Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`; pinned single-thread
environment.  Total probe wall `115.43 s`; peak RSS `245,224 KiB`.

| file | SHA-256 |
|---|---|
| `scripts/s4_symbolic_orbit_generation.py` | `87d9005078110d80c056f1b94c741d9a4cfb23072fa4449661be211a68e1fb18` |
| `reports/s4-symbolic-orbit-generation.json` | `30de7dc89a5a599ca8a391bcb833a4383018225d5e94f52132b211e3d73c1104` |
| `reports/s4-symbolic-orbit-generation-advisor.txt` | `2095e5d29d21f893d5b5bc1aa36096e28e449263930165e42b9fab983ce0fc43` |

Upstream snapshot `artifacts/clanker-vs-the-curve-upstream/` unchanged; all
six `formal-results.txt` lines preserved.  No workflow ceremony or upstream
push.
