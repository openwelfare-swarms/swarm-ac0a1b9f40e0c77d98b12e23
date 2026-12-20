# Independent verification of symbolic orbit generation (e4c16a5/ebdde44)

- **Task:** `s4-symbolic-orbit-generation-verify`
- **Status:** Verified: O(r) symbolic support tables and no-r^2 grid scan, exact route through p15, and generic 24-entry Omega(r^2) obstruction; metadata discrepancies recorded for p19/p37 orbit histograms/global req counts.
- **Verdict:** Verified for counts, no-scan generation, route parity, and obstruction. Refuted only the stronger false reading that p19/p37 support_stats histograms or evaluated counts are minimal orbit histograms/entries.

## 1. Replay and route

- Candidate commits: code `e4c16a5efabccdda94208b4d2f9b09c265e08b43`, receipt `ebdde44`.
- Clean replay deterministic-equal: `True`; candidate wall `109.624 s`, RSS `245248 KiB`.
- Candidate replay stdout SHA-256: `87add461fb9db254c6777741b41c4cd9ef827117bbf4b7397005aae88377ffa1`.

## 2. Independent orbit and obstruction checks

| curve | r | G | line orbits | support orbits | req/orbit | expanded entries | fp mul formula | route ok | [t_hat]P=Q |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| canonical_p19_r13 | 13 | 72 | 3 | 6 | 56 | 283 | 11855 | True | True |
| larger_p37_r31 | 31 | 24 | 4 | 51 | 40 | 2003 | 55745 | True | True |
| larger_p67_r73 | 73 | 24 | 20 | 223 | 24 | 5331 | 194073 | True | True |
| larger_p313_r349 | 349 | 24 | 89 | 5076 | 24 | 121803 | 4435595 | True | True |
| p1033_r1087 | 1087 | 24 | 272 | 49233 | 24 | 1181571 | 43028813 | True | True |
| p16477_r16693 | 16693 | 24 | 4175 | 11610678 | 24 | 278656251 | 10147731743 | True | True |

All symbolic line/support counts and required-entry formulas match the
independent computation.  p15 route invariants are exact: `t_hat=7`,
`[t_hat]P=Q`, `rank(T_o)=16`, `K_certificate=true`, K `323/328`,
zeros/simple/multi `65/32/33`, and all legacy counters zero.

### Obstruction

For the free order-24 generic curves, the independent calculation
confirms `A=(r^2+23)/24`, `req=24`, `E=24(A-1)+3=r^2+2`, and the
actual fast-contraction Fp-mul formula
`(10+21*24+15*24)(A-1)+45 = 874(A-1)+45`.
At p15 this is exactly `10,147,731,743` Fp muls
(`36.416667 r^2`).  Since every order-24 orbit
requires 24 distinct four-factor entries, a per-orbit evaluator
needs `Omega(r^2)` tensor work; removing the `r^2` grid scan alone
cannot make total work sub-`r^2`.

## 3. Findings and limits

- **Supported:** O(r) symbolic projective-line/coset support generation
  has no `r^2` grid scan; line/coset tables are O(r), and the source
  checks and counters pass on all six curves.
- **Verified discrepancy (metadata, not count formula):** ebdde44's
  `support_stats.orbit_sizes` is a simplified `{G: A-1}` histogram.
  For p19/p37 it does not match the true nonzero orbit histograms
  `{72:1,24:4}` / `{24:35,8:15}`.  `support_orbits` (6/51) and the
  free-action obstruction on p67/313/1087/p15 remain exact.
- **p19/p37 evaluated counts:** their `required_entries_per_generic_orbit`
  (56/40) and evaluated totals (283/2003) are the fast evaluator's
  global `req_list` counts, not the minimal 155/1673 entries of the
  old 88aa305 orbit path.  This overcounts p19/p37 but is a constant
  small-r effect; the generic p15 obstruction `E=r^2+2` is exact.
- **No scan claim scope:** the count/support tables are O(r), but the
  contraction still visits `A-1=(r^2-1)/24` representatives and
  evaluates `req` entries each; total work remains Theta(r^2).
- **Remaining category:** the fast evaluator still performs the
  per-representative transform-scalar (`21|G|`) and 24-entry
  four-factor tensor contraction (`15*req`), giving 874 Fp muls
  per nonzero orbit at j0; cross-orbit Fseries aggregation is the
  next required reduction.
- Independent slopes: OLS fp-mul `1.9498198`, last-pair `1.9999999273`; support-orbit last-pair `1.9999929041`.
- No Lp[1/2,O(1)], 100x, or 256-bit claim.
- Advisor preflight: default Astra returned a policy `Blocked` refusal
  without inspecting files; evidence is hashed in the JSON.  The
  concrete falsification is the p19/p37 histogram/evaluated-count
  discrepancy, while the generic 24-entry obstruction is exact.

## 4. Receipt

- Verification script: `scripts/s4_symbolic_orbit_generation_verify.py`
- Command: `Extract e4c16a5 and ebdde44 fresh, run candidate scripts/s4_symbolic_orbit_generation.py --out-json replay.json, then scripts/s4_symbolic_orbit_generation_verify.py --candidate-root <e4c16a5> --candidate-json replay.json --committed-json reports/s4-symbolic-orbit-generation.json --candidate-stdout candidate.stdout`
- Seed: `None` (deterministic)
- Python: `3.14.10`
- Wall: `3.156 s`; peak RSS: `114956 KiB`
- Candidate replay stdout: `87add461fb9db254c6777741b41c4cd9ef827117bbf4b7397005aae88377ffa1`
- Candidate script/committed/replay JSON SHA-256: `87d9005078110d80c056f1b94c741d9a4cfb23072fa4449661be211a68e1fb18` / `30de7dc89a5a599ca8a391bcb833a4383018225d5e94f52132b211e3d73c1104` / `a7dbb0fe6cc8c9f3b937999d32dece45f4877f8d2ea89cb2246eab28ef56bb02`
- Advisor evidence: `reports/s4_symbolic_orbit_generation_verify_advisor.txt` SHA-256 `51425d949448cd7e8a8294ea6f673839acd08562ada7cc46e812bd4c88eaa6fd` (returned_policy_blocked)
- Formal-results exact: `True` (6/6 lines)

