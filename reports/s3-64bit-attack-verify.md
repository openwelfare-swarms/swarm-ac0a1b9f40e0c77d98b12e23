# Independent verification of `d80a332` (`s3-64bit-attack-verify`)

**Target:** kappa-quill `d80a332` — exact 64-bit matched-order plane-target
Pollard-rho recovery. **Verdict:** `Verified` for the finite claims below;
one arithmetic/rate discrepancy and one missing-receipt RSS field noted, plus
portability caveat. Scope is **plane-target generic Pollard-rho**, not the
full 21-key/D_L/K route or a subexponential/128/256-bit claim.

## Fresh archive and toolchain

```bash
git archive d80a332 | tar -x -C /tmp/brine-rho64-replay-1797718128
cd /tmp/brine-rho64-replay-1797718128
gcc -O3 -march=native prototypes/rho64_solver.c -o /tmp/rho64_solver_replay
```

Python `3.14.10`, GCC `16.2.1`, Sage `10.10`; pinned single-thread env
(`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1`).

SHA-256 at `d80a332`:
- `prototypes/rho64_solver.c` `a1690387bdc5eca69e4f4f2c24ee629b62243f4a987e31b8c7ed891317fe028e`
- `prototypes/rho64_route.py` `a00ad9493923697f770b86bc11f697f2c650c0e65b6115537962aac8580dd9ad`
- `reports/s3-64bit-attack.json` `e29a96a2f6f7bc723ff9f94ff29a2ea41f3a03e6a994abfdc367ce0c5e7e820c`

## Claim-by-claim result

| claim | independent replay | status |
|---|---|---|
| curve `p=9223372037854778803` prime, `r=9223372043186831161` prime, `#E(Fp)=r`, matched 64/64 bits, `P` order `r` | fresh Sage check (no candidate imports): `p_prime True`, `N_eq_r True`, `r_prime True`, `p_bits 64 r_bits 64`, `P_r_O True`, `P_nonzero True` | **PASS** |
| public plane target reconstructed from `(p,A,P,Q,r)` and its index is `s=4611686021592798297` | independent Python reconstruction gives `Tv=(4656112155809982237,895765259512365407)` matching report; `[s]P=Tv` true | **PASS** |
| exact Pollard-rho steps `1,138,695,161` | fresh compiled C solver: `found=1 s=4611686021592798297 steps=1138695161 verify=1`; route reports same steps | **PASS** |
| wall ~189.7 s and `t_hat=1234567`, `[t_hat]P=Q` | direct C child `188.79 s`; route replay `194.49 s` (host variance); `t_hat=1234567`, `eq_ok=true`, `tP==Q` verified independently | **PASS** |
| HNF/LLL, norm-r `q`, orthogonal B, plane membership, `t_from_B_ok` | route replay `q=(-2634730822,355117169,464350246,1392780020)`, `lll_steps=127`, `norm_candidates=4`, `orth_ok=true`, `q_in_plane=true`, `t_from_B_ok=true`; direct independent recomputation matches | **PASS** |
| no secret leakage / public child | route invokes C with only `(p,r,P,Tv)`; no `t` on argv or in route computation; `t_hat` derived from public `s/bv mod r` and verified | **PASS** |
| O(1) memory | C solver allocates only 16 increment entries and scalars, no table; short direct `/proc` sample `VmHWM=1,648 KiB`; full-run peak RSS not recorded in committed receipt (see discrepancy) | **Supported** |
| full 21-key / D_L / K at 64-bit | not claimed and not run; route verifies B/HNF/plane/`[t_hat]P=Q` only | **scope confirmed** |

## Non-blocking discrepancies

1. **Throughput arithmetic in `s3_64bit_attack.md`:** it states
   `1,138,695,161 steps (2.6 × 10^8/sec effective)`. Exact calculation is
   `1,138,695,161 / 189.6627 s = 6.004 × 10^6 steps/s` (about 43× lower);
   steps and wall reproduce, only the stated rate is wrong.
2. **Missing RSS field in committed receipt:** report says the Python wrapper
   printed process RSS in the receipt separately, but
   `reports/s3-64bit-attack.json` has no `peak_rss_kib`/RSS field. Direct short
   `/proc` sampling gives `1,648 KiB`; the full-run RSS should be recorded.
3. **Hardcoded `/tmp/rho64_solver`:** `rho64_route.py` compiles to and reuses
   `/tmp/rho64_solver`; fresh archive replay found an existing binary with
   identical SHA-256 `2a82b69b87693a4ed42bb4350e585ce3d5db921df2c84cfa1acf54ad69b3b72c`
   to the freshly compiled replay binary. Correctness unaffected, but clean
   hosts must compile or provide that path.
4. **Wall/RSS run variance:** committed `189.66 s`, direct replay `188.79 s`,
   route replay `194.49 s`; expected host variance.

## Limits

- Plane-target generic Pollard-rho is `O(sqrt r)` time / `O(1)` memory; it
  replaces BSGS's `m=3,037,000,502` baby-step table but is not a new
  subexponential algorithm.
- No full 21-key D_L/K/To/étale recovery at 64 bits and no 128/256-bit claim.
- All row outputs/commands/hashes are recorded in
  `reports/s3-64bit-attack-verify.json`; no candidate edits made.
