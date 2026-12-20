# Setup-based full-box K4 provider API (`s4-k4-provider-api`)

**Status:** `Verified` finite setup-only `full_box_provider` API (no secret
`t`, no `formal_fseries_full_box.full_box_table` fallback call), exact
`4db063b` D/dD/c/alpha/beta parity and negatives on canonical `p19/r13` plus
larger `p37/r31` and `p67/r73`; **no** `Lp[1/2,O(1)]`, `100x`, or 256-bit
claim.

## API

`prototypes/s4_k4_full_derivative_box.py::full_box_provider` has signature

```
full_box_provider(p, A, B, P, Q, r, weights=None, expanded_weights=False)
```

It takes only public/setup data (no `t`), and returns a provider record
containing:

- `c`, `cval`, `gcomp`, `g1`, `alpha`, `beta`,
- `D_total`, `dD_totals`, `specs`, `cols`, `prodS`, `col0dd0`,
- `support_points`, `r2_traversed`, `plane_box_points_enumerated`,
- `point_label_terms_total`, `f2_tensor_muls_formula`,
  `f2_fac_weight_scales_formula`,
- `weights_source`, `interval_weight_info`,
- `full_box_table_fallback_used = false`.

The default `weights=None` uses the exact all-ones `[0,r)^2` box indicator;
passing `expanded_weights=True` runs Section 4
`plane_interval_weights(r, p)`. A separate setup-based K4 recursion entry
point `recursion_81_derivatives_setup(p, A, B, P, Q, r, cutoff=16)` is also
exposed for the no-plane-scan truncated `U_{1,0}` table.

The proof harness monkeypatches
`formal_fseries_full_box.full_box_table` with a raising sentinel while calling
the provider: `full_box_table_fallback_calls = 0` on every curve.

## Exact provider parity and provenance

| curve | `p`/`r` | weights source | support | `r2_traversed` | point-label terms | `c` | `gcomp` | `g1` | D/dD/analytic exact | weight negative |
|---|---:|---|---:|---|---:|---|---|---|---|---|
| canonical | 19/13 | Section 4 interval weights | 169 | true | 68,445 | `(6,0)` | `(0,7)` | `(0,0)` | true | true |
| larger | 37/31 | Section 4 interval weights | 961 | true | 389,205 | `(4,0)` | `(0,6)` | `(0,28)` | true | true |
| larger | 67/73 | all-ones box | 5,329 | true | 2,158,245 | `(25,0)` | `(0,35)` | `(0,0)` | true | true |

All three curves satisfy:

- `D_exact_vs_4db = true`, `dD_exact_vs_4db = true`,
  `analytic_exact_vs_4db = true`,
- `negative_weight_perturbation_detected = true`,
- route negatives `negative_nonisotropic_ok = false` and
  `negative_mu_ok = false`,
- `provider_has_secret_t_parameter = false`,
- `full_box_table_fallback_used = false` and fallback call count `0`.

The all-ones box and Section 4 interval weights agree on canonical
`p19/r13`: `same_box_interval_vs_all_ones_p19 = true`.

## Honest limits

- The full-box provider still evaluates the `r^2` box support
  (`r2_traversed = true`); it is a setup-only full-box provider, not a
  sub-`r^2` full-box algorithm. The `r^2` flag and point-label term counts
  are returned explicitly in the provider record.
- The separate `recursion_81_derivatives_setup` path is the no-plane-scan
  truncated `m=2/H=16` K4 recursion (`r2_traversed = false`).
- Finite curves/tests only; no `Lp[1/2,O(1)]`, `100x`, or 256-bit claim.

## Receipt

- Provider: `prototypes/s4_k4_full_derivative_box.py::full_box_provider`
- Proof harness: `prototypes/s4_k4_provider_api_probe.py`
- Machine receipt: `reports/s4-k4-provider-api.json`
- Command:
  ```
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
    /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/s4_k4_provider_api_probe.py
  ```
- Exit `0`; wall `4.836 s`; peak RSS `422,440 KiB` on this run.
- Fresh-archive replay of commit `c2ef1ee`: exit `0`; wall `2.577 s`; peak
  RSS `111,776 KiB`; all assertions passed. Replay JSON SHA-256 is
  `0e798cef...` (timing fields differ from the committed `ee820974...` run).
- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`.
- Input SHA-256s in JSON:
  - `prototypes/s4_k4_full_derivative_box.py` `4e55a09b...`
  - `prototypes/formal_fseries_full_box.py` `25fa0aae...`
  - `prototypes/formal_interval_recursion.py` `2e01c3e1...`
  - `scripts/s3_b_full_route.py` `61c7ce2f...`
- Output JSON SHA-256 on this run:
  `ee8209747c89cb7d600865dc6c2dc58e782c101487f55c7d5d91a264b111b37c`.
