# s4-transposed-jet-contraction

**Status:** Supported, not verified (independent replay pending): exact reverse-mode 405-output pullback through H16/H40 jet recurrence to terminal factors; forward/adjoint/direct parity and span reconstruction exact; no rho/Lp/100x claim.

**Branch/base:** `work/brine-address-modulated-route` / `650617a`; references 47755f8, ead964e, 6837dcc, 0ca1912.

## 405 -> terminal reverse-mode results

| curve | p/r | H | terminal dim | active cols | rank J | adjoint checked / mismatches | span recon | forward 405 vs Wren | direct ball 81 | reverse s |
|---|---:|---:|---:|---:|---:|---:|---|---|---|---:|
| canonical_p19_r13 | 19/13 | 16 | 4968 | 896 | 147 | 63990 / 0 | True | True | True | 10.18 |
| canonical_p19_r13 | 19/13 | 40 | 9288 | 3184 | 221 | 95985 / 0 | True | True | True | 32.03 |
| larger_p37_r31 | 37/31 | 16 | 4968 | 896 | 147 | 63990 / 0 | True | True | True | 9.20 |
| larger_p37_r31 | 37/31 | 40 | 9288 | 3184 | 221 | 95985 / 0 | True | True | True | 30.06 |
| larger_p67_r73 | 67/73 | 16 | 4968 | 896 | 147 | 63990 / 0 | True | True | True | 9.00 |
| larger_p67_r73 | 67/73 | 40 | 9288 | 3184 | 221 | 95985 / 0 | True | True | True | 28.92 |
| larger_p313_r349 | 313/349 | 16 | 4968 | 896 | 147 | 63990 / 0 | True | True | True | 9.15 |
| larger_p313_r349 | 313/349 | 40 | 9288 | 3184 | 221 | 95985 / 0 | True | True | True | 26.84 |
| p15_p16477_r16693 | 16477/16693 | 16 | 4968 | 896 | 147 | 63990 / 0 | True | True | n/a | 7.64 |
| p15_p16477_r16693 | 16477/16693 | 40 | 9288 | 3184 | 221 | 95985 / 0 | True | True | n/a | 24.49 |

## Exact checks

- Normalization control: `{"adjoint_entries": 12, "adjoint_mismatches": 0, "all_exact": true, "branches": ["pure", "regular"], "has_cancelled_regular": true, "has_pure": true, "has_regular_merge": true, "input_terms": 5, "negative_corrupt_covector_detected": true, "output_terms": 6, "p": 7}`.
- p15 bounded 6/6 fixture exact: `True`.
- All forbidden counters zero: `True`; direct81/Delta/plane/row/orbit/dense-K4-K8/new-pair all zero in the reverse circuit.
- All terminal mask points valid: `True`.
- Reverse op counts and support per row are in JSON (`support`, `leaf_schema`); terminal order is f=0..3, v then w, component 0..vlen-1 per leaf.

## Interface

- `transposed_jet_contraction(p,A,B,P,Q,r,H,verify_wren_forward=True,seed=20261222)`.
- 405 x terminal_feature_dim J, rank, span reconstruction, support, terminal masks, leaf schema.
- Sable can call the same callable for H=4..40; Kappa can replay the forward/adjoint/span controls and leaf schema.

## Limits

- Declared-ball H16/H40 recurrence, not full [0,r)^2 plane box.
- H=16/H40 outputs have rank below 405 on finite tested curves; all 405 rows lie in the reported exact span basis and reconstruct exactly.
- Terminal factors are leaf raw factor vectors (v_f,w_f), not a claim that C_cf/dC_cf coordinates are minimal; leaf_schema exposes z_indices/hf for aggregation.
- pair ops are reused from the accepted forward recurrence (787/3355); reverse adds zero new pair, row or orbit enumeration and no dense K4/K8 multiplication.
- No common-lift J/O kernel containment or rho claim is made; Wren/chair sufficiency gate remains separate.
- No Lp[1/2,O(1)], 100x, or 256-bit claim.

Peak RSS `946,956 KiB`; recorded wall `394.869 s`.
