# K-certificate derivative closure (`s3-k-cert-derivative-close`)

- **Status:** `Verified` for exact canonical replay and p15/r16693 boundary derivative recurrence; no stubbed `bad_der`.
- **Base:** `637cdc0`; this commit replaces the stubbed `_k_certified_assertions` derivative path with `_k_derivative_boundary_check`, checking the accepted dual-frame derivative recurrence exactly on all pairs `(i,j)` with `j=0,1,2`, `i>=j`, `i+j<r` (O(r) pairs).
- **Canonical:** 21/21 keys equal, D/dD/K exact vs deep, `t_hat=7`, both negatives fail, no q_index.
- **p15 fixture:** `p=16477/r=16693`, `t=7`: `ok=true`, `eq_ok=true`, `[t_hat]P=Q`; `K_certificate=true` (`328` rows + FLINT rank `323`), `derivative_pairs_checked=50073`, `derivative_bad_pairs=0`, wall `166.84 s`, peak RSS `487,832 KiB`.
- **Limit:** `Theta(r^2)` label sums remain; p16/r33349 still over 300 s; no 100x/asymptotic/256-bit claim.

## Boundary vs full and negative control

On `p=19/r=13`, `p=67/r=73`, and `p=2053/r=2137`, boundary `j=0,1,2` checks report zero bad derivative pairs and match full `_fast_k_assertions` (`full_bad=0`). A deliberate `+1` perturbation of `K[0][0][0]` is detected by the boundary checker (`badK_boundary_bad=32/211/6403`), proving the derivative check is non-vacuous.
