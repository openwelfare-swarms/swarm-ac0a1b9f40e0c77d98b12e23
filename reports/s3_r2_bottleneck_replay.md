# Independent replay of `s3-r2-bottleneck-attack` (834c398)

- **Audited commit:** `834c3989bb0fc25bd202541ee2132638ca381538`.
- **Fixed descendant:** `baec4e376a845b4f3aa6029a4764654264b58c9b` (receipt-only metadata fixes; behavior/counts unchanged).
- **Status:** `Verified` finite exact replay; no 100x/asymptotic/256-bit claim.
- **Environment:** Python 3.14.10, NumPy 2.5.5, python-flint 0.9.0; pinned single-thread env.
- **Fresh archive replay:** canonical `p=19/r=13` passed all 21 keys, exact `D/dD/K` vs deep, `t_hat=7`, `[t_hat]P=Q`, no `q_index`.
- **Independent arithmetic checks:** batched three-label evaluation exactly equals repeated naive `_eval_one_label`; fast E[3] exact equals accepted enumeration on `p=19,67,1033,2069`; chunked K checks report `bad_val=0`, `bad_der=0` on canonical (49 pairs) and `p=67/r=73` (1369 pairs).
- **Account replay:** `440,167 -> 27,702` F2 = `15.889358x`; JSON SHA-256 `79656c0e541c1f6b22b8a1a8fa30eecb69f8a22e69e97e91a654c7bd8e350ce1`.
- **Ladder replay:** 15/15 pass, total `14.35 s`, max `r=1087` (11 bits), peak child RSS `156,808 KiB`; JSON SHA-256 `111881c805fe790786171f7d1dcf7da1e1bda6b4b368e15ef2393691c07c64d6`.
- **Discrepancy noted:** audited `834c398` canonical metadata reports route negative `t_hat=7/zeros=65` rather than accepted deep `t_hat=null/zeros 9/65`; this is fixed in `baec4e3`.

Reproduce in a fresh `git archive 834c398` with `scripts/s3_b_full_route.py` and `scripts/s3_b_full_route_account.py`.
