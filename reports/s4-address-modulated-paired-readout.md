# s4-address-modulated-paired-readout

Status: **Refuted on actual p37/p67 frames (exact kernel obstruction; independent replay pending)**

## Actual-frame slice ranks (slot0 fixed to e_i; P_i has 729 active paired rows, T_i has 405 rows)

| curve | p/r | r^2 | i | rank P_i | rank [P_i;T_i] | kernel inclusion | witness |
|---|---:|---:|---:|---:|---:|---|---|
| canonical_p19_r13 | 19/13 | 169 | 0 | 169 | 169 | True | - |
| canonical_p19_r13 | 19/13 | 169 | 1 | 169 | 169 | True | - |
| canonical_p19_r13 | 19/13 | 169 | 2 | 169 | 169 | True | - |
| larger_p37_r31 | 37/31 | 961 | 0 | 729 | 837 | False | free_col=729, Tnz=105, sha=3df14568cc |
| larger_p37_r31 | 37/31 | 961 | 1 | 729 | 837 | False | free_col=729, Tnz=105, sha=3df14568cc |
| larger_p37_r31 | 37/31 | 961 | 2 | 729 | 837 | False | free_col=729, Tnz=105, sha=3df14568cc |
| larger_p67_r73 | 67/73 | 5329 | 0 | 729 | 837 | False | free_col=66, Tnz=72, sha=c32fe62806 |
| larger_p67_r73 | 67/73 | 5329 | 1 | 729 | 837 | False | free_col=66, Tnz=72, sha=c32fe62806 |
| larger_p67_r73 | 67/73 | 5329 | 2 | 729 | 837 | False | free_col=66, Tnz=72, sha=c32fe62806 |

## p19/r13 affine-line decoder and 405 parity

- full slice parity `T_i=(A+d_iB)P_i`: `[True, True, True]` for `d=[1, 2, 3]`
- slice-level two-pair 405 parity (constant first factor x=(1,2,3)): `True`
- true lifted paired vector differs from `sum_i x_i P_i`: `True`; off-diagonal true paired nonzeros `390`
- literal two-pair formula with true quadratic paired kernel: exact=`False`, mismatched 405 entries=`44`
- weight-swap control `(d_j-d_i) B P_i v`: exact=`True`, nonzero residual entries=`4`

## Obstruction and controls

- Exact kernel obstruction on p37/r31 and p67/r73: `rank(P_i)=729`, `rank([P_i;T_i])=837`; there exists v with `P_i v=0` and `T_i v!=0`. No A,B,d_i can satisfy `T_i=(A+d_iB)P_i`.
- Synthetic constant-d control (100538c p=103/r=17): paired rank `13`, unpaired target raises to `14`, no linear readout `True`.
- p15 conditional `2C_P+r+810m` (m=6561, C_P=73,437,804): `152,206,711` = `54.62%` of r^2; below r^2=`True`, beats 100x threshold `108,676,212.51`=`False`. Since p37/p67 refute the theorem, this is arithmetic only.

## Provider interface

- `address_modulated_component_provider(p,A,B,P,Q,r,x,d)` returns `component_sums=(S81[81],Sd[4,81])` in original factor order, slice ranks, counts and obstruction. On p19 it is slice-exact; on p37/p67 it reports `factorization_exists=False`.

Advisor preflight: `after-cyclic-dense-next` (`/home/majorplayer/.codex/sessions/2026/12/22/rollout-2026-12-22T02-56-09-01a298e3-64d4-7b80-99ff-15b1407a67e2.jsonl`).

Peak RSS: 446772 KiB; wall: 15.627s.
