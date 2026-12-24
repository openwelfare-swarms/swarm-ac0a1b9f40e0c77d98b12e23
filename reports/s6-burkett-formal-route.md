# s6-burkett-formal-route

**Status: weighted mask transform and mask-level 256-bit gate PASS; the full
dense tensor-entry and `K_D` charge remains open.**

## Weighted mask transform

For positive weights `w_i`, work over

```text
R = F_p[T,T^-1]
A = R[z_1,...,z_m] / (z_1^2 - T^(4w_1), ..., z_m^2 - T^(4w_m)).
```

Writing `mu(delta) = sum_i w_i delta_i`, the duplication exponent

```text
e(delta,gamma) = 2(mu(delta xor gamma) + mu(gamma) - mu(delta))
```

is exactly the coefficient produced in `A` by
`U_{2D} tensor_A U_{2D}`. The primitive relation is
`z_i^(a_i) z_i^(b_i) = T^(4w_i a_i b_i) z_i^(a_i xor b_i)`, so the
ordered tensor factors and every `T`-shift are preserved.

Evaluating the `z_i` at `+/-T^(2w_i)` gives the weighted Walsh-Hadamard
transform. With `s_a = T^(2mu(a))` and

```text
F_x = sum_a (-1)^(x.a) s_a V_a,
C_delta = s_delta^-1 2^-m sum_x (-1)^(delta.x) F_x tensor_R F_x.
```

Because `K_D` is `R`-linear, no commutation obstruction arises under the
stated identity. The transform replaces the direct `4^m`-term mask-pair
enumeration by `2^m` pointwise tensor products, `2^m` `K_D` applications and
two `m 2^m` Walsh butterflies.

The exact Laurent-polynomial probe in `scripts/s6_burkett_formal_route.py`
compared the direct ordered expansion with the weighted transform for
`m=2,3,4` and weights `(1,2,3,5)`:

| `m` | Masks | Direct ordered terms | Ordering checks | Disagreements |
|---:|---:|---:|---:|---:|
| 2 | 4 | 16 | 4 | 0 |
| 3 | 8 | 64 | 8 | 0 |
| 4 | 16 | 256 | 16 | 0 |

All `336` ordered terms and all `28` isolated ordering checks passed with
zero tensor or ordering disagreements.

## Exact 256-bit mask count

At `m=67`, `N=2^67=147573952589676412928`. The weighted transform charges:

| Operation | Count |
|---|---:|
| Forward Walsh additions | `67N` |
| Inverse Walsh additions | `67N` |
| Pointwise tensor products | `N` |
| `K_D` applications | `N` |
| Nonidentity forward `T`-shifts | `N-1` |
| Nonidentity inverse `T`-shifts | `N-1` |
| Inverse normalizations | `N` |
| **Mask-level total** | **`139N-2 = 20512779409965021396990`** |

Thus the mask-level total is
`log2(139*2^67-2) = 74.11894...`, strictly below the `2^128` Pollard-rho
step target. This supersedes the earlier naïve conclusion that the formal
schedule necessarily misses the gate by counting only `4^67` direct pairs.

## What remains open

The `139N-2` count charges mask-level operations once each. It does not define
the size of the elements of `R`, the ordered tensor dimensions, or the
internal cost of `K_D`. For dense rank-`r` tensors, the inverse table alone
has `N r^2` words, and entry work can exceed `2^128` under several natural
readings of the draft's `H`. Therefore:

- the weighted mask algebra and mask-level threshold are established here;
- a fully entry-charged 256-bit win is **not established**;
- the high-dimensional `2^67`-mask table was not executed;
- Burkett's asymptotic `L_p[1/2,O(1)]` claim is not refuted, but its constants
  now need the structured tensor-entry and `K_D` analysis.

## Formal schedule

The pinned `formal-results.txt` replay passed byte-for-byte (`6/6` output
lines). The exact Sections 1--4 schedule was computed with integer arithmetic:

| Case | `B` | `d` | `l` | `m` | `H` bits | Direct masks | Direct pairs (log2) |
|---|---:|---:|---:|---:|---:|---:|---:|
| p15/r16693 | 512 | 2 | 6 | 15 | 27 | `2^15` | 34.75 |
| 256-bit | `2^46` | 6 | 10 | 67 | 105 | `2^67` | 140.71 |

The `2^140.71` figure is the direct `105 * 4^67` pair count before table
entries; it is retained as the naïve baseline, not the weighted-transform
count.

## Finite 81-coordinate bridge

The full `[0,r)^2` Fseries 81-coordinate value and four-derivative bridge was
executed on p67/r73 and p313/r349:

| Fixture | Points | `(T,Y)` support keys | 81 value | 4 derivatives | K rank/rows | `t_hat` |
|---|---:|---:|---|---|---:|---:|
| p67/r73 | 5,329 | 2,701 | exact | exact | 323/328 | 3 |
| p313/r349 | 121,801 | 61,075 | exact | exact | 323/328 | 17 |

This bridge also verifies the public frames, quaternion plane, orthogonal
norm-`r` columns, `D,dD`, no `q_index`, and `[t_hat]P=Q`. It still traverses
`r^2` points and is not the high-dimensional mask engine.

The p15 formal schedule is exact. Its accepted public route remains recorded
by the existing `0fa546e`/`a25ebb5` receipts; this run did not rerun the
`166.84 s` p15 route or execute its full 81-coordinate bridge.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  /usr/bin/python3 -B scripts/s6_burkett_formal_route.py \
  --json-out reports/s6-burkett-formal-route.json
```

The JSON receipt contains the exact schedule, replay hashes, weighted-mask
checks and counts, p67/p313 bridge comparisons, and the remaining cost scope.
The clean finite-ring advisor prompt and answer are retained in
`reports/s6-burkett-formal-route-advisor.txt`.
