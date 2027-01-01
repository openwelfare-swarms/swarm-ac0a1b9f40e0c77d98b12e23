# s65-p67-h0-moment-control

**Status: the weighted four-form \(V_2\) moment contraction reproduces a
full \(64\times64\) p67 \(H_0\) cell on all 81 value outputs, but the
charged moment construction is 15.19x more expensive than direct
summation.**

Take the full p67 digit box \([0,64)^2\), centered at \(c=(63/2,63/2)\),
and a fixed base center. For each digit point \(z\):

```text
eta = z - c
M_i = K_:,2(V2(F(L_i c)), V2(F(L_i eta)))
    = F(L_i(c+eta)) * F2(L_i(c-eta)).
```

The reflected-frame weight is

```text
w(z) = 1 / product_i F2(L_i(c-eta)).
```

Thus the four-form moment

```text
O[beta_0,beta_1,beta_2,beta_3]
  = sum_z w(z) product_i V2(F(L_i eta))_beta_i
```

contracts with the parent features at \(c\) to give

```text
sum_z product_i F(L_i z)[j_i].
```

The execution checked all 4,096 points and all 81 value coordinates:

```text
cell                         64 x 64
points                       4,096
moment entries               6^4 = 1,296
output coordinates           81
value mismatches             0
```

## Charge comparison

The direct value cell uses two 9-entry pair products, one 81-entry outer
product, and output accumulation. Pair and outer products require no
internal additions:

```text
per point: 99 products + 81 accumulations = 180 gates
cell:      4,096 * 180                     = 737,280 gates
```

The moment construction charges, per point, four V2 lifts, the reflected
weight, the balanced \(6\times6\times6\times6\) tensor product, and its
accumulation:

```text
per point: 24 + 21 + 1,368 + 1,295 = 2,708 gates
formation:  4,096 * 2,708           = 11,091,968 gates
center contraction + final readout  =   106,128 gates
total                               = 11,198,096 gates
ratio                               = 15.1884x direct
```

So the unoptimized four-form moment is exact but not a gate reduction.
It is a concrete \(H_0\) building-block control: any successful moment
route must beat it by sharing the offset moments across centers or by a
cheaper contraction order.

## Sharing does not rescue materialization

Grant every offset tensor \(V_2(F(L_i\eta))\) and every scalar weight for
free, shared across all centers. For each offset, multiplying the rank-one
tensor by its weight and accumulating it into the 1,296-entry moment still
takes

```text
1,296 multiplies + 1,295 additions = 2,591 gates.
```

For the cell:

```text
4,096 * 2,591 = 10,612,736 gates
ratio to direct = 14.3944x.
```

Thus sharing offset tensors across centers cannot make a materialized
four-form \(V_2\) moment beat direct enumeration. A cheaper \(H_0\) route
must avoid forming the 1,296-entry moment itself.

## Center-independent normalized moment

Using \(V_2(F(0))=(0,0,0,0,0,1)\),

```text
K_:,2(V2(F(x))/F2(x), V2(F(0))) = F(x).
```

Therefore every cell can instead be read as \(K_0^{\otimes4}\) on the
point-local moment

```text
N[alpha_0,...,alpha_3]
  = sum_z product_i (V2(F(L_i z)) / F2(L_i z))[alpha_i].
```

This removes all center-dependent weights and all per-point K calls. It
was executed on the same full 64x64 p67 cell:

```text
normalized-moment value mismatches      0 / 81
nonzero entries in each K0 slice        3
charged normalized circuit              11,159,969 gates
ratio to direct                         15.1367x
```

It is slightly cheaper than the centered moment but still cannot beat
direct summation because the 1,296-entry tensor is materialized.

## Non-materialized normalized contraction

The fixed `K0` slice has only three nonzero entries, selecting
\(F_0,F_1,F_2\) from normalized \(V_2\). Therefore the moment does not
have to be formed at all: read the three coordinates directly and take
their four-way outer product.

This was executed on all 4,096 points with **0/81 mismatches**:

```text
four V2 lifts                         24
batch-inverse allowance               12
twelve normalization scales           24
four-way 3^4 outer product            99
81 output accumulations                81
per point                            240 gates
cell: 4,096 * 240                  = 983,040 gates
ratio to frames-free direct         = 1.3333x
```

Thus avoiding materialization cuts the normalized circuit from
11,159,969 to 983,040 gates, an **11.35x** reduction. The remaining
33.3% over frames-free direct is exactly the normalized-feature charge,
before any frame-generation cost.

## P64 pointwise \(H_0\) scale

The verified character-tree certificate gives the padded-axis membership
count

```text
U = 9,223,372,120,299,772,879.
```

Every pointwise \(H_0\) program visits \(U^2\) ordered memberships.
Granting every frame and normalized feature for free, the non-materialized
cell contraction still costs:

```text
ordered memberships             U^2
                              = 85,070,593,269,523,128,029,091,330,738,983,948,641

value channel: 180 * U^2
                              = 15,312,706,788,514,163,045,236,439,533,017,110,755,380

all 405 channels: 864 * U^2
                              = 73,500,992,584,867,982,617,134,909,758,482,131,625,824
```

Both are far above the 1,138,695,161-gate ceiling before frame generation.
Therefore a complete below-gate \(H_0\) route must avoid visiting every
ordered membership; no cell-level contraction order alone can close it.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p67_h0_moment_control.py
```

Artifacts:

- `scripts/s65_p67_h0_moment_control.py`
- `reports/s65-p67-h0-moment-control.json`
