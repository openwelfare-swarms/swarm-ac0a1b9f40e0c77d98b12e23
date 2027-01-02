# s71: depth-11 base-64 digit recurrence feasibility

**Worker:** `gln-researcher-70`  
**Target:** real secp256k1 Puzzle #70, scalar interval `[2^69, 2^70)`  
**Budget:** measured plain-affine baseline `20,958,540,544` updates
(`2^34.2868`), `735.098 s`.

## Exact selector

```text
[2^69, 2^70) = [8 * 64^11, 16 * 64^11).
```

The selector is one base-64 digit range `8..15` at position `11`; the lower
11 digits are free.  The lower block has `64^11 = 2^66` words.  The full
interval has `2^69` residues and `I^2 = 2^138` ordered pairs.

## What the depth-11 recurrence would have to do

Let the 11 lower base-64 digits be `d_0,...,d_10`.  A depth-11 digit
recurrence must compute

```text
H_0 = sum_{s,h in I} E(s,h)
```

without visiting the `I^2 = 2^138` pairs.  Even the free lower block alone has
`64^11 = 2^66` words, which is `2^31.713` more than the entire `2^34.287`
budget.  The allowed cost per lower-block word is

```text
2^34.2868 / 2^66 = 2^-31.7132 field ops.
```

So the recurrence must collapse the `2^66`-word block to a constant-size state
(or otherwise avoid materializing the block) before the final leading digit
range `8..15` is summed.

## Exact p67/r73 control

On the smallest fixture with the same K-law/character structure
(`p=67, r=73`, normalized forms `[[1,0],[0,1],[7,60],[60,66]]`), the natural
base-64 digit transition for appending a digit at the 11-digit weight has
exact rank `73 = r`: it is the full residue-vector transition, not a small
constant-size state.  The p67 control also gives the exact tensor
`E(s,h)`; the output-0 tensor has shape `73 x 73`.  Natural digit-cut
flattenings at cut 1 and cut 2 have ranks `4` and `1`, respectively, for this
control.  A direct depth sequence over the 64^d digit words was also
computed: all 81 output coordinates satisfy a common order-7 recurrence
`H_{d+7}=25H_d+27H_{d+1}+33H_{d+3}+41H_{d+4}+9H_{d+6}` with zero
mismatches over 76 retained transitions.  This is a p67-only consequence of
`64^3=1 mod 73`; it is not yet a constant-size recurrence on the real
secp256k1 period, and it does not by itself produce the initial 7 states
without explicit H0 work.

## Exact p64 control

The committed p64 selector has

```text
Delta = 50,656,442,824
Delta/r = 5.492182532246346e-09
Delta bits = 36
base-64 digits = [8, 39, 63, 22, 11, 47]
post-H0 character-tree ledger = 1,099,902,339
explicit H0 reference = 117,227,276,141,327,195,962,565,270,095,333,650,830,921.
```

The p64 depth-6 tree is exact and fits under its ceiling, but the depth-11
secp256k1 interval has a different selector structure: it is not a complete
period and its lower block is `2^66` words.

## Status

**Blocked, not solved.**  No exact closed depth-11 K-law digit recurrence is
currently supplied by the committed formulation.  The exact immediate
obstruction is:

1. the natural digit transition has full `r`-rank at the p67 control;
2. the free lower block has `2^66` words;
3. explicit `H_0` remains `2^138` pairs;
4. all three are above the `2^34.29` budget unless a genuinely sublinear
   state/transition map is constructed.

Artifacts:

- `scripts/s71_depth11_digit_recurrence_probe.py`
- `reports/s71-depth11-digit-recurrence.json`
- this note.
