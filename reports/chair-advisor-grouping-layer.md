# Chair advisor consult: grouping-layer elimination

**Date:** 2026-12-23
**Consult:** clean finite-ring scratch, provider `codex`, model `gpt-6.3-astra`,
slug `chair-grouping-ring`, session `01a2a131-3774-7b82-bb61-a98b9cee163a`.

## Successful answer

The advisor answered the finite-ring question:

1. **Grouping is unnecessary for the stated sum.** For rank-two forms, choose
   two independent forms as coordinates \(x,y\); the other two become
   \(ax+by,cx+dy\). Lower ranks sum over the image with multiplicity
   \(r^{2-\mathrm{rank}L}\).
2. **Exact minimum table reads:** \(3r\) scalar table reads for arbitrary
   explicit \(F\) at rank two. The witness \(F(s)=(1,\delta_0(s),1+\delta_0(s))\)
   shows every table cell can matter. This is a read lower bound, not an
   arithmetic lower bound.
3. **Architecture A — streaming:** for each \(x\), accumulate the last three
   factors over \(y\), form the pair first, then tensor with \(F(x)\).
   Excluding indexing:
   - multiplications: \(36r^2+81r\);
   - additions: \(27r(r-1)+81(r-1)\).
4. **Architecture B — integer packing:** choose binary radix
   \(D>r^2(p-1)^4\), form four packed integers from \(F\) and the linear-form
   constraints, multiply them, and extract the 81 digits. Cost: `12r` shifts,
   `12r-4` packing additions, three wide products, `324` digit extractions,
   `243` additions, and `81` reductions. Quadratic digit capacity remains; it
   is not constant work.
5. **Measured:** both constructions matched direct evaluation on 283 cases
   through \(r=7\), including \(p=r\).

**Missing condition identified by the advisor:** no seed-to-weight map was
specified. A replacement key requires equality of weighted contributions across
every permitted continuation; the recurrence alone does not establish that
equivalence.

## Refined weighted consult

A follow-up consult was sent with the block weight vector and the three fixed
scalar outputs specified. The advisor refused the optimization question,
identifying the local K-law recurrence as an elliptic-curve/cryptanalysis
pattern (`chair-grouping-weighted`, session
`01a2a149-c90d-7bf0-8af9-dbb32099577a`). That refusal is recorded, not treated
as an answer.

## Next question

Ask in a completely application-free form:

> Given the explicit weighted block sum
> \(T=\sum_k w(k)\otimes\Phi(k)\), where \(\Phi(k)\) is determined by the
> four-seed block recurrence and \(w(k)\) is known, what is the minimal
> output-visible key \(Q_g\) (if any) that replaces the full four-corner seed
> tuple? Can the weighted sum be evaluated without grouping keys, auxiliary
> primes, CRT, or block enumeration? Give exact ring-operation counts and a
> small-\(r\) falsification test.

This must include the actual weight map; otherwise the advisor can only answer
the grouping-free streaming/packing question it already answered.
