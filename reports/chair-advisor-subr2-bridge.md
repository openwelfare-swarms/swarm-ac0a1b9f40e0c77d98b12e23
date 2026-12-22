# Chair advisor consult: sub-\(r^2\) bridge from the existing reductions

**Consult:** clean finite-ring scratch, provider `codex`, model `gpt-6.3-astra`,
slug `chair-subr2-bridge`.

## Exact answer

There is a **conditional subquadratic bridge using the local K-law**, not the
paired total. It uses integer lifting and auxiliary prime fields; it is not a
uniform algebraic circuit over \(\mathbb F_p\).

Freeze one slot along lines parallel to its kernel. Divide each line into
\(B^2\)-term blocks, with \(B\) a power of two. For each remaining sequence
\(G_t=F(x+at)\), write

\[
t=u+Bv,\qquad
d=\lfloor u/2\rfloor+B\lfloor v/2\rfloor,\qquad
e=t-2d.
\]

Then

\[
G_t=
\frac{K_{:,j}\big(V_2(G_{t-d})\otimes V_2(F(ad))\big)}{G_e[j]}.
\]

Only four seeds \(e\in\{0,1,B,B+1\}\) are needed, choosing nonzero pivots.
Precontract \(K\) and invert pivots modulo \(p\) before lifting. Evaluate blocks
modulo successive small primes \(q\), grouping identical reduced seeds and
summing frozen weights. Each prime has at most \(3^{12}q^{48}\) groups. The CRT
product exceeding
\[
r^2p(6p^3)^{3B}
\]
suffices by the depth-\(\log_2 B\) recurrence.

For \(\log p=r^{o(1)}\), choosing \(B=\Theta(r^{1/26})\) gives
\[
r^{51/26+o(1)}
\]
work including grouping. The prime-size estimate follows from Chebyshev
bounds.

## Advisor's measured experiment

`p=103`, `r=17`, `B=4`, with
\(L=((1,0),(0,1),(2,3),(5,7))\). All 81 coordinates and four arbitrary-slot
variations matched enumeration. One sum required:

- `1,337,805` multiplications
- `869,472` additions/subtractions
- `65` inversions across fields
- excluding integer reconstruction

Direct enumeration needed only `52,020` operations. The construction is
asymptotic, not presently competitive at that finite size.

## Scope and mismatch findings

- The quotient remains state-specific; the terminal counts supply no weight
  extractor.
- The rank counterexample excludes linear paired readout, not nonlinear
  reconstruction.
- No unconditional \(p\)-independent field-operation improvement is
  established.
- The literal Section 4.2 diagonal Fseries table is not the sub-\(r^2\)
  contraction; terminal support counts alone are insufficient because the
  weighted sum requires the table/reconstruction.

## Next decisive test

Implement the local K-law block recurrence with exact integer lifting and CRT
on the actual finite-ring instances. Require:

1. exact parity with direct enumeration for all 81 coordinates and variations;
2. all setup, pivot inversions, grouping, CRT, and integer reconstruction
   charged;
3. no hidden \(r^2\) scan;
4. measured block sizes and scaling exponent on p19/p37/p67/p313/p1033/p15.

Until that replay is committed, the advisor's result is a **conditional
construction**, not a verified sub-\(r^2\) improvement of the current route.
