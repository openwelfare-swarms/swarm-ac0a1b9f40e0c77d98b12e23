# Exact local K-law / grouping specification (for independent advisor)

**Source of truth:** Wren `d04f970`:
`scripts/s4_local_klaw_subquadratic.py`,
`reports/s4-local-klaw-subquadratic.md`.

This note records the definitions actually executed. It deliberately separates
the local \(F_p\) recurrence from the downstream \(F_{p^2}\) scalar route.

## 1. Ring and base objects

- \(p\) is prime; all local table values, \(V(\cdot)\), \(K\), \(W\), and block
  outputs are over \(\mathbb F_p\).
- \(r\) is a prime and the table length: \(F:\mathbb Z_r\to\mathbb F_p^3\).
  In the real fixtures `r = len(F)`; it is not the block rank \(R\).
- `V(x)` (`s4_local_klaw_subquadratic.py:48`) is the six quadratic monomials
  in the fixed order
  \[
  (x_0^2,x_0x_1,x_0x_2,x_1^2,x_1x_2,x_2^2).
  \]
- \(K\in\mathbb F_p^{3\times3\times6\times6}\) is the fixed lifted K tensor.
  For real fixtures it comes from `lift.K6` with reversed monomial axes
  (`real_curve`, lines 280–315).
- `F[u]` is a 3-vector for \(u\in\mathbb Z_r\); `dF[u]` is its first
  variation. `W` is either `F` (value) or `dF` (one derivative slot).
- Four fixed linear forms are
  \[
  L_i(h,j)=a_i h+b_i j\pmod r,\qquad i=0,1,2,3,
  \]
  represented by pairs \(L_i=(a_i,b_i)\) (`real_curve`, lines 289–295).

There is no standalone symbol `g` in the script. The recurrence sequence is
`G_t`; the grouping map is called `key` in the code. If an advisor uses `g`,
define it explicitly as either the sequence or the grouping map below.

## 2. Direct target sum

`direct(F,W,L,p,slot)` (`lines 90–100`) is the exact reference:

\[
\mathrm{direct}(
  F,W,L,p,\mathrm{slot})[k]
=
\sum_{h,j\in\mathbb Z_r}
\prod_{i=0}^{3}
W_i\bigl(L_i(h,j)\bigr)[\text{digit}_i(k)]
\pmod p,
\]

where \(W_{\mathrm{slot}}=W\) and \(W_i=F\) for \(i\ne\mathrm{slot}\), and
\(k\in\{0,1,2\}^4\) is the 81-coordinate index. The four `permute` digits are
the four factor coordinates (`lines 81–87`).

`all_five(K,F,dF,L,p,B)` (`lines 318–342`) computes:

\[
\mathrm{out}_{405}
=
\bigl[\mathrm{value},\mathrm{d}_0,\mathrm{d}_1,
\mathrm{d}_2,\mathrm{d}_3\bigr],
\]

where `value` is `block(..., W=F, slot=0)` and `d_s` is
`block(..., W=dF, slot=s)`. The 405 coordinates are the full invariant
surface. The scalar route downstream uses the three derived label sums
\((c,\alpha,\beta)\); the 405 surface is retained for parity and key checks.

## 3. Block range and corner seeds

`block(K,F,W,L,p,B,slot)` (`lines 103–251`) requires:

- prime \(r\), prime \(B\) power of two, \(2\le B\), \(B^2\le r\);
- \(t=u+Bv\), \(u=t\bmod B\), \(v=\lfloor t/B\rfloor\);
- \(d=\lfloor u/2\rfloor+B\lfloor v/2\rfloor\);
- mathematical remainder \(e=u\bmod 2+B(v\bmod 2)\in\{0,1,B,B+1\}\);
- code corner index `e_idx = (u%2) + 2*(v%2)` in \(\{0,1,2,3\}\), selecting
  `corners=[0,1,B,B+1]` (`lines 125–135`).

The four seed points are \(t=0,1,B,B+1\). All other
\(t\in[0,B^2)\) are evaluated by the plan; `values[t]` is a 3-vector.

For a chosen `slot`:

- \(a,b=L_{\mathrm{slot}}\);
- `dx,dy=(-b,a)` if \((a,b)\ne(0,0)\), else `(0,1)`;
- `ex,ey=(1,0)` if `dy` else `(0,1)`;
- for the three `rest` factors \(i\ne\mathrm{slot}\):
  \[
  s_i=L_i\cdot(dx,dy)\pmod r,\qquad
  c_i=L_i\cdot(ex,ey)\pmod r.
  \]

For `jline` in \(0,\dots,r-1\) and
`start` in \(0,B^2,2B^2,\dots,r-r\bmod B^2\):

\[
o_i=(jline\,c_i+start\,s_i)\bmod r,
\]

and the four corner indices for free factor \(i\) are

\[
(o_i+t\,s_i)\bmod r,\qquad t\in\{0,1,B,B+1\}.
\]

The four corner values for each free factor form one `col`.

The number of blocks is

\[
N=r\left\lfloor r/B^2\right\rfloor,
\]

and the direct tail has

\[
R=r\,(r\bmod B^2)
\]

points (`lines 155–165`).

## 4. Four-seed local K-law recurrence

For a free factor with seed corner values `G_0,G_1,G_B,G_{B+1}`, the script
evaluates, for each non-corner \(t\), with `s=t-d`:

\[
G_t
=
\frac{
K_{:,j}\!\bigl(V(G_s)\otimes V(F(a d))\bigr)
}{G_{e_idx}[j]}
\pmod p,
\]

where \(j\) is the pivot index of the corner seed selected by `e_idx`, and
`G_e[j]` is a nonzero corner coordinate (`lines 200–226`). In the script
`setup(K,F,d*s,p)` precontracts \(K\) with \(V(F(ds))\); the division is
multiplication by the lifted pivot coefficient
\[
\lambda_e=[x_j^{-1}]_p\in\{0,\ldots,p-1\},
\]
reduced modulo the auxiliary prime \(q\). There is no pivot division in
\(\mathbb F_q\): the auxiliary recurrence is
\[
G_t^{(q)}
=(\lambda_e\bmod q)\,(H_{d,j}\bmod q)\,V(G_{t-d}^{(q)})\pmod q.
\]
This is the exact integer-lift identity. The fixture implementation was
correct; the earlier prose that wrote \(x_j^{-1}\bmod q\) was not. The
advisor audit on the p103 fixture recorded 64 records where both rules
agree, 726 where both are defined but unequal, and 26 where the mod-q
inverse is undefined, for 752 distinct records differing out of 816.

The recurrence is computed independently for the three free factors, then
the block result is

\[
\mathrm{acc}
=
\sum_{t=0}^{B^2-1}
G^{(1)}_t\otimes G^{(2)}_t\otimes G^{(3)}_t
\in\mathbb F_q^{27},
\]

and the slot factor is attached as the 3-vector weight:

\[
\mathrm{block\_out}
=
w_{\mathrm{block}}\otimes\mathrm{acc}
\in\mathbb F_q^{81}.
\]

## 5. The weight \(w(k)\)

There are two uses of “weight” in the code:

- **Block weight:** for `slot`, the slot table `W` is indexed at
  \[
  w_{\mathrm{block}}
  =
  W\bigl((a\,ex+b\,ey)\,jline\bmod r\bigr)
  \in\mathbb F_p^3
  \]
  (`line 140`). For `W=F` this is the value slot; for `W=dF` this is a
  derivative slot.
- **Group weight:** inside each auxiliary prime \(q\), blocks with the same
  grouping key aggregate
  \[
  w_{\mathrm{group}}
  =
  \sum_{\substack{\mathrm{block}\\\mathrm{key}(\mathrm{block},q)
  =\mathrm{key}}}w_{\mathrm{block}}
  \pmod q
  \in\mathbb F_q^3
  \]
  (`lines 189–194`).

Thus \(w(k)\) is a 3-vector per group key, not a scalar. For a scalar output
one applies the fixed downstream scalar functional to the resulting
81-coordinate block tensor.

## 6. Exact grouping key in the executed code

The three `rest` factors produce a list `indices` of length 3; each entry is
the four corner indices for that factor. For each auxiliary prime \(q\),
`ss[i]` is

\[
\bigl(j_i,\ F_i[0]\bmod q,\ F_i[1]\bmod q,\ F_i[2]\bmod q,\
  ([F_i[j_i]^{-1}]_p)\bmod q\bigr)
\]

(`lines 120–124`, `175–178`). The grouping key is

\[
\mathrm{key}
=
\bigl(
  (ss[i] : i\in \mathrm{corner\_indices}_1),
  (ss[i] : i\in \mathrm{corner\_indices}_2),
  (ss[i] : i\in \mathrm{corner\_indices}_3)
\bigr).
\]

So the key is a **three-free-factor × four-corner** tuple of 12 reduced seed
records. Its crude key-space bound is

\[
(3q^4)^{12}=3^{12}q^{48},
\]

not \(81q^{16}\). At \(q=2\), this is already about \(1.50\times10^{20}\);
the p15 block count is only about \(1.74\times10^7\). Hence no collision is
forced by the key-space bound even at \(q=2\).

The executed runs p19–p1033 all have
\[
U=\sum_q |\mathrm{groups}_q|=Q N,
\]
where \(Q\) is the number of auxiliary primes and \(N\) the number of blocks.

## 7. CRT/output ring

The recurrence is evaluated modulo successive auxiliary primes
\(q=2,3,5,\dots\), excluding \(q=p\), until

\[
\mathrm{mod}=\prod q
>
r^2\,p\,(6p^3)^{3B}.
\]

Each prime gives residues in \(\mathbb F_q^{81}\); `out` is reconstructed by
CRT to integer representatives, reduced modulo \(p\), and combined with the
direct tail. The exact target is in \(\mathbb F_p^{81}\). The current
`formula_charge` uses \(U=QN\) as an ungrouped projection.

## 8. What the sum computes downstream

The local `all_five` output is the exact 405-coordinate surface. In the
public scalar route:

1. `s4_quotientnative_vertical_route.contract_405_to_DdD` maps the 405
   surface to \(D/dD\) in the quadratic extension
   \(\mathbb F_{p^2}=\mathbb F_p[\sqrt n]\).
2. `recover_from_DdD` uses the 65 zero labels and simple-zero ratios to recover
   \(q/B_{\text{plane}}/\hat t\), verifying \([\hat t]P=Q\).
3. The older three-label route `s3_b_full_route._scalable_route` computes
   \((c,\alpha,\beta)\) in \(\mathbb F_{p^2}\) and feeds
   `deep.analytic_dl` to construct \(D/dD\). The three label sums are the
   scalar-recovery-critical outputs; the 405 vector is the full parity
   surface.

## 9. Open point for the independent advisor

The quotient certificate

\[
\ker Q\subseteq\ker O
\]

was proved for the separate declared-state quotient (61 block-separated
buckets + 16 \(W\) coordinates at H16), not automatically for this local
block grouping. To eliminate the grouping layer one must define an explicit
output-visible key

\[
Q_g:\{\mathrm{block\ keys}\}\to\{\mathrm{group\ classes}\}
\]

and test

\[
\ker Q_g\subseteq\ker O_{\mathrm{label}}
\]

for all permitted weights/continuations. The recurrence alone does not imply
that inclusion; a counterexample or a collision certificate is required.
