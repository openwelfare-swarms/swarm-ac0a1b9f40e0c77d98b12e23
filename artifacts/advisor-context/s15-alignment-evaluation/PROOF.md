# The first failed evaluation after generalized alignment

## Result

Cedar's change of index coordinates is invertible and both displayed index identities hold. The inferred second K contraction changes one of the four row arguments. There is a rank obstruction on **36 inputs of the actual signed support**. For every nonconstant admissible array with a nonzero value seed the necessary six-column evaluation matrix has rank 6, and adjoining the required paired outputs gives rank at least 7. This is a statement about a fixed bilinear K replacement on the given features. It is not a lower bound on unrestricted nonlinear circuits computing only the final sum.

The proof is symbolic in the admissible seed and K. The only frame calculations run numerically are the p67 controls. The large input files do not specify numerical rows or K.

## 1. What the alignment establishes

Write \(p=9223372037854778803,\ r=9223372043186831161\) and take the four raw linear forms from the selector context. The verifier normalizes the first two rows to the coordinate axes. For the last two rows \((c,d),(d,-c)\) it checks \(c^2+d^2=-1\). It recovers the order 24 of the signed/scalar stabilizer by testing permutations of the four forms with individual signs and cube-root multipliers.

With \(\lambda=1,\mu=628227859903282382\), put
\[
 u,v=(L_0\pm L_3)/2,\qquad w,z=(L_1\pm\mu L_2)/2.
\]
The output of the address computation is
\[
 u=728655056015485400\, z,\qquad
 z=8866324728676138411\,v+4877814389355427171\,w,\qquad
 \det(v,w)=4925799951545056772.
\]
All quantities here are modulo \(r\). The stabilizer acts on the forms. It does not give an action of every unit on the three row coordinates.

Put \(v_x=V(F(x))\) and \(\nu=\mu^{-1}=2756859953189558221\bmod r\). The first K application gives \(F(L_0)\otimes F(L_3)\). The second gives
\[
 K(v_w,v_z)=F(L_1)\otimes F(\mu L_2).
\]
Even allowing a completely different bilinear tensor \(H\) on the two six-coordinate lifts, the necessary pointwise identity is
\[
 H(v_w,v_z)=F(w+z)\otimes F(\nu(w-z)).                         \tag{1}
\]
The same issue occurs on the differentiated factors. The value channel is already necessary.

## 2. The witness survives the complete signed collapse

The mark, symmetric full box and summed nonnegative terminal vectors are the main S133 case in the signed aggregate. The verifier checks all 2,300 folded classes of the supplied normalization. Each of the five steps has nonzero weight only when the residual squared norm is at most 258. On the surviving sign differences the copied old coordinates satisfy the subset bound. Summing the copy and subset signs gives the old nonnegative indicator. Summing the residual weights gives one. The old cap leaves the exact signed digit set
\[
 [0,63]-[129,192],\qquad \sum_i x_i^2\le90112.
\]
For each half of 11 digits, identify the subset \(I\) of high digits. There are at most five high digits in total. For half-address \(a\), enumerate only the low-part integers
\[
 k=(a-129\sum_{i\in I}64^i)\bmod r+jr,\quad 0\le k<64^{11},\quad j\ge0.
\]
Their squared-digit costs are computed by restoring the 129 shifts. A sorted cumulative count of the compatible second-half costs gives the signed residue weight, including every collision. No frame value enters this check.

Take the following point in the **raw** two-coordinate domain:
\[
 P_*=(8709149190771211853,\ 2133494355706591998).
\]
The four forms there equal \((5714411476093232197,1,\nu,3508960567093598964)\).
On \(tP_*\), \(w=t\), \(u=z=0\), and \(v=5714411476093232197\,t\). In order from \(t=1\) through 36 the signed weights are

    2035 3846 -2615 5558 -18504 -1453 5014 6832 -7327 2312 874 -25962
    1493 -441 6762 6147 9045 976 391 -9157 6117 2600 6137 6438
    3554 4808 -447 -9668 -22648 6736 -32506 105 4419 5683 6264 4696

Each is a unit of the base field. Since \(v_0=e_5\), (1) requires a fixed map on six columns. Define \(X\) by the rows \(v_t\) and \(Y\) by the nine entries of \(F(t)\otimes F(\nu t)\) on this list. The first failed matrix equation is
\[
                  XT=Y,\qquad T\in\mathbb F_p^{6\times9}.       \tag{2}
\]
Scaling each row on both sides by its signed weight preserves the ranks. The first pair of factors is nonzero at all witnesses, so exact pointwise recovery of the 81 value coordinates with the correct first pair requires recovery of the second pair. The verifier never constructs \(X,Y\) or the spatial integrand on the large instance.

## 3. Why (2) fails for every nonconstant, nonzero-seed table

### Projective separation

The support of \(F\) contains 0 and 1 and is closed under taking the half-sum and half-difference by the K-law and bilinearity. Halving permutes this finite set. Hence it is closed under addition and the support is the whole prime-order group. If \(F(a)\) is proportional to \(F(b)\), comparison of the K-law at \((a,b)\) and \((b,b)\) shows \(F(a-b)\) proportional to \(F(0)\). If \(a\ne b\), comparison at \((x,a-b)\) and \((x,0)\) then makes all rows collinear. Writing \(F(j)=s_j F(0)\) gives \(s_{j+1}s_{j-1}=s_j^2s_1^2\), hence \(s_j=s_1^{j^2}\). Since \(s_r=1\) and \(\gcd(r,p-1)=1\), \(s_1=1\). Thus the nonconstant case has \(r\) distinct projective points \(\mathcal S\).

### No quadratic curve contains these points

If a line contains a maximal set of \(m\ge4\) points indexed by \(I\), then the lifts on \(I\) span at most three dimensions. For any fixed \(y\), the K-law implies that \(F(x+y)\otimes F(x-y)\), \(x\in I\), also span at most three dimensions. If three first factors are independent, expand any fourth product in these three products and apply the three dual coordinate forms on the first factors. Every nonzero coefficient would force the fourth second factor proportional to one of the first three second factors. This contradicts projective separation. Hence the first factors for \(I+y\) again lie on a line.

Every translated index set therefore occupies a maximal line. The translates are distinct since the index group is prime and the set is proper. Different translates share at most one point, so \(m(m-1)\le r-1\) by counting ordered differences. The case of all points on one line is impossible because \(r>p+1\). In particular two lines, even with one additional point, cannot cover \(\mathcal S\). An irreducible conic has at most \(p+2\) rational points by joining one rational point to the others and using at most one further point per line. A line over the algebraic closure that is not rational contains at most one rational point. Thus no nonzero homogeneous quadratic vanishes throughout \(\mathcal S\).

### A zero-run lemma derived from K

For a homogeneous degree-\(m\) polynomial \(f\) of a row, the paired function
\(f(F(a+b))g(F(a-b))\) with any homogeneous \(g\) of the same degree factors through the monomials of degree \(2m\) in \(F(a)\), by multiplying \(m\) K identities. The rank bound is \(D={2m+2\choose2}\). For forms of bidegree \((1,1)\) in \(F(x),F(\nu x)\), applying K at both scales gives \(D=6^2=36\).

If there are \(D\) consecutive zeros and then a nonzero at \(n\), use \(a_i=n/2+i,\ b_j=n/2-j\), for \(0\le i,j\le D\). Choose the second factor \(g\) nonzero at all \(2i\). A power of a linear form avoiding at most \(D+1<p\) hyperplanes suffices, or a product of two such forms in the bidegree case. The paired matrix is triangular with diagonal \(f(n)g(2i)\ne0\), contradicting rank at most \(D\). Here \(f(n)\) abbreviates evaluation on the indicated row or pair of rows. This argument is an identity, requiring no calculated translation response. By periodicity the run forces global vanishing.

Consequently the first 36 lifts span six dimensions. Any dependence would give a quadratic vanishing on 36 consecutive points, and the lemma needs just 15 for a quadratic. For cubic forms the required run is 28.

### Reduction of a putative quadratic correction to a projective action

Suppose (2) holds, and write \(Q_j(X)\) for column \(j\) of its three-by-three quadratic output. Each component of \(X\times Q_j(X)\) vanishes at the 36 points. The cubic case of the lemma makes it vanish throughout \(\mathcal S\).

In fact these cross products must vanish as polynomials. Here are details of the plane-curve argument. If a cross product \(R\) is nonzero, its components have a greatest common homogeneous divisor of degree at most two. A degree-three divisor would give \(R=D c\) for a nonzero constant vector \(c\), contradicting \(X\cdot R=0\). Work over the algebraic closure. After removing the divisor, the remaining forms of degree \(b\) have no common factor. Pick one nonzero form and a linear combination of the others avoiding each of its finitely many factors. These two degree-\(b\) forms have at most \(2b^3+b\) common points. Indeed choose coordinates with nonzero leading coefficients in the affine variable \(y\). Their nonzero Sylvester resultant in \(x\) has degree at most \(2b^2\), each root gives at most \(b\) values of \(y\), and the line at infinity contributes at most \(b\). For \(b=1\) the sharper bound is one point. Thus a divisor of degree zero or one cannot account for \(r>p+20\) points. A degree-two divisor would have to cover all but at most one point, which the preceding line and conic bounds exclude.

From \(X\times Q_j(X)=0\) identically, coprimality of the coordinate variables implies \(Q_j(X)=X\,\ell_j(X)\) for a linear form \(\ell_j\). Assemble the three forms into a matrix \(R_0\). Equation (2) gives \(R_0F(t)=F(\nu t)\) for \(t=1,\ldots,36\). The bidegree lemma applied to \(R_0F(t)\times F(\nu t)\) gives projective equality wherever the image is nonzero, for every index.

A rank-one or rank-two \(R_0\) could accommodate at most \(p+2\) distinct input points, counting its projective kernel and its projective image together. Rank zero fails on the 36 witnesses. Thus \(R_0\) is invertible, and its projective orbit at the first row has length \(\operatorname{ord}_r(\nu)\). The same reasoning even allows independent nonzero proportionality constants on the 36 witness rows.

## 4. The order contradiction and the wider multiplier test

The exact orders are
\[
 \operatorname{ord}_r(\mu)=\operatorname{ord}_r(\nu)
 =3074457347728943720=(r-1)/3,
 \qquad q=8454673159523\ \mid\ \operatorname{ord}_r(\nu).
\]
Here \(q\) is prime. The order of \(p\) modulo \(q\) is
\[
 D_q=(q-1)/2=4227336579761=17\cdot248666857633.
\]
The verifier checks \(p^{D_q}=1\bmod q\), and the exponents reduced by the two prime factors give 3040100839899 and 6827927639537. Neither is one.

For an invertible \(d\)-dimensional linear transformation to have an orbit with order divisible by \(q\), the factor \(q\) must divide
\[
 |\mathrm{GL}_d(\mathbb F_p)|=p^{d(d-1)/2}\prod_{j=1}^d(p^j-1).
\]
As \(q\ne p\), this forces \(d\ge D_q\). The same necessary condition holds projectively. In particular \(d=3\) is impossible. This proves \(\operatorname{rank}X=6\) and \(\operatorname{rank}[X\mid Y]\ge7\).

The dimension bound also applies if arbitrary nonlinear features of the index are advanced by a fixed linear action and distinguish every row in the orbit. Restrict to the invertible action on the span of the cycle. This is a **dimension** bound, not an arithmetic gate count for an arbitrary program.

The verifier checks more than the one nominated rotation. Set \(m=(r-1)/q=1090920\). Since \(q\) occurs exactly once, every multiplier whose order avoids \(q\) lies in the subgroup of order \(m\). The reported A is checked to be primitive. For every partition into pairs \(i,k\) and \(j,l\), and each subgroup element \(x\), solve
\[
 \det(L_i+x L_k,L_j-y L_l)=0,\qquad
 y=\frac{\det(L_i+xL_k,L_j)}{\det(L_i+xL_k,L_l)}.
\]
A zero denominator cannot also have zero numerator. Sign changes and inversions remain in the subgroup and cover pair reversals. There are exactly two solutions per partition inside the subgroup. They use order-four units, and all six have \(\det(L_i-xL_k,L_j+yL_l)=0\). Thus none supplies the specified invertible two-coordinate change. Any nonsingular aligned choice requires at least one multiplier carrying \(q\). This excludes a repair by choosing a different pair of small linear unit actions. It does not exclude some other use of the singular choices.

## 5. Finite checks

The control evaluator reads the public p67 K and the seed from the two archives. It aligns the seven unit orderings from the K recovery pivot checks before reading the expected output coordinates. It generates the one-dimensional row lifts with the K last-column recurrence and both separate variations. It then performs the two K contractions by streaming one \(z\) at a time. For \(z=Bv+Cw\) it aggregates three six-by-six data-dependent correlations using \(V(v),V(w)\), with zero or one derivative. It contracts each with the sparse K maps at \(Az,z\), then restores the two separate variations by half-sums and half-differences. No pointwise 405-vector or fixed four-factor coefficient array is built.

The original choice \((8,64)\) works because the actual row actions at 8 are \(\operatorname{diag}(1,37,1)\) on values and \(\operatorname{diag}(29,1,29)\) on variations. The checker verifies those identities. For the generalized formula at \(d=60\bmod73\), \((1,53)\) gives \(A=2,B=8,C=29\), and \(\nu=62\). Using the resulting K outputs without transport gives the following differences.

| Test | Correct control mismatches | Uncorrected mismatches per vector | Correct coordinate 80 | Uncorrected coordinate 80 |
|---|---:|---:|---:|---:|
| Complete period, each of seven orderings | 0 | 74 | 33 | 53 |
| Normalized signed cap 309 | 0 | 398 | 34 | 22 |
| Normalized signed cap 256 | 0 | 398 | 34 | 22 |
| Original unit-history cap 309 | 0 | 401 | 2 | 32 |
| Original unit-history cap 256 | 0 | 401 | 30 | 39 |

All 4,455 control entries agree with the supplied references. The legacy unit-history controls use their original measure. The normalized controls independently run the supplied \(c_R\) weights, giving the ordinary 128-square in both p67 cap cases.

At the p67 witness seed the first seven lifts, starting at zero, augmented by the scalar \(F_0(t)F_0(62t)\), have determinant 10 modulo 67. After summation, even the normalized box value channel gives a nonzero augmented determinant for correction on slot 2. The first three columns are the uncorrected slot-2 components and the last is the required component 0:
\[
 \det\begin{pmatrix}
 55&2&29&1\\61&6&35&49\\37&51&13&0\\39&34&41&51
 \end{pmatrix}=16\bmod67 .
\]
The held indices \((j_0,j_1,j_3)\) are \(000,001,002,010\). A common nine-by-nine correction on the middle pair also fails, with the recorded ten-by-ten augmented determinant 4 across value and unaffected variations. These last determinants concern the actual p67 totals only.

## 6. Charges and scope

The following ledger is for one reproducible p67 normalized-box check of the valid alignment. It is a padded verification circuit, not a replacement for the archived 30,957-gate specialized complete-period program. The latter is replayed separately.

| Stage | M | A |
|---|---:|---:|
| Build 2 through 66 from 0,1 including K and row-action literals | 0 | 65 |
| Last-column ladder and lifts | 7,196 | 2,844 |
| Three weighted correlations | 639,480 | 575,532 |
| K contractions and accumulation | 286,014 | 270,246 |
| Signed variation readout and two row corrections | 1,134 | 324 |
| Total | 933,824 | 849,011 |

An operation counter checks the total 1,782,835. The normalized p67 weights are 1, 2 and 4 by public wiring. The six input scalars and 0,1 require eight loads. With one fresh register per gate there are 1,782,843 field words, 3,565,670 operand reads, 1,782,835 gate writes and 405 output reads. Direct unrolled wiring uses 5,348,910 addresses including readout and 1,782,835 opcodes. This is 7,131,745 words with 32-bit instruction fields. No dynamic index arithmetic is needed in that layout. A separate output copy would take 405 additional writes and words. These are counts for the control circuit. The checks of the weights, orders, minors, alternative multipliers and archived controls are independent verification work.

No sub-ceiling 64-bit program or successful large-instance ledger is claimed. The obstruction is to the claimed two-K interface, including replacement by a fixed bilinear map on the same six lifts. A nonlocal cancellation after summing, a nonlinear row transport, or a richer input feature family would require a separate argument. The constant and origin-supported degenerate arrays are exempt as described in the supplied zero-frequency certificate.

## Reproduction

Use Python 3.10 or newer and Node.js. In the inbox containing the ten specified inputs, run the following with the extracted script path.

    python3 -I -B -S /path/to/check.py

The verifier compares results.json and controls.csv with regenerated bytes when present. The p67 legacy check runs the self-contained p67.cjs program from the supplied archive on standard input. It does not use scripts or ledgers outside the specified inputs. The assumptions that p and r are primes come from the problem.
