# Final finite-ring readout context

Use this file together with K-LAW-33-COORDINATE-CONTEXT.md and K-LAW-ORDERED-DEPTH-CONTEXT.md.

Work over an odd prime field F_p and the square-zero ring

  R = F_p[eps_1,eps_2,eps_3,eps_4] / (eps_i*eps_j = 0).

Every element of R is written a_0 + a_1 eps_1 + a_2 eps_2 + a_3 eps_3 + a_4 eps_4.

The frame map is F : Z^s -> R^81. For each coordinate c=0,...,80 write

  F_c(x) = F_c^(0)(x) + F_c^(1)(x) eps_1 + F_c^(2)(x) eps_2
           + F_c^(3)(x) eps_3 + F_c^(4)(x) eps_4.

Here F^(0)(x) is the 81-coordinate value vector and F^(i)(x) is its i-th separate first-variation vector. The four variations are separate directional first variations; no simultaneous-variation term is assumed.

For any target index set X, the required output consists of

  S^(0) = sum_{x in X} F^(0)(x),    S^(i) = sum_{x in X} F^(i)(x),  i=1,2,3,4.

At degree D=1, delta=0,

  U_{1,0} = sum_x T^{N(2x)} X^{Q(2x)} Z^{L(2x)} Y^{sum_i 2x_i} F(Mx),

where the other two permitted files define V_D, F, M, N, Q and L. Thus U_{1,0} has 81 R-valued components. For each c, the value readout is the sum of the constant coefficients of the selected T^{N(2x)}X^{Q(2x)}Z^{L(2x)}Y^{sum_i 2x_i} entries whose recorded exponents correspond to x in X; the four variation readouts are the corresponding sums of the coefficients of eps_1,...,eps_4. Equivalently, sum the selected coefficients in each of the 81 R-valued components and then apply the five projections

  pi_0(a_0+a_1 eps_1+...+a_4 eps_4)=a_0,
  pi_i(a_0+a_1 eps_1+...+a_4 eps_4)=a_i.

The top grouped tensor obeys the duplication identity in the ordered-depth file. The exact recursion of that identity, through the required T cutoff H, produces U_{1,0} in these 81 R-valued components. The final output is the coefficient selector and the five projections above, applied after that recursion. It is not a direct projection of the top grouped tensor without the recursive extraction.

For a target set defined by homogeneous quadratic or linear recorded exponents, select all U_{1,0} coefficients whose exponent tuple satisfies the same target equalities or inequalities. For the full box/ball target, sum all selected entries. The K-law and the separate variation substitutions use the same coefficients in all five channels.
