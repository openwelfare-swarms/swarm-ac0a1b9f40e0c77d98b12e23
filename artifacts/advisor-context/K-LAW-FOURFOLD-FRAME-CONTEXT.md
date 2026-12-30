# Fourfold finite-ring frame and recorded-exponent context

Use this file together with K-LAW-33-COORDINATE-CONTEXT.md,
K-LAW-ORDERED-DEPTH-CONTEXT.md, and K-LAW-FINAL-READOUT-CONTEXT.md.

## 1. Fourfold frame

Let F3 : Z_r -> F_p^3 and dF3 satisfy the supplied K-law. Let L_0,...,L_3 be four fixed linear forms on an index vector x, with
  T_i = L_i(x) mod r.

Define
  F81(x) = F3(T_0) tensor F3(T_1) tensor F3(T_2) tensor F3(T_3)
            in (F_p^3)^tensor4 = F_p^81.

Use lexicographic component order with the last tensor factor varying fastest: when F3(T_i) has coordinate j_i in {0,1,2}, the component index is
  c = j_0 + 3*j_1 + 9*j_2 + 27*j_3.

Let K81 = K^tensor4 act coordinatewise on the four ordered V2 factor pairs:
  K81( tensor_i v_i, tensor_i w_i ) = tensor_i K(v_i,w_i).

Consequently, on four arbitrary index vectors T=(T_0,...,T_3), U=(U_0,...,U_3),
  F81(T+U) tensor F81(T-U)
  = K81( tensor_i V2(F3(T_i)), tensor_i V2(F3(U_i)) ).

The four separate first-variation maps are obtained by replacing exactly one F3(T_i) factor by dF3(T_i) in its indicated direction, while the other three factors remain F3. No simultaneous-variation term is used.

For p=67,r=73, the four fixed concrete rows are
  L_0(s,t) = 37*s + 38*t mod 73,
  L_1(s,t) = 35*s + 37*t mod 73,
  L_2(s,t) = 23*s + 4*t  mod 73,
  L_3(s,t) = 4*s  + 50*t mod 73.
Thus the finite instance uses
  F81(s,t) = tensor_{i=0}^3 F3(L_i(s,t)).

## 2. Recorded exponent maps and per-grouping normalization

Let m be the number of formal scalar variables and let x in Z^m. Write x as the formal box vector with initial part y and a single mark z_*. The integral linear map M : Z^m -> Z^4 has one row for each fourfold factor. If its row i is the fixed form L_i, then on
  x = y + a*z_*
the row acts as
  (M x)_i = L_i(y) + L_i(a)*z_* mod r.
In particular, every auxiliary shaping variable has zero column in M; only the initial coordinates and z_* can be active.

Let w_0,...,w_{m-1} be fixed positive integer weights, and define
  N(y) = sum_i w_i*y_i^2,
  mu(delta) = sum_i w_i*delta_i   for delta in {0,1}^m.

For p=67,r=73 the fixed formal schedule has m=15 and
  (w_0,...,w_14) = (1,1,1,1,1,1,1,1,1,1,1,1,1,1,65536),
  H = 7,864,320.

Let Q=(Q_j) be the fixed tuple of homogeneous integral quadratic forms and let L=(L_j) be the fixed tuple of integral linear forms recorded for the target. Their numerical values are instance data; the propagation question may treat Q,L as fixed public maps. The series at degree D and grouping bit vector delta is exactly
  U_{D,delta}
  = sum_{x in Z^m + delta/2}
      T^{N(2x)-mu(delta)}
      X^{Q(2x)}
      Z^{L(2x)}
      Y^{sum_i 2*x_i}
      V_D(F81(Mx)).

Thus the per-grouping normalization is the single coefficient T^{N(2x)-mu(delta)}. There is no additional division or normalization before coefficient selection.

The target set selects those recorded coefficients whose T,X,Z,Y exponents satisfy the fixed instance equalities or inequalities. It is defined on these same recorded maps.
