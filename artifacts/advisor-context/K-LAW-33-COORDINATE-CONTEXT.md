# Finite-ring 33-coordinate context

Use only the definitions in this file. Work over an odd prime field F_p with a prime r and index ring Z_r.

Let F, dF : Z_r -> F_p^3 satisfy
  F(0)=(0,0,1), dF(0)=(0,1,0),
  F(-x)=J F(x), dF(-x)=-J dF(x), J=diag(-1,-1,1).
Let K be the 3x3x6x6 tensor satisfying
  K(V(F(a)),V(F(b))) = F(a) tensor F(b) for a+b and a-b,
with the two separate first-variation identities obtained by varying one argument at a time, where
  V(x0,x1,x2)=(x0^2,x0*x1,x0*x2,x1^2,x1*x2,x2^2).

In the finite instances also fix:
  i with i^2 = -1 mod r;
  omega with omega^3 = 1, omega != 1 mod r;
  lambda in Z_r;
  mu = 1+i mod r;
  Gamma = <i, omega>, size 12, and m=(r-1)/12.
Let x_n = mu^n x0 mod r with x0=1 and n=0,...,m-1. The elements g*x_n with g in Gamma and these n give every nonzero element of Z_r exactly once.

Define W_0(x)=F_0(x), W_1(x)=F_1(x), W_2(x)=F_2(x), W_3(x)=dF_0(x), W_4(x)=dF_1(x), W_5(x)=dF_2(x).

Define the 33-coordinate block B(x) in F_p^33 as follows. Its first six coordinates are:
  W0(x) W0(omega*x) W2(omega^2*x),
  W0(x) W1(omega*x) W2(omega^2*x),
  W1(x) W1(omega*x) W2(omega^2*x),
  W2(x) W2(omega*x) W2(omega^2*x),
  3 W3(x) W0(omega*x) W0(omega^2*x),
  W3(x) W0(omega*x) W1(omega^2*x)
    + W0(x) W3(omega*x) W1(omega^2*x)
    + W0(x) W0(omega*x) W4(omega^2*x).

The remaining 27 coordinates are W_i(lambda*x) W_j(x) W_k(x) W_l(x), for
  i=0,1,5 and (j,k,l) in (0,0,1),(0,1,1),(0,2,2),(1,1,1),(1,2,2);
  i=2,3,4 and (j,k,l) in (0,0,2),(0,1,2),(1,1,2),(2,2,2).

Define the two states and the integer grade:
  Z(x)=F(x) tensor F(i*x), a 3x3 matrix;
  q(x)=(x^2 + (i*x mod r)^2)/r, an integer, with q(0)=0.
The exact quadratic transition is
  Z(mu*x)=Q(Z(x)),
where Q is the 9-state polynomial obtained from K and reflection.

Define B_{n,g}=B(g*x_n) and q_{n,g}=q(g*x_n). For c=0,...,32 and integer q put
  L_c(q) = 1_{q=0} B_c(0) + sum_{n=0}^{m-1} sum_{g in Gamma} 1_{q_{n,g}=q} B_{n,g,c}.
Then sum_q L_c(q)=B_c(0)+sum_{x!=0} B_c(x), which is the required 33-vector Psi.

Question: Find the smallest closed F_p-state and transition that advances both the state needed for B(x) and the integer grade q(x) as x -> mu*x, so that the exact 33-vector sums L_c(q) can be produced without visiting all (n,g). Give every basis, transition map/matrix, initial value obtained from F(1),dF(1) and K, and fully charged setup, coefficient, state, memory and field-operation counts. If no such state exists in the stated class, give the first exact matrix equation or nonzero minor that fails. Return one concrete finite object; no other workspace file is relevant.
