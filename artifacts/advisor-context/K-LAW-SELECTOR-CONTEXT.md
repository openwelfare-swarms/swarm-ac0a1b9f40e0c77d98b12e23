# Finite-ring selector schedules and coordinate order

Use this file with the four K-LAW context files.

## 1. Coordinate order

For a schedule with even integer d, l shaping steps, and
  m = 1 + d*(l+1),
the scalar coordinate vector has this fixed order:

  z_star,
  y^(0)_0, ..., y^(0)_(d-1),
  w^(0)_0, ..., w^(0)_(d-1),
  ...,
  w^(l-1)_0, ..., w^(l-1)_(d-1).

The initial integer vector is x = y^(0) + a*z_star. The terminal vector is v*z_star. Every selected endpoint a and every terminal vector v is a fixed public integer vector.

## 2. Exact schedules and weights

For the standard schedule S37:

  B = 2097152 = 2^21
  d = 4, l = 8, m = 37
  W_seq = (4194304, 130040, 12834, 2741, 980, 494, 313, 231, 189)
  M0_prime = 4194304
  H = 10414574138294272
  R = H/4 = 2603643534573568
  R_Z = 28
  R_Y = 4345298944

The m coordinate bounds M_i are
  M = [1,
       4194304,4194304,4194304,4194304,
       131072,131072,131072,131072,
       16384,16384,16384,16384,
       4096,4096,4096,4096,
       1024,1024,1024,1024,
       512,512,512,512,512,512,512,512,
       256,256,256,256,256,256,256,256].
The weights are w_i = (M0_prime/M_i)^2, namely
  w = [17592186044416,
       1,1,1,1,
       1024,1024,1024,1024,
       65536,65536,65536,65536,
       1048576,1048576,1048576,1048576,
       16777216,16777216,16777216,16777216,
       67108864,67108864,67108864,67108864,
       67108864,67108864,67108864,67108864,
       268435456,268435456,268435456,268435456,
       268435456,268435456,268435456,268435456].

For the optimized two-coordinate base-64 schedule S133:

  B = 64
  eleven base-64 digits per original coordinate; d = 22, l = 5, m = 133
  W_seq = (128, 127, 127, 127, 127, 127)
  M0_prime = 128
  H = 191758336
  R = H/4 = 47939584
  R_Z = 121
  R_Y = 2059904

The m bounds are M = [1, 128,...,128] (132 entries equal to 128).
The weights are
  w = [16384, 1,1,...,1] (one 16384 and 132 ones).

## 3. Fixed four-factor forms for the 64-bit instance

For p=9223372037854778803 and r=9223372043186831161, the four frame linear forms on two original coordinate integers (s,h), extracted from the completed formal report, are

  L_0(s,h) = 6917529032390123371*s + 2305843010797016432*h mod r
  L_1(s,h) = 6917529032389814729*s + 6917529032390123371*h mod r
  L_2(s,h) = 8316572245822315116*s + 9100319073661129979*h mod r
  L_3(s,h) = 9100319073661129979*s + 906799797364516045*h  mod r.

For the base-64 two-coordinate schedule, write
  s = sum_{q=0}^{10} 64^q s_q,
  h = sum_{q=0}^{10} 64^q h_q,
with the y^(0) block ordered as
  s_0,...,s_10,h_0,...,h_10.
Then each four-factor index is
  T_i = L_i(s,h) mod r,
using the coefficients above multiplied by 64^q mod r for the corresponding digit column.

## 4. Exact box predicates defining Q and L

The target is an integer box [A_i,B_i), 0<=A_i<B_i<=B, in dimension d. Attach any summand to x in that box. Keep the ball ||x||^2 <= d*B^2. In each coordinate use the indicator difference H(x_i-A_i)-H(x_i-B_i), where H(t)=1 for t>=0 and 0 otherwise.

For each expanded endpoint choice a=(a_i), with a_i in {A_i,B_i}, put y=x-a. The sign is the product of endpoint-difference signs. The initial quadratic test is
  ||y+a*z_star||^2 <= d*B^2*z_star^2.

At one shrinking step, with current bound W_j >= 2, set b_j=ceil(W_j^(1/3)) and H_b=d*b_j^4. The inserted residue condition is
  Q_R(y,w) = ||y - b_j*w||^2 <= H_b*z_star^2.
The current ball condition is
  Q_y(y) = ||y||^2 <= d*W_j^2*z_star^2.
Expand the sign product over subsets J of the d coordinates. For each J, add the homogeneous condition
  Q_J(y) = sum_{i in J} y_i^2 <= H_b*z_star^2.
The expanded new y' has coordinate w_i outside J and either w_i or y_i inside J. The resulting quadratic bound is
  ||y'||^2 <= 25*d*W_j^(4/3)*z_star^2.
Repeat l steps with W_0=2B and W_(j+1)=ceil(5*W_j^(2/3)) for these schedules. The terminal condition is
  Q_term(y^(l),v) = ||y^(l)-v*z_star||^2 = 0
for each fixed nonnegative integer terminal vector v.

The recorded quadratic forms Q are exactly these scalar squared-norm forms in the stated coordinate order, including the endpoint and subset-J variants of every expansion term. The linear records L are the corresponding fixed endpoint, sign-mark and terminal linear forms, together with the supplied mark vector a; each selector is the indicator of the equalities and inequalities above. The final series retains coordinates K^* exactly when its recorded Q,L,Y values satisfy one of these expansion terms.

No different coordinate order, weight list or selector convention is intended.
