# Ordered finite-ring depth context

Use this file together with K-LAW-33-COORDINATE-CONTEXT.md. For p=67, r=73, the intended ordered depth-one tensor is the following 48-term map. Every omitted coefficient is zero.

Let V2(x)=(x0^2, x0*x1, x0*x2, x1^2, x1*x2, x2^2). The 3x3x6x6 tensor K has nonzeros (output row; input pair; coefficient):

  row 3*0+0 = 0: (0,5)=1, (1,3)=64, (3,1)=3, (5,0)=66
  row 3*0+1 = 1: (0,1)=6, (1,0)=61, (1,5)=1, (2,4)=2, (4,2)=65, (5,1)=66
  row 3*0+2 = 2: (0,2)=6, (2,0)=6, (2,5)=1, (3,4)=3, (4,3)=3, (5,2)=1
  row 3*1+0 = 3: (0,1)=6, (1,0)=61, (1,5)=1, (2,4)=65, (4,2)=2, (5,1)=66
  row 3*1+1 = 4: (0,3)=61, (3,0)=6, (3,5)=1, (5,3)=66
  row 3*1+2 = 5: (0,4)=61, (1,2)=55, (2,1)=55, (4,0)=61, (4,5)=1, (5,4)=1
  row 3*2+0 = 6: (0,2)=61, (2,0)=6, (2,5)=1, (3,4)=64, (4,3)=3, (5,2)=66
  row 3*2+1 = 7: (0,4)=6, (1,2)=12, (2,1)=55, (4,0)=61, (4,5)=1, (5,4)=66
  row 3*2+2 = 8: (0,0)=31, (1,3)=18, (3,1)=18, (5,5)=1

Equivalently, as a 9 x 36 matrix row by row (column index 6*mi+ni):

  row 0: 5:1, 9:64, 19:3, 30:66
  row 1: 1:6, 6:61, 11:1, 16:2, 26:65, 31:66
  row 2: 2:6, 12:6, 17:1, 22:3, 27:3, 32:1
  row 3: 1:6, 6:61, 11:1, 16:65, 26:2, 31:66
  row 4: 3:61, 18:6, 23:1, 33:66
  row 5: 4:61, 8:55, 13:55, 24:61, 29:1, 34:1
  row 6: 2:61, 12:6, 17:1, 22:64, 27:3, 32:66
  row 7: 4:6, 8:12, 13:55, 24:61, 29:1, 34:66
  row 8: 0:31, 9:18, 19:18, 35:1

The ordered bilinear two-child law R on the nine state coordinates is fixed, not merely symmetric. With J0=J1=-1 and J2=1, write (a,b)=PAIR[mi] and (c,e)=PAIR[ni], where
  PAIR = [(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)].
For arbitrary 3x3 arrays X and Y, define
  R(X,Y)[j,k] = J[k] * sum_{mi,ni} K[j,k,mi,ni] * X[a,c] * Y[b,e]  (mod 67),
where X[a,c] denotes entry (a,c) of X and Y[b,e] entry (b,e) of Y. Thus
  R(Z,Z)=Q(Z) and DQ(X)[Y]=R(X,Y)+R(Y,X).
The ordered split is X[a,c]*Y[b,e], in that order; this specifies all 48 entries and resolves the alternating ambiguity.

Explicit ordered terms of R (output linear index o; X index i; Y index q; coefficient):

  o=0: X[2]*Y[2]:66, X[1]*Y[4]:3, X[3]*Y[4]:64, X[6]*Y[6]:1
  o=1: X[0]*Y[1]:61, X[0]*Y[3]:6, X[2]*Y[5]:66, X[1]*Y[8]:65, X[3]*Y[8]:2, X[6]*Y[7]:1
  o=2: X[0]*Y[2]:6, X[0]*Y[6]:6, X[2]*Y[8]:1, X[4]*Y[5]:3, X[4]*Y[7]:3, X[6]*Y[8]:1
  o=3: X[0]*Y[1]:61, X[0]*Y[3]:6, X[2]*Y[5]:66, X[1]*Y[8]:2, X[3]*Y[8]:65, X[6]*Y[7]:1
  o=4: X[1]*Y[1]:6, X[3]*Y[3]:61, X[5]*Y[5]:66, X[7]*Y[7]:1
  o=5: X[1]*Y[2]:61, X[0]*Y[5]:55, X[0]*Y[7]:55, X[3]*Y[6]:61, X[5]*Y[8]:1, X[7]*Y[8]:1
  o=6: X[0]*Y[2]:6, X[0]*Y[6]:61, X[2]*Y[8]:66, X[4]*Y[5]:3, X[4]*Y[7]:64, X[6]*Y[8]:1
  o=7: X[1]*Y[2]:61, X[0]*Y[5]:55, X[0]*Y[7]:12, X[3]*Y[6]:6, X[5]*Y[8]:66, X[7]*Y[8]:1
  o=8: X[0]*Y[0]:31, X[1]*Y[4]:18, X[3]*Y[4]:18, X[8]*Y[8]:1

Degree-d ordered tensor. Define b_D = binomial(D+2,2), V_D(c)=(c^nu)_{|nu|=D}, with monomials in lexicographic index order. The intended map K_D is uniquely defined by
  V_D(F(x+y)) tensor V_D(F(x-y)) = K_D(V_{2D}(F(x)) tensor V_{2D}(F(y))).
To construct K_D from K, for each pair of output monomials list each monomial's D indices with repetition, pair the two lists in their displayed order, multiply the corresponding D entries of K, and collect coefficients of the basis V_{2D}(x) tensor V_{2D}(y). This fixes the ordered convention even when p <= D; no symmetrizing division is used.
Dimensions: K_1 has 9 rows and 36 columns; K_2 has 36 rows and 225 columns; K_4 has 225 rows and 2025 columns; K_8 has 2025 rows and 23409 columns.

Degree-to-grouping recursion. Let delta and gamma be bit vectors in {0,1}^m, with xor written as delta xor gamma, and let mu(delta)=sum_i w_i*delta_i. For each degree D>=1 let U_{D,delta} be the ordered series whose D-th coordinate is V_D(F(M z)). The fixed duplication rule is
  U_{D,delta} tensor U_{D,delta}
   = sum_{gamma in {0,1}^m} T^{2*(mu(delta xor gamma)+mu(gamma)-mu(delta))}
       * K_D( U_{2D,delta xor gamma}(T^2, ..., Y^2) tensor U_{2D,gamma}(T^2, ..., 1) ).
The two K_D inputs are ordered: the delta-xor-gamma table is first and the gamma table is second. Degree levels are D=1,2,4,8,... .

For the supplied p=67,r=73 box schedule, the formal parameter is s=2, l=6, M0_prime=256, W_seq=[256,202,173,156,145,139,135], H=7864320, and the grouping-bit count is m=1+s*(l+1)=15. The quotient count (r-1)/12=6 is separate from this m=15; degree D and grouping-bit width m must not be identified.

The exact requested small depth checks are D=1,2,4,8 with m=15. Count every coefficient construction, tensor entry, reweighting, index map, and stored word.
