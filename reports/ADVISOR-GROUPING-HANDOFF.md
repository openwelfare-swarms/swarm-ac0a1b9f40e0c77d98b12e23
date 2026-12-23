# Isolated-advisor handoff: weighted local K-law grouping problem

Copy the definitions and code below into the isolated advisor. No repository
access is required. This is a pure finite-ring problem; no cryptanalytic or
application objective is in scope.

## Definitions

- \(p,r\) are primes. Table values and local arithmetic are over
  \(\mathbb F_p\); indices are in \(\mathbb Z_r\).
- \(F:\mathbb Z_r\to\mathbb F_p^3\), with first variation
  \(dF:\mathbb Z_r\to\mathbb F_p^3\).
- \(V(x_0,x_1,x_2)=(x_0^2,x_0x_1,x_0x_2,x_1^2,x_1x_2,x_2^2)\).
- \(K\) is a fixed \(3\times3\times6\times6\) tensor over \(\mathbb F_p\).
- Four fixed linear forms \(L_i:\mathbb Z_r^2\to\mathbb Z_r\),
  \(L_i(h,j)=a_i h+b_i j\bmod r\), \(i=0,1,2,3\).
- `slot` is one of the four factors; `W` is the slot table (`W=F` for the
  value slot, `W=dF` for a derivative slot).
- \(B\) is a power of two with \(2\le B\) and \(B^2\le r\).

The direct 81-coordinate target is

\[
D_{\rm slot}[k]
=
\sum_{h,j\in\mathbb Z_r}
\prod_{i=0}^{3}
W_i(L_i(h,j))[k_i]\pmod p,
\]

where \(W_{\rm slot}=W\), \(W_i=F\) for \(i\ne{\rm slot}\), and
\(k\in\{0,1,2\}^4\).

The value tensor is `slot=0, W=F`; the four derivative tensors use `W=dF`
in each slot. Concatenating value plus four derivatives gives the
405-coordinate surface. For the grouping question, the exact per-block target
is the 81-coordinate block tensor; a fixed three-coordinate linear projection
may be considered separately.

## Block range and recurrence

For a block parameter \(B\), write

\[
t=u+Bv,\quad u=t\bmod B,\quad v=\lfloor t/B\rfloor,
\]
\[
d=\lfloor u/2\rfloor+B\lfloor v/2\rfloor,\quad s=t-d,
\]
\[
e=u\bmod 2+B(v\bmod 2)\in\{0,1,B,B+1\}.
\]

The code's corner index is
`e_idx=(u%2)+2*(v%2)` in \(\{0,1,2,3\}\), selecting
`corners=[0,1,B,B+1]`. The four seeds are the values at
\(t=0,1,B,B+1\); for every other \(t\in[0,B^2)\), the recurrence is

\[
G_t=
\frac{
K_{:,j}\bigl(V(G_{t-d})\otimes V(F(d\,s_i\bmod r))\bigr)
}{
G_e[j]
}
\pmod q,
\]

for each of the three free factors \(i\ne{\rm slot}\), where \(s_i\) is that
factor's slope below, \(j\) is the pivot index of the selected corner seed,
and division is multiplication by \(F_i[j]^{-1}\).

For the chosen slot with \(a,b=L_{\rm slot}\):

\[
(dx,dy)=
\begin{cases}(-b,a),&(a,b)\ne(0,0),\\(0,1),&(a,b)=(0,0),\end{cases}
\qquad
(ex,ey)=
\begin{cases}(1,0),&dy\ne0,\\(0,1),&dy=0.\end{cases}
\]

For each free factor \(i\ne{\rm slot}\):

\[
s_i=L_i\cdot(dx,dy)\bmod r,\qquad
c_i=L_i\cdot(ex,ey)\bmod r.
\]

For \(jline\in\{0,\dots,r-1\}\) and
`start` \(\in\{0,B^2,2B^2,\dots,r-(r\bmod B^2)\}\):

\[
o_i=(jline\,c_i+start\,s_i)\bmod r,
\]

and the four corner indices for free factor \(i\) are

\[
(o_i+t\,s_i)\bmod r,\qquad t\in\{0,1,B,B+1\}.
\]

There are

\[
N=r\left\lfloor r/B^2\right\rfloor
\]

full blocks and

\[
R=r(r\bmod B^2)
\]

direct tail points.

## Weight, grouping key, and output

The slot weight for a block is

\[
w_{\rm block}
=
W\left((a\,ex+b\,ey)\,jline\bmod r\right)
\in\mathbb F_p^3,
\]

so it depends only on `jline`, not on `start`.

For an auxiliary prime \(q\), the reduced seed record at a free-factor corner
is

\[
\mathrm{ss}=
\bigl(j,x_0\bmod q,x_1\bmod q,x_2\bmod q,([x_j^{-1}]_p)\bmod q\bigr),
\]

where \(x=F_i(u)\) is that corner's 3-vector and \(j\) is its pivot.
Here \([x_j^{-1}]_p\) is the canonical representative modulo \(p\); it is not
\(x_j^{-1}\bmod q\). This is the exact integer-lift convention used by the
runnable fixture below.
The grouping key is the **three free factors x four corners** tuple of these
records; the slot factor is the separate weight vector.

Blocks with the same key modulo \(q\) aggregate

\[
w_{\rm group}=\sum_{\text{blocks in group}}w_{\rm block}\pmod q
\in\mathbb F_q^3.
\]

For each group, the recurrence produces three free-factor sequences
\(G^{(1)}_t,G^{(2)}_t,G^{(3)}_t\in\mathbb F_q^3\) and

\[
\mathrm{acc}
=
\sum_{t=0}^{B^2-1}
G^{(1)}_t\otimes G^{(2)}_t\otimes G^{(3)}_t
\in\mathbb F_q^{27},
\]
\[
\mathrm{block\_out}
=
w_{\rm group}\otimes\mathrm{acc}\in\mathbb F_q^{81}.
\]

The 81 output is permuted so the slot factor is restored to its original
position. The code evaluates modulo successive auxiliary primes
\(q=2,3,5,\dots\), \(q\ne p\), until
\(\prod q>r^2p(6p^3)^{3B}\), then reconstructs by CRT and reduces modulo \(p\).

The **warning from the prior advisor** applies: the crude key-space bound is
\[
(3q^4)^{12}=3^{12}q^{48},
\]
not \(81q^{16}\). The executed small instances have \(U=QN\) (no collisions).

## A runnable exact fixture: p=103, r=17, B=4

The following self-contained Python program constructs \(K,F,L,W\), runs the
local recurrence, and compares it with direct enumeration. It has no imports
from the main workspace. The expected result is `parity True` and
`stats {'B':4,'N':17,'R':17,'Q':48,'U':816,'ungrouped':True}`.

```python
from itertools import combinations_with_replacement, product
import math

p, r, B = 103, 17, 4
coords = range(3)
pairs = list(combinations_with_replacement(coords, 2))

def V(x):
    return [x[i] * x[j] for i, j in pairs]

def outer(a, b):
    return [x * y for x in a for y in b]

def setup(K, F, v, p):
    y = V(F[v])
    return [[tuple(sum(x*z for x,z in zip(row,y)) % p for row in K[i][j])
             for i in coords] for j in coords]

def primes(bound, p):
    mod = 1
    q = 2
    while mod <= bound:
        if q != p and all(q % d for d in range(2, math.isqrt(q)+1)):
            yield q
            mod *= q
        q += 1

def permute(out, slot, p):
    ans = []
    for inds in product(coords, repeat=4):
        w = inds[slot]
        x, y, z = inds[:slot] + inds[slot+1:]
        ans.append(out[27*w+9*x+3*y+z] % p)
    return ans

def direct(F, W, L, p, slot):
    out = [0]*81
    for h, j in product(range(len(F)), repeat=2):
        vecs = [(W if i == slot else F)[(h*a+j*b) % len(F)]
                for i, (a,b) in enumerate(L)]
        for k, entry in enumerate(product(*vecs)):
            out[k] = (out[k] + entry[0]*entry[1]*entry[2]*entry[3]) % p
    return out

def block(K, F, W, L, p, B, slot=0):
    r = len(F)
    assert 2 <= B and B & (B-1) == 0 and B*B <= r
    rest = [i for i in range(4) if i != slot]
    a, b = L[slot]
    dx, dy = (-b, a) if (a or b) else (0, 1)
    ex, ey = (1, 0) if dy else (0, 1)
    slope = [(L[i][0]*dx + L[i][1]*dy) % r for i in rest]
    cross = [(L[i][0]*ex + L[i][1]*ey) % r for i in rest]
    pivots = [next(i for i, f in enumerate(x) if f) for x in F]
    seeds = [(j, x[0], x[1], x[2], pow(x[j], -1, p))
             for j, x in zip(pivots, F)]
    corners = [0, 1, B, B+1]
    half = B // 2
    shifts = [u+B*v for v in range(half) for u in range(half) if u or v]
    H = [{d: setup(K, F, d*s % r, p) for d in shifts} for s in slope]
    plan = []
    for t in range(B*B):
        u, v = t % B, t // B
        if u > 1 or v > 1:
            d = u//2 + B*(v//2)
            plan.append((t, t-d, d, u%2 + 2*(v%2)))
    assert len(plan) == B*B - 4
    tail = [0]*81
    blocks = []
    for jline in range(r):
        weight = W[(a*ex + b*ey)*jline % r]
        for start in range(0, r - r % (B*B), B*B):
            origins = [(jline*c + start*s) % r for c, s in zip(cross, slope)]
            blocks.append(([
                [(x + t*s) % r for t in corners]
                for s, x in zip(slope, origins)
            ], weight))
        for t in range(r - r % (B*B), r):
            x, y, z = [F[(jline*c + t*s) % r] for c, s in zip(cross, slope)]
            for i, n in enumerate(outer(outer(weight, x), outer(y, z))):
                tail[i] = (tail[i] + n) % p
    R = r*(r % (B*B))
    N = len(blocks)
    assert N == r*(r//(B*B))
    bound = r*r*pow(6*p**3, 3*B)*p
    out = [0]*81
    mod = 1
    U = Q = 0
    for q in primes(bound, p):
        ss = [(j, x%q, y%q, z%q, inv%q)
              for j, x, y, z, inv in seeds]
        hq = [{d: [[[c%q for c in row] for row in mat] for mat in h]
               for d, h in table.items()} for table in H]
        groups = {}
        for indices, weight in blocks:
            key = tuple(tuple(ss[i] for i in col) for col in indices)
            w = groups.setdefault(key, [0, 0, 0])
            for k in coords:
                w[k] = (w[k] + weight[k]) % q
        U += len(groups)
        Q += 1
        residues = [0]*81
        for key, w in groups.items():
            columns = []
            for col, table in zip(key, hq):
                values = [None]*(B*B)
                for t, seed in zip(corners, col):
                    values[t] = seed[1:4]
                for t, s, d, e in plan:
                    j, _, _, _, inv = col[e]
                    x = V(values[s])
                    mat = table[d][j]
                    values[t] = [
                        (inv*(l*x[0]+m*x[1]+n*x[2]+o*x[3]+y*x[4]+z*x[5])) % q
                        for l, m, n, o, y, z in mat
                    ]
                columns.append(values)
            acc = [0]*27
            for x, y, z in zip(*columns):
                for k, v in enumerate(outer(outer(x, y), z)):
                    acc[k] = (acc[k] + v) % q
            for k, v in enumerate(outer(w, acc)):
                residues[k] = (residues[k] + v) % q
        inv = pow(mod, -1, q)
        for k, v in enumerate(residues):
            out[k] += mod * (((v - out[k]) * inv) % q)
        mod *= q
    assert mod > bound and max(out) <= bound
    return permute([x+y for x, y in zip(out, tail)], slot, p), {
        "B": B, "N": N, "R": R, "Q": Q, "U": U,
        "ungrouped": bool(U == Q*N),
    }

def case_synthetic(p, r, c=1):
    zeta = next(a for a in range(2, p) if pow(a, r, p) == 1)
    E = (0, 1, -1)
    F = [tuple(pow(zeta, c*i*i + x*i, p) for x in E) for i in range(r)]
    monomial = {}
    for k, (x, y) in enumerate(pairs):
        monomial.setdefault(E[x] + E[y], k)
    K = [[[[int(m == monomial[i+j] and n == monomial[i-j])
            for n in range(6)] for m in range(6)]
          for j in E] for i in E]
    return K, F

K, F = case_synthetic(p, r, 1)
L = [(1, 0), (0, 1), (2, 3), (5, 7)]
W = [(u+1, (u*u+3) % p, pow(2, u, p)) for u in range(r)]
val, st = block(K, F, F, L, p, B, 0)
print("p,r,B", p, r, B, "parity", val == direct(F, F, L, p, 0), "stats", st)
```

## Questions for the advisor

1. If only the final weighted sum is required, can it be evaluated directly
   without a grouping key; what is the exact ring-operation count?
2. For the 81-coordinate block output (or its fixed three-coordinate linear
   projection), what is the minimal output-visible key \(Q_g\), and does
   \(\ker Q_g\subseteq\ker O\) hold? Give a smaller explicit key or a witness
   showing none.
3. Since \(w_{\rm block}\) depends only on `jline` and is derived from the
   length-\(r\) table \(W\), can the inner `start` sum be evaluated by a
   convolution, recurrence, or algebraic transform without enumerating blocks?
4. Validate any proposed formula on the runnable `p=103,r=17,B=4` fixture and
   report exact mismatches, charged operations, and edge-block handling.
