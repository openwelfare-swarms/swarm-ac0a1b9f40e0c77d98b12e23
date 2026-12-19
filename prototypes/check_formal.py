"""Exact checks of formal theta doubling on fixed small curves, Python 3.10+.

Needs NumPy. All inputs are in this file. Each coefficient has a value
and a first derivative. The recursion starts only from minimum vectors.
No large input routine or unknown discrete logarithm is used.
"""
from functools import cache
from itertools import product
from math import isqrt
import numpy as np


def inverse(x, p):
    return pow(int(x), -1, p)


def inner_inverse(A, p):
    """If row elimination gives L A = [E; 0], invert on pivot columns."""
    n,width = A.shape
    reduced = np.hstack([A, np.eye(n, dtype=np.int64)]) % p
    pivots = []
    for col in range(width):
        i = len(pivots)
        indices = np.flatnonzero(reduced[i:, col])
        if indices.size == 0:
            continue
        j = i + indices[0]
        reduced[[i, j]] = reduced[[j, i]]
        reduced[i] = reduced[i] * inverse(reduced[i, col], p) % p
        factors = reduced[:, col].copy()
        factors[i] = 0
        reduced = (reduced - factors[:, None] * reduced[i]) % p
        pivots.append(col)
    G = np.zeros_like(A.T)
    G[pivots] = reduced[:len(pivots), width:]
    assert np.array_equal(A @ G % p @ A % p, A)
    return G, len(pivots)


def frames(p, a, b, P, r):
    O = None
    rhs = lambda x: ((x*x+a)*x+b) % p

    def add(T, U):
        if T is O:
            return U
        if U is O:
            return T
        x, y = T
        u, v = U
        if x == u:
            if (v+y) % p == 0:
                return O
            m = (3*x*x+a) * inverse(2*y, p) % p
        else:
            m = (v-y) * inverse(u-x, p) % p
        z = (m*m-x-u) % p
        return (z, (m*(x-z)-y) % p)

    assert (4*a**3+27*b**2) % p and rhs(P[0]) == P[1]**2 % p
    subset = [O]
    for _ in range(r-1):
        subset.append(add(P, subset[-1]))
    assert len(set(subset)) == r and add(P, subset[-1]) is O

    # Compute the periodic scale independently by division polynomials.
    x, y = P

    @cache
    def psi(j):
        if j in (0, 1):
            return j
        if j == 2:
            return 2*y % p
        if j == 3:
            return (3*x**4+6*a*x*x+12*b*x-a*a) % p
        if j == 4:
            return (4*y*(x**6+5*a*x**4+20*b*x**3-5*a*a*x*x
                         -4*a*b*x-8*b*b-a**3)) % p
        k = j//2
        if j % 2:
            return (psi(k+2)*psi(k)**3-psi(k-1)*psi(k+1)**3) % p
        return psi(k)*inverse(2*y, p)*(psi(k+2)*psi(k-1)**2
                                     -psi(k-2)*psi(k+1)**2) % p

    w, = [t for t in range(1, p)
          if all((psi(i+r)*pow(t, (i+r)**2, p)-psi(i)*pow(t, i*i, p)) % p == 0
                 for i in range(1, r))]
    omega = [psi(i)*pow(w, i*i, p) % p for i in range(r)]
    C = [(0, 0, 1)]
    for i in range(1, r):
        x0, y0 = subset[i]
        c0 = pow(omega[i], 3, p)
        C.append((c0, c0*x0 % p, c0*y0 % p))

    # Use x/y at O. Its tangent has dx=-2y and dy=-3x^2-a.
    # Direct derivatives use only the elliptic addition law.
    increment = [0, 0]
    for j in range(1, r-1):
        u, v = subset[j]
        m = ((3*u*u+a)*inverse(2*v, p) if j == 1
             else (v-P[1])*inverse(u-P[0], p))
        increment.append((increment[-1]-m) % p)
    z0 = -increment[-1]*inverse(r, p) % p
    logs = [(j*z0+s) % p for j, s in enumerate(increment)]
    assert all((logs[j]+logs[-j]) % p == 0 for j in range(r))
    deriv = [np.array([0, 1, 0])]
    for j, (x0, y0) in enumerate(subset[1:], 1):
        vector = np.array([0, -2*y0, -3*x0*x0-a], dtype=np.int64)
        deriv.append((3*logs[j]*np.array(C[j])+C[j][0]*vector) % p)
    return np.array(C), np.array(deriv)


@cache
def labels(d):
    return tuple((i, j, d-i-j) for i in range(d+1) for j in range(d+1-i))


def monomials(x, dx, d, p):
    vals, ders = [], []
    for exps in labels(d):
        v, w = 1, 0
        for n, y, s in zip(exps, x, dx):
            for _ in range(n):
                v, w = v*y % p, (v*s + w*y) % p
        vals.append(v)
        ders.append(w)
    return np.array((vals, ders),dtype=np.int64)


def get_tensor(C, p):
    """Recover the bidegree (2,2) tensor from its values on the small orbit."""
    r = len(C)
    zero = [0]*3
    S = np.array([monomials(x,zero,2,p)[0] for x in C])
    R, rank = inner_inverse(S,p)
    assert rank == 6
    idx = np.arange(r)
    a = C[(idx[:,None]+idx)%r]
    b = C[(idx[:,None]-idx)%r]
    values = (a[:,:,:,None]*b[:,:,None,:]%p).transpose(2,3,0,1)
    K = R @ values @ R.T % p
    assert np.array_equal(S @ K @ S.T % p, values)

    @cache
    def lift(d):
        # Interpolate the d-fold products on a triangular grid.
        # This test uses small d only. The proof allows polynomial expansion.
        if d==1:
            return K[::-1,::-1].reshape(9,36)
        grid = [np.array((i,j,1)) for i,j,_ in labels(2*d)]
        G = np.array([monomials(x,zero,2,p)[0] for x in grid])
        H = np.array([monomials(x,zero,2*d,p)[0] for x in grid])
        F,rank = inner_inverse(H,p)
        assert rank == len(grid)
        data = G @ K @ G.T % p
        pairs = [[i for i,k in enumerate(e) for _ in range(k)] for e in labels(d)]
        result=[]
        for a,b in product(pairs,repeat=2):
            val=np.ones((len(grid),len(grid)),dtype=np.int64)
            for i,j in zip(a,b):
                val=val*data[i,j]%p
            result.append(F @ val @ F.T % p)
        return np.array(result).reshape(len(pairs)**2,-1)
    return lift


def termwise(A,B):
    return np.array([np.outer(A[0],B[0]),
                     np.outer(A[1],B[0])+np.outer(A[0],B[1])])


def check(curve, W, phase, n, shifts, cutoff):
    p,a,b,P,r=curve
    C,dC = frames(p,a,b,P,r)
    K = get_tensor(C,p)
    inv2r = inverse(2,r)
    inv2p = inverse(2,p)
    m=len(W)
    masks=list(product((0,1),repeat=m))
    mu={h:sum(v*w for v,w in zip(h,W)) for h in masks}
    seen = cancelled = 0
    max_pow = 0

    def raw(u,D):
        # u=2x. The linear and tangent parts both use the odd half.
        j=sum(x*y for x,y in zip(n,u))*inv2r % r
        h=sum(x*y for x,y in zip(shifts,u))*inv2p % p
        return monomials(C[j],dC[j]*h%p,D,p)

    def direct(mask, D, limit):
        # Independently enumerate the bounded coefficient table.
        # The proof uses this only for limit zero.
        tab={}
        bounds=[isqrt((mu[mask]+limit)//w) for w in W]
        ranges=[[x for x in range(-B,B+1) if x%2==h]
                for B,h in zip(bounds,mask)]
        for u in product(*ranges):
            i=sum(w*x*x for x,w in zip(u,W))-mu[mask]
            if i>limit:
                continue
            q = (u[0]+2*u[1])**2 + (u[-1]-u[0])**2
            key=(i,sum(u))
            tab[key]=(tab.get(key,0)+raw(u,D)*pow(phase,q*D,p))%p
        return {k:v for k,v in tab.items() if v.any()}

    def square_root(mask, D, limit, square):
        # U is the known Laurent polynomial of minimum terms.
        # At each t degree, divide the residual coefficient of the scalar
        # square and cross products by a Laurent polynomial with unit top.
        X=direct(mask,D,0)
        top=sum(mask)
        A=X[0,top]
        pivot=next(i for i,c in enumerate(A[0]) if c)
        inv=inverse(A[0,pivot],p)
        inv2=inv*inv2p%p

        def reduce_value(V):
            # Solve A⊗Y + Y⊗A = V in the dual numbers.
            y0=V[0,pivot,pivot]*inv2%p
            w0=(V[0,pivot]-A[0]*y0)*inv%p
            dv=(V[1]-np.outer(A[1],w0)-np.outer(w0,A[1]))%p
            y1=dv[pivot,pivot]*inv2%p
            w1=(dv[pivot]-A[0]*y1)*inv%p
            out=np.array([w0,w1])
            assert np.array_equal((termwise(A,out)+termwise(out,A))%p,V%p)
            return out

        for k in range(1,limit+1):
            row={j:v.copy() for (i,j),v in square.items() if i==k}
            def subtract(j,M):
                v=(row.get(j,0)-M)%p
                if v.any():
                    row[j]=v
                else:
                    row.pop(j,None)
            for (i,j),u in X.items():
                for (l,h),v in X.items():
                    if i+l==k:
                        subtract(j+h,termwise(u,v))
            while row:
                h=max(row)
                Y=reduce_value(row[h])
                for (i,j),U in X.items():
                    if i==0:
                        subtract(h-top+j,termwise(U,Y)+termwise(Y,U))
                X[k,h-top]=Y
                assert not row or max(row)<h
        return X

    def build(D,limit):
        nonlocal seen, max_pow, cancelled
        if limit<4:
            return {h:direct(h,D,0) for h in masks}
        high=build(2*D,limit//2)
        tensor=K(D)
        out={}
        for mask in masks:
            square={}
            for c in masks:
                a=tuple(s^t for s,t in zip(c,mask))
                sh=2*(mu[c]+mu[a]-mu[mask])
                if sh>limit:
                    continue
                for (i,j),U in high[a].items():
                    for (l,h),V in high[c].items():
                        k=sh+2*(i+l)
                        if k>limit:
                            continue
                        M=termwise(U,V).reshape(2,-1) @ tensor.T % p
                        M=M.reshape(2,len(labels(D)),-1)
                        key=(k,2*j)
                        square[key]=(square.get(key,0)+M)%p
            tab=square_root(mask,D,limit,square)
            expected=direct(mask,D,limit)
            assert set(tab)==set(expected)
            assert all(np.array_equal(tab[k],expected[k]) for k in tab)
            seen+=len(tab)
            max_pow=max(D,max_pow)
            v=sum(V for (i,j),V in tab.items() if i==0)
            cancelled+=int(not (v[0]%p).any())
            out[mask]=tab
        return out

    result=build(1,cutoff)
    assert result[(0,)*m]
    print(f"p={p} r={r} dimension={m} levels through D={max_pow} "
          f"coefficient vectors={seen} vanishing unmarked minima={cancelled}")



def check_residues(b,p,rad):
    """Test the shared residue weights and the sign expansion on a 2D box."""
    H = 4*b**4//3
    vals = {z:[] for z in product(range(b),repeat=2)}
    A = np.zeros((b*b,H+1),dtype=np.int64)
    limit = isqrt(H)
    for x,y in product(range(-limit,limit+1),repeat=2):
        n=x*x+y*y
        if n<=H:
            vals[x%b,y%b].append((x,y,n))
            A[b*(x%b)+y%b,n]+=1
    A%=p
    R,rank=inner_inverse(A,p)
    coeff=R.sum(axis=1)%p
    assert all(A@coeff%p==1)
    trials=0
    for i,j in product(range(-rad,rad+1),repeat=2):
        out=0
        for x,y,n in vals[i%b,j%b]:
            if not coeff[n]:
                continue
            u,v=(i-x)//b,(j-y)//b
            # One term for each set of differences. For two arguments
            # these are the four possible subsets.
            di,dj=int(i>=0)-int(u>=0),int(j>=0)-int(v>=0)
            weight=int(u>=0 and v>=0)
            if i*i<=H:
                weight+=di*int(v>=0)
            if j*j<=H:
                weight+=dj*int(u>=0)
            if i*i+j*j<=H:
                weight+=di*dj
            out+=int(coeff[n])*weight
        assert out%p==int(i>=0 and j>=0)
        trials+=1
    print(f"p={p} modulus={b} residue classes={b*b} rank={rank} sign pairs={trials}")

if __name__=="__main__":
    check((19,0,2,(4,3),13),(1,1,2),2,(2,3,5),(4,1,-2),20)
    check((31,3,11,(2,5),37),(1,2),7,(5,3),(3,-1),28)
    # For this curve an unmarked shortest coefficient vanishes.
    check((37,5,11,(0,14),31),(2,1,3),3,(1,7,2),(4,0,2),18)
    check_residues(3,19,14)
    check_residues(4,31,26)
    check_residues(5,37,38)

