import sys
from itertools import product
from pathlib import Path as _Path
_ROOT = _Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_ROOT / 'artifacts' / 'prime-field-formal-source'))
from check_formal import frames, inverse

class F2:
    def __init__(self,p,nr): self.p=p; self.nr=nr%p
    def add(self,a,b): return ((int(a[0])+int(b[0]))%self.p,(int(a[1])+int(b[1]))%self.p)
    def sub(self,a,b): return ((int(a[0])-int(b[0]))%self.p,(int(a[1])-int(b[1]))%self.p)
    def mul(self,a,b):
        p=self.p; nr=self.nr
        return ((int(a[0])*int(b[0])+nr*int(a[1])*int(b[1]))%p,(int(a[0])*int(b[1])+int(a[1])*int(b[0]))%p)
    def inv(self,a):
        p=self.p; nr=self.nr
        n=(int(a[0])*int(a[0])-nr*int(a[1])*int(a[1]))%p
        ni=pow(n,-1,p)
        return (int(a[0])*ni%p,(-int(a[1]))*ni%p)
    def scale(self,a,b): return (int(a)*int(b[0])%self.p,int(a)*int(b[1])%self.p)
    def zero(self): return (0,0)
    def one(self): return (1,0)
    def eq(self,a,b): return a==b
def make_F2(p):
    nr=next(x for x in range(2,p) if pow(x,(p-1)//2,p)==p-1)
    return F2(p,nr)

def ec_add(F,A,P,Q):
    if P is None: return Q
    if Q is None: return P
    x,y=P; u,v=Q
    if x==u:
        if F.add(y,v)==F.zero(): return None
        m=F.mul(F.add(F.scale(3,F.mul(x,x)),(A,0)),F.inv(F.scale(2,y)))
    else: m=F.mul(F.sub(v,y),F.inv(F.sub(u,x)))
    z=F.sub(F.sub(F.mul(m,m),x),u)
    return (z,F.sub(F.mul(m,F.sub(x,z)),y))
def ec_mul(F,A,k,P):
    R=None; Q=P
    while k:
        if k&1: R=ec_add(F,A,R,Q)
        Q=ec_add(F,A,Q,Q); k>>=1
    return R

def line_through(F,P,Q):
    x1,y1=P;x2,y2=Q
    m=F.mul(F.sub(y2,y1),F.inv(F.sub(x2,x1)))
    c=F.sub(y1,F.mul(m,x1))
    return m,c

def find_E3_points(F,A,B):
    p=F.p
    pts=[]
    # solve by iterating x and y pairs; p up to 229 would be p^4=2.7B too slow. Need better root finding. For p=37 okay 1.8M*? loop 37^4? we can precompute square map.
    sq={}
    for c in range(p):
      for d in range(p):
        y=(c,d); yy=F.mul(y,y)
        sq.setdefault(yy,[]).append(y)
    for a in range(p):
      for b in range(p):
        x=(a,b)
        rhs=F.add(F.add(F.mul(F.mul(x,x),x),F.scale(A,x)),(B,0))
        for y in sq.get(rhs,[]):
            pts.append((x,y))
    # nonzero order 3
    E3=[P for P in pts if ec_add(F,A,ec_add(F,A,P,P),P) is None]
    return E3

def compute_W(F,A,B,Z):
    # use rational functions: W: s_i(T) -> h_Z(T)*s_i(T+Z), h_Z=((y - tangent_{-Z}(x))/(x - xZ))^3.
    # Compute 3x3 matrix by evaluating at 3 points where all terms finite, invert eval matrix.
    # Instead, derive coefficients by sampling many points and linear solve? Use points from E(F2) excluding ±Z,O.
    # For efficiency, select 4 random-ish points and solve overdetermined first 3.
    negZ=(Z[0],F.sub(F.zero(),Z[1]))
    xZ=Z[0]
    # tangent line at -Z
    xx,yy=negZ
    m=F.mul(F.add(F.scale(3,F.mul(xx,xx)),(A,0)),F.inv(F.scale(2,yy)))
    c=F.sub(yy,F.mul(m,xx))
    # sample points: try x coords in Fp to find point with x in base field? If no, use Fp2 x. We can find point by iterating small x pairs and sqrt y using square table.
    # Build square root map once outside? pass F and use global cache
    sq=getattr(F,'sq',None)
    if sq is None:
        sq={}
        p=F.p
        for a in range(p):
          for b in range(p):
            y=(a,b); sq.setdefault(F.mul(y,y),[]).append(y)
        F.sq=sq
    p=F.p
    chosen=[]
    # collect candidate points with x != xZ and not ±Z,O, and denominator/numerator okay
    cands=[]
    for a in range(p):
      for b in range(p):
        x=(a,b)
        rhs=F.add(F.add(F.mul(F.mul(x,x),x),F.scale(A,x)),(B,0))
        for y in F.sq.get(rhs,[]):
          P=(x,y)
          if x==xZ or P==negZ or P==Z: continue
          cands.append(P)
      if len(cands)>200: break
    if len(chosen)<3: chosen=cands[:5]
    # pick 3 with invertible eval
    import itertools
    G=None
    for comb in itertools.combinations(cands[:20],3):
        rows=[[F.one(),P[0],P[1]] for P in comb]
        # det via elimination
        # check rank by gauss
        M=[row[:] for row in rows]
        ok=True; pivs=[]
        for col in range(3):
            piv=None
            for r in range(len(pivs),3):
                if M[r][col]!=F.zero(): piv=r; break
            if piv is None: ok=False; break
            M[len(pivs)],M[piv]=M[piv],M[len(pivs)]
            iv=F.inv(M[len(pivs)][col]); M[len(pivs)]=[F.mul(iv,x) for x in M[len(pivs)]]
            for r in range(3):
                if r!=len(pivs) and M[r][col]!=F.zero():
                    f=M[r][col]; M[r]=[F.sub(M[r][c],F.mul(f,M[len(pivs)][c])) for c in range(3)]
            pivs.append(col)
        if ok:
            chosen_pts=list(comb); G=rows; break
    assert G is not None
    # invert G
    M=[G[i]+[F.one() if i==j else F.zero() for j in range(3)] for i in range(3)]
    for col in range(3):
        piv=next(r for r in range(col,3) if M[r][col]!=F.zero())
        M[col],M[piv]=M[piv],M[col]
        iv=F.inv(M[col][col]); M[col]=[F.mul(iv,x) for x in M[col]]
        for r in range(3):
            if r!=col and M[r][col]!=F.zero():
                f=M[r][col]; M[r]=[F.sub(M[r][c],F.mul(f,M[col][c])) for c in range(6)]
    Ginv=[row[3:] for row in M]
    def val_h(T):
        x,y=T
        return F.sub(F.sub(y,F.mul(m,x)),c)
    cols=[]
    for i in range(3):
        vals=[]
        for T in chosen_pts:
            s=[F.one(),T[0],T[1]][i]
            TZ=ec_add(F,A,T,Z)
            sZ=[F.one(),TZ[0],TZ[1]][i]
            vals.append(F.mul(val_h(T),sZ))
        coeff=[]
        for r in range(3):
            acc=F.zero()
            for j in range(3): acc=F.add(acc,F.mul(Ginv[r][j],vals[j]))
            coeff.append(acc)
        cols.append(coeff)
    # cols[i] is image of basis i in the (1,x,y) coordinate basis
    return [[cols[j][i] for j in range(3)] for i in range(3)]

def matmul(F,A,B):
    out=[[F.zero()]*3 for _ in range(3)]
    for i in range(3):
      for j in range(3):
        s=F.zero()
        for k in range(3): s=F.add(s,F.mul(A[i][k],B[k][j]))
        out[i][j]=s
    return out
def matvec(F,A,v):
    return [ (lambda s: s)(__import__('functools').reduce(lambda a,b:F.add(a,b),[F.mul(A[i][j],v[j]) for j in range(3)],F.zero())) for i in range(3)]
def matscale(F,A,c): return [[F.mul(c,x) for x in row] for row in A]

def quat_basis(r):
    if r % 4 == 1:
        u = next(x for x in range(1, r) if x * x % r == r - 1)
        v = 0
    else:
        u, v = next((u, v) for u in range(r) for v in range(r) if (u * u + v * v) % r == r - 1)
    inv2 = inverse(2, r)
    # L_t = [[s,h],[t s,t h]] in the quaternion matrix [[a,b],[c,d]].
    # a=(s+u h+v k)/2 etc. Parameterize v,w as affine functions of t.
    av = (inv2 % r, 0, (-u * inv2) % r, (-v * inv2) % r)
    bv = (0, (-inv2) % r, (-v * inv2) % r, (u * inv2) % r)
    aw = (0, inv2 % r, (-v * inv2) % r, (u * inv2) % r)
    bw = (inv2 % r, 0, (u * inv2) % r, (v * inv2) % r)
    return (u, v), av, bv, aw, bw

def norm_W(F,A,B,Z):
    M=compute_W(F,A,B,Z)
    J=[[F.one(),F.zero(),F.zero()],[F.zero(),F.one(),F.zero()],[F.zero(),F.zero(),F.sub(F.zero(),F.one())]]
    M3=matmul(F,matmul(F,M,M),M); d=M3[0][0]
    assert all(M3[i][j]==(d if i==j else F.zero()) for i in range(3) for j in range(3)), ('M3',M3)
    JMJ=matmul(F,matmul(F,J,M),J); JM=matmul(F,JMJ,M); c=JM[0][0]
    assert all(JM[i][j]==(c if i==j else F.zero()) for i in range(3) for j in range(3)), ('JM',JM)
    return matscale(F,M,F.mul(c,F.inv(d)))

def proj_coeff(F,a,b):
    for k in range(3):
        if a[k]!=F.zero():
            r=F.mul(b[k],F.inv(a[k]))
            if all(F.mul(a[j],r)==b[j] for j in range(3)): return r
    return None if all(x==F.zero() for x in b) else None

def test(p,A,B,P,R,t):
    F=make_F2(p); curve=(A,B)
    E3=find_E3_points(F,A,B)
    U,V=next((U,V) for U in E3 for V in E3 if U[0]!=V[0])
    WU=norm_W(F,A,B,U); WV=norm_W(F,A,B,V)
    h0=[F.sub(F.zero(),U[0]),F.one(),F.zero()]
    hs=[h0, matvec(F,WV,h0), matvec(F,WV,matvec(F,WV,h0))]
    # check W's satisfy WJ relations
    I=[[F.one() if i==j else F.zero() for j in range(3)] for i in range(3)]
    J=[[F.one(),F.zero(),F.zero()],[F.zero(),F.one(),F.zero()],[F.zero(),F.zero(),F.sub(F.zero(),F.one())]]
    assert matmul(F,matmul(F,WU,WU),WU)==I
    assert matmul(F,matmul(F,WV,WV),WV)==I
    assert matmul(F,matmul(F,matmul(F,J,WU),J),WU)==I
    assert matmul(F,matmul(F,matmul(F,J,WV),J),WV)==I
    # verify WU diagonal on hs with cube roots
    eig=[]
    for j in range(3):
        img=matvec(F,WU,hs[j]); r=proj_coeff(F,hs[j],img); eig.append(r)
    # verify WV shifts: WV hs[j] =? hs[j+1]
    shifts=[proj_coeff(F,hs[j],matvec(F,WV,hs[j])) for j in range(3)]
    # Wait WV hs[j] should proportional hs[j+1]? j=0 -> hs[1]; j=1 -> hs[2]; j=2 -> hs[0].
    print('shifts', shifts)
    # Compute C,dC
    C,dC=frames(p,A,B,P,R)
    labels=list(product(range(3),repeat=4)); idxmap={lab:i for i,lab in enumerate(labels)}
    def ev(Cv,co): return F.add(F.add(F.mul(co[0],(int(Cv[0])%p,0)),F.mul(co[1],(int(Cv[1])%p,0))),F.mul(co[2],(int(Cv[2])%p,0)))
    # quaternion basis
    uv,av,bv,aw,bw=quat_basis(R)
    # Check isotropic
    vmod=[(av[i]+t*bv[i])%R for i in range(4)]; wmod=[(aw[i]+t*bw[i])%R for i in range(4)]
    # Build o
    o=[F.zero()]*81
    for h in range(R):
        us=[(h*av[i])%R for i in range(4)]
        sets=[[ev(C[ui],hs[j]) for j in range(3)] for ui in us]
        for idx,lab in enumerate(labels):
            pr=F.one()
            for i in range(4): pr=F.mul(pr,sets[i][lab[i]])
            o[idx]=F.add(o[idx],pr)
    def mul3(a,b): return tuple((x+y)%3 for x,y in zip(a,b))
    def sub3(a,b): return tuple((x-y)%3 for x,y in zip(a,b))
    To=[[F.mul(o[idxmap[mul3(k,h)]],o[idxmap[sub3(k,h)]]) for h in labels] for k in labels]
    # rank
    Mx=[r[:] for r in To]; rank=0
    for col in range(81):
        piv=next((r for r in range(rank,81) if Mx[r][col]!=F.zero()),None)
        if piv is None: continue
        Mx[rank],Mx[piv]=Mx[piv],Mx[rank]
        iv=F.inv(Mx[rank][col]); Mx[rank]=[F.mul(iv,x) for x in Mx[rank]]
        for r in range(81):
            if r!=rank and Mx[r][col]!=F.zero():
                f=Mx[r][col]; Mx[r]=[F.sub(Mx[r][c],F.mul(f,Mx[rank][c])) for c in range(81)]
        rank+=1
    sym=all(o[idxmap[tuple((-x)%3 for x in k)]]==o[idxmap[k]] for k in labels)
    # Compute G with G matrix satisfying To G To = To? We need check K law K(b_i,b_j)=b_{i+j}⊗b_{i-j}. Instead check formula with arbitrary generalized inverse.
    # Find G via solve: columns of To span; build inner inverse using row reduction or simple: since To symmetric? We can compute G using Gauss-Jordan on To or use pinv over Fp2:
    # Actually verify K law directly from formula with G: need a G with To G To=To. Construct by rank decomposition? Use To row echelon to get inner inverse.
    # For small, solve for G with To G To=To via linear system 81^3? Instead use prior function inner_inverse style. We'll skip for now and check via alternative: K(b_i,b_j) = To-shift formula using known G = something.
    # D full
    D=[F.zero()]*81; dD=[[F.zero()]*4 for _ in range(81)]
    for h in range(R):
      for j in range(R):
        us=[(h*av[i]+j*aw[i])%R for i in range(4)]
        sets=[[ev(C[ui],hs[ll]) for ll in range(3)] for ui in us]
        dsets=[[ev(dC[ui],hs[ll]) for ll in range(3)] for ui in us]
        for idx,lab in enumerate(labels):
          pr=F.one(); pd=[F.one()]*4
          for i in range(4):
            pr=F.mul(pr,sets[i][lab[i]])
            for dd in range(4): pd[dd]=F.mul(pd[dd],sets[i][lab[i]] if i!=dd else dsets[i][lab[i]])
          D[idx]=F.add(D[idx],pr)
          for dd in range(4): dD[idx][dd]=F.add(dD[idx][dd],pd[dd])
    z=[i for i,v in enumerate(D) if v==F.zero()]
    simple=[i for i in z if any(dD[i][d]!=F.zero() for d in range(4))]
    multi=[i for i in z if all(dD[i][d]==F.zero() for d in range(4))]
    ratio_groups={}
    for si in simple:
      grad=dD[si]; nrm=F.zero()
      for x in grad: nrm=F.add(nrm,F.mul(x,x))
      ratios=tuple(F.mul(F.scale(R,F.mul(x,x)),F.inv(nrm)) for x in grad)
      ratio_groups.setdefault(ratios,[]).append(si)
    print(f'p={p} r={R} rankTo={rank} sym={sym} zeros={len(z)} simple={len(simple)} multi={len(multi)} ratio_groups={len(ratio_groups)}')
    for rg,ids in list(ratio_groups.items())[:3]: print(' ratios',rg,'count',len(ids),'labs',[labels[i] for i in ids[:2]])
    return rank,len(z),len(simple),len(multi),len(ratio_groups)

if __name__=='__main__':
    test(19,0,2,(4,3),13,7)
    test(37,5,11,(0,14),31,12)
    test(31,3,11,(2,5),37,5)


if __name__ == '__main__':
    for args in [(19,0,2,(4,3),13,7), (37,5,11,(0,14),31,12), (31,3,11,(2,5),37,5)]:
        test(*args)
