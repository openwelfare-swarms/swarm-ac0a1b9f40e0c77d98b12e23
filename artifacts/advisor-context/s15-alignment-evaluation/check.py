import json,math,itertools,zipfile,re
from pathlib import Path
rece=json.loads(Path("s15-64bit-alignment.json").read_bytes())
P,r,c,d=[rece[s] for s in ('p','r','c','d')]
ar=rece['general_alignment']
lam,mu,A,B,C=[ar[s] for s in ('lambda','mu','A','B','C')]
def det(x,y):return (x[0]*y[1]-x[1]*y[0])%r
def inv(x):return pow(x,-1,r)
def scaled(k,t): return tuple(k*z%r for z in t)
def summed(x,y):return tuple((w+v)%r for w,v in zip(x,y))
def delta(x,y):return summed(x,scaled(-1,y))
L=[tuple(map(int,a)) for a in re.findall(r'L_\d\(s,h\) = (\d+)\*s \+ (\d+)\*h',Path("K-LAW-SELECTOR-CONTEXT.md").read_text())]
factors=(2,3,5,9091,8454673159523)
def order(x):
 a=r-1
 for f in factors:
    while a%f==0 and pow(x,a//f,r)==1:a//=f
 return a

def stabilizer(L,r):
    inv=lambda s:pow(s,-1,r)
    det=lambda x,y:(x[0]*y[1]-x[1]*y[0])%r
    omega=next(v for i in range(2,100) if (v:=pow(i,(r-1)//3,r))!=1)
    roots=[1,omega,omega**2%r]
    G=roots+[r-s for s in roots]
    def mult(a,x):return tuple(a*v%r for v in x)
    d=inv(det(L[0],L[1]))
    N=[(det(l,L[1])*d%r,det(L[0],l)*d%r) for l in L]
    rows=[[mult(g,l) for g in G]for l in N]
    out=[]
    for i,j in itertools.permutations(range(4),2):
        for A,B in itertools.product(rows[i],rows[j]):
            V=[tuple((x*t+y*s)%r for t,s in zip(A,B)) for x,y in N]
            if all(any(u in R for R in rows) for u in V):out.append((A,B))
    return N,len(set(out))

Q=8454673159523
M=(r-1)//Q
def sweep(m):
    g=pow(A,(r-1)//m,r)
    U=[1]
    for _ in range(1,m):U.append(U[-1]*g%r)
    V=set(U)
    assert len(V)==m and U[-1]*g%r==1
    for i,j,k,l in [(0,1,2,3),(0,2,1,3),(0,3,1,2)]:
        a,b,e,f=L[i],L[j],L[k],L[l]
        t=det(a,b);s=det(e,b);u=det(a,f);v=det(e,f)
        hit=[];zero=0
        assert (s*u-t*v)%r
        for i0 in range(0,len(U),8192):
            sub=U[i0:i0+8192]
            den=[(u+x*v)%r for x in sub]
            prod=[1]
            for z in den:prod.append(prod[-1]*(z or 1)%r)
            el=inv(prod[-1])
            for k0 in range(len(sub)-1,-1,-1):
                x,z=sub[k0],den[k0]
                if not z:zero+=1;continue
                y=(t+x*s)*el*prod[k0]%r
                el=el*z%r
                if y in V:
                    assert det(summed(a,scaled(x,e)),delta(b,scaled(y,f)))==0
                    hit.append((x,y,order(x),order(y),det(delta(a,scaled(x,e)),summed(b,scaled(y,f)))))
            assert el==1
        yield (i,k,j,l),zero,hit

from bisect import bisect_right
radix=[64**i for i in range(11)]
masks=[(j,sum(129*radix[u]for u in h),h) for j in range(6) for h in itertools.combinations(range(11),j)]
def norm_costs(a):
    out=[[]for _ in range(6)]
    for j,offset,high in masks:
        for h in range((a-offset)%r,64**11,r):
            s=129**2*j
            for u in high:s+=258*((h>>(6*u))&63)
            if s>90112:continue
            while h:
                s+=(h&63)**2;h>>=6
            if s<=90112:out[j].append(s)
    return [sorted(q) for q in out]
def wt(x,y):
    X=norm_costs(x);Y=norm_costs(y)
    return sum((-1)**(i+j)*sum(bisect_right(B,90112-t) for t in a)for i,a in enumerate(X) for j,B in enumerate(Y[:6-i]))
def point():
    d=inv(det(L[1],L[2]))
    a=(L[2][1]-inv(mu)*L[1][1])*d%r
    b=(inv(mu)*L[1][0]-L[2][0])*d%r
    assert (a*L[1][0]+b*L[1][1])%r==1 and (a*L[2][0]+b*L[2][1])%r==inv(mu)
    return a,b

def check_weights(coeff):
    # Columns j count residues +j. Reflection covers -j.
    unit=[]
    for j in range(4):
        x={}
        for u in range(-16,17):
            if (u-j)%6==0:x[u*u]=x.get(u*u,0)+1
        unit.append(tuple(x.items()))
    seen=sparse=0
    def check(t,first,h):
        nonlocal seen,sparse
        if t==22:
            assert sum(h0*coeff[i] for i,h0 in h.items())%P==1
            seen+=1;sparse+=len(h)
            return
        for j in range(first,4):
            out={}
            for i,v in h.items():
                for d,q in unit[j]:
                    if i+d<=258:out[i+d]=out.get(i+d,0)+v*q
            check(t+1,j,out)
    check(0,0,{0:1})
    assert seen==2300
    return seen,sparse

def verify64(arrays):
    normL,size=stabilizer(L,r)
    assert size==rece['signed_scalar_stabilizer_order']==24
    assert normL==[(1,0),(0,1),(c,d),(d,r-c)]
    assert (1+c*c+d*d)%r==0 and lam==1 and mu==-(1+d)*inv(1-d)%r
    assert (1+lam*mu+(lam-mu)*d)%r==0
    half=inv(2)
    u,v,w,zz=[scaled(half,summed(normL[i],scaled(m,normL[j]))) for i,j,m in
              [(0,3,lam),(0,3,-lam),(1,2,mu),(1,2,-mu)]]
    assert [list(t) for t in [u,v,w,zz]]==[ar[k] for k in ['u','v','w','z']]
    assert u==scaled(A,zz) and zz==summed(scaled(B,v),scaled(C,w))
    assert det(v,w)==ar['det_v_w']==(1+mu)*half%r
    assert A*B*C*det(v,w)%r!=0
    assert P<r and math.gcd(r,P-1)==1 and r>P+20
    # All primality checks below are for the small auxiliary prime factors.
    def prime_factor(n):
        assert n>1 and all(n%t for t in range(2,math.isqrt(n)+1))
    for v0 in set(factors)|{17,248666857633}:prime_factor(v0)
    assert 8*3*5*9091*Q==r-1
    assert order(A)==r-1
    assert order(mu)==(r-1)//3 and order(mu)%Q==0
    D=17*248666857633
    assert 2*D==Q-1 and pow(P,D,Q)==1
    witnesses=[pow(P,D//q,Q) for q in (17,248666857633)]
    assert all(x!=1 for x in witnesses)
    assert math.gcd(order(mu),math.prod(P**j-1 for j in (1,2,3)))==8
    assert pow(mu,M,r)!=1
    norm=check_weights(arrays['s133_d22_b6_p64']['c'])
    a,b=point()
    actual=[(a*x+b*y)%r for x,y in L]
    assert actual[0]==(-actual[3])%r and actual[1:3]==[1,inv(mu)]
    weights=[wt(a*i%r,b*i%r) for i in range(1,37)]
    assert all(n%P for n in weights)
    # Verify both directions of the inverse index addresses.
    assert (a*L[1][0]+b*L[1][1])%r==1
    sweep_result={}
    for key,zero,hit in sweep(M):
        assert not zero and len(hit)==2 and all(h[2:]==(4,4,0) for h in hit)
        sweep_result[str(key)]=hit
    return {'normalized_rows':normL,'alignment':[A,B,C,det(v,w)],'signed_scalar_order':size,
        'mu':mu,'inverse_mu':inv(mu),'order_mu':order(mu),'Q':Q,'order_P_mod_Q':D,
        'order_witnesses':witnesses,'mu_pow_M':pow(mu,M,r),
        'max_common_order_factor_GL3':8,'subgroup_size':M,'sweep_hits':sweep_result,
        'norm_cases_and_taps':norm,'witness_generator':[a,b],'forms_at_generator':actual,
        'surviving_weights':weights,'consecutive_inputs':len(weights),
        'gap_rank_cubic':math.comb(6+2,2),'gap_rank_mixed':6**2}

import csv,hashlib,itertools,math,json,re,struct,subprocess
from zipfile import ZipFile
from pathlib import Path
from itertools import product,combinations,combinations_with_replacement
p=67;r0=73
z=ZipFile("p67-complete-period-transform.zip")
y=ZipFile("signed-aggregate-S37-S133-v2.zip")
k67=json.loads(z.read("K_sparse.json"))
raw=y.read("readout.py").decode()
forms=[tuple(map(int,v)) for v in re.findall(r'\((\d+),(\d+)\)',next(s for s in raw.splitlines() if 'A=[(a*s+b*h)' in s))]
assert len(forms)==4
pairs=list(combinations_with_replacement(range(3),2))
def seed0():
    a,b=re.search(r'seed (\[.*?\]) (\[.*?\])',y.read("checks.txt").decode()).groups()
    return json.loads(a)+json.loads(b)
def lift(x):
    a,b=x[:3],x[3:]
    return ([a[i]*a[j]%p for i,j in pairs],[(a[i]*b[j]+a[j]*b[i])%p for i,j in pairs])
def summands(seq):
    it=iter(seq);s=next(it)
    for b in it:s=s+b
    return s
def last_col(a,b):
    return [summands(v*a[i]*b[j] for i,j,v in k67[h])%p for h in (2,5,8)]
def make_rows(seed):
    num=type(seed[0])
    points=[[num(i) for i in (0,0,1,0,1,0)],seed]
    cache=[lift(t) for t in points]
    assert seed[2]
    q=seed[2]
    for _ in range(6):q=q*q%p
    q=q*seed[2]%p
    h=q*34%p
    for n in range(2,r0):
        a,da=cache[(n+1)//2];b,db=cache[n//2]
        v=last_col(a,b);d=last_col(da,b)
        if n%2:
            v=[c*q%p for c in v]
            d=[(x+y0)*h%p for x,y0 in zip(d,last_col(a,db))]
        points.append(v+d)
        cache.append(lift(v+d))
    return points,cache
def replay(seed):
    b=z.read("circuit.u16")
    a=struct.unpack('<%dH'%(len(b)//2),b)
    prime,high,n,nz,n0,no=a[:6]
    assert (prime,no,n,nz,n0)==(p,405,30957,13,37)
    reg=[None]*high
    reg[:8]=[0,1]+seed
    for i in range(6,6+3*n,3):
        s,t,op=a[i:i+3];q=op>>14
        x0,y0=reg[s],reg[t]
        assert 0<=q<3
        reg[op&16383]=(x0+y0 if q==0 else x0-y0 if q==1 else x0*y0)%p
    out=[reg[i] for i in a[6+3*n:]]
    assert all(out[:nz]) and not any(out[nz:nz+n0])
    return out[:nz],out[-no:]

def verify_norm(config):
    b,d,pp=map(config.get,['b','d','p'])
    c=config['c'];n=len(c)-1
    h=math.isqrt(n)
    hist=[]
    for j in range(b//2+1):
        row={}
        for t in range(-h,h+1):
            if t%b==j:row[t*t]=row.get(t*t,0)+1
        hist.append(row)
    num=taps=0
    def rec(i,j,z):
        nonlocal num,taps
        if i==d:
            assert sum(c[k]*v for k,v in z.items())%pp==1
            num+=1;taps+=len(z);return
        for a in range(j,len(hist)):
            out={}
            for k,v in z.items():
                for u,l in hist[a].items():
                    if k+u<=n:out[k+u]=out.get(k+u,0)+v*l
            rec(i+1,a,out)
    rec(0,0,{0:1})
    assert num==config['folded_classes']
    return [num,taps]

def shrink67(bound,arrays):
    W=[256,202,173,156,145,139,135]
    b=[7,6,6,6,6,6]
    U=[bound]
    for w,m in zip(W[:-1],b):
        assert (m-1)**3<w<=m**3
        t=math.isqrt(2*m**4)
        U.append(max(min(U[-1],t),(U[-1]+t)//m))
    nxt={(x,z):int(min(x,z)>=0) for x,z in product(range(-U[-1],U[-1]+1),repeat=2)}
    checks=0;terms=0
    for i in reversed(range(len(b))):
        m=b[i];H=2*m**4;limit=2*W[i]**2
        weights=arrays['p67_d2_b'+str(m)]['c']
        allowed={(a,c):[] for a,c in product(range(m),repeat=2)}
        for x,z in product(range(-4,5),repeat=2):
            u=x*x+z*z
            if u<len(weights) and weights[u]:
                allowed[x%m,z%m].append((x,z,weights[u]))
        cur={}
        for a in range(-U[i],U[i]+1):
            for c in range(-U[i],a+1):
                n=a*a+c*c
                if n>limit:continue
                total=0
                for x,z,w in allowed[a%m,c%m]:
                    j,k=(a-x)//m,(c-z)//m
                    val=nxt[j,k]
                    h=val
                    if a*a<=H:h+=nxt[a,k]-val
                    if c*c<=H:h+=nxt[j,c]-val
                    if n<=H:h+=nxt[a,c]-nxt[a,k]-nxt[j,c]+val
                    total+=h*w;terms+=1
                cur[a,c]=cur[c,a]=total%p
                assert total%p==int(min(a,c)>=0)
                checks+=1
        nxt=cur
    H=[0]*(r0*r0)
    for a,b0 in product(range(-181,182),repeat=2):
        if a*a+b0*b0>32768:continue
        t=nxt.get((a,b0),0)-nxt.get((a-128,b0),0)-nxt.get((a,b0-128),0)+nxt.get((a-128,b0-128),0)
        assert t==int(0<=a<128 and 0<=b0<128)
        n=(a%r0)*r0+b0%r0
        H[n]=(H[n]+t)%p
    return H,checks,terms
def original67(bound):
    process=['node','-']+(['--cap256'] if bound==256 else [])
    data=subprocess.run(process,input=y.read("p67.cjs"),capture_output=True,check=True,timeout=14)
    q=json.loads(data.stdout)
    assert q['U'][0]==bound and not any(a[3] for a in q['report'])
    return q

def p67geometry(lambda0,mu0):
    inv0=lambda u:pow(u,-1,r0)
    half=lambda u:tuple(37*v%r0 for v in u)
    def pair(i,j,c):
        return half([x+c*y for x,y in zip(forms[i],forms[j])])
    U,V,W,Z=pair(0,3,lambda0),pair(0,3,-lambda0),pair(1,2,mu0),pair(1,2,-mu0)
    cross=lambda x,y:(x[0]*y[1]-x[1]*y[0])%r0
    de=cross(V,W)
    a,b,c=U[0]*inv0(Z[0])%r0,cross(Z,W)*inv0(de)%r0,cross(V,Z)*inv0(de)%r0
    assert a*b*c and all((a*Z[i]-U[i])%r0==(b*V[i]+c*W[i]-Z[i])%r0==0 for i in (0,1))
    return a,b,c,inv0(c),tuple(n*inv0(de)%r0 for n in (W[1],-V[1],-W[0],V[0]))

def p67contract(seed,weights,lam0,mu0,transport):
    # Contract one 6 by 6 inner correlation at a time. No pointwise frame tensor.
    t,lifts=make_rows(seed)
    if transport:
        assert (lam0,mu0)==(8,64)
        for j in range(r0):
            assert t[8*j%r0]==[int(a)*b%p for a,b in zip(t[j],(1,37,1,29,1,29))]
    a,b,c,ci,(e,f,g,h)=p67geometry(lam0,mu0)
    total=[0]*405
    def col(fixed,right):
        mat=[[0]*6 for _ in range(9)]
        for k,sparse in enumerate(k67):
            for i,j,q in sparse:
                l,m=(j,i) if right else (i,j)
                mat[k][l]=(mat[k][l]+q*fixed[m])%p
        return mat
    def join(X,Y):
        return [[summands(a*b for a,b in zip(row,c0))%p for c0 in Y] for row in X]
    def dotV(x,q):return join(x,list(zip(*q)))
    for z0 in range(r0):
        Q=[[[0]*6 for _ in range(6)]for _ in range(3)]
        for v in range(r0):
            w=((z0-b*v)*ci)%r0
            wt=1 if weights is None else weights[((e*v+f*w)%r0)*r0+(g*v+h*w)%r0]
            F,G=lifts[v];U,H=lifts[w]
            for i in range(6):
                A=wt*F[i];B=wt*G[i]
                row0,row1,row2=Q[0][i],Q[1][i],Q[2][i]
                for j in range(6):
                    row0[j]+=A*U[j];row1[j]+=B*U[j];row2[j]+=A*H[j]
        X,Xp=[col(d,True) for d in lifts[a*z0%r0]]
        Y,Yp=[col(d,False) for d in lifts[z0]]
        X0,X1,X2=[dotV(X,q) for q in Q]
        for stage,R in enumerate([join(X0,Y),join(dotV(Xp,Q[0]),Y),join(X1,Y),join(X2,Y),join(X0,Yp)]):
            for i,row in enumerate(R):
                for j,w in enumerate(row):
                    n=27*(i%3)+i//3+3*(j//3)+9*(j%3)
                    total[81*stage+n]+=w
    ans=[0]*405
    for j in range(81):
        w,x,y0,t0,l=[total[j+81*s] for s in range(5)]
        for ch,value in enumerate((w,34*(x+y0),34*(t0+l),34*(t0-l),34*(x-y0))):
            if transport:
                i2,i3=(j//9)%3,j//27
                a2=((29,1,29) if ch==3 else (1,37,1))[i2]
                a3=((37,1,37) if ch==4 else (1,29,1))[i3]
                value=value*a2*a3
            ans[ch*81+j]=value%p
    return ans

def determinant(matrix,mod):
    a=[list(row) for row in matrix];value=1
    for j in range(len(a)):
        t=next((i for i in range(j,len(a)) if a[i][j]%mod),None)
        if t is None:return 0
        if t!=j:a[j],a[t]=a[t],a[j];value=-value
        d=a[j][j];v=pow(d,-1,mod)
        for i in range(j+1,len(a)):
            u=v*a[i][j]%mod
            for k in range(j,len(a)):
                a[i][k]=(a[i][k]-u*a[j][k])%mod
        value=value*d%mod
    return value%mod
def first_aug_minor(rows):
    basis=[];indices=[];raw=[]
    for label,row in rows:
        z0=row[:]
        for j,w in basis:z0=[(v-z0[j]*b)%p for v,b in zip(z0,w)]
        if not any(z0):continue
        j=next(i for i,x in enumerate(z0) if x)
        basis.append((j,[x*pow(z0[j],-1,p)%p for x in z0]))
        indices.append(label);raw.append(row)
        if len(basis)==len(row):return indices,determinant(raw,p),raw
    return None
def transport_minor(good,uncorrected,row):
    rows=[]
    for i0,i1,i3 in product(range(3),repeat=3):
        offset=i0+3*i1+27*i3
        cells=[uncorrected[offset+9*i] for i in range(3)]
        rows.append([[i0,i1,i3],cells+[good[offset+9*row]]])
    return first_aug_minor(rows)
def wide_minor(good,uncorrected,i1,i2,chs):
    rows=[]
    for ch,i0,i3 in product(chs,range(3),range(3)):
        offset=ch*81+i0+27*i3
        cells=[uncorrected[offset+3*i] for i in range(9)]
        rows.append([[ch,i0,i3],cells+[good[offset+3*i1+9*i2]]])
    return first_aug_minor(rows)

class Count(int):
    M=A=0
    def __mul__(self,b):
        Count.M+=1
        return Count(int(self)*int(b)%p)
    __rmul__=__mul__
    def __add__(self,b):
        Count.A+=1
        return Count((int(self)+int(b))%p)
    __radd__=__add__
    def __sub__(self,b):
        Count.A+=1
        return Count((int(self)-int(b))%p)
    def __mod__(self,b):
        assert b==p
        return self

def price_check(expected):
    Count.M=Count.A=0
    x=Count(1)
    for i in range(2,p):x=x+1
    weights=[1<<((i<55)+(j<55)) for i,j in product(range(73),repeat=2)]
    got=p67contract(list(map(Count,seed0())),weights,8,64,True)
    assert expected==list(map(int,got))
    M=Count.M;A=Count.A;n=M+A
    return {'M':M,'A':A,'total':n,'reg_words_SSA':n+8,'load_inputs_and_literals':8,
            'operand_reads':2*n,'gate_writes':n,'direct_addresses':3*n+405,
            'program_32bit_words':4*n+405,'result_reads':405,'runtime_index_arithmetic':0}

def verify67(arrays):
    T,_=make_rows(seed0())
    assert stabilizer(forms,73)==([(1,0),(0,1),(7,60),(60,66)],24)
    l=(1+60)*pow(59,-1,73)%73
    assert l==53 and pow(l,-1,73)==62
    coeff=[lift(x)[0] for x in T]
    m=first_aug_minor([(x,coeff[x]+[T[x][0]*T[(62*x)%73][0]%67]) for x in range(7)])
    assert m is not None and m[1]==10
    controls=json.loads(z.read('verification.json'))['units']
    piv=controls[0]['pivots_unsigned_registers']
    # Determine order from the recorded K recovery pivot checks, without outputs.
    matches=[j for j in range(1,73)if T[j][0]==piv[6] and T[j][2]==piv[3] and T[j][1]*29%p==piv[9]]
    assert matches==[6]
    uniform=list(csv.DictReader(z.read("outputs.csv").decode().splitlines()))
    archive=list(csv.DictReader(y.read("p67.tsv").decode().splitlines(),delimiter='\t'))
    def probe(name,seed,G,expected):
        v=p67contract(seed,G,8,64,True)
        t=p67contract(seed,G,1,l,False)
        assert v==expected and len(v)==405
        e=[sum(x!=u for x,u in zip(v[k:k+81],t[k:k+81]))for k in range(0,405,81)]
        post=transport_minor(v,t,0)
        wide=wide_minor(v,t,0,0,[0,1,4])
        record={'control_mismatches':0,'uncorrected_mismatches_by_channel':e,
             'uncorrected_mismatches':sum(e),'control80':v[80],'uncorrected80':t[80],
             'post_4det':post[1] if post else None,'post_10det':wide[1]if wide else None}
        if name in ('complete_1','normalized_256'):
            record['post_4_witness']=post
            record['post_10_witness']=wide
        return record,v,t
    cases={};saved=[]
    for a in controls:
        u=a['unit']
        seed=T[u*matches[0]%73]
        piv,v=replay(seed)
        expected=[int(row['unit_'+str(u)])for row in uniform]
        assert piv==a['pivots_unsigned_registers'] and v==expected
        name='complete_'+str(u)
        q,x1,x2=probe(name,seed,None,expected)
        cases[name]=q;saved.append((name,x1,x2))
    tap_details={}
    for bound in (309,256):
        norm,n,taps=shrink67(bound,arrays)
        hist=original67(bound)
        assert norm==hist['G0']
        tap_details[bound]=[n,taps]
        for tag,G,column in [('normalized',norm,'ordinary_box'),
                              ('unit_history',hist['G'],'signed_cap'+str(bound))]:
            name=tag+'_'+str(bound)
            expected=[int(row[column]) for row in archive]
            rec,x1,x2=probe(name,seed0(),G,expected)
            cases[name]=rec;saved.append((name,x1,x2))
    assert len(saved)==11
    price=price_check([int(row['ordinary_box']) for row in archive])
    assert (price['M'],price['A'])==(933824,849011)
    assert cases['normalized_256']['post_4det']==16 and cases['normalized_256']['post_10det']==4
    assert cases['complete_1']['uncorrected_mismatches']==74 and cases['normalized_309']['uncorrected_mismatches']==398
    fields=[['index']+[name+suffix for name,a,b in saved for suffix in ('_control','_uncorrected')]]
    fields.extend([[i]+[x[i] for _,a,b in saved for x in [a,b]] for i in range(405)])
    csvout=''.join(','.join(map(str,row))+'\n' for row in fields)
    return {'normalized_control_ledger':price,'first_mixed_minor':m,'valid_geometry':p67geometry(8,64),
            'new_geometry':p67geometry(1,53),'cR_test_sizes':tap_details,
            'checks':cases,'control_coordinates':len(saved)*405},csvout
files=['ADVISOR-FRAMING-NOTES.md','s15-64bit-alignment.md','s15-64bit-alignment.json',
       's133-zero-frequency-power.zip','s133-cR-signed-minor.zip','p67-complete-period-transform.zip',
       'signed-aggregate-S37-S133-v2.zip','K-LAW-C_R-S7-CONTEXT.md',
       'K-LAW-C_R-EXACT.json','K-LAW-SELECTOR-CONTEXT.md']
def verify():
    assert __debug__
    arrays=json.loads(Path(files[8]).read_bytes())
    dig={s:hashlib.sha256(Path(s).read_bytes()).hexdigest() for s in files}
    for k in [files[3],files[4]]:
        with ZipFile(k)as packet:
            record=json.loads(packet.read('results.json'))
            for x,h in record['input_sha256'].items():
                if x in dig:assert dig[x]==h
    lv=verify64(arrays)
    sv,out=verify67(arrays)
    return json.dumps({'sha256':dig,'p64':lv,'p67':sv},indent=2)+'\n',out

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    report,table=verify()
    for name,value in [('results.json',report),('controls.csv',table)]:
        target=Path(__file__).with_name(name)
        if target.exists():assert target.read_text()==value
    print('PASS   all 4455 p67 control coordinates   36 active S133 witnesses   0 nonsingular small-order alignments')
