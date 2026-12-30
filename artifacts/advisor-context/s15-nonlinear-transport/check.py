def steps(n):
    known={1}
    queue=[n]
    while queue:
        k=queue.pop()
        if k in known:continue
        known.add(k)
        queue.extend([k//2,(k+1)//2])
    return sorted(known-{1})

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
def lift(row):
    f,g=row[:3],row[3:]
    v=[];d=[]
    for i,j in pairs:
        v.append(f[i]*f[j]%p)
        h=f[i]*g[j]
        d.append((h+(h if i==j else f[j]*g[i]))%p)
    return v,d
def inv67(x):
    assert x
    s=x
    for _ in range(6):s=s*s%p
    return s*x%p
def dot(x,y):
    it=iter(a*b for a,b in zip(x,y))
    s=next(it)
    for v in it:s+=v
    return s%p
def sparse(a,b):
    out=[]
    for j in (2,5,8):
        it=iter(q*a[u]*b[v] for u,v,q in k67[j])
        s=next(it)
        for x in it:s+=x
        out.append(s%p)
    return out
def jump(n,lo,hi,q,halfq):
    a,da=lo;b,db=hi
    u=sparse(a,b)
    v=sparse(da,b)
    if n%2==0:return u+v
    h=sparse(a,db)
    return [s*q%p for s in u]+[(s+t)*halfq%p for s,t in zip(v,h)]
def make_rows(seed):
    f=type(seed[0])
    T=[[f(i) for i in (0,0,1,0,1,0)],seed]
    V=[lift(x) for x in T]
    q=inv67(seed[2]);half=34*q%p
    for n in range(2,73):
        row=jump(n,V[n//2],V[(n+1)//2],q,half)
        T.append(row);V.append(lift(row))
    return T,V,q,half
def duals(T,q,half):
    # F_2 has no zeros in the checked small inputs. Reflection fixes F_2.
    prefix=[T[2][2]]
    for i in range(3,37):prefix.append(prefix[-1]*T[i][2]%p)
    x=inv67(prefix[-1]);inv=[T[0][2],q]+[None]*35
    for i in range(36,2,-1):
        inv[i]=x*prefix[i-3]%p
        x=x*T[i][2]%p
    inv[2]=x
    h=[type(q)(34),half]+[a*34%p for a in inv[2:]]
    return inv+inv[:0:-1],h+h[:0:-1]

def ladder(first,q,half,plan):
    v={1:first}
    for n in plan:
        row=jump(n,v[n//2],v[(n+1)//2],q,half)
        if n!=plan[-1]:v[n]=lift(row)
    return row
def carry(T,V,q,half):
    plan=steps(62)
    Y=[T[0]]
    for a in range(1,37):Y.append(ladder(V[a],q[a],half[a],plan))
    for x in Y[:0:-1]:
        Y.append([(0-x[i])%p if i in (0,1,5) else x[i] for i in range(6)])
    return Y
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

# Generic single-address division-free ladder. Operations can be either
# F_p arithmetic or opcodes issued by a static gate-counting backend.
class Algebra:
    def __init__(self,prime,emit=None):
        self.p=prime
        self.count=[0,0];self.emit=emit
    def gate(self,i,x,y):
        self.count[int(i!=2)]+=1
        if self.emit is not None:return self.emit(i,x,y)
        return (x+y if i==0 else x-y if i==1 else x*y)%self.p
    def add(self,x,y):return self.gate(0,x,y)
    def sub(self,x,y):return self.gate(1,x,y)
    def mul(self,x,y):return self.gate(2,x,y)
    def dot(self,a,b):return summands_op(self.add,(self.mul(x,y) for x,y in zip(a,b)))
    def reciprocal(self,x):
        t=x
        for l in bin(self.p-2)[3:]:
            t=self.mul(t,t)
            if l=='1':t=self.mul(t,x)
        return t
    def make_dual(self,s):
        a,b,c=map(self.reciprocal,s)
        m=self.sub(1,self.mul(s[0],a))
        n=self.sub(1,self.mul(s[1],b))
        pos=[a,self.mul(m,b),self.mul(self.mul(m,n),c)]
        neg=[self.sub(0,pos[0]),self.sub(0,pos[1]),pos[2]]
        return pos,neg
    def lift_pair(self,x):
        v=[];d=[]
        for i,j in pairs:
            v.append(self.mul(x[i],x[j]))
            a=self.mul(x[i+3],x[j])
            d.append(self.add(a,a if i==j else self.mul(x[i],x[j+3])))
        return v,d
def summands_op(op,it):
    v=next(it)
    for t in it:v=op(v,t)
    return v
def generic(field,seed,K,n,half=None):
    if n==1:return seed
    if half is None:half=field.reciprocal(field.add(1,1))
    _,ell=field.make_dual(seed[:3])
    odd=[[field.dot(ell,[K[3*i+j][6*u+v] for j in range(3)])
          for i in range(3) for u in range(6)] for v in range(6)]
    even=[[K[3*i+2][6*u+v] for i in range(3) for u in range(6)] for v in range(6)]
    def right(H,b):
        return [field.dot(row,b) for row in zip(*H)]
    def act(x,A):
        return [field.dot(x,A[j:j+6]) for j in (0,6,12)]
    vals={1:field.lift_pair(seed)}
    for k in steps(n):
        x,dx=vals[k//2];v,dv=vals[(k+1)//2]
        a=right(odd if k%2 else even,v)
        y0=act(x,a);y1=act(dx,a)
        if k%2:
            y2=act(x,right(odd,dv))
            y1=[field.mul(half,field.add(u,vv)) for u,vv in zip(y1,y2)]
        new=y0+y1
        if k!=n:vals[k]=field.lift_pair(new)
    return new

def emit_large(n,p):
    # No numeric K is assumed. The 324 tensor inputs remain symbolic.
    # Ordered wire slots 0,1 literals, 2..7 seed, 8..331 K.
    blob=bytearray()
    def gate(op,x,y):
        out=332+len(blob)//16
        blob.extend(struct.pack('<4I',op,x,y,out))
        return out
    a=Algebra(p,gate)
    outputs=generic(a,list(range(2,8)),[list(range(i,i+36)) for i in range(8,332,36)],n)
    blob.extend(struct.pack('<6I',*outputs))
    g=sum(a.count)
    assert len(blob)==4*(4*g+6)
    return bytes(blob),{'M':a.count[0],'A':a.count[1],'gates':g,'SSA_field_words':g+332,
        'pinned_input_words':332,'opcode_words':g,'direct_address_words':3*g+6,
        'operand_reads':2*g,'gate_writes':g,'readout_reads':6,'online_index_ops':0,
        'program_bytes':len(blob),'outputs':outputs,'program_sha256':hashlib.sha256(blob).hexdigest()}
def dense_K67():
    K=[[0]*36 for _ in range(9)]
    for i,row in enumerate(k67):
        for x,w,u in row:K[i][6*x+w]=u
    return K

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
    def __rsub__(self,b):
        Count.A+=1
        return Count((int(b)-int(self))%p)
    def __mod__(self,b):
        assert b==p
        return self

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

class Minor:
    def __init__(self,k):
        self.piv={};self.labels=[];self.det=1;self.n=k
    def add(self,t,v):
        if len(self.piv)==self.n:return
        w=v[:self.n]
        for i,u in self.piv.items():
            if w[i]:w=[(a-w[i]*b)%67 for a,b in zip(w,u)]
        if not any(w):return
        k=next(i for i,x in enumerate(w) if x)
        self.det=self.det*w[k]*(-1)**sum(i>k for i in self.piv)%67
        self.labels.append(t);d=pow(w[k],-1,67)
        self.piv[k]=[x*d%67 for x in w]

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


def contract(seed,weights,log=None,check=True,probe=None):
    def charge(stage):
        if log is not None:log[stage]=(Count.M,Count.A)
    T,V,seed_iv,seed_h=make_rows(seed);charge('rows')
    q,half=duals(T,seed_iv,seed_h);charge('duals')
    Y=carry(T,V,q,half);charge('ladder_with_reflection')
    if check:
        assert all(Y[x]==T[62*x%r0] for x in range(73))
        assert all(q[x]*T[x][2]%67==1 for x in range(73))
    a,b,c,ci,(e,f,g,h)=p67geometry(1,53)
    total=[0]*405
    def pre(v,left):
        arr=[]
        for j in range(9) if left else (2,5,8):
            row=[0]*6
            for s,t,k in k67[j]:
                u,w=(s,t) if left else (t,s)
                row[w]=(row[w]+k*v[u])%p
            arr.append(row)
        return arr
    for z0 in range(73):
        L,dL=[pre(v,True) for v in V[a*z0%73]]
        R,dR=[pre(v,False) for v in V[z0]]
        W=[[[0]*6 for _ in range(9)] for _ in range(4)]
        lookup=[[None]*73 for t in range(9)] if probe is not None else None
        for v in range(73):
            w=(z0-b*v)*ci%73
            wt=1 if weights is None else weights[(e*v+f*w)%73*73+(g*v+h*w)%73]
            x=(w-z0)%73
            s,t=wt*q[x]%p,wt*half[x]%p
            h0=[dot(u,V[w][0])*s%p for u in R]
            dh=[(dot(u,V[w][1])+dot(l,V[w][0]))*t%p for u,l in zip(R,dR)]
            y=Y[x]
            for i in range(3):
                for j in range(3):
                    beta=3*i+j
                    coef=h0[i]*y[j]%p
                    if lookup is not None:lookup[beta][w]=coef
                    for k0,k1,vec in ((0,0,coef),(1,1,coef),(2,0,dh[i]*y[j]%p),(3,0,h0[i]*y[j+3]%p)):
                        target=W[k0][beta]
                        for m,u in enumerate(V[v][k1]):target[m]+=u*vec
        if lookup is not None:
            for jj,row in enumerate(lookup):probe(z0,jj,row)
        for group,(mat,bank) in enumerate(((L,0),(dL,0),(L,1),(L,2),(L,3))):
            for i,row in enumerate(mat):
                for j,w in enumerate(W[bank]):
                    n=81*group+27*(i%3)+i//3+3*(j//3)+9*(j%3)
                    total[n]+=dot(row,w)
    charge('contraction')
    for j in range(81):
        p0,m0=total[j+81],total[j+162]
        total[j+81]=(p0+m0)*34
        total[j+162]=total[j+243]
        total[j+243]=total[j+324]
        total[j+324]=(p0-m0)*34
    charge('readout')
    return [v%p for v in total]

FILES=['ADVISOR-FRAMING-NOTES.md','s15-alignment-evaluation.zip',
       's133-cR-signed-minor.zip','p67-complete-period-transform.zip',
       'signed-aggregate-S37-S133-v2.zip','K-LAW-C_R-S7-CONTEXT.md','K-LAW-C_R-EXACT.json',
       'K-LAW-SELECTOR-CONTEXT.md','s15-64bit-alignment.md','s15-64bit-alignment.json']
def replay_one(blob,seed,K,prime):
    slots=[0,1]+list(seed)+sum(K,[])
    assert len(slots)==332
    for op,a,b,u in struct.iter_unpack('<4I',blob[:-24]):
        assert op<3 and u==len(slots)
        x0,y0=slots[a],slots[b]
        slots.append((x0+y0 if op==0 else x0-y0 if op==1 else x0*y0)%prime)
    return [slots[i] for i in struct.unpack('<6I',blob[-24:])]
def total_mass():
    # Integer verification of the signed cardinality via D f' = 22 D' f.
    terms=[(i*i,1 if i<64 else -1) for i in (*range(1,64),*range(129,193))]
    a=[1]
    for n in range(1,90113):
        t=0
        for k,e in terms:
            if k>n:break
            t+=e*(23*k-n)*a[n-k]
        h,remainder=divmod(t,n)
        assert remainder==0
        a.append(h)
    return sum(a)
def ceildiv(a,b):return (a+b-1)//b
def large():
    raw=json.loads(Path(FILES[-1]).read_bytes())
    P=raw['p'];R=raw['r'];c,d=raw['c'],raw['d'];al=raw['general_alignment']
    a,b,h,mu=(al[k]for k in ('A','B','C','mu'))
    nu=pow(mu,-1,R)
    assert (nu,P,R)==(2756859953189558221,9223372037854778803,9223372043186831161)
    rows=[tuple(map(int,v)) for v in re.findall(r'L_\d\(s,h\) = (\d+)\*s \+ (\d+)\*h',Path(FILES[7]).read_text())]
    det=lambda u,v:(u[0]*v[1]-u[1]*v[0])%R
    iv=pow(det(*rows[:2]),-1,R)
    N=[(det(x,rows[1])*iv%R,det(rows[0],x)*iv%R) for x in rows]
    assert N==[(1,0),(0,1),(c,d),(d,R-c)] and (c*c+d*d+1)%R==0
    def lin(i,j,t):return tuple((x+t*y)*pow(2,-1,R)%R for x,y in zip(N[i],N[j]))
    u,v,w,l=lin(0,3,1),lin(0,3,-1),lin(1,2,mu),lin(1,2,-mu)
    assert det(v,w)==al['det_v_w']!=0 and a*b*h%R
    for j in range(2):
        assert u[j]==a*l[j]%R and l[j]==(b*v[j]+h*w[j])%R
    Q=8454673159523
    assert all(Q%k!=0 for k in range(2,math.isqrt(Q)+1))
    m=(R-1)//Q
    assert m*Q==R-1 and P%Q!=1 and math.gcd(P-1,R)==1
    elt=pow(nu,m,R)
    assert elt!=1 and pow(elt,Q,R)==1
    J=total_mass()
    prior=json.loads(ZipFile(FILES[2]).read('results.json'))
    assert J==prior['mass_Z']<0
    C=math.comb
    assert 7*R<64**11<8*R and 6*129**2>90112
    max_entry=64*sum(C(22,k)for k in range(6))
    assert 49*max_entry<P
    slack=90112-5*129**2
    N5=C(22,5)*sum(C(k+4,4)*C(17+math.isqrt(17*(slack-259*k)),17)
                      for k in range(slack//259+1))
    neg=64*(22+C(22,3))
    S=ceildiv(-J-N5,neg)
    assert S==561992855101243000528804840955153898
    floors={}
    for size in (1,6,24,48,49,50):
        planes=ceildiv(S,size)
        live=ceildiv(planes,R)-1
        nrow=ceildiv(live,m)
        npair=ceildiv(planes-1,(R+1)*m)
        floors[size]=dict(min_representatives=planes,nonzero_t_min=live,
                         explicit_scalar_wires=nrow,explicit_gate_floor=nrow-6,
                         fused_pair_wires=npair,fused_pair_gate_floor=npair-6)
    assert floors[24]['explicit_gate_floor']==2327217213
    assert floors[24]['fused_pair_gate_floor']==2327217213
    assert floors[49]['fused_pair_gate_floor']>1138695161
    blob,stats=emit_large(nu,P)
    plan=steps(nu)
    e=sum(n%2==0 for n in plan);o=len(plan)-e
    assert (e,o)==(60,61)
    L=(P-2).bit_count()+(P-2).bit_length()-2
    assert L==81
    calc_M=4*L+5+324+15*(e+o)+144*e+273*o
    calc_A=1+4+216+6*(e+o)+120*e+228*o
    assert [stats['M'],stats['A']]==[calc_M,calc_A]
    stats.update(even=e,odd=o,K_or_variation_calls=2*e+3*o,
                 steps=[[n,n//2,(n+1)//2]for n in plan])
    return blob,dict(nu=nu,q=Q,orbits_on_units=m,order_q_element=elt,
                    max_abs_integer_weight=max_entry,mass=J,negative_small_cap=neg,
                    high_five_upper=N5,support_minimum=S,gate_floors=floors,one_address=stats)

def small(arrays,nu):
    T,_,_,_=make_rows(seed0())
    K=dense_K67()
    for n in (62,nu):
        blob,stats=emit_large(n,p)
        for j in range(73):assert replay_one(blob,T[j],K,p)==T[(n*j)%73]
    controls=json.loads(z.read("verification.json"))["units"]
    piv=controls[0]["pivots_unsigned_registers"]
    align=[i for i in range(1,73) if T[i][0]==piv[6] and T[i][2]==piv[3] and T[i][1]*29%p==piv[9]]
    assert align==[6]
    ref=list(csv.DictReader(z.read('outputs.csv').decode().splitlines()))
    smallref=list(csv.DictReader(y.read('p67.tsv').decode().splitlines(),delimiter='\t'))
    cases={}
    for record in controls:
        j=record['unit'];seed=T[align[0]*j%r0]
        v=contract(seed,None)
        expected=[int(i['unit_'+str(j)]) for i in ref]
        pivots,repeated=replay(seed)
        assert pivots==record['pivots_unsigned_registers']
        assert v==expected==repeated
        cases['complete_'+str(j)]=v
    taps={}
    for k in (309,256):
        old=original67(k)
        normalized,checks,terms=shrink67(k,arrays)
        assert normalized==old['G0']
        taps[k]=[checks,terms]
        for name,weights,key in [('normalized',normalized,'ordinary_box'),('legacy',old['G'],'signed_cap'+str(k))]:
            v=contract(seed0(),weights)
            assert v==[int(a[key])for a in smallref]
            cases[name+'_'+str(k)]=v
    assert len(cases)==11
    weights=[1<<((i<55)+(j<55))for i in range(73)for j in range(73)]
    # The small normalized weights are nonzero at every address.
    assert normalized==weights
    full=Minor(73);part=Minor(57)
    def observe(z0,pair,row):
        if pair==8:
            full.add(z0,row)
            if z0<57:part.add(z0,row)
    v=contract(seed0(),weights,probe=observe)
    assert v==cases['normalized_256'] and len(full.piv)==73 and full.det==48
    assert len(part.piv)==57 and part.det==20
    Count.M=Count.A=0
    t=Count(1)
    for i in range(2,67):t+=1
    ledger={'literal_pool':(Count.M,Count.A)}
    v=contract(list(map(Count,seed0())),weights,log=ledger,check=False)
    assert list(map(int,v))==cases['normalized_256']
    prev=(0,0);prices={}
    for stage,cum in ledger.items():
        prices[stage]=[i-j for i,j in zip(cum,prev)]
        prev=cum
    assert prices=={'literal_pool':[0,65],'rows':[6977,2844],'duals':[144,0],
                    'ladder_with_reflection':[30528,12564],'contraction':[1812079,1593590],'readout':[162,162]}
    g=Count.M+Count.A
    data={'stage_M_A':prices,'M':Count.M,'A':Count.A,'gates':g,'registers_SSA':g+8,
          'literal_and_seed_loads':8,'gate_reads':2*g,'result_writes':g,'response_reads':405,
          'address_words':3*g+405,'program_u32_words':4*g+405,'runtime_index_ops':0,
          'row_K_equivalents':177,'ladder_K_equivalents':36*(2*5+3*4)}
    rows=['index,'+','.join(cases)]
    for idx in range(405):rows.append(','.join(map(str,[idx]+[t[idx]for t in cases.values()])))
    return dict(mismatches={n:0 for n in cases},compared=405*len(cases),p67_config=p67geometry(1,53),
                coordinate80={k:v[80]for k,v in cases.items()},residue_steps=taps,
                dense_ladder_inputs_checked=2*73,dense_ladder_mismatches=0,
                scalar_pair_leading_minor57=part.det,scalar_pair_det73=full.det,
                normalized_control=data),'\n'.join(rows)+'\n'

def verify():
    dig={s:hashlib.sha256(Path(s).read_bytes()).hexdigest() for s in FILES}
    archived=json.loads(ZipFile(FILES[1]).read('results.json'))
    for k,h in archived['sha256'].items():
        if k in dig:assert dig[k]==h
    arrays=json.loads(Path(FILES[6]).read_bytes())
    norm={k:verify_norm(a) for k,a in arrays.items()}
    assert norm['s133_d22_b6_p64']==[2300,35331]
    assert 22*6**4+22*24**2<22*127**2
    for x in range(-128,193):assert int(0<=x<=128)-int(64<=x<=192)==int(0<=x<64)-int(129<=x<=192)
    binary,large_report=large()
    small_report,cases=small(arrays,large_report['nu'])
    report={'input_sha256':dig,'cR_classes_taps':norm,'p64':large_report,'p67':small_report}
    return {'nu-p64.u32':binary,'results.json':(json.dumps(report,indent=2)+'\n').encode(),'controls.csv':cases.encode()}

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    for name,value in verify().items():
        if value!=Path(__file__).with_name(name).read_bytes():
            raise ValueError('Mismatch for '+name)
    print('PASS   4455 p67 coordinates   146 dense transports   exact p64 gate stream and cost obstruction')
