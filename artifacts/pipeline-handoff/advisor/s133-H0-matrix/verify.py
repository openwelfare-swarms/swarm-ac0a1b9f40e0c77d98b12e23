from pathlib import Path
from itertools import product,combinations_with_replacement
from math import log2
import json, re, sys
def boxes(r,N):
    a,rem=divmod(N,r)
    d=r-rem
    tags=[]
    for rev,L in enumerate((r,d)):
        for k in range((L.bit_length()-1)//6,-1,-1):
            step=64**k; digit=L//step%64
            if digit:tags.append((rev,step,L//(64*step)*(64*step),digit))
    return a+1,d,tags
def masklist(tags,t,r):
    out=[]
    for i,(rev,step,start,digit) in enumerate(tags):
        x=(r-1-t if rev else t)-start
        if 0<=x<64*step:
            out.append((64*i+x//step,x//step<digit))
    return tuple(out)
def atomize(tags,r):
    cuts={0,r}
    for rev,step,a,n in tags:
        for d in range(65):
            t=a+step*d
            if t<=r:cuts.add(r-t if rev else t)
    E=sorted(cuts);atoms=[]
    for a,b in zip(E,E[1:]):
        m=masklist(tags,a,r)
        assert m==masklist(tags,b-1,r) and m
        atoms.append((a,b,m))
    return atoms
def input_case(src,small):
    if small:
        p,r=67,73
        text=(src/'K-LAW-ORDERED-DEPTH-CONTEXT.md').read_text()
        K=[[] for i in range(3)]
        for m,z in enumerate(re.findall(r'row 3\*\d\+\d = \d+: (.+)',text)):
            if m%3==2:K[m//3]=[tuple(map(int,z)) for z in re.findall(r'\((\d+),(\d+)\)=(\d+)',z)]
        # Same independently constructed control as the earlier character check.
        seed=[3,9,44,49,59,57]
        path='K-LAW-FOURFOLD-FRAME-CONTEXT.md'
    else:
        d=json.loads((src/'s15-p64-K-seed.json').read_bytes())
        p,r=d['p'],d['r']
        seed=d['F_seed']+d['dF_seed']
        K=[[(m,n,w) for m,row in enumerate(mat[2])for n,w in enumerate(row)if w]for mat in d['K']]
        path='K-LAW-SELECTOR-CONTEXT.md'
    L=[tuple(map(int,u))for u in re.findall(r'L_\d\(s,[ht]\) = (\d+)\*s\s*\+\s*(\d+)\*[ht]',(src/path).read_text())]
    assert len(L)==4 and [len(q)for q in K]==[6,6,4]
    for row in K:
        assert all((b,a,c) in row for a,b,c in row)
    return p,r,seed,K,L

def segments(atoms,n):
    return [(x,min(b-x,n),[i for i,_ in membership])
            for a,b,membership in atoms for x in range(a,b,n)]
def reference_rows(p,r,seed,K):
    pairs=list(combinations_with_replacement(range(3),2))
    cache={0:([0,0,1],[0,1,0]),1:(seed[:3],seed[3:])}
    def lift(x,d):
        return [x[i]*x[j]%p for i,j in pairs],[(x[i]*d[j]+x[j]*d[i])%p for i,j in pairs]
    def col(x,y):
        return [sum(x[i]*y[j]*c for i,j,c in row)%p for row in K]
    def at(t):
        if t not in cache:
            a,b=lift(*at(t//2));c,d=lift(*at((t+1)//2))
            x=col(a,c);y=col(b,c)
            if t%2:
                z=pow(seed[2],-1,p)
                x=[q*z%p for q in x]
                y=[(q+w)*z*((p+1)//2)%p for q,w in zip(y,col(a,d))]
            cache[t]=x,y
        return cache[t]
    def fill_line(a,d,w):
        # Direct oracle only. Halve the intercept of the progression, keeping its slope.
        if w<=2:return [at((a+j*d)%r) for j in range(w)]
        series=fill_line((a*((r+1)//2))%r,d,w//2+1)
        adj=pow(at((-d)%r)[0][2],-1,p)
        out=[]
        for j in range(w):
            v,dv=lift(*series[j//2]);z,dz=lift(*series[(j+1)//2])
            x=col(v,z);y=col(dv,z)
            if j%2:
                x=[c*adj%p for c in x]
                y=[(c+q)*adj*((p+1)//2)%p for c,q in zip(y,col(v,dz))]
            index=(a+j*d)%r
            if index in cache:assert cache[index]==(x,y)
            cache[index]=(x,y)
            out.append((x,y))
        return out
    return at,fill_line
def oracle(case,segs):
    p,r,seed,K,L=case
    at,fill_line=reference_rows(p,r,seed,K)
    if r>73:
        coords=sorted({a+j for a,w,m in segs for j in range(w)})
        start=prev=coords[0]
        lines=[]
        for x in coords[1:]:
            if x>prev+1:
                lines.append((start,prev-start+1))
                start=x
            prev=x
        lines.append((start,prev-start+1))
        for s in coords:
            for first,width in lines:
                if width>2:
                    for a,b in L:fill_line((a*s+b*first)%r,b,width)
    bins={}
    for (a,u,I),(b,v,J) in product(segs,repeat=2):
        acc=[0]*405
        # Test-only direct products with j0 fastest.
        for s,t in product(range(a,a+u),range(b,b+v)):
            f=[at((x*s+y*t)%r)for x,y in L]
            for h in range(5):
                X=[row[int(h==j+1)]for j,row in enumerate(f)]
                for i,(d,c,q,z) in enumerate(product(*X[::-1])):
                    acc[81*h+i]+=d*c*q*z
        for i,j in product(I,J):
            out=bins.setdefault((i,j),[0]*405)
            bins[i,j]=[(a+b)%p for a,b in zip(acc,out)]
    return bins

def check_output(bins,exact):
    assert bins.keys()==exact.keys()
    dif=[0]*5
    for tag,row in bins.items():
        assert len(row)==len(exact[tag])==405
        for k,(a,b) in enumerate(zip(row,exact[tag])):
            dif[k//81]+=a!=b
    return dif
def ceildiv(a,b):return (a+b-1)//b
def schedule(p,r,n,t,b,m,u,e,scatter,active):
    # m segments per axis, u singletons, e total length, scatter total label count per axis
    assert 1<=t<=n and n%t==0 and (n//t)&(n//t-1)==0
    l=(r-1).bit_length();f=(p-2).bit_length()+(p-2).bit_count()-2
    D=1296
    Z=m*m;E=m*e;S=m*(m-u)
    d=n.bit_length()-t.bit_length()
    panels=2*((Z//b)*ceildiv(b*D,n)+ceildiv((Z%b)*D,n))
    mm=t**3*7**d
    ma=(t-1)*t*t*7**d+5*(7**d*t*t-n*n)
    charges={}
    def pay(name,count,mul,add):charges[name]=[count*mul,count*add]
    pay('seed_half_inverses',1,2*f+31,13)
    pay('8_increments',8*l,196,80)
    pay('16_shift_slices',16,16,2)
    pay('R_starts',8*n*l,79,26)
    pay('R_line_advances',n*(n-2),f+101,44)
    pay('R_products_and_inverses',n,3*n+3*(n-1)+f,0)
    pay('two_edge_starts',4*(Z+2*S)*l,196,80)
    pay('two_edge_advances',2*(E-Z-S),f+265,168)
    pay('product_lifts',2*E,1368,0)
    pay('panels_both_directions',panels,mm,ma)
    pay('slices',2*E,128,16)
    pay('fiber_contractions',E*(1107+1080),14,11)
    pay('tile_accumulation',E,0,405+324)
    pay('scatter',scatter**2,0,405)
    pay('variation_halves',active**2,324,0)
    M,A=map(sum,zip(*charges.values()))
    return dict(m=m,singletons=u,axis_length=e,total_memberships=scatter,live_axis_bins=active,
                width=n,base=t,batch=b,tiles=Z,edge_positions_per_side=E,
                panels_both_directions=panels,per_panel=[mm,ma],levels=d,
                charges=charges,multiplications=M,additions=A,total=M+A,log2_total=log2(M+A))
def test_data(case,segs,b):
    p,r,seed,K,L=case
    lines=[f'{x} {y}' for x,y in L]+[' '.join(map(str,seed))]
    for row in K:
        lines.append(str(len(row)))
        lines.extend(f'{i} {j} {c}'for i,j,c in row)
    lines.append(f'{len(segs)} {b}')
    for a,l,labels in segs:
        lines.append(' '.join(map(str,[a,l,len(labels),*labels])))
    return '\n'.join(lines)+'\n'
def replay(exe,case,segs,n,t,b,independent=None):
    import subprocess
    out=subprocess.run([str(exe)],input=test_data(case,segs,b),capture_output=True,text=True,check=True,timeout=26)
    got={}
    for line in out.stdout.splitlines():
        i,j,*row=map(int,line.split())
        assert (i,j) not in got
        got[i,j]=row
    p,r=case[:2]
    cost=schedule(p,r,n,t,b,len(segs),sum(l==1 for a,l,c in segs),sum(l for a,l,c in segs),
                   sum(len(c) for a,l,c in segs),len({w for a,l,c in segs for w in c}))
    meters=list(map(int,out.stderr.split()))
    assert len(meters)==2
    exact=oracle(case,segs if independent is None else independent)
    diff=check_output(got,exact)
    cost['output_discrepancies']=diff
    assert meters==[cost['multiplications'],cost['additions']],meters
    assert not any(diff)
    return got,cost
def raw_atoms(r):
    L=1<<66
    d=8*r-L
    assert 0<8*d<r
    return [(0,r-8*d,((8,True),))]+[(r-(i+1)*d,r-i*d,((i,True),))for i in reversed(range(8))]

def tags_profile(src,N,n,t,raw=False):
    p,r,seed,K,L=input_case(src,False)
    c,d,tags=boxes(r,N)
    if raw: assert N==1<<69
    atoms=raw_atoms(r) if raw else atomize(tags,r)
    m=sum(ceildiv(h-a,n)for a,h,_ in atoms)
    u=sum((h-a)%n==1 for a,h,_ in atoms)
    scatter=sum(len(w)*ceildiv(h-a,n)for a,h,w in atoms)
    active=len({i for a,h,w in atoms for i,_ in w})
    b=max(1,n//1296)
    t_plan=schedule(p,r,n,t,b,m,u,r,scatter,active)
    t_plan.update(N=N,r=r,p=p,weight_high=c,delta=d,cutoff=r-d,atoms=len(atoms))
    if raw:
        # Y to the 8 x 8 active original bins, then sum. Reuse 2 to form 4,8.
        t_plan['raw_H0_M_A']=[405*17,405*280+2]
        t_plan['raw_H0_total']=t_plan['total']+sum(t_plan['raw_H0_M_A'])
        t_plan['raw_S_additions']=405*63
        t_plan['raw_S_total']=t_plan['raw_H0_total']+405*63
    else:
        t_plan['mask_tags']=tags
        t_plan['axis_nodes']=[sum(2**max(0,k-(ell&-ell).bit_length()+1) for _,_,_,ell in tags)for k in range(7)]
        t_plan['output_words_dense']=405*(64*len(tags))**2
    t_plan['active_bins']=active*active
    t_plan['output_words_live']=405*(active*active)
    t_plan['R_words']=n*n
    t_plan['matrix_bytes']=8*n*n
    t_plan['field_allocation_bound']=12*n*n+(2*1296+144)*n*b+405*b+t_plan['output_words_live']+65536
    t_plan['gate_address_operands']=3*t_plan['total']
    t_plan['segment_pairs']=m*m
    t_plan['tile_bin_pairs']=scatter**2
    return t_plan
def all_plans(src):
    N=1<<69
    return {k:tags_profile(src,N,n,t,raw) for k,n,t,raw in [
        ('canonical',11<<42,11,False),('raw',11<<42,11,True),
        ('blocked',5632,11,False)]}

def readout(bins,p,c,tags):
    out=[0]*405
    for (i,j),row in bins.items():
        a,b=tags[i//64],tags[j//64]
        if i%64<a[3] and j%64<b[3]:
            w=(-1 if a[0] else c)*(-1 if b[0] else c)
            out=[(x+w*y)%p for x,y in zip(out,row)]
    return out
def extract_raw(Y,p):
    rows=[[sum(Y[i,j][k]for j in range(9))%p for k in range(405)]for i in range(9)]
    cols=[[sum(Y[i,j][k]for i in range(9))%p for k in range(405)]for j in range(8)]
    big=[8*sum(c)%p for c in zip(*rows)]
    left=[[8*(x-y)%p for x,y in zip(big,row)]for row in rows[:8]]
    right=[[8*x%p for x in row]for row in cols]
    return {(i,j):[(x-y+w)%p for x,y,w in zip(left[i],right[j],Y[i,j])]
            for i in range(8)for j in range(8)}

def raw_check(case):
    # Independent short interval with identical 8-way layout. No large input needed.
    p,r=case[:2]; L=8*r-5
    d=8*r-L
    parts=[(0,r-8*d,[8])]+[(r-(a+1)*d,d,[a])for a in range(8)]
    single=oracle(case,[(i,1,[i])for i in range(r)])
    Y=oracle(case,parts)
    bins=extract_raw(Y,p)
    counts=[[0]*r for _ in range(8)]
    for u in range(8*L):counts[u//L][u%r]+=1
    assert all(counts[a][i]==8-(r-(a+1)*d<=i<r-a*d)for a in range(8)for i in range(r))
    # Exact wide-integer lanes are only used to accelerate this verification.
    direct={key:sum(a<<(32*k) for k,a in enumerate(v))for key,v in single.items()}
    assert r*r*64*(p-1)<2**32
    for i,j in bins:
        v=sum(counts[i][s]*counts[j][h]*word for (s,h),word in direct.items())
        assert [((v>>(32*k)) & (2**32-1))%p for k in range(405)]==bins[i,j]
    return {'literal_axis':8*L,'bins':len(bins),'errors':0}

def direct_weighted(case,N):
    p,r=case[:2]
    full=oracle(case,[(i,1,[i])for i in range(r)])
    a,b=divmod(N,r)
    out=[0]*405
    for (i,j),v in full.items():
        w=(a+(i<b))*(a+(j<b))
        out=[x+y*w for x,y in zip(out,v)]
    return [x%p for x in out]
def compile_kernel(code,exe,small,n,t):
    import subprocess
    args=['g++','-std=c++17','-O3','-Wall','-Wextra','-Werror',f'-DWIDTH={n}',f'-DLEAF={t}']
    if small:args.append('-DSMALL')
    subprocess.run(args+['-x','c++','-','-o',str(exe)],input=code,text=True,check=True,timeout=18)
def run_case(src,mode,code):
    import tempfile
    if mode=='plan':return all_plans(src)
    small=mode=='p67'
    case=input_case(src,small)
    p,r=case[:2]
    n,t,b=(4,1,1)if small else (22,11,3)
    with tempfile.TemporaryDirectory()as tmp:
        exe=Path(tmp)/'run'
        compile_kernel(code,exe,small,n,t)
        test={}
        for N in ([73*8-26,2**69] if small else [2**69]):
            c,d,tags=boxes(r,N)
            all_atoms=atomize(tags,r)
            if small:
                windows=[(0,r)]
            else:
                s0=r-d
                windows=[(0,1),(s0-1,1),(s0,64),(r-1,1)]
            atoms=[(max(x,a),min(x+w,y),m) for x,w in windows for a,y,m in all_atoms if max(x,a)<min(x+w,y)]
            segs=segments(atoms,n)
            # An independent point-to-bin definition using Euclidean division.
            pointwise=[]
            for first,w in windows:
                for x in range(first,first+w):
                    labels=[]
                    for i,(flip,step,start,cap)in enumerate(tags):
                        pos=(r-1-x if flip else x)-start
                        j=pos//step
                        if 0<=j<64:labels.append(64*i+j)
                    pointwise.append((x,1,labels))
            got,cost=replay(exe,case,segs,n,t,b,pointwise)
            sub={'budget':cost,'bins':len(got),'coordinates':405*len(got),
                 'whole_residue_square':small,'windows':windows}
            if small:
                answer=readout(got,p,c,tags)
                direct=direct_weighted(case,N)
                assert answer==direct
                sub['weighted_readout_mismatches']=sum(a!=b for a,b in zip(answer,direct))
                sub['weighted_vector']=answer
            else:
                rev,step,a,cap=tags[12]
                assert rev==1 and step==64 and cap==57 and r-a-57*step==r-d
                assert [x for x,_,labels in pointwise if 824 in labels]==list(range(r-d,r-d+64))
                sub['complete_bin_824_824']=got[824,824]
                sub['complete_bin_errors']=0
            test[str(N)]=sub
        if small:test['literal_top_test']=raw_check(case)
        return test
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be on')
    home=Path(__file__).resolve().parent
    source=Path(sys.argv[1])
    mode=sys.argv[2]
    if mode not in ('plan','p67','p64-cut'):raise ValueError(mode)
    result=run_case(source,mode,(home/'matrix.cpp').read_text())
    assert json.loads((home/(mode+'.json')).read_text())==json.loads(json.dumps(result))
    if mode=='plan':print('Verified gate formulas, no full P64 run.')
    else:
        for key,v in result.items():
            if 'budget' in v:
                print('N',key,'bins',v['bins'],'errors by channel',v['budget']['output_discrepancies'])
            else:print(key,v)
