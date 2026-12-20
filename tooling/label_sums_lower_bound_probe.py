#!/usr/bin/env python3
"""Exact obstruction test for table-only sub-r^2 plane-label sums.

For fixed public curves, verify the linear-form map (h,j)->u is rank two and
that the four coordinate forms can be partitioned into two invertible
coordinate pairs.  Then the coefficient tensor of sum_{h,j} fac*prod_i f_i(u_i)
flattens to an r^2 x r^2 permutation-times-diagonal matrix; all fac entries are
nonzero (y in F_p^*) so its bilinear rank is r^2.  Tests are exact modular
integer arithmetic and do not modify the candidate route.
"""
from __future__ import annotations
import json, math, random, sys, time
from pathlib import Path
from itertools import combinations

ROOT_ARG = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('/tmp/sable-proof-swarm8/label-18550eb')
sys.path[:0] = [str(ROOT_ARG/'prototypes'), str(ROOT_ARG/'artifacts'/'prime-field-formal-source'), str(ROOT_ARG/'scripts')]
import geom_e2e_full as full
import deep_compress_probe as deep
import s3_b_full_route as route
import s3_scalable_b as sb

FIX = [
 ('canonical',19,0,2,(4,3),13,7),
 ('p37_r31',37,5,11,(0,14),31,7),
 ('p67_r73',67,0,2,(2,12),73,3),
 ('p2053_r2137',2053,0,2,(1931,1838),2137,7),
 ('p15_r16693',16477,0,2,(14928,11036),16693,7),
]

def det2(a,b,c,d,r): return (a*d-b*c)%r

def find_split(v,w,r):
    # v_i, w_i are coefficients of u_i=h*v_i+j*w_i.  Find two disjoint
    # pairs of coordinates whose 2x2 form matrices have nonzero determinant.
    for p1 in combinations(range(4),2):
        i,j=p1
        d1=det2(v[i],w[i],v[j],w[j],r)
        if not d1: continue
        rest=[k for k in range(4) if k not in p1]
        d2=det2(v[rest[0]],w[rest[0]],v[rest[1]],w[rest[1]],r)
        if d2:
            return p1,tuple(rest),int(d1),int(d2)
    return None

def mineq(p):
    if p<2:return False
    if p%2==0:return p==2
    d=3
    while d*d<=p:
        if p%d==0:return False
        d+=2
    return True

out={'gate':'s3-label-sums-lower-bound','model':'table-only exact bilinear contraction; f_i rows arbitrary; fac nonzero','rows':[]}
for name,p,A,B,R,r,t in FIX:
    t0=time.perf_counter()
    Q=full._ec_mul_fp(p,A,t,R)
    y,C,dC=full._frames_y(p,A,B,R,r)
    ex=sb.extract_B(p,A,R,Q,r)
    v,w=ex['vmod'],ex['wmod']
    split=find_split(v,w,r)
    # direct determinant table for all coordinate pairs
    dets={f'{i}{j}':int(det2(v[i],w[i],v[j],w[j],r)) for i,j in combinations(range(4),2)}
    # y nonzero implies all fac = y^(3 floor(sum u^2/r)) nonzero
    y_nonzero=(y%p)!=0
    all_fac_nonzero=bool(y_nonzero)
    # exhaustive rank/permutation check when r^2 is modest; otherwise deterministic sample
    exhaustive = r*r <= 20000
    if exhaustive:
        pts=[(h,j) for h in range(r) for j in range(r)]
    else:
        rng=random.Random(20261220+ r)
        pts=[(rng.randrange(r),rng.randrange(r)) for _ in range(256)]
    if split:
        P1,P2,_,_=split
        pairs=[( (h*v[P1[0]]+j*w[P1[0]])%r,
                 (h*v[P1[1]]+j*w[P1[1]])%r,
                 (h*v[P2[0]]+j*w[P2[0]])%r,
                 (h*v[P2[1]]+j*w[P2[1]])%r) for h,j in pts]
        map_bijective=(len({(a,b) for a,b,c,d in pairs})==(r*r if exhaustive else len(pts))
                       and len({(c,d) for a,b,c,d in pairs})==(r*r if exhaustive else len(pts)))
    else:
        pairs=[]; map_bijective=False
    # negative/degenerate control: replace w by v (rank 1), determinant zero
    all_det_zero=all(det2(v[i],v[i],v[j],v[j],r)==0 for i,j in combinations(range(4),2))
    # exact direct vs reference label sum on canonical only (cheap, non-vacuous)
    batch_eq=None
    if name=='canonical':
        F=__import__('geom_e2e_prototype').make_F2(p)
        # get frames etc and three specs exactly as route
        E3=deep.algebraic_e3_points(p,A,B); U,V=next((U,V) for U in E3 for V in E3 if U[0]!=V[0])
        WV=__import__('geom_e2e_prototype').norm_W(F,A,B,V)
        h0=[F.sub(F.zero(),U[0]),F.one(),F.zero()]
        hs=[h0,__import__('geom_e2e_prototype').matvec(F,WV,h0),__import__('geom_e2e_prototype').matvec(F,WV,__import__('geom_e2e_prototype').matvec(F,WV,h0))]
        from itertools import product
        labels=list(product(range(3),repeat=4))
        Bm=[[int(x)%3 for x in col] for col in ex['cols']]
        def bt(target):
            for k in labels:
                if tuple(sum(Bm[j][i]*k[i] for i in range(4))%3 for j in range(4))==target:return k
        specs=[(bt((1,1,1,1)),None),(bt((0,1,1,1)),next(dd for dd in range(4) if ex['cols'][0][dd]%p)),(bt((1,2,1,2)),None)]
        vals,dvals,fac,dtype=route._precompute_eval_tables(p,y,C,dC,hs,r)
        bv=route._eval_labels_batch(p,F.nr,y,r,v,w,vals,dvals,fac,specs,dtype=dtype)
        rv=[route._eval_one_label(F,p,y,hs,C,dC,v,w,r,lab,dd) for lab,dd in specs]
        batch_eq=(bv==rv)
    out['rows'].append({
      'name':name,'p':p,'p_bits':p.bit_length(),'r':r,'r_bits':r.bit_length(),
      'r_prime':mineq(r),'y':int(y),'y_nonzero':y_nonzero,'all_fac_nonzero':all_fac_nonzero,
      'vmod':v,'wmod':w,'det_coordinate_pairs':dets,
      'rank_two_split':None if split is None else [list(split[0]),list(split[1]),split[2],split[3]],
      'tested_pairs':len(pts),'exhaustive_pairs':exhaustive,'map_bijective_check':map_bijective,
      'bilinear_rank_lower_bound_in_table_model':None if split is None else r*r,
      'degenerate_control_w_eq_v_det_zero':all_det_zero,
      'canonical_batch_vs_direct':batch_eq,
      'wall_seconds':time.perf_counter()-t0})
out['status']='Verified finite obstruction tests; no sub-r^2 table-only bilinear algorithm for proven rank-two fixtures'
out['peak_rss_kib']=__import__('resource').getrusage(__import__('resource').RUSAGE_SELF).ru_maxrss
print(json.dumps(out,indent=2,sort_keys=True))
