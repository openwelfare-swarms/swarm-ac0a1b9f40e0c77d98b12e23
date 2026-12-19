#!/usr/bin/env python3
"""Independent referee replay probe for kappa 6d0d080 deep_compress_probe.

The candidate modules provide frame/K helpers; the referee independently wraps
F2 calls, computes a direct unfactored D/dD from the frames, and compares to
solve_deep's returned arrays.  No candidate assertion/result JSON is trusted.
"""
from __future__ import annotations
import importlib.util, json, resource, sys, time
from itertools import product
from pathlib import Path

cand_root = Path(sys.argv[1])
sys.path[:0] = [str(cand_root/'prototypes'), str(cand_root/'artifacts'/'prime-field-formal-source')]
import geom_e2e_prototype as base
import geom_e2e_full as full
import deep_compress_probe as deep

P,A,B,P0,Q0,R = 19,0,2,(4,3),(8,1),13
KEYS = ("zeros","simple","multi","ratio_groups","B_zero_ok","norm_ok","shift_ok","ratio_cols","t_hat","eq_ok","ok","rank_To","To_symmetric","K_bad_pairs","derivative_bad_pairs","derivative_pairs_checked","etale_psi3_squarefree","etale_x_roots_Fp2","etale_geometric_points","etale_rational_points","frame_y")

def count_call(fn, *args, **kw):
    counts={k:0 for k in ('mul','add','sub','inv','scale')}
    orig={k:getattr(base.F2,k) for k in counts}
    for k,o in orig.items():
        def wrap(self,*a,_k=k,_o=o):
            counts[_k]+=1; return _o(self,*a)
        setattr(base.F2,k,wrap)
    t0=time.perf_counter(); r=fn(*args,**kw); wall=time.perf_counter()-t0
    for k,o in orig.items(): setattr(base.F2,k,o)
    return r, counts, wall

# Independent direct unfactored reference for canonical instance.
def direct_ref():
    F=base.make_F2(P)
    E3=deep.algebraic_e3_points(P,A,B)
    U,V=next((U,V) for U in E3 for V in E3 if U[0]!=V[0])
    WV=base.norm_W(F,A,B,V)
    h0=[F.sub(F.zero(),U[0]),F.one(),F.zero()]
    hs=[h0,base.matvec(F,WV,h0),base.matvec(F,WV,base.matvec(F,WV,h0))]
    y,C,dC=full._frames_y(P,A,B,P0,R)
    qidx,_=deep.point_table_fast(P,A,P0,Q0,R)
    uv,av,bv,aw,bw=base.quat_basis(R)
    vmod=[(av[i]+bv[i]*qidx)%R for i in range(4)]
    wmod=[(aw[i]+bw[i]*qidx)%R for i in range(4)]
    labels=list(product(range(3),repeat=4))
    def ev(Cv,co):
        return F.add(F.add(F.mul(co[0],(Cv[0]%P,0)),F.mul(co[1],(Cv[1]%P,0))),F.mul(co[2],(Cv[2]%P,0)))
    D=[F.zero()]*81; dD=[[F.zero()]*4 for _ in range(81)]
    for h in range(R):
      for j in range(R):
        us=[(h*vmod[i]+j*wmod[i])%R for i in range(4)]
        fac=pow(y,3*(sum(x*x for x in us)//R),P)
        sets=[[ev(C[ui],hs[ll]) for ll in range(3)] for ui in us]
        dsets=[[ev(dC[ui],hs[ll]) for ll in range(3)] for ui in us]
        for k,lab in enumerate(labels):
          pr=F.scale(fac,F.one()); pd=[F.scale(fac,F.one())]*4
          for i in range(4):
            pr=F.mul(pr,sets[i][lab[i]])
            for dd in range(4):
              pd[dd]=F.mul(pd[dd],sets[i][lab[i]] if i!=dd else dsets[i][lab[i]])
          D[k]=F.add(D[k],pr)
          for dd in range(4): dD[k][dd]=F.add(dD[k][dd],pd[dd])
    return D,dD

def main():
    base_res, base_c, base_w = count_call(full.solve_public,P,A,B,P0,Q0,R)
    cand, cand_c, cand_w = count_call(deep.solve_deep,P,A,B,P0,Q0,R)
    Dref,dDref=direct_ref()
    Kref=full._solve_K(P,A,B)
    Kref=[[[int(Kref[k][a][b])%P for b in range(6)] for a in range(6)] for k in range(9)]
    checks={
      'all_21_keys_equal': all(base_res[k]==cand[k] for k in KEYS),
      'direct_D_equal': cand['_D']==Dref,
      'direct_dD_equal': cand['_dD']==dDref,
      'direct_K_equal': cand['_K']==Kref,
      't_hat_7_eq': cand['t_hat']==7 and cand['eq_ok'],
      'negative_nonisotropic': deep.solve_deep(P,A,B,P0,Q0,R,negative_nonisotropic=True)['ok'] is False,
      'negative_mu': deep.solve_deep(P,A,B,P0,Q0,R,negative_mu=True)['ok'] is False,
    }
    # Independent p=19,31,37 fast K equality check against full._solve_K.
    kmulti={}
    for pp,AA,BB in ((19,0,2),(31,3,11),(37,5,11)):
      Kf,rank,rows,times=deep.fast_k(pp,AA,BB)
      Kr=full._solve_K(pp,AA,BB)
      Kr=[[[int(Kr[k][a][b])%pp for b in range(6)] for a in range(6)] for k in range(9)]
      kmulti[str(pp)]={'equal':Kf==Kr,'rank':rank,'rows':rows}
    p11=deep.solve_deep(11,1,7,(7,7),(1,3),5)
    out={'checks':checks,
         'counts':{'baseline':base_c,'candidate':cand_c,
                   'ratios':{k:base_c[k]/cand_c[k] for k in base_c},
                   'all_five_ratio':sum(base_c.values())/sum(cand_c.values())},
         'k_multi':kmulti,
         'p11_rdiv':{k:p11.get(k) for k in ('ok','eq_ok','t_hat','etale_x_roots_Fp2','etale_geometric_points','shift_ok')},
         'wall_seconds':{'baseline':base_w,'candidate':cand_w},
         'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    print(json.dumps(out,sort_keys=True))
if __name__=='__main__': main()
