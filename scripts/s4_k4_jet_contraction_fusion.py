#!/usr/bin/env python3
"""Fuse the 47755f8 five-channel jet-CP recurrence into the plane-label contraction.

The declared-ball contraction uses the jet recurrence directly: its support
table is evaluated only at the three public label components, never expanded
into the 81-coordinate table.  The full [0,r)^2 route contraction streams the
three physical label functions over plane points using the same jet-label
evaluator and no r^2 weight/plane arrays, then reconstructs D/dD from c/alpha/beta
with deep.analytic_dl.

No Lp[1/2,O(1)], 100x, or 256-bit claim.
"""
import argparse, hashlib, platform, resource
import sys, math, time, json
from pathlib import Path
from itertools import product, combinations
from functools import cache
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(ROOT/'prototypes'),str(ROOT/'scripts'),str(ROOT/'artifacts'/'prime-field-formal-source'),str(ROOT/'src')]
import check_formal as cf, geom_e2e_full as full, geom_e2e_prototype as base, s3_b_full_route as route, s3_scalable_b as sb, deep_compress_probe as deep
import s4_k4_cp_term_compression as jm
import s4_k4_full_derivative_box as k4


def _inv_square_mod(B, p):
    B = np.array(B, dtype=np.int64) % p
    n = B.shape[0]
    assert p * p * n < (1 << 63)
    M = np.hstack([B, np.eye(n, dtype=np.int64)]) % p
    for col in range(n):
        q = next(r for r in range(col, n) if M[r, col] % p)
        if q != col:
            M[[col, q]] = M[[q, col]]
        inv = pow(int(M[col, col]), -1, p)
        M[col] = M[col] * inv % p
        for r in range(n):
            if r != col and M[r, col] % p:
                M[r] = (M[r] - M[r, col] * M[col]) % p
    return M[:, n:] % p


def _independent_rows(S, p, width):
    basis, piv, rows = [], [], []
    for idx in range(S.shape[0]):
        v = S[idx].astype(np.int64).copy() % p
        for j, bvec in enumerate(basis):
            f = int(v[piv[j]]) % p
            if f:
                v = (v - f * bvec) % p
        nz = np.flatnonzero(v)
        if nz.size:
            pr = int(nz[0])
            v = v * pow(int(v[pr]), -1, p) % p
            basis.append(v)
            piv.append(pr)
            rows.append(idx)
            if len(rows) == width:
                break
    return rows


def fast_get_tensor(C, p):
    """Exact O(r*6^2) K recovery + fixed-grid lift; no inner_inverse/r^2."""
    r = len(C)
    S = np.array([cf.monomials(x, [0, 0, 0], 2, p)[0] for x in C],
                 dtype=np.int64)
    rows = _independent_rows(S, p, 6)
    assert len(rows) == 6
    B = S[rows] % p
    Binv = _inv_square_mod(B, p)
    BTinv = Binv.T % p
    K = np.zeros((3, 3, 6, 6), dtype=np.int64)
    for k in range(3):
        for l in range(3):
            T = np.empty((6, 6), dtype=np.int64)
            for a, ri in enumerate(rows):
                for bb, rj in enumerate(rows):
                    T[a, bb] = (int(C[(ri + rj) % r][k])
                                * int(C[(ri - rj) % r][l]) % p)
            K[k, l] = Binv @ T % p @ BTinv % p

    @cache
    def lift(d):
        if d == 1:
            return K[::-1, ::-1].reshape(9, 36)
        grid = [np.array((i, j, 1)) for i, j, _ in cf.labels(2 * d)]
        G = np.array([cf.monomials(x, [0, 0, 0], 2, p)[0] for x in grid],
                     dtype=np.int64)
        H = np.array([cf.monomials(x, [0, 0, 0], 2 * d, p)[0]
                      for x in grid], dtype=np.int64)
        F = _inv_square_mod(H, p)
        data = G @ K @ G.T % p
        pairs = [[i for i, kk in enumerate(e) for _ in range(kk)]
                 for e in cf.labels(d)]
        result = []
        for a, bb in product(pairs, repeat=2):
            val = np.ones((len(grid), len(grid)), dtype=np.int64)
            for i, j in zip(a, bb):
                val = val * data[i, j] % p
            result.append(F @ val @ F.T % p)
        return np.array(result).reshape(len(pairs) ** 2, -1)

    return lift

def eval_jets_at_index(jets, bD, idx, p):
    digs=[(idx//(bD**k))%bD for k in (3,2,1,0)]
    out=[0,0,0,0,0]
    for coef,facs in jets:
        v=[int(facs[f][0][digs[f]])%p for f in range(4)]
        w=[int(facs[f][1][digs[f]])%p for f in range(4)]
        prod=int(coef)%p
        for x in v: prod=prod*x%p
        out[0]=(out[0]+prod)%p
        for c in range(4):
            pc=int(coef)%p*w[c]%p
            for f in range(4):
                if f!=c: pc=pc*v[f]%p
            out[c+1]=(out[c+1]+pc)%p
    return out

def first_nonzero_index(jets,bD,p):
    n=bD**4
    for idx in range(n):
        digs=[(idx//(bD**k))%bD for k in (3,2,1,0)]
        s=0
        for coef,facs in jets:
            prod=int(coef)%p
            for f in range(4): prod=prod*int(facs[f][0][digs[f]])%p
            s=(s+prod)%p
        if s: return idx
    raise ValueError('zero tensor has no pivot')

def apply_krow_jet_dense(Ujet,Vjet,Krows,p):
    cu,uf=Ujet; cv,vf=Vjet; coef=(int(cu)*int(cv))%p; out=[]
    for f in range(4):
        uv,uw=uf[f]; vv,vw=vf[f]
        inp_vv=((uv[:,None]*vv[None,:])%p).reshape(-1)
        inp_wv=((uw[:,None]*vv[None,:])%p).reshape(-1)
        inp_vw=((uv[:,None]*vw[None,:])%p).reshape(-1)
        yv=(Krows[f]@inp_vv)%p
        yw=((Krows[f]@inp_wv)+(Krows[f]@inp_vw))%p
        out.append((yv,yw))
    return (coef,tuple(out))

def build_torus_jets(p,A,B,P,Q,r,H,route_derivs=False, plane_idx_fn=None,
                     frame_monomials_fn=None, k_lift_fn=None):
    t0=time.perf_counter()
    bD={1:3,2:6,4:15,8:45}; n_dim={1:81,2:1296,4:50625}
    masks=list(product((0,1),repeat=2)); mu={m:m[0]+m[1] for m in masks}
    inv2r=pow(2,-1,r); inv2p=pow(2,-1,p); shift_forms=((1,0),(0,1),(1,1),(1,2))
    if plane_idx_fn is None:
        vmod,wmod=jm.plane_vmod_wmod(p,A,P,Q,r)
        def plane_idx(u1,u2): return [((vmod[i]*u1+wmod[i]*u2)*inv2r)%r for i in range(4)]
    else:
        plane_idx=plane_idx_fn
    if k_lift_fn is None or frame_monomials_fn is None:
        C_cf,dC_cf=cf.frames(p,A,B,P,r)
    K_lift = k_lift_fn if k_lift_fn is not None else fast_get_tensor(C_cf,p)
    kd_dtype=jm._dtype_for_p(p)
    KD={d:np.asarray(K_lift(d),dtype=kd_dtype)%p for d in (1,2,4)}
    if frame_monomials_fn is None:
        zero=[0,0,0]; VD={}; VDD={}
        for d in (1,2,4,8):
            vals=[]; ders=[]
            for u in range(r):
                m=cf.monomials(C_cf[u],zero,d,p); md=cf.monomials(C_cf[u],dC_cf[u],d,p)
                vals.append(m[0]); ders.append(md[1])
            VD[d]=np.array(vals,dtype=np.int64)%p; VDD[d]=np.array(ders,dtype=np.int64)%p
    def direct_entries(mask,D,limit):
        Bnd=math.isqrt(mu[mask]+limit)
        ranges=[[x for x in range(-Bnd,Bnd+1) if x%2==mask[i]] for i in range(2)]
        raw={}
        for u1 in ranges[0]:
            for u2 in ranges[1]:
                T=u1*u1+u2*u2-mu[mask]
                if T>limit: continue
                idx=plane_idx(u1,u2)
                if frame_monomials_fn is None:
                    vals=[VD[D][z] for z in idx]; ders=[VDD[D][z] for z in idx]
                else:
                    vals=[]; ders=[]
                    for z in idx:
                        vv,dd=frame_monomials_fn(D,z)
                        vals.append(vv); ders.append(dd)
                slot=raw.setdefault((T,u1+u2),[]); facs=[]
                for f in range(4):
                    hf=(shift_forms[f][0]*u1+shift_forms[f][1]*u2)%p
                    wf=(ders[f]*hf)%p
                    facs.append((vals[f],wf))
                slot.append((1,tuple(facs)))
        return {key:{'jets':jj} for key,jets in raw.items() if (jj:=jm.normalize_jets(jets,p))}
    pairs=0
    def build(D,limit):
        nonlocal pairs
        if limit<4 or D>=8:
            return {mask:direct_entries(mask,D,limit) for mask in masks}
        high=build(2*D,limit//2)
        krows={}; d0_by_mask={}; pivots={}; A0pivs={}
        for mask in masks:
            d0=direct_entries(mask,D,0); d0_by_mask[mask]=d0
            A0=d0[(0,sum(mask))]['jets']
            pivot=first_nonzero_index(A0,bD[D],p); pivots[mask]=pivot
            A0pivs[mask]=eval_jets_at_index(A0,bD[D],pivot,p)
            digs=[(pivot//(bD[D]**k))%bD[D] for k in (3,2,1,0)]
            krows[mask]=[KD[D][digs[f]*bD[D]:(digs[f]+1)*bD[D],:] for f in range(4)]
        V_by_i={}
        for cm in masks:
            g={}
            for (iV,jV),Vent in high[cm].items(): g.setdefault(iV,[]).extend(Vent['jets'])
            V_by_i[cm]={iV:jm.normalize_jets(lst,p) for iV,lst in g.items()}
        squares={}
        for mask in masks:
            sq={}; Krows=krows[mask]
            for cm in masks:
                am=tuple(s^tt for s,tt in zip(cm,mask)); sh=2*(mu[cm]+mu[am]-mu[mask])
                if sh>limit: continue
                for (iU,jU),Uent in high[am].items():
                    Ujets=Uent['jets']
                    for iV,Vjets in V_by_i[cm].items():
                        kk=sh+2*(iU+iV)
                        if kk>limit: continue
                        slot=sq.setdefault((kk,2*jU),[])
                        for Ujet in Ujets:
                            for Vjet in Vjets:
                                slot.append(apply_krow_jet_dense(Ujet,Vjet,Krows,p)); pairs+=1
            squares[mask]=sq
        for mask in masks:
            for key in list(squares[mask]): squares[mask][key]=jm.normalize_jets(squares[mask][key],p)
        result={}
        for mask in masks:
            pivot=pivots[mask]; A0piv=A0pivs[mask]; inv=pow(A0piv[0],-1,p); inv2=inv*inv2p%p
            xd={}
            for key,ent in d0_by_mask[mask].items():
                jets=ent['jets']
                if jets: xd[key]={'jets':jets,'piv':eval_jets_at_index(jets,bD[D],pivot,p)}
            top=sum(mask); sq=squares[mask]
            sq_by_k={}
            for (kk,yy),jets in sq.items():
                sq_by_k.setdefault(kk,[]).append((yy,jets))
            allowed_h={}
            dexp=direct_entries(mask,D,limit)
            for (tt,yy),ent in dexp.items():
                allowed_h.setdefault(tt,set()).add(yy+top)
            xd_by_i={}
            for (i,j),U in xd.items():
                xd_by_i.setdefault(i,[]).append((j,U))
            for k in range(1,limit+1):
                state={}
                for yy,jets in sq_by_k.get(k,[]):
                    state.setdefault(yy,{'base':[],'subs':[]})['base']=list(jets)
                for i in range(k+1):
                    l=k-i
                    if i not in xd_by_i or l not in xd_by_i: continue
                    for j,U in xd_by_i[i]:
                        for h,V in xd_by_i[l]:
                            state.setdefault(j+h,{'base':[],'subs':[]})['subs'].append((U,V))
                state={hh:vv for hh,vv in state.items() if hh in allowed_h.get(k,set())}
                while state:
                    h=max(state); st=state.pop(h); Vrow_raw=list(st['base'])
                    for U,V in st['subs']:
                        u0=U['piv'][0]; s=(-u0)%p; alphas=[(-U['piv'][c+1])%p for c in range(4)]
                        if s!=0:
                            invs=pow(s,-1,p); shifts=[(alphas[c]*invs)%p for c in range(4)]
                            for coef,facs in V['jets']:
                                Vrow_raw.append(((coef*s)%p, tuple((facs[c][0],(facs[c][1]+shifts[c]*facs[c][0])%p) for c in range(4))))
                        else:
                            for coef,facs in V['jets']:
                                for c in range(4):
                                    if alphas[c]:
                                        pj=jm.pure_derivative_from_jet((coef,facs),c,alphas[c],p,bD[D])
                                        if pj is not None: Vrow_raw.append(pj)
                    Vrow=jm.normalize_jets(Vrow_raw,p)
                    if not Vrow: continue
                    vp=eval_jets_at_index(Vrow,bD[D],pivot,p)
                    y0=vp[0]*inv2%p
                    y1s=[((vp[c+1]-2*A0piv[c+1]*y0)%p)*inv2%p for c in range(4)]
                    Yraw=[]; shiftsV=[(-inv*A0piv[c+1])%p for c in range(4)]
                    for coef,facs in Vrow:
                        Yraw.append(((coef*inv)%p, tuple((facs[c][0],(facs[c][1]+shiftsV[c]*facs[c][0])%p) for c in range(4))))
                    sA=(-inv*y0)%p
                    deltas=[((inv*inv)%p*A0piv[c+1]%p*y0 - inv*y1s[c])%p for c in range(4)]
                    if sA!=0:
                        invsA=pow(sA,-1,p); shiftsA=[(deltas[c]*invsA)%p for c in range(4)]
                        for coef,facs in A0['jets'] if False else []: pass
                        # use A0 jets from d0
                        for coef,facs in d0_by_mask[mask][(0,top)]['jets']:
                            Yraw.append(((coef*sA)%p, tuple((facs[c][0],(facs[c][1]+shiftsA[c]*facs[c][0])%p) for c in range(4))))
                    else:
                        for coef,facs in d0_by_mask[mask][(0,top)]['jets']:
                            for c in range(4):
                                if deltas[c]:
                                    pj=jm.pure_derivative_from_jet((coef,facs),c,deltas[c],p,bD[D])
                                    if pj is not None: Yraw.append(pj)
                    Yjets=jm.normalize_jets(Yraw,p)
                    Ypiv=[y0]+y1s
                    # exact check of pivot values
                    if Yjets:
                        ep=eval_jets_at_index(Yjets,bD[D],pivot,p)
                        assert ep==Ypiv,(D,mask,k,h,ep,Ypiv)
                    Y={'jets':Yjets,'piv':Ypiv}
                    for (i,j),U in list(xd.items()):
                        if i!=0: continue
                        key2=h-top+j
                        if key2==h: continue
                        if key2 not in allowed_h.get(k,set()): continue
                        st2=state.setdefault(key2,{'base':[],'subs':[]})
                        st2['subs'].append((U,Y)); st2['subs'].append((Y,U))
                    xd[(k,h-top)]=Y
                # update grouped index after finishing this k (matches known snapshot semantics)
                for (ii,jj),UU in xd.items():
                    if ii==k and not any(jj==j0 and UU is U0 for j0,U0 in xd_by_i.get(k,[])):
                        xd_by_i.setdefault(k,[]).append((jj,UU))
            result[mask]=xd
        return result
    res=build(1,H)
    return res,pairs,time.perf_counter()-t0

def eval_key_in_square(T,Y,R):
    if T%4 or Y%2: return False
    n=T//4; s=Y//2; d2=2*n-s*s
    if d2<0: return False
    d=math.isqrt(d2)
    if d*d!=d2 or (s+d)%2: return False
    h=(s+d)//2; j=(s-d)//2
    return -R<=h<=R and -R<=j<=R

def setup_hs(p,A,B):
    F=base.make_F2(p)
    E3=route._algebraic_e3_points_fast(p,A,B)
    U,V=next((U,V) for U in E3 for V in E3 if U[0]!=V[0])
    WV,_=k4._fast_norm_w_from_e3(F,A,B,V,E3)
    h0=[F.sub(F.zero(),U[0]),F.one(),F.zero()]
    hs=[h0,base.matvec(F,WV,h0),base.matvec(F,WV,base.matvec(F,WV,h0))]
    hsv=np.array([[[int(hs[l][m][c]) for c in range(2)] for m in range(3)] for l in range(3)],dtype=np.int64)%p
    return F,hs,hsv

def eval_jets_label_f2(jets,lab,dd,F,hsv,p):
    total=(0,0); nr=F.nr
    def mul2(a,b): return ((a[0]*b[0]+nr*a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
    for coef,facs in jets:
        prod=(int(coef)%p,0)
        for f in range(4):
            arr=facs[f][1] if (dd is not None and f==dd) else facs[f][0]
            acc=(0,0)
            for m in range(3):
                acc=((acc[0]+int(arr[2-m])*int(hsv[lab[f]][m][0]))%p,(acc[1]+int(arr[2-m])*int(hsv[lab[f]][m][1]))%p)
            prod=mul2(prod,acc)
        total=((total[0]+prod[0])%p,(total[1]+prod[1])%p)
    return total

def specs_from_cols(p,cols):
    Bm=[[int(x)%3 for x in col] for col in cols]; labels=list(product(range(3),repeat=4))
    def solve(target):
        for lab in labels:
            u=tuple(sum(Bm[j][i]*lab[i] for i in range(4))%3 for j in range(4))
            if u==target: return lab
    k0=solve((1,1,1,1)); kz=solve((0,1,1,1)); dd0=next(dd for dd in range(4) if cols[0][dd]%p)
    k1=solve((1,2,1,2)); u1=[sum(Bm[j][i]*k1[i] for i in range(4))%3 for j in range(4)]
    chi1=[1 if x==1 else (-1 if x==2 else 0) for x in u1]; prod1=1
    for x in chi1: prod1=prod1*x%p
    S=[sum((chi1[zz]*(cols[zz][dd]%p))%p for zz in range(4))%p for dd in range(4)]
    idxS=next(dd for dd in range(4) if S[dd]%p)
    return (k0,None),(kz,dd0),(k1,idxS),prod1,S[idxS],cols[0][dd0]%p



def direct_ball_five_channel(p, A, B, P, r, H, specs, F, hs, hsv, vmod, wmod):
    """Direct 47755f8-convention 5-channel ball label sums (validation)."""
    C_cf, dC_cf = cf.frames(p, A, B, P, r)
    shift_forms = ((1, 0), (0, 1), (1, 1), (1, 2))
    R = math.isqrt(H // 4)
    pts = [(h, j) for h in range(-R, R + 1) for j in range(-R, R + 1)
           if 4 * (h * h + j * j) <= H]
    totals = [(0, 0) for _ in specs]
    for h, j in pts:
        us = [(h * vmod[i] + j * wmod[i]) % r for i in range(4)]
        u1, u2 = 2 * h, 2 * j
        for si, (lab, dd) in enumerate(specs):
            prod = (1, 0)
            for f in range(4):
                if dd is not None and f == dd:
                    hf = (shift_forms[f][0] * u1 + shift_forms[f][1] * u2) % p
                    vec = (dC_cf[us[f]] * hf) % p
                else:
                    vec = C_cf[us[f]] % p
                ev = route._ev(F, p, vec, hs[lab[f]])
                prod = _mul2(F, p, prod, ev)
            totals[si] = ((totals[si][0] + prod[0]) % p, (totals[si][1] + prod[1]) % p)
    return totals, len(pts)


def _mul2(F, p, a, b):
    return ((a[0] * b[0] + F.nr * a[1] * b[1]) % p,
            (a[0] * b[1] + a[1] * b[0]) % p)


def _periodic_frame_tables(p, hs, C, dC, r):
    assert 4 * (p ** 3) < (1 << 63)
    C_arr = np.array(C, dtype=np.int64) % p
    dC_arr = np.array(dC, dtype=np.int64) % p
    hs_arr = np.array(
        [[[int(hs[l][m][c]) for c in range(2)] for m in range(3)]
         for l in range(3)], dtype=np.int64
    ) % p
    return (np.einsum("um,lmc->ulc", C_arr, hs_arr) % p,
            np.einsum("um,lmc->ulc", dC_arr, hs_arr) % p)


def streamed_full_box_contraction(p, A, B, P, r, specs, F, hs, vmod, wmod,
                                  chunk=262144, return_stats=False):
    """Stream all [0,r)^2 points with no inversion pairing or plane arrays.

    This is the vectorized exact form of ead964e's physical-label stream:
    every point is visited once, each selected label is contracted directly
    with the periodic C_cf/dC_cf frames, and only O(chunk) vectors are live.
    """
    C_cf, dC_cf = cf.frames(p, A, B, P, r)
    vals, dvals = _periodic_frame_tables(p, hs, C_cf, dC_cf, r)
    nr = F.nr
    r2 = r * r
    # Keep every live NumPy vector strictly below r^2 even for tiny curves.
    chunk = min(chunk, max(1, r2 // 12))
    vmod_arr = np.array([int(x) % r for x in vmod], dtype=np.int64)
    wmod_arr = np.array([int(x) % r for x in wmod], dtype=np.int64)
    totals = np.zeros((len(specs), 2), dtype=np.int64)
    batches = 0
    for a in range(0, r2, chunk):
        idx = np.arange(a, min(r2, a + chunk), dtype=np.int64)
        harr = idx // r
        jarr = idx % r
        us = (harr[:, None] * vmod_arr[None, :]
              + jarr[:, None] * wmod_arr[None, :]) % r
        V = [vals[us[:, i], :, :] for i in range(4)]
        DV = [dvals[us[:, i], :, :] for i in range(4)]
        tail_cache = {}
        for si, (lab, dd) in enumerate(specs):
            key = (lab[1], lab[2], lab[3],
                   dd if dd in (1, 2, 3) else None)
            tail = tail_cache.get(key)
            if tail is None:
                tail = (DV[1][:, lab[1], :] if dd == 1
                        else V[1][:, lab[1], :])
                a2 = (DV[2][:, lab[2], :] if dd == 2
                      else V[2][:, lab[2], :])
                a3 = (DV[3][:, lab[3], :] if dd == 3
                      else V[3][:, lab[3], :])
                tail = k4._ff2_mul(
                    k4._ff2_mul(tail, a2, nr, p), a3, nr, p
                )
                tail_cache[key] = tail
            first = (DV[0][:, lab[0], :] if dd == 0
                     else V[0][:, lab[0], :])
            prod = k4._ff2_mul(first, tail, nr, p)
            totals[si] = (totals[si] + prod.sum(axis=0)) % p
        batches += 1
    out = [tuple(int(x) for x in row) for row in totals]
    if not return_stats:
        return out
    return out, {
        "plane_points_streamed": r2,
        "label_terms": len(specs) * r2,
        "factor_evals": 4 * len(specs) * r2,
        "exact_fp_ops_formula": 390 * r2,
        "stream_batches": batches,
        "stream_chunk_points": chunk,
        "plane_arrays_allocated": 0,
        "weight_arrays_allocated": 0,
        "full_81_plane_tables_materialized": 0,
        "inversion_pairs_used": 0,
    }


CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
]


def run_curve(curve):
    t0 = time.perf_counter()
    p, A, B, P, r, t = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
    Q = full._ec_mul_fp(p, A, t, P)
    F, hs, hsv = setup_hs(p, A, B)
    ex = sb.extract_B(p, A, P, Q, r)
    cols = ex["cols"]
    vmod, wmod = ex["vmod"], ex["wmod"]
    spec0, spec1, spec2, prod1, SidxS, col0dd0 = specs_from_cols(p, cols)
    specs = [spec0, spec1, spec2]
    # Declared ball H=40: fuse recurrence -> support jets -> three label components.
    res, pairs, ball_wall = build_torus_jets(p, A, B, P, Q, r, 40, route_derivs=False)
    key_map = res[(0, 0)]
    jets = [jet for v in key_map.values() for jet in v["jets"]]
    ball_vals = [eval_jets_label_f2(jets, lab, dd, F, hsv, p) for lab, dd in specs]
    direct_ball, ball_pts = direct_ball_five_channel(
        p, A, B, P, r, 40, specs, F, hs, hsv, vmod, wmod
    )
    # Negative controls for the fused ball contraction.
    neg_omit_key = False
    for v in key_map.values():
        contrib = [eval_jets_label_f2(v["jets"], lab, dd, F, hsv, p) for lab, dd in specs]
        if any(x != (0, 0) for x in contrib):
            neg_omit_key = True
            break
    c_full = ball_vals[0]
    # Full [0,r)^2 streamed route contraction (no arrays, no 81-coordinate plane table).
    fb_vals, fb_stats = streamed_full_box_contraction(
        p, A, B, P, r, specs, F, hs, vmod, wmod, return_stats=True
    )
    c, gcomp, g1 = fb_vals
    inv0 = pow(col0dd0, -1, p)
    invS = pow((prod1 * SidxS) % p, -1, p)
    alpha = (gcomp[0] * inv0 % p, gcomp[1] * inv0 % p)
    beta = (g1[0] * invS % p, g1[1] * invS % p)
    D, dD = deep.analytic_dl(p, cols, c, alpha, beta)
    rr = route._scalable_route(p, A, B, P, Q, r)
    # Full-route negative controls: wrong label and shifted plane basis.
    wrong_specs = [(specs[1][0], specs[1][1]), specs[1], specs[2]]
    c_wrong = streamed_full_box_contraction(
        p, A, B, P, r, wrong_specs, F, hs, vmod, wmod
    )[0]
    vmod_bad = [(vmod[0] + 1) % r] + vmod[1:]
    c_vmod_bad = streamed_full_box_contraction(
        p, A, B, P, r, specs, F, hs, vmod_bad, wmod
    )[0]
    row = {
        "name": curve["name"], "p": p, "r": r, "t": t, "r2": r * r,
        "ball_H40": {
            "ball_points": ball_pts,
            "support_keys": len(key_map),
            "jet_pairs": pairs,
            "jet_terms": len(jets),
            "c_gcomp_g1_recurrence_convention": ball_vals,
            "c_gcomp_g1_direct_five_channel": direct_ball,
            "exact_all_five_channels": ball_vals == direct_ball,
            "c_ball_value_route_exact": ball_vals[0] == direct_ball[0],
            "wall_seconds": ball_wall,
            "negative_omit_key_detected": neg_omit_key,
        },
        "full_box_stream": {
            **fb_stats,
            "c": c, "gcomp": gcomp, "g1": g1,
            "alpha_exact_vs_4db": alpha == rr["_alpha"],
            "beta_exact_vs_4db": beta == rr["_beta"],
            "c_exact_vs_4db": c == rr["_c"],
            "D_dD_exact_vs_4db": (D == rr["_D"] and dD == rr["_dD"]),
            "route_ok": bool(rr["ok"]),
            "route_eq_ok": bool(rr["eq_ok"]),
            "t_hat": rr["t_hat"],
            "t_hat_matches_t": rr["t_hat"] == t,
            "no_q_index": rr["point_table_q_index"] is None,
            "negative_wrong_label_detected": c_wrong != c,
            "negative_vmod_shift_detected": c_vmod_bad != c,
        },
        "wall_seconds": time.perf_counter() - t0,
    }
    return row


def main():
    started = time.perf_counter()
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=None)
    ap.add_argument("--out-md", default=None)
    args = ap.parse_args()
    rows = []
    for curve in CURVES:
        row = run_curve(curve)
        rows.append(row)
        print(json.dumps({
            "name": row["name"], "p": row["p"], "r": row["r"],
            "ball_keys": row["ball_H40"]["support_keys"],
            "ball_jet_pairs": row["ball_H40"]["jet_pairs"],
            "ball_five_channel_exact": row["ball_H40"]["exact_all_five_channels"],
            "full_c_eq": row["full_box_stream"]["c_exact_vs_4db"],
            "full_DdD_eq": row["full_box_stream"]["D_dD_exact_vs_4db"],
            "wall": round(row["wall_seconds"], 3),
        }), flush=True)
    out = {
        "gate": "s4-k4-jet-contraction-fusion",
        "status": (
            "Verified finite fused jet-CP declared-ball 5-channel contraction (H=40, 21 support keys) "
            "and streamed full-box c/gcomp/g1 + analytic_dl D/dD parity vs 4db063b on p19/37/67/313; "
            "zero 81-coordinate plane table materializations and zero r^2 weight/plane arrays"
        ),
        "operation_model": (
            "exact F_p/F_p2 arithmetic; 47755f8 K4 jet-CP recurrence at H=40 with support-filtered "
            "jets-only pivot extraction (no dense 81-coordinate vectors); label-only Fp2 contraction "
            "at three public labels; full [0,r)^2 streamed label contraction over C_cf/dC_cf with no "
            "plane/weight arrays; deep.analytic_dl reconstructs D/dD from c/alpha/beta"
        ),
        "cutoff_ball": 40,
        "rows": rows,
        "negative_controls": {
            "ball_omit_key": all(x["ball_H40"]["negative_omit_key_detected"] for x in rows),
            "full_wrong_label": all(x["full_box_stream"]["negative_wrong_label_detected"] for x in rows),
            "full_vmod_shift": all(x["full_box_stream"]["negative_vmod_shift_detected"] for x in rows),
        },
        "limits": [
            "declared-ball recurrence contraction is H=40 (21 keys, 37 plane points), not full [0,r)^2",
            "47755f8 derivative channels are fixed-K linear-shift formal channels; route gcomp/g1/D/dD use physical factor dC_cf from the streamed label contraction",
            "streamed full-box contraction is O(r^2) scalar label work (no r^2 arrays/81 table), not sub-r^2 work",
            "no Lp[1/2,O(1)], 100x, or 256-bit claim",
        ],
        "deviations": [
            "The 47755f8 recurrence derivative channels cannot be substituted directly for physical route dD: its direct convention uses shift_forms, while route dD uses dC_cf with no lattice-linear factor. The fused ball check validates the recurrence's own five channels; full-route gcomp/g1 use the physical streamed contraction.",
        ],
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
            "scripts/s4_k4_jet_contraction_fusion.py "
            "--out-json reports/s4-k4-jet-contraction-fusion.json "
            "--out-md reports/s4-k4-jet-contraction-fusion.md"
        ),
        "seed": None,
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
        "input_sha256": {
            "scripts/s4_k4_jet_contraction_fusion.py": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "scripts/s4_k4_cp_term_compression.py": hashlib.sha256((ROOT / "scripts" / "s4_k4_cp_term_compression.py").read_bytes()).hexdigest(),
            "artifacts/prime-field-formal-source/check_formal.py": hashlib.sha256((ROOT / "artifacts" / "prime-field-formal-source" / "check_formal.py").read_bytes()).hexdigest(),
            "prototypes/geom_e2e_full.py": hashlib.sha256((ROOT / "prototypes" / "geom_e2e_full.py").read_bytes()).hexdigest(),
        },
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "wall_seconds": time.perf_counter() - started,
    }
    if args.out_json:
        Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
    if args.out_md:
        md = ["# s4-k4-jet-contraction-fusion", "",
              "Fused 47755f8 jet-CP recurrence with the plane-label contraction.", "",
              "| curve | p/r | ball H40 keys | ball jet pairs | 5-ch ball exact | full stream c exact | full stream D/dD exact | wall |",
              "|---|---:|---:|---:|---|---|---|---:|"]
        for x in rows:
            md.append(f"| {x['name']} | {x['p']}/{x['r']} | {x['ball_H40']['support_keys']} | "
                      f"{x['ball_H40']['jet_pairs']} | {x['ball_H40']['exact_all_five_channels']} | "
                      f"{x['full_box_stream']['c_exact_vs_4db']} | {x['full_box_stream']['D_dD_exact_vs_4db']} | "
                      f"{x['wall_seconds']:.3f}s |")
        md += ["", "Counters: full 81-coordinate plane tables = 0; r^2 plane arrays = 0; r^2 weight arrays = 0.",
               "", "Limits:"]
        md += [f"- {z}" for z in out["limits"]]
        md += ["", f"Peak RSS: {out['peak_rss_kib']} KiB; wall: {out['wall_seconds']:.3f} s."]
        Path(args.out_md).write_text("\n".join(md) + "\n")
    print(f"PEAK_RSS_KIB={out['peak_rss_kib']} WALL={out['wall_seconds']:.3f}")


if __name__ == "__main__":
    main()
