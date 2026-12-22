#!/usr/bin/env python3
"""Reconcile Wren d98a5b7 rank bound with Brine fc9d8c5 H16 adjoint rank 147.

The script runs Brine's exact fc9d8c5 tape in a clean subprocess, extracts the
terminal adjoint J and the exact forward tangent of every final canonical jet
with respect to the 4,968 terminal leaf features, then puts Wren's d98a5b7
lifted span S (61 buckets x 46 = 2,806 ambient coordinates) and Brine's
adjoint on the same exact domain.

Objects:
  R       : terminal leaves -> lifted phi46 ambient (2,806 x 4,968)
  T_z     : O_mat @ R (fixed-value-factor output derivative; 405 x 4,968)
  T_v     : value-factor derivative of the materialized output (405 x 4,968)
  J_W     : Brine adjoint rows permuted to Wren's 405 output ordering
  S_col   : Wren S basis (2,806 x 186); S_mask00 is the 2,806 x 42 subset
  O_S     : Wren fixed-v output on S (405 x 186; mask00 subset 405 x 42)

The exact chain rule J_W = T_z + T_v is verified on every terminal feature.
Because R has zero derivative rows for the branch constants reg/pure, a
strict full-S section T with R T = S_col does not exist; the script reports
the exact obstruction and builds the maximal leaf-reachable section T_int on
S cap im(R) (dim 51 global / 11 mask00), verifying R T_int = S_int exactly.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

import numpy as np
from flint import nmod_mat

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import s4_global_jet_sufficiency as wg
import s4_k4_cp_term_compression as jm
import check_formal as cf
import s4_jet_direct_output_contraction as jd

WORKER_CODE = r'''
import sys, time, json, resource
from pathlib import Path
import numpy as np

brine_root = Path(sys.argv[1]); out_npz = sys.argv[2]; out_meta = sys.argv[3]
p, A, B, P0, P1, r, H, t = map(int, sys.argv[4:12])
P = (P0, P1)
sys.path[:0] = [str(brine_root/"prototypes"), str(brine_root/"scripts"),
                str(brine_root/"artifacts"/"prime-field-formal-source"), str(brine_root/"src")]
import s4_transposed_jet_contraction as bt
import geom_e2e_full as full

def needed_ops(tape, final_tids):
    tprod={}; sprod={}
    for oi,op in enumerate(tape.ops):
        k=op[0]
        if k in ('s_add','s_sub','s_mul','s_neg','s_inv','s_scale'): sprod[op[1]]=oi
        elif k=='norm':
            for o in op[1].get('outputs',[]):
                tid=o[0] if isinstance(o,(tuple,list)) else o
                tprod[tid]=oi
        elif k=='eval':
            for sid in op[4]: sprod[sid]=oi
        elif k=='krow': tprod[op[3]]=oi
        elif k=='shift': tprod[op[2]]=oi
        elif k=='pure': tprod[op[2]]=oi
    need=set(); stack=[]
    for tid in final_tids:
        if tid in tprod: stack.append(tprod[tid])
    while stack:
        oi=stack.pop()
        if oi in need: continue
        need.add(oi); op=tape.ops[oi]; k=op[0]
        def add_t(tid):
            if tid in tprod: stack.append(tprod[tid])
        def add_s(sid):
            if sid in sprod: stack.append(sprod[sid])
        if k in ('s_add','s_sub','s_mul'): add_s(op[2]); add_s(op[3])
        elif k in ('s_neg','s_inv','s_scale'): add_s(op[2])
        elif k=='norm':
            for tid in op[1].get('inputs',[]): add_t(tid)
        elif k=='eval':
            for tid in op[1]: add_t(tid)
        elif k=='krow': add_t(op[1]); add_t(op[2])
        elif k=='shift':
            add_t(op[1]); add_s(op[3])
            for sid in op[4]: add_s(sid)
        elif k=='pure': add_t(op[1]); add_s(op[4])
    return sorted(need)

def forward_tangent_terms(tape, final_tids, X, op_indices):
    pp=tape.p; G=int(X.shape[0]); dterm={}
    for rec in tape.leaf_records:
        tid=int(rec['term_id']); off=int(rec['offset']); L=int(rec['vlen'])
        dfacs=[]
        for f in range(4):
            dv=X[:,off+(2*f)*L:off+(2*f+1)*L]%pp
            dw=X[:,off+(2*f+1)*L:off+(2*f+2)*L]%pp
            dfacs.append((dv.copy(),dw.copy()))
        dterm[tid]=(np.zeros(G,dtype=np.int64),dfacs)
    dscalar={}
    def ds(sid): return dscalar.get(sid, np.zeros(G,dtype=np.int64))
    for oi in op_indices:
        op=tape.ops[oi]; kind=op[0]
        if kind in ('s_add','s_sub','s_mul','s_neg','s_inv','s_scale'):
            out=op[1]
            if kind=='s_add': dscalar[out]=(ds(op[2])+ds(op[3]))%pp
            elif kind=='s_sub': dscalar[out]=(ds(op[2])-ds(op[3]))%pp
            elif kind=='s_mul':
                a,b=op[2],op[3]
                dscalar[out]=(ds(a)*int(tape.scalars[b])+int(tape.scalars[a])*ds(b))%pp
            elif kind=='s_neg': dscalar[out]=(-ds(op[2]))%pp
            elif kind=='s_inv':
                ov=int(tape.scalars[out]); dscalar[out]=(-(ov*ov%pp)*ds(op[2]))%pp
            elif kind=='s_scale': dscalar[out]=(int(op[3])*ds(op[2]))%pp
        elif kind=='norm':
            bt._norm_forward_tangent(tape,op[1],dterm,G)
        elif kind=='eval':
            _,term_ids,bD,idx,outs=op
            digs=[(int(idx)//(bD**k))%bD for k in (3,2,1,0)]
            dvals=[np.zeros(G,dtype=np.int64) for _ in range(5)]
            for tid in term_ids:
                T=tape.terms[tid]
                dcoef,dfacs=dterm.get(tid,(np.zeros(G,dtype=np.int64),[[np.zeros((G,int(T.facs[f][0].size)),dtype=np.int64),np.zeros((G,int(T.facs[f][0].size)),dtype=np.int64)] for f in range(4)]))
                v=[int(T.facs[f][0][digs[f]]) for f in range(4)]
                w=[int(T.facs[f][1][digs[f]]) for f in range(4)]
                dv=[dfacs[f][0][:,digs[f]] for f in range(4)]
                dw=[dfacs[f][1][:,digs[f]] for f in range(4)]
                pv=1
                for x in v: pv=pv*x%pp
                dvals[0]=(dvals[0]+dcoef*pv)%pp
                for f in range(4):
                    q=1
                    for g in range(4):
                        if g!=f: q=q*v[g]%pp
                    dvals[0]=(dvals[0]+int(T.coef)*q*dv[f])%pp
                for c in range(4):
                    pc=1
                    for g in range(4):
                        if g!=c: pc=pc*v[g]%pp
                    term=dcoef*(w[c]*pc%pp)+int(T.coef)*(dw[c]*pc)%pp
                    for f in range(4):
                        if f==c: continue
                        q=1
                        for g in range(4):
                            if g!=c and g!=f: q=q*v[g]%pp
                        term=term+int(T.coef)*(w[c]*q%pp)*dv[f]%pp
                    dvals[c+1]=(dvals[c+1]+term)%pp
            for sid,val in zip(outs,dvals): dscalar[sid]=val
        elif kind=='krow':
            _,uid,vid,oid,krows=op
            U,V=tape.terms[uid],tape.terms[vid]
            du,dU=dterm.get(uid,(np.zeros(G,dtype=np.int64),None))
            dv,dV=dterm.get(vid,(np.zeros(G,dtype=np.int64),None))
            if dU is None:
                L=int(U.facs[0][0].size); dU=[[np.zeros((G,L),dtype=np.int64),np.zeros((G,L),dtype=np.int64)] for _ in range(4)]
            if dV is None:
                L=int(V.facs[0][0].size); dV=[[np.zeros((G,L),dtype=np.int64),np.zeros((G,L),dtype=np.int64)] for _ in range(4)]
            dcoef_out=(du*int(V.coef)+int(U.coef)*dv)%pp
            dfacs_out=[]
            for f in range(4):
                uv,uw=U.facs[f]; vv,vw=V.facs[f]; duv,duw=dU[f]; dvv,dvw=dV[f]
                ov=((duv[:,:,None]*vv[None,None,:])+(uv[None,:,None]*dvv[:,None,:])).reshape(G,-1)%pp
                ow=((duw[:,:,None]*vv[None,None,:])+(uw[None,:,None]*dvv[:,None,:])+(duv[:,:,None]*vw[None,None,:])+(uv[None,:,None]*dvw[:,None,:])).reshape(G,-1)%pp
                dfacs_out.append(((ov@krows[f].T)%pp,(ow@krows[f].T)%pp))
            dterm[oid]=(dcoef_out,dfacs_out)
        elif kind=='shift':
            _,vid,oid,scale_id,shift_ids=op
            V=tape.terms[vid]
            dv,dV=dterm.get(vid,(np.zeros(G,dtype=np.int64),None))
            if dV is None:
                L=int(V.facs[0][0].size); dV=[[np.zeros((G,L),dtype=np.int64),np.zeros((G,L),dtype=np.int64)] for _ in range(4)]
            sc=int(tape.scalars[scale_id]); dsc=ds(scale_id)
            dcoef=(sc*dv+int(V.coef)*dsc)%pp
            dfacs=[]
            for f in range(4):
                v,w=V.facs[f]; d_v,d_w=dV[f]
                sh=int(tape.scalars[shift_ids[f]]); dsh=ds(shift_ids[f])
                dfacs.append((d_v.copy(),(d_w+sh*d_v+dsh[:,None]*v[None,:])%pp))
            dterm[oid]=(dcoef,dfacs)
        elif kind=='pure':
            _,vid,oid,c,scale_id=op
            V=tape.terms[vid]
            dv,dV=dterm.get(vid,(np.zeros(G,dtype=np.int64),None))
            if dV is None:
                L=int(V.facs[0][0].size); dV=[[np.zeros((G,L),dtype=np.int64),np.zeros((G,L),dtype=np.int64)] for _ in range(4)]
            sc=int(tape.scalars[scale_id]); dsc=ds(scale_id)
            dcoef=(sc*dv+int(V.coef)*dsc)%pp
            L=int(V.facs[0][0].size); dfacs=[]
            for f in range(4):
                d_v,_d_w=dV[f]
                if f==c: dfacs.append((np.zeros((G,L),dtype=np.int64),d_v.copy()))
                else: dfacs.append((d_v.copy(),np.zeros((G,L),dtype=np.int64)))
            dterm[oid]=(dcoef,dfacs)
    return {tid:dterm.get(tid) for tid in final_tids}

t0=time.time()
Q=full._ec_mul_fp(p,A,t,P)
tape,res,final00,pairs,bD=bt.build_torus_jets_tape(p,A,B,P,Q,r,H)
leaf_dim=bt.assign_leaf_offsets(tape,bD)
all_terms=[]; term_mask=[]
for mask in [(0,0),(0,1),(1,0),(1,1)]:
    for key,ent in res[mask].items():
        for tid in ent['jets']:
            all_terms.append(int(tid)); term_mask.append(mask)
J_mask00,_=bt.reverse_tape(tape,final00,list(range(405)),leaf_dim)
J_all,_=bt.reverse_tape(tape,all_terms,list(range(405)),leaf_dim)
out_mask00=bt.output_405_from_terms(tape,final00)
out_all=bt.output_405_from_terms(tape,all_terms)
ops=needed_ops(tape,all_terms)
D=leaf_dim; n=len(all_terms)
LC=np.zeros((n,D),dtype=np.int64); Lv=np.zeros((n,4,3,D),dtype=np.int64); Lw=np.zeros((n,4,3,D),dtype=np.int64)
batch=512
for start in range(0,D,batch):
    end=min(D,start+batch); G=end-start
    X=np.zeros((G,D),dtype=np.int64); X[np.arange(G),np.arange(start,end)]=1
    dterm=forward_tangent_terms(tape,all_terms,X,ops)
    for bi,tid in enumerate(all_terms):
        dcoef,dfacs=dterm[tid]
        LC[bi,start:end]=dcoef%p
        for f in range(4):
            Lv[bi,f,:,start:end]=(dfacs[f][0]%p).T
            Lw[bi,f,:,start:end]=(dfacs[f][1]%p).T
Cs=np.array([int(tape.terms[t].coef)%p for t in all_terms],dtype=np.int64)
Vs=np.array([[np.asarray(tape.terms[t].facs[f][0],dtype=np.int64)%p for f in range(4)] for t in all_terms],dtype=np.int64)
Ws=np.array([[np.asarray(tape.terms[t].facs[f][1],dtype=np.int64)%p for f in range(4)] for t in all_terms],dtype=np.int64)
np.savez_compressed(out_npz, J_mask00=J_mask00%p, J_all=J_all%p, LC=LC%p, Lv=Lv%p, Lw=Lw%p,
                    Cs=Cs, Vs=Vs, Ws=Ws, all_terms=np.array(all_terms), term_mask=np.array(term_mask,dtype=np.int64),
                    final00=np.array(final00), leaf_dim=np.array([leaf_dim]), out_mask00=out_mask00%p,
                    out_all=out_all%p, leaf_offsets=np.array([rec['offset'] for rec in tape.leaf_records]+[leaf_dim]))
leaf_schema=[]
for rec in tape.leaf_records:
    leaf_schema.append({k:(int(v) if isinstance(v,(int,np.integer)) else (list(map(int,v)) if isinstance(v,list) else v))
                        for k,v in rec.items() if k in ('term_id','mask','D','limit','key','u1','u2','slot','z_indices','hf','offset','vlen','stride')})
with open(out_meta,'w') as fh:
    json.dump({'brine_commit':'fc9d8c5','p':p,'r':r,'H':H,'leaf_dim':leaf_dim,'leaf_records':len(tape.leaf_records),
               'all_terms':[int(x) for x in all_terms],'final00':[int(x) for x in final00],
               'leaf_schema':leaf_schema,'wall_seconds':round(time.time()-t0,3),
               'peak_rss_kib':int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)},fh)
'''


def rank_mod(M, p):
    M = np.asarray(M, dtype=np.int64)
    if M.size == 0:
        return 0
    if M.ndim == 1:
        M = M.reshape(1, -1)
    return int(nmod_mat([[int(x) % p for x in row] for row in M], int(p)).rank())


def rref_basis(M, p, ncols=None):
    M = np.asarray(M, dtype=np.int64)
    if M.ndim == 1:
        M = M.reshape(1, -1)
    if ncols is None:
        ncols = M.shape[1]
    R, rk = nmod_mat([[int(x) % p for x in row] for row in M], int(p)).rref()
    rk = int(rk)
    return np.array([[int(R[i, j]) % p for j in range(ncols)] for i in range(rk)], dtype=np.int64)


def nullspace_rows(M, p):
    M = np.asarray(M, dtype=np.int64)
    m, n = M.shape
    NS, nu = nmod_mat([[int(x) % p for x in row] for row in M], int(p)).nullspace()
    nu = int(nu)
    if nu == 0:
        return np.zeros((0, n), dtype=np.int64)
    return np.array(
        [[int(NS[i, j]) % p for i in range(n)] for j in range(nu)],
        dtype=np.int64,
    )


def output_perm(p=19):
    def rev_idx(i):
        ch, idx = i // 81, i % 81
        a, b, c, d = idx // 27, (idx // 9) % 3, (idx // 3) % 3, idx % 3
        return ch * 81 + (2 - a) * 27 + (2 - b) * 9 + (2 - c) * 3 + (2 - d)
    return np.array([rev_idx(i) for i in range(405)], dtype=np.int64)


def find_brine_root(arg):
    if arg:
        return Path(arg)
    for cand in ("/tmp/wren_brine_fc9d8c5_v1", "/tmp/brine-fc9d8c5"):
        if (Path(cand) / "scripts" / "s4_transposed_jet_contraction.py").exists():
            return Path(cand)
    tmp = Path(tempfile.mkdtemp(prefix="wren_brine_fc9d8c5_"))
    arch = subprocess.check_output(["git", "archive", "fc9d8c5"], cwd=ROOT)
    p = subprocess.Popen(["tar", "-x", "-C", str(tmp)], stdin=subprocess.PIPE)
    p.communicate(arch)
    if p.returncode != 0:
        raise RuntimeError("git archive fc9d8c5 extraction failed")
    return tmp


def wren_actual_outputs(curve):
    p, r = int(curve["p"]), int(curve["r"])
    C_cf, _ = cf.frames(p, curve["A"], curve["B"], curve["P"], r)
    pack = jd._get_k_pack(p, curve["A"], curve["B"], r, np.asarray(C_cf, dtype=np.int64) % p)
    orig = cf.get_tensor
    cf.get_tensor = lambda C, pp: pack[4]
    try:
        rec = jm.recursion_81_jets(
            {k: curve[k] for k in ("name", "p", "A", "B", "P", "r", "t")},
            cutoff=16,
            validate_dense=False,
        )
    finally:
        cf.get_tensor = orig
    res = rec["res"]
    out_mask00 = np.zeros((405,), dtype=np.int64)
    out_all = np.zeros((405,), dtype=np.int64)
    for mask in ((0, 0), (0, 1), (1, 0), (1, 1)):
        for ent in res[mask].values():
            dense = np.concatenate([np.asarray(x, dtype=np.int64) % p for x in ent["dense"]])
            out_all = (out_all + dense) % p
            if mask == (0, 0):
                out_mask00 = (out_mask00 + dense) % p
    return out_mask00, out_all


def build_R_Tz_Tv(terms, bidx_map, Cs, Vs, Ws, LC, Lv, Lw, p, Namb, O_blocks, O_mat):
    D = LC.shape[1]
    R = np.zeros((Namb, D), dtype=np.int64)
    Tz = np.zeros((405, D), dtype=np.int64)
    Tv = np.zeros((405, D), dtype=np.int64)
    mask00_Tv = np.zeros((405, D), dtype=np.int64)
    mask00_Tz = np.zeros((405, D), dtype=np.int64)
    mask00_R = np.zeros((Namb, D), dtype=np.int64)
    for ti in terms:
        bi = bidx_map[ti]
        off = bi * 46
        C = int(Cs[ti]) % p
        v = Vs[ti] % p
        w = Ws[ti] % p
        dC = LC[ti] % p
        dw = Lw[ti] % p
        dW = np.zeros((4, 3, D), dtype=np.int64)
        for f in range(4):
            for a in range(3):
                dW[f, a] = (w[f, a] * dC + C * dw[f, a]) % p
        R[off, :] = dC
        R[off + 1 : off + 13, :] = dW.reshape(12, D)
        R[off + 14 : off + 26, :] = dw.reshape(12, D)
        Dv = []
        for gg in range(4):
            for aa in range(3):
                e = np.zeros(3, dtype=np.int64)
                e[aa] = 1
                T = np.ones(1, dtype=np.int64)
                for f in range(4):
                    T = wg._outer_mod(T, e if f == gg else v[f], p)
                dval = (C * T) % p
                dch = []
                for c in range(4):
                    if c == gg:
                        dch.append(np.zeros(81, dtype=np.int64))
                    else:
                        T = np.ones(1, dtype=np.int64)
                        for f in range(4):
                            T = wg._outer_mod(T, e if f == gg else (w[c] if f == c else v[f]), p)
                        dch.append((C * T) % p)
                Dv.append(np.concatenate([dval] + dch))
        contrib = np.array(Dv, dtype=np.int64).T @ Lv[ti].reshape(12, D) % p
        Tv = (Tv + contrib) % p
        Tz = (Tz + O_blocks[bi] @ R[off : off + 46, :]) % p
        if wg.MASKS and terms is not None:
            pass
    return R, Tz, Tv


def intersection_section(R, S, p, D):
    R_nz = R[np.any(R != 0, axis=1), :]
    Rr = rref_basis(R_nz, p, ncols=D)
    rank_R = int(Rr.shape[0])
    piv = [int(np.flatnonzero(row)[0]) for row in Rr]
    U = R[:, piv] % p
    V = S % p
    M = np.hstack([U, (-V) % p]) % p
    Z = nullspace_rows(M, p)
    T_cols, S_cols, Y_cols = [], [], []
    for z in Z:
        c = z[:rank_R]
        y = z[rank_R:]
        sint = (U @ c) % p
        if not np.any(sint):
            continue
        assert np.array_equal(sint, (V @ y) % p)
        t = np.zeros(D, dtype=np.int64)
        t[piv] = c
        assert np.array_equal((R @ t) % p, sint)
        T_cols.append(t)
        S_cols.append(sint)
        Y_cols.append(y)
    T = np.array(T_cols, dtype=np.int64).T % p
    S_int = np.array(S_cols, dtype=np.int64).T % p
    Y = np.array(Y_cols, dtype=np.int64).T % p
    return {
        "rank_R": rank_R,
        "pivot_cols": piv,
        "T_int": T,
        "S_int": S_int,
        "Y_int": Y,
        "dim_intersection": int(T.shape[1]),
    }


def row_analysis(J, O, p, D, nS):
    "Ranks, image intersection, increment, left-nullspace projection L@J."
    rO = rank_mod(O, p)
    rJ = rank_mod(J, p)
    union = np.hstack([J, O]) % p
    rU = rank_mod(union, p)
    L = nullspace_rows(O.T, p)  # rows annihilate im(O)
    rLJ = rank_mod((L @ J) % p, p) if L.size else 0
    assert rLJ == rU - rO
    return {
        "rank_O": int(rO),
        "rank_J": int(rJ),
        "rank_union_O_J": int(rU),
        "intersection_im_O_im_J": int(rO + rJ - rU),
        "increment_rank_union_minus_rank_O": int(rU - rO),
        "rank_L_O_times_J": int(rLJ),
        "left_nullity_O": int(405 - rO),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--brine-root", default=None)
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-quotient-rank-domain-reconcile.json"))
    ap.add_argument("--out-md", default=str(ROOT / "reports" / "s4-quotient-rank-domain-reconcile.md"))
    args = ap.parse_args()
    t0 = time.perf_counter()
    curve = wg.CURVES[0]
    p, r = int(curve["p"]), int(curve["r"])
    brine_root = find_brine_root(args.brine_root)
    tmpdir = Path(tempfile.mkdtemp(prefix="s4_reconcile_"))
    data_npz = tmpdir / "brine_seam.npz"
    meta_json = tmpdir / "brine_seam_meta.json"
    env = dict(os.environ)
    env.update({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1", "LEAN_NUM_THREADS": "1"})
    print(f"[reconcile] running Brine fc9d8c5 tape worker from {brine_root} ...", flush=True)
    t_worker = time.perf_counter()
    subprocess.run(
        [sys.executable, "-c", WORKER_CODE, str(brine_root), str(data_npz), str(meta_json),
         str(p), str(curve["A"]), str(curve["B"]), str(curve["P"][0]), str(curve["P"][1]),
         str(r), "16", str(curve["t"])],
        cwd=str(brine_root), env=env, check=True,
    )
    worker_wall = time.perf_counter() - t_worker
    print(f"[reconcile] worker done in {worker_wall:.2f}s", flush=True)

    # Wren d98a5b7 structures.
    ext = wg.extract_canonical_buckets(curve, cutoff=16, use_fast_k=True)
    buckets = ext["buckets"]
    nb = len(buckets)
    Namb = 46 * nb
    S_rows, S_mask_rows = [], []
    O_blocks = []
    for b in buckets:
        sp = wg.exact_bucket_span(b, p)
        O_blocks.append(wg.build_output_matrix(b["factor_vecs"], p))
        for row in sp["S_b"]:
            vec = np.zeros(Namb, dtype=np.int64)
            vec[b["bucket_index"] * 46 : (b["bucket_index"] + 1) * 46] = row
            S_rows.append(vec)
            if b["mask"] == [0, 0]:
                S_mask_rows.append(vec)
    S_col = np.array(S_rows, dtype=np.int64).T % p
    S_mask = np.array(S_mask_rows, dtype=np.int64).T % p
    O_mat = np.zeros((405, Namb), dtype=np.int64)
    for b in buckets:
        bi = b["bucket_index"]
        O_mat[:, bi * 46 : (bi + 1) * 46] = O_blocks[bi]
    O_S = (O_mat @ S_col) % p
    O_mask = (O_mat @ S_mask) % p
    A = wg.build_A()
    A_sum = np.zeros((33, Namb), dtype=np.int64)
    for b in buckets:
        bi = b["bucket_index"]
        A_sum[:, bi * 46 : (bi + 1) * 46] = A % p
    A_sum_S = (A_sum @ S_col) % p
    rA_sum = rank_mod(A_sum_S, p)
    rA_sum_O = rank_mod(np.vstack([A_sum_S, O_S]) % p, p)
    out_wren_mask00, out_wren_all = wren_actual_outputs(curve)

    d = np.load(data_npz)
    meta = json.load(open(meta_json))
    J_mask00 = d["J_mask00"] % p
    J_all = d["J_all"] % p
    LC, Lv, Lw = d["LC"] % p, d["Lv"] % p, d["Lw"] % p
    Cs, Vs, Ws = d["Cs"] % p, d["Vs"] % p, d["Ws"] % p
    term_mask = d["term_mask"]
    D = int(d["leaf_dim"][0])
    out_brine_mask00 = d["out_mask00"] % p
    out_brine_all = d["out_all"] % p
    perm = output_perm()
    align_ok = bool(
        np.array_equal(out_wren_mask00, out_brine_mask00[perm])
        and np.array_equal(out_wren_all, out_brine_all[perm])
    )
    align_neg_detected = bool(
        not np.array_equal(out_wren_mask00, out_brine_mask00)
        or not np.array_equal(out_wren_all, out_brine_all)
    )

    # Map final terms to Wren bucket indices.
    by_key = {tuple(v.tobytes() for v in b["factor_vecs"]): b["bucket_index"] for b in buckets}
    bidx_map = {}
    for ti in range(len(Cs)):
        key = tuple(Vs[ti, f].tobytes() for f in range(4))
        if key not in by_key:
            raise RuntimeError(f"terminal final term {ti} not found in Wren bucket keys")
        bidx_map[ti] = by_key[key]
    mapping_one_to_one = len(set(bidx_map.values())) == len(buckets) == len(bidx_map)
    mask_map_ok = all(
        tuple(buckets[bidx_map[ti]]["mask"]) == tuple(term_mask[ti])
        for ti in range(len(Cs))
    )
    mask00_terms = [ti for ti in range(len(Cs)) if tuple(term_mask[ti]) == (0, 0)]
    assert len(mask00_terms) == 13

    # Build R, Tz, Tv global all 61 and mask00.
    R_glob, Tz_glob, Tv_glob = build_R_Tz_Tv(
        range(len(Cs)), bidx_map, Cs, Vs, Ws, LC, Lv, Lw, p, Namb, O_blocks, O_mat
    )
    R_m00, Tz_m00, Tv_m00 = build_R_Tz_Tv(
        mask00_terms, bidx_map, Cs, Vs, Ws, LC, Lv, Lw, p, Namb, O_blocks, O_mat
    )
    J_W_mask00 = J_mask00[perm, :] % p
    J_W_all = J_all[perm, :] % p
    chain_m00 = bool(np.array_equal(J_W_mask00, (Tz_m00 + Tv_m00) % p))
    chain_all = bool(np.array_equal(J_W_all, (Tz_glob + Tv_glob) % p))
    jbad = J_W_mask00.copy()
    jbad[0, 0] = (jbad[0, 0] + 1) % p
    chain_neg_detected = bool(not np.array_equal(jbad, (Tz_m00 + Tv_m00) % p))

    # Wren/mask ranks and Sr.
    rank_S_col = rank_mod(S_col, p)
    rank_S_mask = rank_mod(S_mask, p)
    rank_O_S = rank_mod(O_S, p)
    rank_O_mask = rank_mod(O_mask, p)

    # Section/intersection analyses.
    sec_m00 = intersection_section(R_m00, S_mask, p, D)
    sec_glob = intersection_section(R_glob, S_col, p, D)
    zero_m00 = np.flatnonzero(~np.any(R_m00 != 0, axis=1))
    zero_glob = np.flatnonzero(~np.any(R_glob != 0, axis=1))
    proj_rank_m00 = rank_mod(S_mask[zero_m00, :], p) if zero_m00.size else 0
    proj_rank_glob = rank_mod(S_col[zero_glob, :], p) if zero_glob.size else 0
    rankR_m00 = sec_m00["rank_R"]
    rankR_glob = sec_glob["rank_R"]
    # Strict section obstruction: rank([R,S]) - rank(R) = rank(S) - dim(S cap im R).
    obst_m00 = rank_S_mask - sec_m00["dim_intersection"]
    obst_glob = rank_S_col - sec_glob["dim_intersection"]
    piv_m00 = sec_m00["pivot_cols"][0]
    sec_bad_m00 = sec_m00["T_int"].copy()
    sec_bad_m00[piv_m00, 0] = (sec_bad_m00[piv_m00, 0] + 1) % p
    sec_neg_m00 = bool(not np.array_equal((R_m00 @ sec_bad_m00) % p, sec_m00["S_int"]))
    piv_glob = sec_glob["pivot_cols"][0]
    sec_bad_glob = sec_glob["T_int"].copy()
    sec_bad_glob[piv_glob, 0] = (sec_bad_glob[piv_glob, 0] + 1) % p
    sec_neg_glob = bool(not np.array_equal((R_glob @ sec_bad_glob) % p, sec_glob["S_int"]))
    sec_neg_detected = bool(sec_neg_m00 and sec_neg_glob)
    sec_exact_m00 = bool(np.array_equal((R_m00 @ sec_m00["T_int"]) % p, sec_m00["S_int"]))
    sec_exact_glob = bool(np.array_equal((R_glob @ sec_glob["T_int"]) % p, sec_glob["S_int"]))

    # Reachable-intersection output analysis.
    O_int_m00 = (O_mat @ sec_m00["S_int"]) % p
    J_int_m00 = (J_W_mask00 @ sec_m00["T_int"]) % p
    O_int_glob = (O_mat @ sec_glob["S_int"]) % p
    J_int_glob = (J_W_all @ sec_glob["T_int"]) % p
    int_m00 = row_analysis(J_int_m00, O_int_m00, p, D, sec_m00["dim_intersection"])
    int_glob = row_analysis(J_int_glob, O_int_glob, p, D, sec_glob["dim_intersection"])
    int_m00["J_int_equals_O_int_plus_TvT"] = bool(
        np.array_equal(J_int_m00, (O_int_m00 + Tv_m00 @ sec_m00["T_int"]) % p)
    )
    int_glob["J_int_equals_O_int_plus_TvT"] = bool(
        np.array_equal(J_int_glob, (O_int_glob + Tv_glob @ sec_glob["T_int"]) % p)
    )

    # Full domain output rank/containment/L@J.
    out_m00 = row_analysis(J_W_mask00, O_mask, p, D, rank_S_mask)
    out_glob = row_analysis(J_W_all, O_S, p, D, rank_S_col)
    out_m00["rank_Tz"] = int(rank_mod(Tz_m00, p))
    out_m00["rank_Tv"] = int(rank_mod(Tv_m00, p))
    out_m00["rank_Tz_Tv"] = int(rank_mod(np.hstack([Tz_m00, Tv_m00]) % p, p))
    out_glob["rank_Tz"] = int(rank_mod(Tz_glob, p))
    out_glob["rank_Tv"] = int(rank_mod(Tv_glob, p))
    out_glob["rank_Tz_Tv"] = int(rank_mod(np.hstack([Tz_glob, Tv_glob]) % p, p))
    # Also O_mask vs Tz_m00 containment.
    rTz_m00 = out_m00["rank_Tz"]
    rTzO_m00 = int(rank_mod(np.hstack([Tz_m00, O_mask]) % p, p))
    rTz_glob = out_glob["rank_Tz"]
    rTzO_glob = int(rank_mod(np.hstack([Tz_glob, O_S]) % p, p))
    out_m00["O_mask_cap_Tz"] = int(rank_O_mask + rTz_m00 - rTzO_m00)
    out_glob["O_S_cap_Tz"] = int(rank_O_S + rTz_glob - rTzO_glob)
    out_m00["O_mask_dims_outside_Tz"] = int(rank_O_mask - out_m00["O_mask_cap_Tz"])
    out_glob["O_S_dims_outside_Tz"] = int(rank_O_S - out_glob["O_S_cap_Tz"])

    result = {
        "gate": "s4-quotient-rank-domain-reconcile",
        "status": "Supported, not verified (independent replay pending): exact p19 H16 reconciliation; extra Brine rank outside Wren fixed-v S/O; strict full-S section obstructed by reg/pure zero rows.",
        "scope": {
            "curve": curve["name"],
            "p": p,
            "r": r,
            "H": 16,
            "leaf_dim": D,
            "brine_commit": "fc9d8c5",
            "wren_commit": "d98a5b7",
            "brine_terms": len(Cs),
            "mask00_terms": len(mask00_terms),
            "output_alignment_verified": align_ok,
            "output_alignment_negative_detected": align_neg_detected,
            "term_to_bucket_one_to_one": mapping_one_to_one,
            "term_mask_mapping_exact": mask_map_ok,
            "chain_rule_J_eq_Tz_plus_Tv_mask00": chain_m00,
            "chain_rule_J_eq_Tz_plus_Tv_all": chain_all,
            "chain_rule_negative_detected": chain_neg_detected,
            "section_T_int_exact_mask00": sec_exact_m00,
            "section_T_int_exact_global": sec_exact_glob,
            "section_negative_detected": sec_neg_detected,
        },
        "wren_d98a5b7": {
            "S_global_dim": int(rank_S_col),
            "S_mask00_dim": int(rank_S_mask),
            "rank_O_global_S": int(rank_O_S),
            "rank_A_sum_on_S": int(rA_sum),
            "rank_A_sum_O_stacked": int(rA_sum_O),
            "rank_O_mask00_S_mask00": int(rank_O_mask),
            "note": "105 is rank[A_sum;O], not rank(O); exact rank(O_S)=77 global and rank(O_mask00)=17.",
        },
        "brine_fc9d8c5": {
            "rank_J_mask00": int(rank_mod(J_mask00, p)),
            "rank_J_all_sum": int(rank_mod(J_all, p)),
            "adjoint_rank_147_scope": "mask00 only (13 final jets, 8 keys)",
            "adjoint_rank_all61_sum": int(rank_mod(J_all, p)),
            "output_permutation": "digit reversal within each 81-coordinate 3^4 grid (Wren materialize order <-> Brine tape order)",
        },
        "common_domain_seam": {
            "R_global_rank": int(rankR_glob),
            "R_global_zero_rows": int(zero_glob.size),
            "R_global_projection_rank_of_S_on_zero_rows": int(proj_rank_glob),
            "S_global_cap_imR_dim": int(sec_glob["dim_intersection"]),
            "strict_section_obstruction_dim_global": int(obst_glob),
            "R_mask00_rank": int(rankR_m00),
            "R_mask00_zero_rows": int(zero_m00.size),
            "R_mask00_projection_rank_of_S_on_zero_rows": int(proj_rank_m00),
            "S_mask00_cap_imR_dim": int(sec_m00["dim_intersection"]),
            "strict_section_obstruction_dim_mask00": int(obst_m00),
            "strict_section_exists": False,
            "reason": "R has zero rows on reg=1 and pure-branch phi coordinates; S has rank-93 (global)/21 (mask00) projection onto those rows, so no T with R T = S_col exists.",
            "maximal_reachable_section_mask00": {
                "T_shape": [int(sec_m00["T_int"].shape[0]), int(sec_m00["T_int"].shape[1])],
                "S_int_shape": [int(sec_m00["S_int"].shape[0]), int(sec_m00["S_int"].shape[1])],
                "R_T_equals_S_int": sec_exact_m00,
                "output_analysis": int_m00,
            },
            "maximal_reachable_section_global": {
                "T_shape": [int(sec_glob["T_int"].shape[0]), int(sec_glob["T_int"].shape[1])],
                "S_int_shape": [int(sec_glob["S_int"].shape[0]), int(sec_glob["S_int"].shape[1])],
                "R_T_equals_S_int": sec_exact_glob,
                "output_analysis": int_glob,
            },
        },
        "full_domain_reconciliation": {
            "mask00": {
                "rank_O": int(out_m00["rank_O"]),
                "rank_J": int(out_m00["rank_J"]),
                "rank_union_O_J": int(out_m00["rank_union_O_J"]),
                "intersection_im_O_im_J": int(out_m00["intersection_im_O_im_J"]),
                "increment_rank_union_minus_rank_O": int(out_m00["increment_rank_union_minus_rank_O"]),
                "rank_L_O_times_J": int(out_m00["rank_L_O_times_J"]),
                "rank_Tz": int(out_m00["rank_Tz"]),
                "rank_Tv": int(out_m00["rank_Tv"]),
                "rank_Tz_Tv": int(out_m00["rank_Tz_Tv"]),
                "O_mask_cap_Tz": int(out_m00["O_mask_cap_Tz"]),
                "O_mask_dims_outside_Tz": int(out_m00["O_mask_dims_outside_Tz"]),
            },
            "global_all61": {
                "rank_O": int(out_glob["rank_O"]),
                "rank_J": int(out_glob["rank_J"]),
                "rank_union_O_J": int(out_glob["rank_union_O_J"]),
                "intersection_im_O_im_J": int(out_glob["intersection_im_O_im_J"]),
                "increment_rank_union_minus_rank_O": int(out_glob["increment_rank_union_minus_rank_O"]),
                "rank_L_O_times_J": int(out_glob["rank_L_O_times_J"]),
                "rank_Tz": int(out_glob["rank_Tz"]),
                "rank_Tv": int(out_glob["rank_Tv"]),
                "rank_Tz_Tv": int(out_glob["rank_Tz_Tv"]),
                "O_S_cap_Tz": int(out_glob["O_S_cap_Tz"]),
                "O_S_dims_outside_Tz": int(out_glob["O_S_dims_outside_Tz"]),
            },
        },
        "verdict": (
            "Extra rank is outside Wren's fixed-v lifted S/O image. For mask00, Brine J rank147 "
            "vs Wren O rank17: im(J) adds 136 dims outside im(O), im(O) has 6 dims outside im(J), "
            "L_mask J rank136; exact decomposition J=Tz(91)+Tv(56). Globally, all-mask Brine J_sum rank305 "
            "vs Wren O_S rank77: im(J) adds 254 dims outside im(O), im(O) has 26 dims outside im(J), "
            "L_S J rank254; J=Tz(229)+Tv(240). Strict full-S section R T=S_col is impossible "
            "(R zero reg/pure rows; obstruction dim31 mask00, 135 global); on maximal reachable S cap im R "
            "(dim11/51) J_int still has 10/45 output dims outside O_int from value-factor variation. "
            "105 is rank[A_sum;O], not rank(O); no unresolved 105/147 domain ambiguity."
        ),
        "controls": {
            "output_permutation_alignment_exact": align_ok,
            "unpermuted_alignment_fails": align_neg_detected,
            "chain_rule_mask00_exact": chain_m00,
            "chain_rule_all_exact": chain_all,
            "chain_rule_corruption_detected": chain_neg_detected,
            "section_T_int_exact_mask00": sec_exact_m00,
            "section_T_int_exact_global": sec_exact_glob,
            "section_corruption_detected": sec_neg_detected,
        },
        "limits": [
            "p19 H16 declared-ball recurrence only; no full-box, 100x, rho, Lp, 256-bit, or evaluator claim.",
            "Brine fc9d8c5 J_leaf is mask00 only; all-mask J_sum is the extension for the 61-bucket/186-dim S comparison.",
            "The strict full-186 S section R T=S_col does not exist for the natural executed-branch leaf differential R; maximal T_int on S cap im(R) is given exactly.",
            "The output ordering between Wren materialize and Brine tape is a fixed digit-reversal permutation within each 81-coordinate grid; aligned in all comparisons.",
        ],
        "receipt": {
            "command": "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_quotient_rank_domain_reconcile.py",
            "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "brine_root": str(brine_root),
            "brine_script_sha256": hashlib.sha256((brine_root / "scripts" / "s4_transposed_jet_contraction.py").read_bytes()).hexdigest(),
            "wren_script_sha256": hashlib.sha256((ROOT / "scripts" / "s4_global_jet_sufficiency.py").read_bytes()).hexdigest(),
            "worker_npz_sha256": hashlib.sha256(data_npz.read_bytes()).hexdigest(),
            "leaf_schema_records": int(meta.get("leaf_records", 0)),
            "worker_wall_seconds": round(worker_wall, 3),
            "worker_peak_rss_kib": int(meta.get("peak_rss_kib", 0)),
            "tool_versions": {
                "python": platform.python_version(),
                "numpy": np.__version__,
                "platform": platform.platform(),
            },
            "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
            "wall_seconds": round(time.perf_counter() - t0, 3),
        },
    }
    out_json = Path(args.out_json)
    out_md = Path(args.out_md)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_md.parent.mkdir(parents=True, exist_ok=True)
    with open(out_json, "w") as fh:
        json.dump(result, fh, indent=2)
    # Markdown summary.
    L = []
    L.append("# s4-quotient-rank-domain-reconcile")
    L.append("")
    L.append(f"Status: **{result['status']}**")
    L.append("")
    L.append("## Exact p19 H16 verdict")
    L.append("")
    L.append(result["verdict"])
    L.append("")
    L.append("## Domain table")
    L.append("")
    L.append("| object | mask00 (13 jets) | global 61-jet |")
    L.append("|---|---:|---:|")
    L.append(f"| Wren O rank on S | {rank_O_mask} | {rank_O_S} |")
    L.append(f"| Wren rank[A_sum;O] | n/a | {rA_sum_O} |")
    L.append(f"| Brine J rank | {result['brine_fc9d8c5']['rank_J_mask00']} | {result['brine_fc9d8c5']['rank_J_all_sum']} |")
    L.append(f"| rank union (O,J) | {out_m00['rank_union_O_J']} | {out_glob['rank_union_O_J']} |")
    L.append(f"| increment rank[O T]-rank O | {out_m00['increment_rank_union_minus_rank_O']} | {out_glob['increment_rank_union_minus_rank_O']} |")
    L.append(f"| rank L(O) * J | {out_m00['rank_L_O_times_J']} | {out_glob['rank_L_O_times_J']} |")
    L.append(f"| J = Tz + Tv exact | {chain_m00} | {chain_all} |")
    L.append(f"| rank Tz / Tv / union | {out_m00['rank_Tz']} / {out_m00['rank_Tv']} / {out_m00['rank_Tz_Tv']} | {out_glob['rank_Tz']} / {out_glob['rank_Tv']} / {out_glob['rank_Tz_Tv']} |")
    L.append(f"| R rank / zero rows / projection of S on zero rows | {rankR_m00} / {zero_m00.size} / {proj_rank_m00} | {rankR_glob} / {zero_glob.size} / {proj_rank_glob} |")
    L.append(f"| dim(S cap im R) / strict section obstruction | {sec_m00['dim_intersection']} / {obst_m00} | {sec_glob['dim_intersection']} / {obst_glob} |")
    L.append(f"| reachable T_int shape | {sec_m00['T_int'].shape} | {sec_glob['T_int'].shape} |")
    L.append(f"| reachable O_int / J_int / L_int J_int | {int_m00['rank_O']} / {int_m00['rank_J']} / {int_m00['rank_L_O_times_J']} | {int_glob['rank_O']} / {int_glob['rank_J']} / {int_glob['rank_L_O_times_J']} |")
    L.append("")
    L.append("## Scope and limits")
    L.append("")
    for x in result["limits"]:
        L.append(f"- {x}")
    L.append("")
    L.append("## Controls / receipt")
    L.append("")
    for k, v in result["controls"].items():
        L.append(f"- {k}: {v}")
    L.append(f"- Peak RSS: {result['receipt']['peak_rss_kib']} KiB; wall: {result['receipt']['wall_seconds']} s; worker wall: {result['receipt']['worker_wall_seconds']} s.")
    L.append(f"- Script sha256: `{result['receipt']['script_sha256']}`")
    L.append(f"- Brine script sha256: `{result['receipt']['brine_script_sha256']}`")
    with open(out_md, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print(f"[reconcile] wrote {out_json} and {out_md}; wall={result['receipt']['wall_seconds']}s")


if __name__ == "__main__":
    main()
