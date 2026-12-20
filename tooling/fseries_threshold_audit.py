#!/usr/bin/env python3
"""Independent Fseries/Section 4 support-threshold audit.

Computes exact W_j, l, Section 4.2 diagonal weights, terminal nonnegative
ball counts, and checks the prototype plane-box support.  No candidate edits.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
CAND = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('/tmp/sable-proof-swarm8/fseries-0e2c3f7')
sys.path[:0] = [str(CAND/'src'), str(CAND/'prototypes'), str(CAND/'artifacts'/'prime-field-formal-source')]
import box_residue as br
import formal_interval_recursion as fir

def np2(n): return 1 << (n-1).bit_length() if n > 1 else 1

def diag(W,d=2):
    l=len(W)-1; m=1+d*(l+1)
    M=[1]+[np2(W[0])]*d
    for j in range(l): M += [np2(W[j+1])]*d
    M0=max(M); weights=[(M0//x)**2 for x in M]
    return {'m':m,'M0_prime':M0,'H':4*m*d*M0*M0,'weights':weights}

out={'gate':'s4-fseries-support-threshold-audit','rows':[],'limits':[
 'W_l is terminal radius bound, not support count; plane-box support is r^2 because residue (h,j) has representative (h,j) in initial ball',
 'formal Fvol has hidden exponents/constants; no exact threshold from formula without fixing them',
 'plane_interval_weights exact support checked only through r=200; larger support not independently enumerated']}
for B in [13,31,73,100,136,137,138,140,150,200,500,1000,16693,1000000]:
    l=br.default_steps(B); W=[2*B]
    for _ in range(l): W.append(br._next_W(W[-1]))
    Wl=W[-1]
    term=None
    if B<=200:
        term=sum(1 for x in range(B) for y in range(B) if x*x+y*y<=2*Wl*Wl)
    dg=diag(W)
    out['rows'].append({'B':B,'r2':B*B,'l':l,'W_seq':W,'W_l':Wl,'W_l_less_than_B':Wl<B,
      'terminal_nonneg_ball_count':term,'terminal_strictly_less':None if term is None else term<B*B,
      'm':dg['m'],'M0_prime':dg['M0_prime'],'H_section4_2':dg['H'],'min_weight':min(dg['weights']),'max_weight':max(dg['weights'])})

# Exact prototype support at selected small r (this is the actual 2D plane-box
# weight support implementation, not the m-dimensional Fseries support).
support=[]
for r,p in [(13,19),(31,37),(73,67),(150,1000003),(200,1000003)]:
    t=time.perf_counter()
    sup,st=fir.plane_interval_weights(r,p,mode='standard')
    support.append({'r':r,'p':p,'nnz':len(sup),'r2':r*r,'strictly_less':len(sup)<r*r,
                    'W_l':st['W_seq'][-1],'l':st['l'],'wall_s':time.perf_counter()-t})
out['plane_box_support']=support
print(json.dumps(out,indent=2,sort_keys=True))
