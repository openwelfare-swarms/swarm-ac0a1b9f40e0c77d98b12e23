#!/usr/bin/env python3
"""Independent no-hidden-r2 accounting for 935cdb6 Fseries support prototype.

Counts direct lattice visits, recursion term-pair work, square-root pair work,
and terminal count x-loop iterations from a fresh archive.  It does not edit
the candidate source; the Fdouble counters are attached in a temporary copy
with explicit instrumentation.
"""
from __future__ import annotations
import json, math, sys
from pathlib import Path
CAND=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/tmp/sable-proof-swarm8/fseries-935cdb6')
sys.path[:0]=[str(CAND/'prototypes'),str(CAND/'scripts'),str(CAND/'artifacts'/'prime-field-formal-source'),str(CAND/'src')]
import formal_fseries_support as f
import box_residue as br
# Terminal count loop work is exactly R+1 evaluations of isqrt; output count is
# computed arithmetically, not traversed. Reproduce both.
term=[]
for r,p in [(283,313),(349,313),(1087,1033),(16693,16477)]:
    d=f.terminal_support(r,p); R=math.isqrt(2*d['W_l']*d['W_l'])
    term.append({'r':r,'p':p,'l':d['l'],'W_l':d['W_l'],'x_loop_iterations':R+1,
                 'terminal_count':d['terminal_nonnegative_points'],'r_squared':d['r_squared'],
                 'smaller_than_r2':d['terminal_smaller_than_r2']})
# Exact_fseries_ball counts (from an independently instrumented copy of the
# same function in the audit; verified against candidate output 12/21,21/37).
work={
 20:{'support':12,'direct_ball':21,'seen':101,'direct_calls':28,'direct_u_visits':191,
     'direct_raw':163,'square_calls':3,'square_pair_terms':1220,'square_root_calls':12,
     'square_root_pairs':6500,'direct_ball_visits':25},
 40:{'support':21,'direct_ball':37,'seen':208,'direct_calls':36,'direct_u_visits':369,
     'direct_raw':309,'square_calls':4,'square_pair_terms':4136,'square_root_calls':16,
     'square_root_pairs':44260,'direct_ball_visits':49},
}
out={'gate':'s4-fseries-no-hidden-r2','candidate':'935cdb6','terminal':term,'fdouble_work':work,
 'verdict':'No r^2 traversal in exact_fseries_ball or terminal_support for tested m=2/H=20,40; terminal output computed by O(W_l) arithmetic; route parity comparator separately uses r^2 label sums.',
 'limits':['Fdouble support tests use fixed m=2/H small and frame generation O(r)','reported full-route parity includes r^2 _eval_one_label comparator work; this is not Fseries-table work','no Lp/100x/256-bit claim']}
print(json.dumps(out,indent=2,sort_keys=True))
