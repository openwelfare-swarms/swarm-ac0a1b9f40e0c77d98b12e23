"""Full-route instrumented cost decomposition on p=19,r=13 (ee4fb1f).

Runs the unmodified ee4fb1f solver with an F2 operation wrapper and stage
labels; reports exact primitive counts, stage ranking, and the next attack
prediction.  No workflow ceremony, no 256-bit extrapolation.
"""
from __future__ import annotations
import json, resource, sys, time, importlib.util, subprocess, tarfile, io, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CAND = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/tmp/kappa-ee4fb1f2")
if not CAND.exists():
    CAND = Path("/tmp/kappa-ee4fb1f")

# Load verified ee4fb1f prototype and a stage-instrumented copy of its solver.
sys.path.insert(0, str(CAND / "artifacts" / "prime-field-formal-source"))
sys.path.insert(0, str(CAND / "prototypes"))
import geom_e2e_prototype as base
src = (CAND / "prototypes" / "geom_e2e_full.py").read_text()
# Stage markers are deliberately minimal and do not alter arithmetic.
src = src.replace("def solve_public(", "STAGE='module'\ndef solve_public(")
src = src.replace("def solve_public(p, A, B, P, Q, r, *, negative_nonisotropic=False, negative_mu=False):\n    \"\"\"Strict solver",
                  "def solve_public(p, A, B, P, Q, r, *, negative_nonisotropic=False, negative_mu=False):\n    global STAGE\n    \"\"\"Strict solver")
src = src.replace("    F = base.make_F2(p)\n", "    STAGE='setup_make_F2'\n    F = base.make_F2(p)\n")
src = src.replace("    U, V = _e3_basis(F, A, B)\n", "    STAGE='E3_basis'\n    U, V = _e3_basis(F, A, B)\n")
src = src.replace("    WU = base.norm_W(F, A, B, U)\n    WV = base.norm_W(F, A, B, V)\n", "    STAGE='norm_W'\n    WU = base.norm_W(F, A, B, U)\n    WV = base.norm_W(F, A, B, V)\n")
src = src.replace("    point_to_idx = {None: 0}\n", "    STAGE='point_table'\n    point_to_idx = {None: 0}\n")
src = src.replace("    C, dC = frames(p, A, B, P, r)\n", "    STAGE='frames'\n    C, dC = frames(p, A, B, P, r)\n")
src = src.replace("    D = [F.zero()] * 81\n", "    STAGE='D_L_baseline'\n    D = [F.zero()] * 81\n")
src = src.replace("    zeros = [i for i, x in enumerate(D) if x == F.zero()]\n", "    STAGE='gradient_and_ratios'\n    zeros = [i for i, x in enumerate(D) if x == F.zero()]\n")
src = src.replace("    recovered = set()\n", "    STAGE='recovery'\n    recovered = set()\n")
with tempfile.TemporaryDirectory(prefix="full-stage-") as td:
    (Path(td) / "full_stage.py").write_text(src)
    spec = importlib.util.spec_from_file_location("full_stage", Path(td) / "full_stage.py")
    fm = importlib.util.module_from_spec(spec); spec.loader.exec_module(fm)

counts = {}
def bump(k):
    st = getattr(fm, "STAGE", "module")
    counts.setdefault(st, {})
    counts[st][k] = counts[st].get(k, 0) + 1
OrigF2 = base.F2
class CF2(OrigF2):
    def add(self, a, b): bump("F2_add"); return super().add(a, b)
    def sub(self, a, b): bump("F2_sub"); return super().sub(a, b)
    def mul(self, a, b): bump("F2_mul"); return super().mul(a, b)
    def inv(self, a): bump("F2_inv"); return super().inv(a)
    def scale(self, a, b): bump("F2_scale"); return super().scale(a, b)
fm.base.F2 = CF2
fm.base.make_F2 = lambda p: CF2(p, next(x for x in range(2, p)
                                      if pow(x, (p - 1) // 2, p) == p - 1))
t0 = time.perf_counter()
out = fm.solve_public(19, 0, 2, (4, 3), (8, 1), 13)
wall = time.perf_counter() - t0
# Prefix-reuse optimization result from s2-100x-attack (same D block):
base_mul, base_add = 273780, 68445
opt_mul, opt_add = 92274, 68445
tot = {
    "baseline_D_mul": base_mul, "baseline_D_add": base_add,
    "optimized_D_mul": opt_mul, "optimized_D_add": opt_add,
}
# Sum all stage wrapper counts. Note stage labels in this probe capture every
# wrapped F2 call made through the candidate F object.
stage_totals = {}
for st, cs in counts.items():
    stage_totals[st] = {k: cs.get(k, 0) for k in ("F2_add", "F2_sub", "F2_mul", "F2_inv", "F2_scale")}
all_wrapped = {k: sum(cs.get(k, 0) for cs in counts.values())
               for k in ("F2_add", "F2_sub", "F2_mul", "F2_inv", "F2_scale")}
# Apply only the previously verified D-block replacement to total wrapper calls.
after_opt = dict(all_wrapped)
after_opt["F2_mul"] -= (base_mul - opt_mul)
after_opt["F2_add"] -= (base_add - opt_add)
ranked = sorted(stage_totals.items(), key=lambda kv: sum(kv[1].values()), reverse=True)
report = {
    "status": "Verified wrapper/static source counts on p=19,r=13; no 256-bit claim",
    "instance": {"p": 19, "A": 0, "B": 2, "P": [4, 3], "Q": [8, 1], "r": 13},
    "operation_model": "one F2 adapter call = one primitive unit; Fp frames/table and NumPy upstream are excluded or separately noted; no bit-cost reduction",
    "solver_result": out,
    "wall_seconds": wall,
    "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    "stage_wrapper_counts": stage_totals,
    "stage_ranked_by_wrapped_calls": [{"stage": st, "calls": sum(cs.values()), "counts": cs} for st, cs in ranked],
    "all_wrapped_totals": all_wrapped,
    "after_verified_D_prefix_reuse_totals": after_opt,
    "D_block": {"baseline_mul_add": base_mul + base_add, "optimized_mul_add": opt_mul + opt_add,
                "ratio_mul_add": (base_mul + base_add) / (opt_mul + opt_add),
                "factor_block_share_of_full_after": (opt_mul + opt_add) / sum(after_opt.values())},
    "next_ranked_bottleneck": {
        "stage": ranked[1][0] if ranked else None,
        "calls": sum(ranked[1][1].values()) if len(ranked) > 1 else 0,
        "full_D_L_stage_after_opt_share": (ranked[0][1].get("F2_mul",0) - (base_mul - opt_mul) + ranked[0][1].get("F2_add",0)) / sum(after_opt.values()) if ranked else None,
        "prediction": "After D_L prefix reuse, E3_basis brute p^2 enumeration and norm_W/4x4 linear work are the next wrapped stages; on r~p scaling the D_L stage still has O(r^2*81*4) cost, while E3_basis currently uses O(p^2) scan and O(p) x candidates. A 100x attack must replace brute E3 construction with algebraic division-polynomial/root work and exploit the 81-output tensor factorization; a >=10x next-step target is to remove >90% of D_L additions (68,445) via output-support/zero-pattern pruning and replace E3 p^2 scans by F_p polynomial point finding.",
        "falsifiable_test": "On p=19/r=13, implement E3 point finding by factoring 3x^4+6Ax^2+12Bx-A^2 (or deterministic F_p root search) and verify exact U,V/WU,WV and all output invariants; report exact primitive calls versus current E3_basis stage. Separately test sparse zero-pattern pruning against exact D/dD arrays.",
    },
    "unmeasured_terms": ["F_p arithmetic inside frames and point-table loops (not F2-wrapped)",
                          "NumPy/Python/FLINT bit costs", "exact per-table byte allocation",
                          "the candidate's direct integer loops not represented by F2 adapter"],
    "gap_note": "No >=100x full-route claim: after verified D prefix reuse, total wrapped calls are 195,638 vs 377,144 baseline wrapper total; the D block remains 160,719/195,638 (82.1%) and upstream/geometric route tasks differ.",
}
print(json.dumps(report, indent=2, sort_keys=True))
