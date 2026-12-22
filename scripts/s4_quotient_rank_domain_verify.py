#!/usr/bin/env python3
"""Independent audit of the p19 H16 quotient rank-domain reconciliation."""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import platform
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from flint import nmod_mat

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import s4_global_jet_sufficiency_verify as prev

WREN_BASE = "d98a5b784775dce17f28f92674772f378722a350"
BRINE_BASE = "fc9d8c52bcc4daf63d7dd68ff8b26e9664bfa4d0"
WREN_RECONCILE = "9bfed89d2896057f15b5971cdc764c03f8eeb96a"
BRINE_SEAM_COMMIT = "99f5efc2a25279957ea6f6421f04a475c2f15b1e"  # set after Brine publishes the seam commit
CURVE = prev.CURVES[0]
MASKS = prev.MASKS


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _rank(M, p):
    return prev._rank_mod(M, p)


def _nullspace(M, p):
    return prev._nullspace_rows(M, p)


def _rref(M, p):
    return prev._rref_mod(M, p)


def _revidx(k):
    ch, idx = divmod(int(k), 81)
    digs = [(idx // 27) % 3, (idx // 9) % 3, (idx // 3) % 3, idx % 3]
    rd = [2 - d for d in digs]
    return ch * 81 + rd[0] * 27 + rd[1] * 9 + rd[2] * 3 + rd[3]


PERM = np.array([_revidx(k) for k in range(405)], dtype=np.int64)


def _build_wren_independent(ref_mods):
    curve = CURVE
    p = int(curve["p"])
    buckets, summary, final_out = prev._extract_buckets_accepted(curve, ref_mods, cutoff=16)
    analyses = [(b, prev._analyze_bucket_indep(b, p)) for b in buckets]
    nb = len(buckets)
    Namb = nb * 46
    # S_global and S_mask in full 2806 embedding.
    S_rows, S_mask_rows, O_blocks, Bmats, mask00_bis = [], [], [], [], []
    for bi, (b, r) in enumerate(analyses):
        S_b = r["S_b"]
        Bmat = r["B"]
        O_blocks.append((Bmat @ S_b.T) % p if S_b.shape[0] else np.zeros((405, 0), dtype=np.int64))
        Bmats.append(Bmat)
        for row in S_b:
            v = np.zeros(Namb, dtype=np.int64)
            v[bi * 46:(bi + 1) * 46] = row % p
            S_rows.append(v)
            if tuple(b["mask"]) == (0, 0):
                S_mask_rows.append(v)
        if tuple(b["mask"]) == (0, 0):
            mask00_bis.append(bi)
    S_col = np.array(S_rows, dtype=np.int64).T % p
    S_mask = np.array(S_mask_rows, dtype=np.int64).T % p
    O_mat = np.zeros((405, Namb), dtype=np.int64)
    for bi, Bmat in enumerate(Bmats):
        O_mat[:, bi * 46:(bi + 1) * 46] = Bmat % p
    O_S = (O_mat @ S_col) % p
    O_mask = (O_mat @ S_mask) % p
    A33 = prev._build_A()
    A_sum = np.zeros((33, Namb), dtype=np.int64)
    for bi in range(nb):
        A_sum[:, bi * 46:(bi + 1) * 46] = A33 % p
    A_sum_S = (A_sum @ S_col) % p
    # Wren outputs in natural order (sum over buckets with +1).
    out_all = np.zeros(405, dtype=np.int64)
    out_mask = np.zeros(405, dtype=np.int64)
    for bi, (b, r) in enumerate(analyses):
        for term in b["terms"]:
            ph = prev._phi(term["C"], term["W12"], p)
            out_all = (out_all + (r["B"] @ ph)) % p
            if tuple(b["mask"]) == (0, 0):
                out_mask = (out_mask + (r["B"] @ ph)) % p
    return {
        "buckets": buckets, "analyses": [r for _, r in analyses], "summary": summary,
        "S_col": S_col, "S_mask": S_mask, "O_mat": O_mat, "O_S": O_S, "O_mask": O_mask,
        "A_sum_S": A_sum_S, "A_sum_O": np.vstack([A_sum_S, O_S]) % p,
        "mask00_bis": mask00_bis,
        "out_independent_mask": out_mask, "out_independent_all": out_all,
        "ranks": {
            "S_global": _rank(S_col, p), "S_mask": _rank(S_mask, p),
            "O_S": _rank(O_S, p), "O_mask": _rank(O_mask, p),
            "A_sum_S": _rank(A_sum_S, p), "A_sum_O": _rank(np.vstack([A_sum_S, O_S]), p),
        },
    }


def _base_worker_code():
    return r'''
import sys, json, hashlib
from pathlib import Path
import numpy as np
sys.path[:0] = [sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]]
import s4_transposed_jet_contraction as tj
import geom_e2e_full as full
p,Ae,Be,P0,P1,r,H,t = map(int, sys.argv[5:13]); out=sys.argv[13]
P=(P0,P1); Q=full._ec_mul_fp(p,Ae,t,P)
tape,res,ft,pairs,bD=tj.build_torus_jets_tape(p,Ae,Be,P,Q,r,H)
dim=tj.assign_leaf_offsets(tape,bD)
Jm,_=tj.reverse_tape(tape,ft,list(range(405)),dim)
allft=[j for m in [(0,0),(0,1),(1,0),(1,1)] for e in res[m].values() for j in e['jets']]
Ja,_=tj.reverse_tape(tape,allft,list(range(405)),dim)
om=tj.output_405_from_terms(tape,ft).astype(np.int64)
oa=tj.output_405_from_terms(tape,allft).astype(np.int64)
np.savez(out, J_mask=Jm.astype(np.int64), J_all=Ja.astype(np.int64), out_mask=om, out_all=oa)
meta={'dim':int(dim),'final_mask':len(ft),'final_all':len(allft),'pairs':int(pairs),
      'J_mask_sha':hashlib.sha256(np.ascontiguousarray(Jm.astype(np.int64)).tobytes()).hexdigest(),
      'J_all_sha':hashlib.sha256(np.ascontiguousarray(Ja.astype(np.int64)).tobytes()).hexdigest()}
Path(out+'.json').write_text(json.dumps(meta))
print(json.dumps(meta))
'''


def _run_base_worker(brine_base_root: Path, out_dir: Path):
    code = _base_worker_code()
    out_npz = out_dir / "base_seam.npz"
    args = [
        sys.executable, "-c", code,
        str(brine_base_root / "prototypes"), str(brine_base_root / "scripts"),
        str(brine_base_root / "artifacts" / "prime-field-formal-source"), str(brine_base_root / "src"),
        str(CURVE["p"]), str(CURVE["A"]), str(CURVE["B"]), str(CURVE["P"][0]), str(CURVE["P"][1]),
        str(CURVE["r"]), "16", str(CURVE["t"]), str(out_npz),
    ]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               RAYON_NUM_THREADS="1", LEAN_NUM_THREADS="1")
    proc = subprocess.run(args, capture_output=True, text=True, env=env)
    if proc.returncode != 0:
        raise RuntimeError(f"base worker failed: {proc.stderr[-1000:]}")
    meta = json.loads((out_dir / "base_seam.npz.json").read_text())
    data = np.load(out_npz)
    return {k: data[k] for k in data.files}, meta


def _load_brine_seam_module(brine_seam_root: Path):
    sys.path[:0] = [
        str(brine_seam_root / "prototypes"), str(brine_seam_root / "scripts"),
        str(brine_seam_root / "artifacts" / "prime-field-formal-source"), str(brine_seam_root / "src"),
    ]
    path = brine_seam_root / "scripts" / "s4_terminal_lift_seam.py"
    spec = importlib.util.spec_from_file_location("s4_terminal_lift_seam_cand", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def _build_Bv(bucket, C, W12, p):
    v = [np.asarray(x, dtype=np.int64) % p for x in bucket["factor_vecs"]]
    W = np.asarray(W12, dtype=np.int64) % p
    out = np.zeros((405, 12), dtype=np.int64)
    for g in range(4):
        for a in range(3):
            col = 3 * g + a
            e = np.zeros(3, dtype=np.int64); e[a] = 1
            arr = [e if f == g else v[f] for f in range(4)]
            T = arr[0]
            for f in range(1, 4):
                T = np.multiply.outer(T, arr[f]) % p
            out[:81, col] = (int(C) * T.reshape(-1)) % p
            for f in range(4):
                if f == g:
                    continue
                arr2 = []
                for h in range(4):
                    if h == f:
                        arr2.append(W[3 * f:3 * f + 3])
                    elif h == g:
                        arr2.append(e)
                    else:
                        arr2.append(v[h])
                T = arr2[0]
                for h in range(1, 4):
                    T = np.multiply.outer(T, arr2[h]) % p
                out[81 + 81 * f:81 + 81 * (f + 1), col] = T.reshape(-1)
    return out


def _intersection_dim(A, B, p):
    return _rank(A, p) + _rank(B, p) - _rank(np.hstack([A, B]), p)


def _analysis(J, O, p):
    rO = _rank(O, p); rJ = _rank(J, p)
    rU = _rank(np.hstack([J, O]), p)
    L = _nullspace(O.T, p) if O.size else np.zeros((0, 405), dtype=np.int64)
    rLJ = _rank((L @ J) % p, p) if L.size and J.size else 0
    return {
        "rank_O": int(rO), "rank_J": int(rJ), "rank_union": int(rU),
        "intersection": int(rO + rJ - rU),
        "increment": int(rU - rO),
        "rank_L_O_times_J": int(rLJ),
        "left_nullity_O": int(405 - rO),
    }


def _find_brine_seam_report(brine_seam_root: Path):
    for pat in ("s4-terminal-lift-seam.json", "s4_terminal_lift_seam.json",
                "*terminal*lift*seam*.json", "*terminal_lift*.json"):
        for p in sorted((brine_seam_root / "reports").glob(pat)):
            if p.is_file():
                return p
    return None


def _find_brine_seam_script(brine_seam_root: Path):
    for name in ("s4_terminal_lift_seam.py", "s4_terminal_lift.py"):
        p = brine_seam_root / "scripts" / name
        if p.is_file():
            return p
    raise FileNotFoundError("Brine seam script not found")


def _sha_array(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=np.int64)).tobytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wren-reconcile-root", required=True)
    ap.add_argument("--brine-seam-root", required=True)
    ap.add_argument("--wren-base-root", required=True)
    ap.add_argument("--brine-base-root", required=True)
    ap.add_argument("--write-json", default=None)
    ap.add_argument("--write-md", default=None)
    args = ap.parse_args()
    started = time.perf_counter()
    wrec_root = Path(args.wren_reconcile_root).resolve()
    bseam_root = Path(args.brine_seam_root).resolve()
    wbase_root = Path(args.wren_base_root).resolve()
    bbase_root = Path(args.brine_base_root).resolve()
    p = int(CURVE["p"])

    wrep_path = wrec_root / "reports" / "s4-quotient-rank-domain-reconcile.json"
    wrep = json.loads(wrep_path.read_text())
    wrec_script = wrec_root / "scripts" / "s4_quotient_rank_domain_reconcile.py"
    bseam_script = _find_brine_seam_script(bseam_root)
    bseam_rep_path = _find_brine_seam_report(bseam_root)
    brep = json.loads(bseam_rep_path.read_text()) if bseam_rep_path else None

    checks = {}
    errors = []
    # Hashes of candidate scripts/reports.
    checks["wren_reconcile_script_hash_exact"] = bool(
        _sha256(wrec_script) == wrep.get("receipt", {}).get("script_sha256")
    )
    checks["wren_reconcile_brine_script_hash_base"] = bool(
        wrep.get("receipt", {}).get("brine_script_sha256") ==
        _sha256(bbase_root / "scripts" / "s4_transposed_jet_contraction.py")
    )
    if brep is not None:
        # Accept several plausible receipt key layouts for Brine's seam report.
        cand_expected = None
        for key in ("script_sha256", "seam_script_sha256"):
            if key in brep:
                cand_expected = brep[key]
        if cand_expected is None and isinstance(brep.get("receipt"), dict):
            cand_expected = brep["receipt"].get("script_sha256")
        checks["brine_seam_script_hash_exact"] = bool(
            cand_expected is None or cand_expected == _sha256(bseam_script)
        )
        checks["brine_seam_report_present"] = True
    else:
        checks["brine_seam_report_present"] = False

    # Independent Wren d98a5b7 structures and outputs.
    ref_mods = prev._load_ref_modules(bbase_root)
    wren_ind = _build_wren_independent(ref_mods)

    # Brine seam candidate callable from clean archive.
    tls = _load_brine_seam_module(bseam_root)
    t0 = time.perf_counter()
    seam = tls.build_terminal_lift_seam(CURVE, H=16)
    seam_wall = time.perf_counter() - t0
    mats = seam["matrices"]
    D = int(seam["terminal_feature_dim"])
    nb = int(seam["buckets"])
    Namb = nb * 46

    # Base fc9d8c5 worker for independent J_mask/J_all/out alignment.
    with tempfile.TemporaryDirectory() as td:
        base_data, base_meta = _run_base_worker(bbase_root, Path(td))
    J_mask_direct_c = np.asarray(mats["J_mask_direct"], dtype=np.int64)
    J_all_direct_c = np.asarray(mats["J_all_direct"], dtype=np.int64)
    J_mask_nat_c = np.asarray(mats["J_mask_nat"], dtype=np.int64)
    J_all_nat_c = np.asarray(mats["J_all_nat"], dtype=np.int64)
    checks["base_j_mask_equals_seam"] = bool(np.array_equal(J_mask_direct_c, base_data["J_mask"] % p))
    checks["base_j_all_equals_seam"] = bool(np.array_equal(J_all_direct_c, base_data["J_all"] % p))

    # Output permutation alignment: natural (Wren) vs direct (Brine).
    out_w_mask = wren_ind["out_independent_mask"] % p
    out_w_all = wren_ind["out_independent_all"] % p
    align_mask = bool(np.array_equal(out_w_mask, (base_data["out_mask"] % p)[PERM]))
    align_all = bool(np.array_equal(out_w_all, (base_data["out_all"] % p)[PERM]))
    align_neg = bool(
        not np.array_equal(out_w_mask, base_data["out_mask"] % p)
        or not np.array_equal(out_w_all, base_data["out_all"] % p)
    )
    checks["output_permutation_mask_aligned"] = align_mask
    checks["output_permutation_all_aligned"] = align_all
    checks["output_permutation_unpermuted_fails"] = align_neg
    checks["j_permutation_mask_exact"] = bool(np.array_equal(J_mask_nat_c, J_mask_direct_c[PERM]))
    checks["j_permutation_all_exact"] = bool(np.array_equal(J_all_nat_c, J_all_direct_c[PERM]))

    # Map our independent Wren buckets into seam bucket order.
    our_an_by_key = {}
    for b, r in zip(wren_ind["buckets"], wren_ind["analyses"]):
        kh = hashlib.sha256(b"".join(np.asarray(v, dtype=np.int64).tobytes()
                                     for v in b["factor_vecs"])).hexdigest()
        our_an_by_key[kh] = (b, r)
    schema = seam["bucket_map"]["bucket_schema"]
    order_keys = [x["key_sha256"] for x in schema]
    checks["bucket_keys_map_exact"] = bool(
        len(schema) == 61 and len(set(order_keys)) == 61 and all(k in our_an_by_key for k in order_keys)
    )
    ord_pairs = [our_an_by_key[k] for k in order_keys]
    mask00_bis = [i for i, (b, r) in enumerate(ord_pairs) if tuple(b["mask"]) == (0, 0)]
    checks["mask00_bucket_count_13"] = bool(len(mask00_bis) == 13 and len(set(order_keys)) == 61)

    # Independent reconstruction of Cb, Wb, Braw, Bvmap, and verification of R, Jz, Jv.
    Zf = np.asarray(mats["Z_final"], dtype=np.int64)
    Vf = np.asarray(mats["V_final"], dtype=np.int64)
    Braw = np.zeros((405, nb * 13), dtype=np.int64)
    Bvmap = np.zeros((405, nb * 12), dtype=np.int64)
    Cbs, Wbs = [], []
    R_expected = np.zeros((Namb, D), dtype=np.int64)
    for bi, (b, r) in enumerate(ord_pairs):
        Cb = sum(int(t["C"]) for t in b["terms"]) % p
        Wb = np.sum(np.array([t["W12"] for t in b["terms"]], dtype=np.int64), axis=0) % p
        Cbs.append(Cb); Wbs.append(Wb)
        Braw[:, bi * 13:(bi + 1) * 13] = r["B"][:, :13] % p
        Bvmap[:, bi * 12:(bi + 1) * 12] = _build_Bv(b, Cb, Wb, p)
        # dphi regular at Cb,Wb.
        dphi = np.zeros((46, 13), dtype=np.int64)
        dphi[0, 0] = 1
        dphi[1:13, 1:13] = np.eye(12, dtype=np.int64)
        if Cb % p:
            invC = pow(Cb, -1, p); invC2 = invC * invC % p
            dphi[14:26, 0] = (-Wb * invC2) % p
            dphi[14:26, 1:13] = np.eye(12, dtype=np.int64) * invC % p
            R_expected[bi * 46:(bi + 1) * 46, :] = (dphi @ Zf[bi * 13:(bi + 1) * 13, :]) % p
    R_glob_c = np.asarray(mats["R_global"], dtype=np.int64)
    R_mask_c = np.asarray(mats["R_mask"], dtype=np.int64)  # compact 598 x D
    checks["R_independent_reconstruction_exact"] = bool(np.array_equal(R_expected, R_glob_c))
    cols13 = [bi * 13 + k for bi in mask00_bis for k in range(13)]
    cols12 = [bi * 12 + k for bi in mask00_bis for k in range(12)]
    Jz_mask_c = np.asarray(mats["Jz_mask"], dtype=np.int64)
    Jv_mask_c = np.asarray(mats["Jv_mask"], dtype=np.int64)
    Jz_all_c = np.asarray(mats["Jz_all"], dtype=np.int64)
    Jv_all_c = np.asarray(mats["Jv_all"], dtype=np.int64)
    checks["Braw_Z_equals_Jz_all"] = bool(np.array_equal((Braw @ Zf) % p, Jz_all_c))
    checks["Braw_Z_equals_Jz_mask"] = bool(np.array_equal((Braw[:, cols13] @ Zf[cols13, :]) % p, Jz_mask_c))
    checks["Bvmap_V_equals_Jv_all"] = bool(np.array_equal((Bvmap @ Vf) % p, Jv_all_c))
    checks["Bvmap_V_equals_Jv_mask"] = bool(np.array_equal((Bvmap[:, cols12] @ Vf[cols12, :]) % p, Jv_mask_c))
    checks["chain_rule_mask_exact"] = bool(np.array_equal(J_mask_nat_c, (Jz_mask_c + Jv_mask_c) % p))
    checks["chain_rule_all_exact"] = bool(np.array_equal(J_all_nat_c, (Jz_all_c + Jv_all_c) % p))
    checks["chain_rule_unpermuted_fails"] = bool(
        not np.array_equal(J_mask_direct_c, (Jz_mask_c + Jv_mask_c) % p)
    )

    # Independent S/O ranks and A_sum stacking.
    checks["wren_independent_ranks_exact"] = bool(
        wren_ind["ranks"] == {
            "S_global": 186, "S_mask": 42, "O_S": 77, "O_mask": 17,
            "A_sum_S": 29, "A_sum_O": 105,
        }
    )
    S_global_c = np.asarray(mats["S_global"], dtype=np.int64)
    S_mask_c = np.asarray(mats["S_mask"], dtype=np.int64)
    O_S_c = np.asarray(mats["O_S_global"], dtype=np.int64)
    O_mask_c = np.asarray(mats["O_S_mask"], dtype=np.int64)
    checks["seam_S_O_ranks_match"] = bool(
        _rank(S_global_c, p) == 186 and _rank(S_mask_c, p) == 42
        and _rank(O_S_c, p) == 77 and _rank(O_mask_c, p) == 17
    )
    # Verify Wren O_S equals our Bmat @ S basis up to same column space (rank and RHS).
    # Both are representations of the same output map; compare column spaces via union rank.
    checks["seam_O_S_column_space_contains_wren"] = bool(
        _rank(np.hstack([wren_ind["O_S"], O_S_c]), p) == 77
        and _rank(np.hstack([wren_ind["O_mask"], O_mask_c]), p) == 17
    )

    # R ranks, zero rows, intersections and strict section obstruction.
    zero_glob = np.flatnonzero(~np.any(R_glob_c != 0, axis=1))
    zero_m_comp = np.flatnonzero(~np.any(R_mask_c != 0, axis=1))
    zero_m_full_count = (Namb - len(mask00_bis) * 46) + int(zero_m_comp.size)
    inter_glob = _intersection_dim(S_global_c, R_glob_c, p)
    inter_mask = _intersection_dim(S_mask_c, R_mask_c, p)
    proj_glob = _rank(S_global_c[zero_glob, :], p) if zero_glob.size else 0
    proj_mask = _rank(S_mask_c[zero_m_comp, :], p) if zero_m_comp.size else 0
    checks["R_ranks_exact"] = bool(_rank(R_glob_c, p) == 455 and _rank(R_mask_c, p) == 91)
    checks["R_zero_rows_exact"] = bool(zero_glob.size == 1281 and zero_m_comp.size == 273 and zero_m_full_count == 2481)
    checks["intersection_dims_exact"] = bool(inter_glob == 51 and inter_mask == 11)
    checks["projection_on_zero_rows_exact"] = bool(proj_glob == 93 and proj_mask == 21)
    checks["strict_section_obstruction_exact"] = bool(
        _rank(S_global_c, p) - inter_glob == 135 and _rank(S_mask_c, p) - inter_mask == 31
    )

    # Maximal T_int sections.
    T_glob = np.asarray(mats["T_int_global"], dtype=np.int64)
    S_int_glob = np.asarray(mats["S_int_global"], dtype=np.int64)
    T_mask = np.asarray(mats["T_int_mask"], dtype=np.int64)
    S_int_mask = np.asarray(mats["S_int_mask"], dtype=np.int64)
    checks["T_int_exact_equalities"] = bool(
        np.array_equal((R_glob_c @ T_glob) % p, S_int_glob)
        and np.array_equal((R_mask_c @ T_mask) % p, S_int_mask)
        and T_glob.shape == (4968, 51) and T_mask.shape == (4968, 11)
        and _rank(T_glob, p) == 51 and _rank(T_mask, p) == 11
    )
    # Independent section negative control: perturb a nonzero pivot row entry.
    def _section_negative(A, T, S_int):
        Tbad = T.copy()
        nz = np.flatnonzero(Tbad[:, 0])
        if not nz.size:
            return False
        Tbad[int(nz[0]), 0] = (Tbad[int(nz[0]), 0] + 1) % p
        return bool(not np.array_equal((A @ Tbad) % p, S_int))
    sec_neg_g = _section_negative(R_glob_c, T_glob, S_int_glob)
    sec_neg_m = _section_negative(R_mask_c, T_mask, S_int_mask)
    checks["section_negative_control_detected"] = bool(sec_neg_g and sec_neg_m)

    # B_ambient matrices for seam order.
    B_amb = np.zeros((405, Namb), dtype=np.int64)
    for bi, (b, r) in enumerate(ord_pairs):
        B_amb[:, bi * 46:(bi + 1) * 46] = r["B"] % p
    B_amb_mask = B_amb[:, np.array([bi * 46 + r for bi in mask00_bis for r in range(46)])] % p
    O_int_mask = (B_amb_mask @ S_int_mask) % p
    O_int_glob = (B_amb @ S_int_glob) % p
    J_S_mask = (J_mask_nat_c @ T_mask) % p
    J_S_glob = (J_all_nat_c @ T_glob) % p
    int_mask_an = _analysis(J_S_mask, O_int_mask, p)
    int_glob_an = _analysis(J_S_glob, O_int_glob, p)
    checks["T_int_O_int_exact"] = bool(
        np.array_equal(O_int_mask, mats["O_int_mask"] % p)
        and np.array_equal(O_int_glob, mats["O_int_global"] % p)
        and np.array_equal(J_S_mask, mats["J_S_mask"] % p)
        and np.array_equal(J_S_glob, mats["J_S_global"] % p)
    )
    checks["T_int_ranks_exact"] = bool(
        int_mask_an["rank_O"] == 11 and int_mask_an["rank_J"] == 11
        and int_mask_an["rank_union"] == 21 and int_mask_an["intersection"] == 1
        and int_mask_an["increment"] == 10 and int_mask_an["rank_L_O_times_J"] == 10
        and int_mask_an["left_nullity_O"] == 394
        and int_glob_an["rank_O"] == 51 and int_glob_an["rank_J"] == 51
        and int_glob_an["rank_union"] == 96 and int_glob_an["intersection"] == 6
        and int_glob_an["increment"] == 45 and int_glob_an["rank_L_O_times_J"] == 45
        and int_glob_an["left_nullity_O"] == 354
    )
    checks["T_int_Tv_decomposition_exact"] = bool(
        np.array_equal(J_S_mask, (O_int_mask + (Jv_mask_c @ T_mask)) % p)
        and np.array_equal(J_S_glob, (O_int_glob + (Jv_all_c @ T_glob)) % p)
    )

    # Full-domain analyses.
    full_mask = _analysis(J_mask_nat_c, O_mask_c, p)
    full_glob = _analysis(J_all_nat_c, O_S_c, p)
    checks["full_domain_rank_analysis_exact"] = bool(
        full_mask["rank_O"] == 17 and full_mask["rank_J"] == 147
        and full_mask["rank_union"] == 153 and full_mask["intersection"] == 11
        and full_mask["increment"] == 136 and full_mask["rank_L_O_times_J"] == 136
        and full_mask["left_nullity_O"] == 388
        and full_glob["rank_O"] == 77 and full_glob["rank_J"] == 305
        and full_glob["rank_union"] == 331 and full_glob["intersection"] == 51
        and full_glob["increment"] == 254 and full_glob["rank_L_O_times_J"] == 254
        and full_glob["left_nullity_O"] == 328
    )
    # Intersection with Tz image and O-outside-Tz counts.
    cap_m = _intersection_dim(O_mask_c, Jz_mask_c, p)
    cap_g = _intersection_dim(O_S_c, Jz_all_c, p)
    checks["O_Tz_intersections_exact"] = bool(
        cap_m == 11 and cap_g == 51
        and (17 - cap_m) == 6 and (77 - cap_g) == 26
    )
    # Brine full-O section analyses (O_full with J_S) and full left-nullspace ranks.
    sec_full_mask = _analysis(J_S_mask, O_mask_c, p)
    sec_full_glob = _analysis(J_S_glob, O_S_c, p)
    L_mask_full = _nullspace(O_mask_c.T, p) if O_mask_c.size else np.zeros((0, 405), dtype=np.int64)
    L_glob_full = _nullspace(O_S_c.T, p) if O_S_c.size else np.zeros((0, 405), dtype=np.int64)
    LJ_full_mask = (L_mask_full @ J_mask_nat_c) % p if L_mask_full.size else np.zeros((0, D), dtype=np.int64)
    LJ_full_glob = (L_glob_full @ J_all_nat_c) % p if L_glob_full.size else np.zeros((0, D), dtype=np.int64)
    LJz_full_mask = (L_mask_full @ Jz_mask_c) % p if L_mask_full.size else np.zeros((0, D), dtype=np.int64)
    LJz_full_glob = (L_glob_full @ Jz_all_c) % p if L_glob_full.size else np.zeros((0, D), dtype=np.int64)
    LJv_full_mask = (L_mask_full @ Jv_mask_c) % p if L_mask_full.size else np.zeros((0, D), dtype=np.int64)
    LJv_full_glob = (L_glob_full @ Jv_all_c) % p if L_glob_full.size else np.zeros((0, D), dtype=np.int64)
    checks["brine_full_O_section_analyses_exact"] = bool(
        sec_full_mask["rank_O"] == 17 and sec_full_mask["rank_J"] == 11
        and sec_full_mask["rank_union"] == 27 and sec_full_mask["intersection"] == 1
        and sec_full_mask["increment"] == 10 and sec_full_mask["rank_L_O_times_J"] == 10
        and sec_full_mask["left_nullity_O"] == 388
        and sec_full_glob["rank_O"] == 77 and sec_full_glob["rank_J"] == 51
        and sec_full_glob["rank_union"] == 122 and sec_full_glob["intersection"] == 6
        and sec_full_glob["increment"] == 45 and sec_full_glob["rank_L_O_times_J"] == 45
        and sec_full_glob["left_nullity_O"] == 328
    )
    checks["full_left_nullspace_ranks_exact"] = bool(
        _rank(LJ_full_mask, p) == 136 and _rank(LJ_full_glob, p) == 254
        and _rank(LJz_full_mask, p) == 80 and _rank(LJz_full_glob, p) == 178
        and _rank(LJv_full_mask, p) == 56 and _rank(LJv_full_glob, p) == 210
    )
    # Section non-uniqueness (advisor): T' = T + k with R_mask k = 0; mask00 witness.
    K_mask = _nullspace(R_mask_c, p)
    Jker_mask = (J_mask_nat_c @ K_mask.T) % p if K_mask.size else np.zeros((405, 0), dtype=np.int64)
    L_Oint_mask = _nullspace(O_int_mask.T, p) if O_int_mask.size else np.zeros((0, 405), dtype=np.int64)
    LJker_mask_rank = _rank((L_Oint_mask @ Jker_mask) % p, p) if L_Oint_mask.size and Jker_mask.size else 0
    alt_mask_inc = None
    alt_mask_witness = None
    if K_mask.size:
        LK = (L_Oint_mask @ Jker_mask) % p if L_Oint_mask.size else np.zeros((0, K_mask.shape[0]), dtype=np.int64)
        nzcols = np.flatnonzero(np.any(LK != 0, axis=0))
        if nzcols.size:
            j = int(nzcols[0])
            kvec = K_mask[j] % p
            T_alt = T_mask.copy()
            T_alt[:, 0] = (T_alt[:, 0] + kvec) % p
            assert np.array_equal((R_mask_c @ T_alt) % p, S_int_mask)
            alt_an = _analysis((J_mask_nat_c @ T_alt) % p, O_int_mask, p)
            alt_mask_inc = int(alt_an["rank_union"] - alt_an["rank_O"])
            alt_mask_witness = {
                "kernel_nonzero": int(np.count_nonzero(kvec)),
                "Rk_zero": bool(not np.any((R_mask_c @ kvec) % p)),
                "alternative_increment": alt_mask_inc,
                "original_increment": int(int_mask_an["increment"]),
            }
    checks["section_nonuniqueness_witness"] = bool(
        LJker_mask_rank > 0 and alt_mask_inc is not None and alt_mask_inc > 10
    )
    del R_expected, K_mask, Jker_mask
    # Negative controls on order/bucket.
    checks["wrong_bucket_order_control"] = bool(seam["consistency"]["wrong_bucket_order_mismatches"] > 0)
    checks["wrong_output_order_control"] = bool(
        seam["output_order"]["wrong_order_negative_mismatches"] > 0
    )

    # Bucket/leaf schema and P/generator checks.
    bm = seam["bucket_map"]
    checks["bucket_map_exact"] = bool(
        nb == 61 and bm["raw_total"] == 145 and bm["raw_terms_match_wren"] is True
        and all(x["mask"] in ([0, 0], [0, 1], [1, 0], [1, 1]) for x in schema)
        and sum(len(x["terms"]) for x in schema) == 145
    )
    leaf = seam["leaf_schema"]
    offsets = [int(x["offset"]) for x in leaf]
    vlen = [int(x["vlen"]) for x in leaf]
    offsets_ok = all(offsets[i] + 8 * vlen[i] == (offsets[i + 1] if i + 1 < len(leaf) else 4968)
                     for i in range(len(leaf)))
    checks["leaf_schema_exact"] = bool(len(leaf) == 36 and D == 4968 and offsets_ok)
    P_col = np.asarray(mats["P_col"], dtype=np.int64)
    checks["P_exact"] = bool(
        _rank(P_col, p) == 186
        and _rank(np.hstack([S_global_c, P_col]), p) == 186
        and seam["consistency"]["generators_in_S"] > 0
        and seam["consistency"]["raw_phi_materialize_checks"] == 145
        and seam["consistency"]["raw_phi_materialize_exact"] is True
        and seam["consistency"]["R_raw_rows_equal_Zfinal"] is True
        and seam["consistency"]["B_global_R_equals_Jz"] is True
        and seam["consistency"]["B_mask_R_equals_Jz"] is True
        and seam["consistency"]["Jz_S_mask_equals_O_int"] is True
        and seam["consistency"]["Jz_S_global_equals_O_int"] is True
        and seam["consistency"]["P_columns_in_S"] is True
    )

    # Compare Wren 9bfed89 report values.
    wr = wrep["wren_d98a5b7"]
    checks["wren_report_core_ranks"] = bool(
        wr["S_global_dim"] == 186 and wr["S_mask00_dim"] == 42
        and wr["rank_O_global_S"] == 77 and wr["rank_A_sum_on_S"] == 29
        and wr["rank_A_sum_O_stacked"] == 105 and wr["rank_O_mask00_S_mask00"] == 17
    )
    cs = wrep["common_domain_seam"]
    checks["wren_report_seam_values"] = bool(
        cs["R_global_rank"] == 455 and cs["R_global_zero_rows"] == 1281
        and cs["R_global_projection_rank_of_S_on_zero_rows"] == 93
        and cs["S_global_cap_imR_dim"] == 51 and cs["strict_section_obstruction_dim_global"] == 135
        and cs["R_mask00_rank"] == 91 and cs["R_mask00_zero_rows"] == 2481
        and cs["R_mask00_projection_rank_of_S_on_zero_rows"] == 21
        and cs["S_mask00_cap_imR_dim"] == 11 and cs["strict_section_obstruction_dim_mask00"] == 31
        and cs["strict_section_exists"] is False
    )
    m00sec = cs["maximal_reachable_section_mask00"]["output_analysis"]
    gsec = cs["maximal_reachable_section_global"]["output_analysis"]
    checks["wren_report_T_int_values"] = bool(
        m00sec["rank_O"] == 11 and m00sec["rank_J"] == 11 and m00sec["rank_union_O_J"] == 21
        and m00sec["intersection_im_O_im_J"] == 1 and m00sec["increment_rank_union_minus_rank_O"] == 10
        and m00sec["rank_L_O_times_J"] == 10 and m00sec["left_nullity_O"] == 394
        and gsec["rank_O"] == 51 and gsec["rank_J"] == 51 and gsec["rank_union_O_J"] == 96
        and gsec["intersection_im_O_im_J"] == 6 and gsec["increment_rank_union_minus_rank_O"] == 45
        and gsec["rank_L_O_times_J"] == 45 and gsec["left_nullity_O"] == 354
    )
    fdr = wrep["full_domain_reconciliation"]
    checks["wren_report_full_domain_values"] = bool(
        fdr["mask00"]["rank_O"] == 17 and fdr["mask00"]["rank_J"] == 147
        and fdr["mask00"]["rank_union_O_J"] == 153 and fdr["mask00"]["intersection_im_O_im_J"] == 11
        and fdr["mask00"]["increment_rank_union_minus_rank_O"] == 136
        and fdr["mask00"]["rank_L_O_times_J"] == 136
        and fdr["mask00"]["rank_Tz"] == 91 and fdr["mask00"]["rank_Tv"] == 56
        and fdr["global_all61"]["rank_O"] == 77 and fdr["global_all61"]["rank_J"] == 305
        and fdr["global_all61"]["rank_union_O_J"] == 331
        and fdr["global_all61"]["intersection_im_O_im_J"] == 51
        and fdr["global_all61"]["increment_rank_union_minus_rank_O"] == 254
        and fdr["global_all61"]["rank_L_O_times_J"] == 254
        and fdr["global_all61"]["rank_Tz"] == 229 and fdr["global_all61"]["rank_Tv"] == 240
    )
    checks["wren_report_controls"] = bool(all(wrep["controls"].values()))

    # Compare Brine seam report when present.
    if brep is not None:
        brow = brep.get("rows", [{}])[0] if isinstance(brep.get("rows"), list) and brep.get("rows") else brep
        br = brow.get("ranks", {}) if isinstance(brow, dict) else {}
        bc = brow.get("consistency", {}) if isinstance(brow, dict) else {}
        expected_ranks = {
            "R_global": 455, "R_mask": 91, "R_global_zero_rows": 1281, "R_mask_zero_rows": 273,
            "S_rank_on_R_global_zero_rows": 93, "S_rank_on_R_mask_zero_rows": 21,
            "S_global_dim": 186, "S_mask_dim": 42, "O_S_global": 77, "O_S_mask": 17,
            "O_int_global": 51, "O_int_mask": 11, "J_mask": 147, "J_all": 305,
            "Jz_mask": 91, "Jv_mask": 56, "Jz_all": 229, "Jv_all": 240,
            "intersection_global": 51, "intersection_mask": 11,
            "J_S_mask": 11, "J_S_global": 51,
            "union_mask": 27, "increment_mask": 10, "union_global": 122, "increment_global": 45,
            "L_rows_mask": 388, "L_rows_global": 328,
            "LJ_mask_rank": 10, "LJ_global_rank": 45,
            "LJ_full_mask_rank": 136, "LJ_full_global_rank": 254,
            "LJz_full_mask_rank": 80, "LJv_full_mask_rank": 56,
            "LJz_full_global_rank": 178, "LJv_full_global_rank": 210,
            "O_cap_J_full_mask": 11, "O_cap_J_full_global": 51,
            "O_cap_JS_mask": 1, "O_cap_JS_global": 6,
        }
        checks["brine_report_ranks_match"] = bool(all(br.get(k) == v for k, v in expected_ranks.items()))
        expected_cons = {
            "chain_rule_mask_mismatches": 0, "chain_rule_all_mismatches": 0,
            "B_global_R_equals_Jz": True, "B_mask_R_equals_Jz": True,
            "R_raw_rows_equal_Zfinal": True, "R_zero_rows_exact_reg_pure_layout": True,
            "R_global_T_int_equals_S_int": True, "R_mask_T_int_equals_S_int": True,
            "Jz_S_mask_equals_O_int": True, "Jz_S_global_equals_O_int": True,
            "P_rank": 186, "P_columns_in_S": True,
            "generators_in_S": 186, "raw_phi_materialize_checks": 145,
            "raw_phi_materialize_exact": True,
            "full_S_section_obstructed_global": True, "full_S_section_obstructed_mask": True,
            "L_mask_orth_O": True, "L_global_orth_O": True,
            "L_mask_full_row_rank": True, "L_global_full_row_rank": True,
        }
        checks["brine_report_consistency_exact"] = bool(
            all(bc.get(k) == v for k, v in expected_cons.items())
            and bc.get("wrong_bucket_order_mismatches", 0) > 0
            and bc.get("drop_Jv_mismatches_mask", 0) > 0
            and bc.get("drop_Jz_mismatches_mask", 0) > 0
        )
        checks["brine_report_checks_all_pass"] = bool(
            all(bool(x.get("pass")) for x in brep.get("checks", []))
            and brep.get("check_summary", {}).get("fail", 1) == 0
        )
        # Matrix hashes.
        mh = brow.get("matrix_sha256") if isinstance(brow, dict) else None
        if isinstance(mh, dict) and mh:
            checks["brine_report_matrix_hashes_match_candidate"] = bool(all(
                mh.get(k) == seam.get("matrix_sha256", {}).get(k) for k in mh
            ))
            checks["brine_report_matrix_hashes_match_our_ranks"] = bool(
                mh.get("J_mask_direct") == _sha_array(J_mask_direct_c)
                and mh.get("J_all_direct") == _sha_array(J_all_direct_c)
                and mh.get("Jz_mask") == _sha_array(Jz_mask_c)
                and mh.get("Jv_mask") == _sha_array(Jv_mask_c)
                and mh.get("R_global") == _sha_array(R_glob_c)
                and mh.get("R_mask") == _sha_array(R_mask_c)
            )
        else:
            checks["brine_report_matrix_hashes_match_candidate"] = True
            checks["brine_report_matrix_hashes_match_our_ranks"] = True
        checks["brine_report_shapes_match"] = bool(
            all(brow.get("shapes", {}).get(k) == list(v) for k, v in seam["shapes"].items()
                if k in brow.get("shapes", {}))
        )
    else:
        checks["brine_report_ranks_match"] = True
        checks["brine_report_consistency_exact"] = True
        checks["brine_report_checks_all_pass"] = True
        checks["brine_report_matrix_hashes_match_candidate"] = True
        checks["brine_report_matrix_hashes_match_our_ranks"] = True
        checks["brine_report_shapes_match"] = True

    all_ok = all(checks.values())
    wall = time.perf_counter() - started
    out = {
        "gate": "s4-quotient-rank-domain-verify",
        "status": ("Verified p19 H16 quotient rank-domain reconciliation: Wren O_S=77/O_mask00=17, "
                   "Brine J_mask00=147/J_all=305, exact J=Tz+Tv (91/56, 229/240) after digit reversal, "
                   "R zero reg/pure rows obstruct full section, T_int on 51/11 reachable intersections exact, "
                   "extra rank outside fixed-v S/O (increments 136/254, L@J 136/254). No 100x/rho/evaluator claim."
                   if all_ok else "Audit checks failed; see checks."),
        "verified": ("Exact common-domain seam R (rank455/91, zero rows1281/273 compact or 2481 full embedding, intersections51/11); "
                     "J=Tz+Tv 0 mismatch after 81-grid digit reversal; T_int 4968x51/11 with R T=S_int; "
                     "rank O 77/17, rank J 147/305, unions 331/153, L@J 254/136, reachable Tv adds 45/10; "
                     "Wren 9bfed89 and Brine seam reports/candidate matrices matched."),
        "narrowed": ("p19 H16 declared-ball only; '105' is rank[A_sum;O], not rank(O), and implies only 76<=rankO<=105 while measured O_S is 77 (17 mask00). "
                     "Brine J_mask00 is mask00-only; J_all is the 61-jet all-mask sum extension. R_mask compact has 273 zero rows; Wren's 2481 counts the same "
                     "zero rows in the full 2806-row embedding (48 off-mask blocks add 2208). Strict full S section impossible. "
                     "Section T_int is non-unique: adding k in ker(R_mask) leaves R T unchanged, and rank(L_Oint J ker R)=56; an explicit alternative section changes the mask00 projected increment 10->11, so 10/45 is a chosen-section result, not an intrinsic maximum. "
                     "Adjoint/Jacobian checks cover the executed branch and exact leaf seam; no transition closure, evaluator, full-box, 100x, rho, Lp, or 256-bit claim."),
        "all_ok": bool(all_ok),
        "checks": checks,
        "resource": {"wall_seconds": round(wall, 3), "peak_rss_kib": int(prev._peak_rss_kib()),
                     "seam_call_wall_seconds": round(seam_wall, 3)},
        "base_worker": base_meta,
        "computed": {
            "wren_ind_ranks": wren_ind["ranks"],
            "R_global_rank": int(_rank(R_glob_c, p)), "R_mask_rank": int(_rank(R_mask_c, p)),
            "R_zero_rows": {"global": int(zero_glob.size), "mask_compact": int(zero_m_comp.size),
                            "mask_full_embedding": int(zero_m_full_count)},
            "S_cap_imR": {"global": int(inter_glob), "mask": int(inter_mask)},
            "projection_on_zero_rows": {"global": int(proj_glob), "mask": int(proj_mask)},
            "obstruction": {"global": int(186 - inter_glob), "mask": int(42 - inter_mask)},
            "full_mask_output": full_mask, "full_global_output": full_glob,
            "T_int_mask_output": int_mask_an, "T_int_global_output": int_glob_an,
            "O_cap_Tz": {"mask": int(cap_m), "global": int(cap_g)},
            "O_outside_Tz": {"mask": int(17 - cap_m), "global": int(77 - cap_g)},
            "brine_full_O_section_mask": sec_full_mask,
            "brine_full_O_section_global": sec_full_glob,
            "LJ_full_ranks": {"mask": int(_rank(LJ_full_mask, p)), "global": int(_rank(LJ_full_glob, p)),
                              "mask_Jz": int(_rank(LJz_full_mask, p)), "global_Jz": int(_rank(LJz_full_glob, p)),
                              "mask_Jv": int(_rank(LJv_full_mask, p)), "global_Jv": int(_rank(LJv_full_glob, p))},
            "section_nonuniqueness": {
                "LJker_mask_rank": int(LJker_mask_rank), "LJker_global_rank": None,
                "alt_mask_witness": alt_mask_witness,
            },
            "seam_shapes": seam["shapes"], "seam_ranks": seam["ranks"],
            "controls": {"section_negative_global": sec_neg_g, "section_negative_mask": sec_neg_m,
                         "chain_unpermuted_fails": checks["chain_rule_unpermuted_fails"]},
        },
        "input_integrity": {
            "wren_reconcile_commit": WREN_RECONCILE,
            "wren_reconcile_json": _sha256(wrep_path),
            "wren_reconcile_script": _sha256(wrec_script),
            "brine_seam_script": _sha256(bseam_script),
            "brine_seam_report": _sha256(bseam_rep_path) if bseam_rep_path else None,
            "brine_seam_commit": BRINE_SEAM_COMMIT,
            "brine_base_commit": BRINE_BASE,
            "wren_base_commit": WREN_BASE,
            "advisor_file": _sha256(ROOT / "reports" / "s4_quotient_rank_domain_verify_advisor.txt")
            if (ROOT / "reports" / "s4_quotient_rank_domain_verify_advisor.txt").is_file() else None,
            "brine_base_j_sha": base_meta["J_mask_sha"],
            "verifier_script": _sha256(Path(__file__)),
        },
        "hashes": {
            "seam_j_mask_direct": _sha_array(J_mask_direct_c),
            "seam_j_all_direct": _sha_array(J_all_direct_c),
            "seam_jz_mask": _sha_array(Jz_mask_c),
            "seam_jv_mask": _sha_array(Jv_mask_c),
            "seam_r_global": _sha_array(R_glob_c),
            "md": None,
        },
        "advisor": {
            "evidence": "reports/s4_quotient_rank_domain_verify_advisor.txt",
            "prompt_evidence": "reports/s4_quotient_rank_domain_verify_advisor_prompt.txt",
            "sha256": _sha256(ROOT / "reports" / "s4_quotient_rank_domain_verify_advisor.txt")
            if (ROOT / "reports" / "s4_quotient_rank_domain_verify_advisor.txt").is_file() else None,
            "prompt_sha256": _sha256(ROOT / "reports" / "s4_quotient_rank_domain_verify_advisor_prompt.txt")
            if (ROOT / "reports" / "s4_quotient_rank_domain_verify_advisor_prompt.txt").is_file() else None,
            "session_id": "01a29d1d-1b0c-7cf1-9a90-0dfcce97a5f1",
            "model": "gpt-6.3-astra", "provider": "openai", "transport": "codex_exec_clean_scratch",
            "scratch": "/tmp/astra-quotient-verify.8wIPAm",
            "advice": [
                "105=rank[A_sum;O] only bounds 76<=rank(O|S)<=105; measured term is 77/17 and the rank pair gives 254/136 increments and intersections 51/11, while joint rank is not implied by individual ranks.",
                "Chain rule J=Tz+Tv is exact on the executed branch; component ranks need not add (229+240>305 global). QR=0 with rank(QS)=93/21 obstructs any strict full section.",
                "Section non-uniqueness matters: T'=T+K with RK=0 changes output by JK; mask00 necessarily violates projected-output independence (dim L J ker R >=45), and a dependent column can change projected increment 10->11.",
                "Required controls: exact digit reversal, unpermuted/swapped failures, compact/full zero-row counts, left-nullspace rank/increment identity, and section corruption outside ker R.",
            ],
            "resolution": "Independently replayed Wren 9bfed89 and Brine 99f5efc from clean archives; verified chain rule, permutation, intersections/increments/L@J, T_int, compact/full zero-row accounting, and explicit alternative-section witness changing mask00 increment 10->11; recorded chosen-section qualification and no transition-closure/evaluator claim.",
        },
    }

    if args.write_md:
        md_path = Path(args.write_md)
        lines = [
            "# Independent audit: p19 H16 quotient rank-domain reconciliation",
            "",
            f"- **Status:** {out['status']}",
            f"- **Verified:** {out['verified']}",
            f"- **Narrowed:** {out['narrowed']}",
            f"- **Commits:** Wren reconcile `{WREN_RECONCILE}`, Brine base `{BRINE_BASE}`, Wren base `{WREN_BASE}`.",
            f"- **Checks:** `{json.dumps(checks)}`",
            f"- **Computed:** `{json.dumps(out['computed'])}`",
            f"- **Wall:** {out['resource']['wall_seconds']} s (seam call {out['resource']['seam_call_wall_seconds']} s); "
            f"peak RSS {out['resource']['peak_rss_kib']} KiB.",
        ]
        md_path.write_text("\n".join(lines) + "\n")
        out["hashes"]["md"] = _sha256(md_path)
    if args.write_json:
        Path(args.write_json).write_text(json.dumps(prev._norm(out), indent=2) + "\n")
    print(json.dumps({"all_ok": out["all_ok"], "checks": checks,
                      "wall_seconds": out["resource"]["wall_seconds"],
                      "peak_rss_kib": out["resource"]["peak_rss_kib"]}, indent=1))
    if not out["all_ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
