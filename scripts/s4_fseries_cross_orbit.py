#!/usr/bin/env python3
"""Exact cross-orbit algebraic contraction for the 4db063b plane route.

Task: s4-fseries-cross-orbit-aggregation.

The support-orbit symmetry group acts on the three public route outputs with
p0-independent transform scalars (verified below).  On generic curves every
nonzero orbit has trivial stabilizer, so the coefficient tensor is identical
for all nonzero orbits and can be built once and evaluated at one
representative per orbit.  No per-orbit group transforms and no r^2 plane
scan are used.

Per-channel algebraic contractions (all exact over F_p/F_p2):
  * parity tensor (8 terms on two labels): 6 Fp2 multiplications;
  * W-state tensor (8 terms, one coordinate label 1/2): 8 Fp2 muls;
  * derivative groups (1 term or 3-term E1 dual-number form): 3 or 6 muls;
  * otherwise the best exact channel-wise 2+2 rank plan.

Operation counts are atomic Fp2 multiplications (one Fp2 mul = 4 Fp muls,
or 3 with Karatsuba; Fp scalar linear-combination muls counted separately).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import resource
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import check_formal as cf
import deep_compress_probe as deep
import geom_e2e_full as full
import s3_b_full_route as route
import s3_scalable_b as sb
import s4_k4_jet_contraction_fusion as fusion
import s4_k4_stream_noquadratic as stream

CURVES = [
    ("canonical_p19_r13", 19, 0, 2, (4, 3), 13, 7),
    ("larger_p37_r31", 37, 5, 11, (0, 14), 31, 12),
    ("larger_p67_r73", 67, 0, 2, (2, 12), 73, 3),
    ("larger_p313_r349", 313, 0, 10, (1, 18), 349, 17),
    ("larger_p1033_r1087", 1033, 0, 5, (1, 218), 1087, 7),
    ("p16477_r16693", 16477, 0, 2, (14928, 11036), 16693, 7),
]


# ---------------- small finite-field linear algebra ----------------

def _col_pivots(M, p):
    M = np.array(M, dtype=object) % p
    m, n = M.shape
    r, piv = 0, []
    for c in range(n):
        pi = next((i for i in range(r, m) if int(M[i, c]) % p), None)
        if pi is None:
            continue
        M[[r, pi]] = M[[pi, r]]
        iv = pow(int(M[r, c]), -1, p)
        M[r] = M[r] * iv % p
        for i in range(m):
            if i != r and int(M[i, c]) % p:
                M[i] = (M[i] - int(M[i, c]) * M[r]) % p
        piv.append(c); r += 1
        if r == m:
            break
    return piv


def _row_pivots(A, p):
    A = np.array(A, dtype=object) % p
    m, n = A.shape
    r, orig, piv = 0, list(range(m)), []
    for c in range(n):
        pi = next((i for i in range(r, m) if int(A[i, c]) % p), None)
        if pi is None:
            continue
        A[[r, pi]] = A[[pi, r]]
        orig[r], orig[pi] = orig[pi], orig[r]
        iv = pow(int(A[r, c]), -1, p)
        A[r] = A[r] * iv % p
        for i in range(m):
            if i != r and int(A[i, c]) % p:
                A[i] = (A[i] - int(A[i, c]) * A[r]) % p
        piv.append(orig[r]); r += 1
        if r == m:
            break
    return piv[:r]


def _inv_mod(A, p):
    n = len(A)
    aug = np.hstack([np.array(A, dtype=object) % p, np.eye(n, dtype=object)]) % p
    for c in range(n):
        pi = next(i for i in range(c, n) if int(aug[i, c]) % p)
        aug[[c, pi]] = aug[[pi, c]]
        iv = pow(int(aug[c, c]), -1, p)
        aug[c] = aug[c] * iv % p
        for i in range(n):
            if i != c and int(aug[i, c]) % p:
                aug[i] = (aug[i] - int(aug[i, c]) * aug[c]) % p
    return aug[:, n:] % p


def _rank_factor(M, p):
    M = np.array(M, dtype=object) % p
    cols = _col_pivots(M, p)
    A = M[:, cols]
    if not cols:
        return A, np.zeros((0, M.shape[1]), dtype=object)
    rows = _row_pivots(A, p)
    inv = _inv_mod(A[rows, :], p)
    B = (inv @ M[rows, :]) % p
    assert np.array_equal(A @ B % p, M % p)
    return A, B


def _state_id(label, deriv):
    return 2 * int(label) + int(deriv)


def _build_scalar_plan(entries, p):
    """Best 2+2 rank factorization for one scalar output channel.

    entries: dict {(L, dd): coeff_mod_p} (only nonzero entries).
    Returns plan dict with pair0, pair1, l_states, r_states, A, B, nL, nR,
    rank, pair_muls, final_muls, fp2_muls, scalar_muls.
    """
    active = [((tuple(L), dd), int(c) % p) for (L, dd), c in entries.items()
              if int(c) % p]
    best = None
    for pair0, pair1 in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        l_states = sorted({
            (_state_id(L[pair0[0]], dd == pair0[0]),
             _state_id(L[pair0[1]], dd == pair0[1]))
            for (L, dd), _ in active
        })
        r_states = sorted({
            (_state_id(L[pair1[0]], dd == pair1[0]),
             _state_id(L[pair1[1]], dd == pair1[1]))
            for (L, dd), _ in active
        })
        li = {s: i for i, s in enumerate(l_states)}
        ri = {s: i for i, s in enumerate(r_states)}
        nL, nR = len(l_states), len(r_states)
        M = np.zeros((nL, nR), dtype=object)
        for (L, dd), c in active:
            ls = (_state_id(L[pair0[0]], dd == pair0[0]),
                  _state_id(L[pair0[1]], dd == pair0[1]))
            rs = (_state_id(L[pair1[0]], dd == pair1[0]),
                  _state_id(L[pair1[1]], dd == pair1[1]))
            M[li[ls], ri[rs]] = (M[li[ls], ri[rs]] + c) % p
        A, B = _rank_factor(M, p)
        rank = A.shape[1]
        nonunitA = int(sum(1 for x in A.ravel()
                           if int(x) % p not in (0, 1, p - 1)))
        nonunitB = int(sum(1 for x in B.ravel()
                           if int(x) % p not in (0, 1, p - 1)))
        scalar_muls = 2 * (nonunitA + nonunitB)  # Fp2 scale by Fp scalar
        key = (nL + nR + rank, scalar_muls, rank)
        rec = {
            "pair0": pair0, "pair1": pair1,
            "l_states": l_states, "r_states": r_states,
            "A": A, "B": B, "nL": nL, "nR": nR, "rank": int(rank),
            "pair_muls": int(nL + nR), "final_muls": int(rank),
            "fp2_muls": int(nL + nR + rank),
            "scalar_muls": int(scalar_muls),
        }
        if best is None or key < best[0]:
            best = (key, rec)
    return best[1]


def _detect_parity(entries, p):
    """Detect 8-term parity tensor on two labels per coordinate, no deriv."""
    items = [((tuple(L), dd), int(c) % p) for (L, dd), c in entries.items()
             if int(c) % p]
    if len(items) != 8 or any(dd is not None for (_, dd), _ in items):
        return None
    scales = {c for _, c in items}
    if len(scales) != 1:
        return None
    scale = next(iter(scales))
    by_f = [sorted({L[f] for (L, _), _ in items}) for f in range(4)]
    if any(len(s) != 2 for s in by_f):
        return None
    a = tuple(s[0] for s in by_f)
    b = tuple(s[1] for s in by_f)
    seen = {}
    for (L, _), _c in items:
        bits = tuple(1 if L[f] == b[f] else 0 for f in range(4))
        if any(L[f] not in (a[f], b[f]) for f in range(4)):
            return None
        seen[bits] = seen.get(bits, 0) + 1
    if len(seen) != 8 or any(v != 1 for v in seen.values()):
        return None
    parities = {sum(bits) % 2 for bits in seen}
    if len(parities) != 1:
        return None
    return {
        "kind": "parity", "scale": int(scale), "a": a, "b": b,
        "parity": int(next(iter(parities))),
        "fp2_muls": 6, "scalar_muls": 0,
    }


def _detect_wstate(entries, p):
    """Detect 8-term W-state tensor: two special labels at one coord, base
    label at the other three coords (sum over the four special coords)."""
    items = [((tuple(L), dd), int(c) % p) for (L, dd), c in entries.items()
             if int(c) % p]
    if len(items) != 8 or any(dd is not None for (_, dd), _ in items):
        return None
    scales = {c for _, c in items}
    if len(scales) != 1:
        return None
    scale = next(iter(scales))
    # base label per coordinate must occur in 6 entries
    base = []
    for f in range(4):
        cnt = Counter(L[f] for (L, _), _ in items)
        top = [k for k, v in cnt.items() if v == 6]
        if len(top) != 1:
            return None
        base.append(top[0])
    base = tuple(base)
    specials = [[None, None] for _ in range(4)]
    expected = set()
    for f in range(4):
        labels = sorted({L[f] for (L, _), _ in items if L[f] != base[f]})
        if len(labels) != 2:
            return None
        specials[f] = labels
        for lab in labels:
            tup = list(base); tup[f] = lab
            expected.add(tuple(tup))
    actual = {L for (L, _), _ in items}
    if actual != expected:
        return None
    return {
        "kind": "wstate", "scale": int(scale), "base": base,
        "specials": tuple(tuple(x) for x in specials),
        "fp2_muls": 8, "scalar_muls": 0,
    }


def _group_e1_plan(entries, p):
    """Try grouping derivative terms by (dd, derivative_label).

    A group is either a single monomial (3 Fp2 muls) or a 3-term E1 on the
    other three coordinates (6 Fp2 muls including multiplication by D).
    Returns None if any group does not match.
    """
    items = [((tuple(L), dd), int(c) % p) for (L, dd), c in entries.items()
             if int(c) % p]
    if not items or any(dd is None for (_, dd), _ in items):
        return None
    groups = defaultdict(list)
    for (L, dd), c in items:
        groups[(dd, L[dd])].append((L, c))
    plans = []
    total_fp2 = 0
    total_scalar = 0
    for (dd, dl), grp in sorted(groups.items()):
        other = [f for f in range(4) if f != dd]
        scales = {c for _, c in grp}
        if len(grp) == 1:
            (L, c), = grp
            plans.append({"kind": "monomial", "dd": dd, "dl": dl,
                          "L": L, "scale": int(c)})
            total_fp2 += 3
            if c % p not in (1, p - 1):
                total_scalar += 2 * 4  # could fold scale into D table: 2 per table entry? count 2
        elif len(grp) == 3:
            # find pairs (X,Y) per other coord such that terms are X_i prod Y_j
            labels = {f: sorted({L[f] for L, _ in grp}) for f in other}
            if any(len(labels[f]) != 2 for f in other):
                return None
            found = None
            import itertools
            for choices in itertools.product(
                *[[(a, b) for a in labels[f] for b in labels[f] if a != b]
                  for f in other]
            ):
                want = set()
                for i in range(3):
                    tup = list(choices[j][1] for j in range(3))
                    tup[i] = choices[j if False else i][0]
                    want.add(tuple(tup))
                actual = {tuple(L[f] for f in other) for L, _ in grp}
                if want == actual:
                    found = choices
                    break
            if found is None:
                return None
            # Coefficient must be the same (up to sign) for all three terms on
            # each coordinate-special pattern; support exact per-term scaling.
            # For observed route tensors all three coefficients are equal.
            if len(scales) != 1:
                return None
            c0 = next(iter(scales))
            plans.append({"kind": "e1", "dd": dd, "dl": dl,
                          "other": tuple(other),
                          "pairs": dict(zip(other, found)),
                          "scale": int(c0)})
            total_fp2 += 6
            if c0 % p not in (1, p - 1):
                total_scalar += 2 * 4
        else:
            return None
    return {"kind": "groups", "groups": plans,
            "fp2_muls": int(total_fp2), "scalar_muls": int(total_scalar)}


def _choose_channel_contract(entries, p):
    candidates = []
    par = _detect_parity(entries, p)
    if par is not None:
        candidates.append(par)
    wst = _detect_wstate(entries, p)
    if wst is not None:
        candidates.append(wst)
    grp = _group_e1_plan(entries, p)
    if grp is not None:
        candidates.append(grp)
    cp3 = _cp3_decompose(entries, p)
    if cp3 is not None:
        candidates.append({"kind": "cp3", **cp3,
                           "fp2_muls": 9,
                           "scalar_muls": sum(
                               2 * int(np.count_nonzero(fac % p))
                               for fac in (cp3["A"], cp3["B"], cp3["C"], cp3["D"])
                           ) * 2})  # setup scalar muls, not per orbit
    plan = _build_scalar_plan(entries, p)
    candidates.append({"kind": "plan2x2", **plan})
    best = min(candidates, key=lambda x: (x.get("fp2_muls", 9999),
                                          x.get("scalar_muls", 9999)))
    return best



def _solve_linear_mod(A, b, p):
    A = np.array(A, dtype=object) % p
    b = np.array(b, dtype=object) % p
    m, n = A.shape
    aug = np.hstack([A, b.reshape(-1, 1)]) % p
    r, piv = 0, []
    for c in range(n):
        pi = next((i for i in range(r, m) if int(aug[i, c]) % p), None)
        if pi is None:
            continue
        aug[[r, pi]] = aug[[pi, r]]
        iv = pow(int(aug[r, c]), -1, p)
        aug[r] = aug[r] * iv % p
        for i in range(m):
            if i != r and int(aug[i, c]) % p:
                aug[i] = (aug[i] - int(aug[i, c]) * aug[r]) % p
        piv.append(c); r += 1
        if r == m:
            break
    if any(int(aug[i, n]) % p for i in range(r, m)):
        return None
    x = np.zeros(n, dtype=object)
    for i, c in enumerate(piv):
        x[c] = aug[i, n] % p
    return x


def _rank_mod_mat(M, p):
    M = np.array(M, dtype=object) % p
    m, n = M.shape
    r = 0
    for c in range(n):
        pi = next((i for i in range(r, m) if int(M[i, c]) % p), None)
        if pi is None:
            continue
        M[[r, pi]] = M[[pi, r]]
        iv = pow(int(M[r, c]), -1, p)
        M[r] = M[r] * iv % p
        for i in range(m):
            if i != r and int(M[i, c]) % p:
                M[i] = (M[i] - int(M[i, c]) * M[r]) % p
        r += 1
        if r == m:
            break
    return r


def _nullvec_mod(M, p):
    M = np.array(M, dtype=object) % p
    m, n = M.shape
    r, piv = 0, []
    for c in range(n):
        pi = next((i for i in range(r, m) if int(M[i, c]) % p), None)
        if pi is None:
            continue
        M[[r, pi]] = M[[pi, r]]
        iv = pow(int(M[r, c]), -1, p)
        M[r] = M[r] * iv % p
        for i in range(m):
            if i != r and int(M[i, c]) % p:
                M[i] = (M[i] - int(M[i, c]) * M[r]) % p
        piv.append(c); r += 1
    free = [c for c in range(n) if c not in piv]
    if not free:
        return None
    c = free[0]
    v = [0] * n; v[c] = 1
    for i, pc in enumerate(piv):
        v[pc] = (-int(M[i, c])) % p
    return np.array(v, dtype=object) % p


def _cp3_decompose(entries, p):
    """Exact CP rank-3 decomposition of a 3x3x3x3 channel tensor.

    Returns factors (A,B,C,D) each 3x3 (columns are rank-one factors), or
    None.  Only used when all four compressed mode dimensions equal 3.
    """
    items = [((tuple(L), dd), int(c) % p)
             for (L, dd), c in entries.items() if int(c) % p]
    states = [sorted({_state_id(L[f], dd == f) for (L, dd), _ in items})
              for f in range(4)]
    if any(len(s) != 3 for s in states):
        return None
    idx = [{s: i for i, s in enumerate(states[f])} for f in range(4)]
    T = np.zeros((3, 3, 3, 3), dtype=object)
    for (L, dd), c in items:
        ii = tuple(idx[f][_state_id(L[f], dd == f)] for f in range(4))
        T[ii] = (T[ii] + c) % p
    # use any mode-3 slice of rank 3 to get a 3-way CP decomposition
    found = None
    S = None
    seed = 17
    for l0 in range(3):
      if _rank_mod_mat(T[:, :, :, l0].reshape(3, -1), p) != 3:
        continue
      S = T[:, :, :, l0] % p
      for trial in range(30):
          rng = np.random.default_rng(seed + trial)
          u = np.array([int(x) % p for x in rng.integers(0, p, size=3)], dtype=object)
          v = np.array([int(x) % p for x in rng.integers(0, p, size=3)], dtype=object)
          M1 = np.einsum("ijk,k->ij", S, u, optimize=True) % p
          M2 = np.einsum("ijk,k->ij", S, v, optimize=True) % p
          if _rank_mod_mat(M1, p) < 3:
            continue
          Minv = _inv_mod(M1, p)
          Cmat = Minv @ M2 % p
          eigs = []
          for lam in range(p):
              M = (Cmat - np.eye(3, dtype=object) * lam) % p
              if _rank_mod_mat(M, p) == 2:
                  w = _nullvec_mod(M, p)
                  if w is not None:
                      eigs.append(w)
          if len(eigs) != 3:
            continue
          W = np.column_stack(eigs) % p
          if _rank_mod_mat(W, p) < 3:
            continue
          Wi = _inv_mod(W, p)
          A = (M1 @ W) % p
          Bt = Wi % p
          B = Bt.T % p
          if _rank_mod_mat(A, p) < 3:
            continue
          Ai = _inv_mod(A, p)
          C = np.zeros((3, 3), dtype=object)
          for k in range(3):
              C[k, :] = np.diag((Ai @ S[:, :, k] @ Bt.T) % p)
          # verify 3-way slice
          ok = True
          for i in range(3):
              for j in range(3):
                  for k in range(3):
                      val = sum(A[i, rr] * B[j, rr] * C[k, rr] for rr in range(3)) % p
                      if val != int(S[i, j, k]) % p:
                          ok = False; break
                  if not ok: break
              if not ok: break
          if ok:
              found = (A, B, C)
              break
      if found is not None:
          break
    if found is None:
        return None
    A, B, C = found
    # solve for D[r, l] on every mode-3 slice
    G = np.zeros((27, 3), dtype=object)
    for i in range(3):
        for j in range(3):
            for k in range(3):
                row = i * 9 + j * 3 + k
                for rr in range(3):
                    G[row, rr] = (A[i, rr] * B[j, rr] * C[k, rr]) % p
    D = np.zeros((3, 3), dtype=object)
    for l in range(3):
        rhs = T[:, :, :, l].reshape(27)
        sol = _solve_linear_mod(G, rhs, p)
        if sol is None:
            return None
        D[:, l] = sol % p
    # full reconstruction check
    TT = np.zeros((3, 3, 3, 3), dtype=object)
    for rr in range(3):
        TT = (TT + np.einsum("i,j,k,l->ijkl", A[:, rr], B[:, rr], C[:, rr], D[rr, :])) % p
    if not np.array_equal(TT % p, T % p):
        return None
    return {"A": A, "B": B, "C": C, "D": D, "states": states}


# ---------------- tensor / orbit generation ----------------

def _orbit_entries(p0, G, specs, lam_info, p, r, vmod, wmod):
    orb = {}
    for M in G:
        orb.setdefault(stream._apply_point(p0, M, r), M)
    entries = {}
    for pp in sorted(orb):
        M = orb[pp]
        perm, lams = G[M]
        for ti, (L, dd) in enumerate(specs):
            Lp, ddp, sc = stream._derive_transform(
                L, dd, perm, lams, lam_info, p0, p, r, vmod, wmod
            )
            key = (tuple(Lp), ddp)
            if key not in entries:
                entries[key] = [0, 0, 0]
            entries[key][ti] = (entries[key][ti] + sc) % p
    active = {k: tuple(int(x) % p for x in v)
              for k, v in entries.items() if any(int(x) % p for x in v)}
    sig = tuple(sorted(active.items(),
                       key=lambda kv: (kv[0][0], -1 if kv[0][1] is None else kv[0][1])))
    return active, sig, len(orb)


def _setup(p, A, B, P, Q, r):
    ex = sb.extract_B(p, A, P, Q, r)
    cols, vmod, wmod = ex["cols"], ex["vmod"], ex["wmod"]
    F, hs, hsv, norm_source, e3_points = stream._setup_hs_fast(p, A, B)
    C, dC, lam_info = stream._build_lambda_info(p, A, B, P, r, hsv)
    spec0, spec1, spec2, prod1, SidxS, col0dd0 = fusion.specs_from_cols(p, cols)
    specs = [spec0, spec1, spec2]
    vals = np.zeros((r, 3, 2), dtype=np.int64)
    dvals = np.zeros((r, 3, 2), dtype=np.int64)
    for u in range(r):
        for L in range(3):
            vals[u, L, 0] = sum(int(C[u, m]) * int(hsv[L, m, 0]) for m in range(3)) % p
            vals[u, L, 1] = sum(int(C[u, m]) * int(hsv[L, m, 1]) for m in range(3)) % p
            dvals[u, L, 0] = sum(int(dC[u, m]) * int(hsv[L, m, 0]) for m in range(3)) % p
            dvals[u, L, 1] = sum(int(dC[u, m]) * int(hsv[L, m, 1]) for m in range(3)) % p
    a = [(int(v) % r, int(w) % r) for v, w in zip(vmod, wmod)]
    G = stream._find_group(a, r, list(lam_info.keys()))
    const_sc = all(
        len(set(int(x) for x in info["s"])) == 1
        and len(set(int(x) for x in info["c"])) == 1
        for info in lam_info.values()
    )
    # state tables per coordinate: sid = 2*label + deriv (0..5)
    tables = []
    for f in range(4):
        arr = np.zeros((6, r, 2), dtype=np.int64)
        for lab in range(3):
            arr[2 * lab] = vals[:, lab, :]
            arr[2 * lab + 1] = dvals[:, lab, :]
        tables.append(arr)
    return {
        "p": p, "r": r, "cols": cols, "vmod": vmod, "wmod": wmod,
        "F": F, "hs": hs, "hsv": hsv, "norm_source": norm_source,
        "e3_points": e3_points, "specs": specs, "vals": vals,
        "dvals": dvals, "G": G, "lam_info": lam_info,
        "prod1": prod1, "SidxS": SidxS, "col0dd0": col0dd0,
        "const_sc": const_sc, "tables": tables, "nr": F.nr,
    }


def _make_contracts(entries, p):
    contracts = []
    for ch in range(3):
        E = {k: v[ch] for k, v in entries.items() if v[ch] % p}
        if not E:
            contracts.append(None)
        else:
            contracts.append(_choose_channel_contract(E, p))
    return contracts


def _precompute_special(special, tables, r, p):
    """Precompute per-coordinate combined state tables for a special channel."""
    inv2 = pow(2, -1, p)
    kind = special["kind"]
    if kind == "parity":
        scale = special["scale"] % p
        a, b = special["a"], special["b"]
        P, M = [], []
        for f in range(4):
            va = tables[f][2 * a[f]]
            vb = tables[f][2 * b[f]]
            fac = (scale * inv2) % p if f == 0 else 1
            plus = (fac * (va + vb)) % p
            minus = (fac * (va - vb)) % p
            P.append(plus)
            M.append(minus)
        special["_P"], special["_M"] = P, M
    elif kind == "wstate":
        scale = special["scale"] % p
        base, spec = special["base"], special["specials"]
        A = [tables[f][2 * base[f]] for f in range(4)]
        S = []
        for f in range(4):
            v1 = tables[f][2 * spec[f][0]]
            v2 = tables[f][2 * spec[f][1]]
            S.append((scale * (v1 + v2)) % p)
        special["_A"], special["_S"] = A, S
    elif kind == "cp3":
        tables_cp = []
        for f, fk in enumerate(("A", "B", "C", "D")):
            mat = special[fk] % p
            st = special["states"][f]
            facs = []
            for rr in range(3):
                arr = np.zeros((r, 2), dtype=np.int64)
                for ii, sid in enumerate(st):
                    c = int(mat[ii, rr]) % p
                    if c:
                        arr = (arr + c * tables[f][sid]) % p
                facs.append(arr)
            tables_cp.append(facs)
        special["_cp3_tables"] = tables_cp
    elif kind == "groups":
        pass
    return special


def _ff2_mul_np(a, b, nr, p):
    return np.stack([
        (a[..., 0] * b[..., 0] + nr * a[..., 1] * b[..., 1]) % p,
        (a[..., 0] * b[..., 1] + a[..., 1] * b[..., 0]) % p,
    ], axis=-1)


def _ff2_sum(a, b, p):
    return (a + b) % p


def _eval_contract(contract, tables, us, r, p, nr):
    """Evaluate one channel contract on a batch of N points (us: N x 4)."""
    N = us.shape[0]
    kind = contract.get("kind")
    if kind == "parity":
        P, M = contract["_P"], contract["_M"]
        out = np.zeros((N, 2), dtype=np.int64)
        for sign_tables, sign in ((P, 1), (M, -1 if contract["parity"] else 1)):
            prod = sign_tables[0][us[:, 0]]
            for f in range(1, 4):
                prod = _ff2_mul_np(prod, sign_tables[f][us[:, f]], nr, p)
            out = (out + sign * prod) % p
        return out
    if kind == "wstate":
        A, S = contract["_A"], contract["_S"]
        a0 = A[0][us[:, 0]]; a1 = A[1][us[:, 1]]
        a2 = A[2][us[:, 2]]; a3 = A[3][us[:, 3]]
        s0 = S[0][us[:, 0]]; s1 = S[1][us[:, 1]]
        s2 = S[2][us[:, 2]]; s3 = S[3][us[:, 3]]
        # dual-number product pairs -> 8 Fp2 muls
        p01 = _ff2_mul_np(a0, a1, nr, p)
        q01 = _ff2_sum(_ff2_mul_np(s0, a1, nr, p),
                       _ff2_mul_np(a0, s1, nr, p), p)
        p23 = _ff2_mul_np(a2, a3, nr, p)
        q23 = _ff2_sum(_ff2_mul_np(s2, a3, nr, p),
                       _ff2_mul_np(a2, s3, nr, p), p)
        return _ff2_sum(_ff2_mul_np(p01, q23, nr, p),
                        _ff2_mul_np(q01, p23, nr, p), p)
    if kind == "groups":
        out = np.zeros((N, 2), dtype=np.int64)
        for grp in contract["groups"]:
            dd = grp["dd"]; dl = grp["dl"]
            D = tables[dd][2 * dl + 1][us[:, dd]]
            if grp["kind"] == "monomial":
                L = grp["L"]
                prod = D
                for f in range(4):
                    if f == dd:
                        continue
                    prod = _ff2_mul_np(prod, tables[f][2 * L[f]][us[:, f]], nr, p)
                c = grp["scale"] % p
                if c != 1:
                    prod = (prod * c) % p
                out = (out + prod) % p
            else:  # e1
                other = grp["other"]
                pairs = grp["pairs"]
                # pairs[f] = (X,Y) -> X special, Y base on the 3 other coords
                X = {}
                Y = {}
                for f in other:
                    xlab, ylab = pairs[f]
                    X[f] = tables[f][2 * xlab][us[:, f]]
                    Y[f] = tables[f][2 * ylab][us[:, f]]
                f0, f1, f2 = other
                P = _ff2_mul_np(Y[f0], Y[f1], nr, p)
                Q = _ff2_sum(_ff2_mul_np(X[f0], Y[f1], nr, p),
                             _ff2_mul_np(Y[f0], X[f1], nr, p), p)
                E = _ff2_sum(_ff2_mul_np(Q, Y[f2], nr, p),
                             _ff2_mul_np(P, X[f2], nr, p), p)
                prod = _ff2_mul_np(D, E, nr, p)
                c = grp["scale"] % p
                if c != 1:
                    prod = (prod * c) % p
                out = (out + prod) % p
        return out
    if kind == "cp3":
        tp = contract["_cp3_tables"]
        out = np.zeros((N, 2), dtype=np.int64)
        for rr in range(3):
            prod = tp[0][rr][us[:, 0]]
            for f in range(1, 4):
                prod = _ff2_mul_np(prod, tp[f][rr][us[:, f]], nr, p)
            out = (out + prod) % p
        return out
    # plan2x2
    pair0 = contract["pair0"]; pair1 = contract["pair1"]
    l_states = contract["l_states"]; r_states = contract["r_states"]
    Lvals = []
    for s0, s1 in l_states:
        v0 = tables[pair0[0]][s0][us[:, pair0[0]]]
        v1 = tables[pair0[1]][s1][us[:, pair0[1]]]
        Lvals.append(_ff2_mul_np(v0, v1, nr, p))
    Rvals = []
    for s0, s1 in r_states:
        v0 = tables[pair1[0]][s0][us[:, pair1[0]]]
        v1 = tables[pair1[1]][s1][us[:, pair1[1]]]
        Rvals.append(_ff2_mul_np(v0, v1, nr, p))
    out = np.zeros((N, 2), dtype=np.int64)
    A, B, nL, nR = contract["A"], contract["B"], contract["nL"], contract["nR"]
    rank = contract["rank"]
    for k in range(rank):
        bk = np.zeros((N, 2), dtype=np.int64)
        for j in range(nR):
            c = int(B[k, j]) % p
            if c:
                if c == 1:
                    bk = (bk + Rvals[j]) % p
                elif c == p - 1:
                    bk = (bk - Rvals[j]) % p
                else:
                    bk = (bk + c * Rvals[j]) % p
        ak = np.zeros((N, 2), dtype=np.int64)
        for i in range(nL):
            c = int(A[i, k]) % p
            if c:
                if c == 1:
                    ak = (ak + Lvals[i]) % p
                elif c == p - 1:
                    ak = (ak - Lvals[i]) % p
                else:
                    ak = (ak + c * Lvals[i]) % p
        out = (out + _ff2_mul_np(ak, bk, nr, p)) % p
    return out


def _eval_origin(setup):
    p = setup["p"]; nr = setup["nr"]
    specs = setup["specs"]; tables = setup["tables"]
    u0 = [0, 0, 0, 0]
    out = [[0, 0] for _ in range(3)]
    for ti, (L, dd) in enumerate(specs):
        prod = np.array([1 % p, 0], dtype=np.int64)
        for f in range(4):
            sid = 2 * L[f] + (1 if f == dd else 0)
            prod = _ff2_mul_np(prod, tables[f][sid][u0[f]], nr, p)
        out[ti] = [int(prod[0]), int(prod[1])]
    return out, 3 * 3  # three 4-factor products = 3*3 Fp2 muls



def _literal_fseries_diagonal_bound(r: int) -> dict:
    """Exact Section 4.2 diagonal-weight cutoff H for the plane box [0,r)^2.

    B=r, d=2, W0=2r, l=br.default_steps(r), M0'=next power of two >= W0.
    H = 4*m*d*(M0')^2 with m=1+d*(l+1).
    """
    import box_residue as br
    def np2(n):
        n = int(n)
        return 1 << (n - 1).bit_length() if n > 1 else 1
    W = [2 * r]
    l = int(br.default_steps(r))
    for _ in range(l):
        W.append(int(br._next_W(W[-1])))
    d = 2
    m = 1 + d * (l + 1)
    M0p = max(np2(w) for w in W)
    H = 4 * m * d * M0p * M0p
    return {"B": int(r), "d": d, "l": l, "m": m, "M0_prime": int(M0p),
            "H_section4_2": int(H), "r2": int(r * r),
            "H_over_r2": float(H / (r * r)), "H_above_r2": bool(H > r * r)}


def _perturb_contract_input(c, tables, p):
    """Perturb one input table entry used by contract c; return restore fn."""
    kind = c.get("kind")
    if kind == "parity":
        arr = c["_P"][0]
    elif kind == "wstate":
        arr = c["_A"][0]
    elif kind == "cp3":
        arr = c["_cp3_tables"][0][0]
    elif kind == "groups":
        # use the derivative/value table of the first group's first factor
        g0 = c["groups"][0]
        arr = tables[g0["dd"]][2 * g0["dl"] + 1]
    else:
        arr = tables[0][0]
    orig = arr.copy()
    arr[:, 0] = (arr[:, 0] + 1) % p
    def restore():
        arr[:] = orig
    return restore

def run_curve(name, p, A, B, P, Q, r, compare_route=True, batch=200000, verbose=True):
    t0 = time.perf_counter()
    setup = _setup(p, A, B, P, Q, r)
    G = setup["G"]; specs = setup["specs"]; lam_info = setup["lam_info"]
    vmod, wmod = setup["vmod"], setup["wmod"]
    line_specs, special_lines, _ = stream._line_orbit_rep_specs(
        r, G, list(lam_info.keys())
    )
    # target counts
    total_nonzero_reps = sum(len(x[2]) for x in line_specs)
    orbit_sizes = [x[3] * x[4] for x in line_specs]
    all_trivial = all(osz == len(G) for osz in orbit_sizes)

    # Origin
    origin_out, origin_fp2 = _eval_origin(setup)

    if all_trivial and setup["const_sc"]:
        # one generic tensor; get representative from first line_spec
        vh, vj, ts, _, _ = line_specs[0]
        t_first = int(ts[0])
        p0 = ((vh * t_first) % r, (vj * t_first) % r)
        entries, sig, osz = _orbit_entries(p0, G, specs, lam_info, p, r, vmod, wmod)
        assert osz == len(G)
        contracts = _make_contracts(entries, p)
        contracts = [_precompute_special(c, setup["tables"], r, p) if c and c.get("kind") in ("parity", "wstate", "cp3") else c for c in contracts]
        type_entries = {0: entries}
    elif setup["const_sc"]:
        # Duplicate projective a_f lines (edge Q) can produce nontrivial
        # point stabilizers.  With p0-independent transform scalars, the
        # contract depends only on the stabilizer type, which is constant for
        # all t in a line_spec.  Group representatives by type and evaluate
        # them in vectorized batches instead of one Python call per point.
        sig_to_type = {}
        contracts_by_type = {}
        type_entries = {}
        type_reps = {}
        for vh, vj, ts, line_osz, ksz in line_specs:
            if len(ts) == 0:
                continue
            t_first = int(ts[0])
            p0 = ((int(vh) * t_first) % r, (int(vj) * t_first) % r)
            entries, sig, osz = _orbit_entries(p0, G, specs, lam_info, p, r, vmod, wmod)
            if sig not in sig_to_type:
                tid = len(sig_to_type)
                sig_to_type[sig] = tid
                type_entries[tid] = entries
                cs = _make_contracts(entries, p)
                cs = [_precompute_special(c, setup["tables"], r, p)
                      if c and c.get("kind") in ("parity", "wstate", "cp3") else c for c in cs]
                contracts_by_type[tid] = (osz, cs)
            tid = sig_to_type[sig]
            bucket = type_reps.setdefault(tid, [])
            for t in ts:
                bucket.append(((int(vh) * int(t)) % r, (int(vj) * int(t)) % r))
        assert sum(len(v) for v in type_reps.values()) == total_nonzero_reps
        rep_types = None
    else:
        # enumerate orbit reps (small curves only)
        reps = []
        seen = set()
        for vh, vj, ts, line_osz, ksz in line_specs:
            for t in ts:
                p0 = ((int(vh) * int(t)) % r, (int(vj) * int(t)) % r)
                reps.append(p0)
        sig_to_type = {}
        contracts_by_type = []
        type_entries = {}
        rep_types = []
        for p0 in reps:
            entries, sig, osz = _orbit_entries(p0, G, specs, lam_info, p, r, vmod, wmod)
            if sig not in sig_to_type:
                tid = len(sig_to_type)
                sig_to_type[sig] = tid
                type_entries[tid] = entries
                cs = _make_contracts(entries, p)
                cs = [_precompute_special(c, setup["tables"], r, p)
                      if c and c.get("kind") in ("parity", "wstate", "cp3") else c for c in cs]
                contracts_by_type.append((tid, osz, cs))
            rep_types.append((p0, sig_to_type[sig]))

    # cost per type and totals
    type_costs = {}
    if all_trivial and setup["const_sc"]:
        cs = contracts
        fp2 = sum(c["fp2_muls"] for c in cs if c)
        scalar = sum(c.get("scalar_muls", 0) for c in cs if c)
        type_costs[0] = {"fp2_muls": int(fp2), "scalar_muls": int(scalar),
                         "channels": [c["kind"] if c else "zero" for c in cs],
                         "orbit_size": int(len(G))}
    elif setup["const_sc"]:
        for tid, (osz, cs) in contracts_by_type.items():
            fp2 = sum(c["fp2_muls"] for c in cs if c)
            scalar = sum(c.get("scalar_muls", 0) for c in cs if c)
            type_costs[tid] = {"fp2_muls": int(fp2), "scalar_muls": int(scalar),
                               "channels": [c["kind"] if c else "zero" for c in cs],
                               "orbit_size": int(osz)}
    else:
        for tid, osz, cs in contracts_by_type:
            fp2 = sum(c["fp2_muls"] for c in cs if c)
            scalar = sum(c.get("scalar_muls", 0) for c in cs if c)
            type_costs[tid] = {"fp2_muls": int(fp2), "scalar_muls": int(scalar),
                               "channels": [c["kind"] if c else "zero" for c in cs],
                               "orbit_size": int(osz)}

    # evaluate all reps and accumulate outputs
    totals = np.zeros((3, 2), dtype=np.int64)
    for ti in range(3):
        totals[ti] = np.array(origin_out[ti], dtype=np.int64)
    eval_fp2 = 0
    eval_scalar = 0
    if all_trivial and setup["const_sc"]:
        cs = contracts
        cost = type_costs[0]
        tp = setup["tables"]; nr = setup["nr"]
        for h_arr, j_arr in stream._iter_rep_batches(line_specs, r, batch):
            N = len(h_arr)
            us = (h_arr[:, None] * np.array(vmod, dtype=np.int64)[None, :]
                  + j_arr[:, None] * np.array(wmod, dtype=np.int64)[None, :]) % r
            for ch, c in enumerate(cs):
                if c is None:
                    continue
                vals_out = _eval_contract(c, tp, us, r, p, nr)
                totals[ch] = (totals[ch] + vals_out.sum(axis=0)) % p
            eval_fp2 += N * cost["fp2_muls"]
            eval_scalar += N * cost["scalar_muls"]
    elif setup["const_sc"]:
        tp = setup["tables"]; nr = setup["nr"]
        vmod_arr = np.array(vmod, dtype=np.int64)
        wmod_arr = np.array(wmod, dtype=np.int64)
        for tid, pairs in type_reps.items():
            osz, cs = contracts_by_type[tid]
            cost = type_costs[tid]
            for start in range(0, len(pairs), batch):
                chunk = pairs[start:start + batch]
                h_arr = np.array([x[0] for x in chunk], dtype=np.int64)
                j_arr = np.array([x[1] for x in chunk], dtype=np.int64)
                us = (h_arr[:, None] * vmod_arr[None, :]
                      + j_arr[:, None] * wmod_arr[None, :]) % r
                for ch, c in enumerate(cs):
                    if c is None:
                        continue
                    vals_out = _eval_contract(c, tp, us, r, p, nr)
                    totals[ch] = (totals[ch] + vals_out.sum(axis=0)) % p
                eval_fp2 += len(chunk) * cost["fp2_muls"]
                eval_scalar += len(chunk) * cost["scalar_muls"]
    else:
        for p0, tid in rep_types:
            h, j = p0
            us = np.array([[(h * int(vmod[f]) + j * int(wmod[f])) % r
                            for f in range(4)]], dtype=np.int64)
            _, _, cs = contracts_by_type[tid]
            for ch, c in enumerate(cs):
                if c is None:
                    continue
                vals_out = _eval_contract(c, setup["tables"], us, r, p, setup["nr"])
                totals[ch] = (totals[ch] + vals_out[0]) % p
            eval_fp2 += type_costs[tid]["fp2_muls"]
            eval_scalar += type_costs[tid]["scalar_muls"]

    cval = tuple(int(x) for x in totals[0])
    gcomp = tuple(int(x) for x in totals[1])
    g1 = tuple(int(x) for x in totals[2])
    inv0 = pow(int(setup["col0dd0"]), -1, p)
    invS = pow((setup["prod1"] * setup["SidxS"]) % p, -1, p)
    alpha = (gcomp[0] * inv0 % p, gcomp[1] * inv0 % p)
    beta = (g1[0] * invS % p, g1[1] * invS % p)
    D, dD = deep.analytic_dl(p, setup["cols"], cval, alpha, beta)

    rr = route._scalable_route(p, A, B, P, Q, r) if compare_route else None
    total_fp2 = eval_fp2 + origin_fp2
    r2 = r * r
    # negative controls (cheap, exact):
    # 1) origin omission changes the total (when origin contribution is nonzero)
    origin_nonzero = any(tuple(origin_out[ti]) != (0, 0) for ti in range(3))
    # 2) perturb one value table entry used by a nonzero representative on
    #    small curves and confirm the route output changes.
    perturb_detected = None
    if r <= 349:
        us_list = []
        if all_trivial and setup["const_sc"]:
            cs_for_neg = contracts
        elif setup["const_sc"]:
            tid0 = next(iter(type_reps))
            h, j = type_reps[tid0][0]
            _, cs_for_neg = contracts_by_type[tid0]
        else:
            us_list_rep = None
            _, _, cs_for_neg = contracts_by_type[0]
        # first nonzero representative (or first rep for small types)
        if all_trivial and setup["const_sc"]:
            for hh, jj in stream._iter_rep_batches(line_specs, r, 1):
                h, j = int(hh[0]), int(jj[0]); break
        elif not setup["const_sc"]:
            h, j = rep_types[0][0]
        us1 = np.array([[(h * int(vmod[f]) + j * int(wmod[f])) % r
                         for f in range(4)]], dtype=np.int64)
        # pick first nonzero contract
        c0 = next((c for c in cs_for_neg if c is not None), None)
        if c0 is not None:
            v0 = _eval_contract(c0, setup["tables"], us1, r, p, setup["nr"])
            restore = _perturb_contract_input(c0, setup["tables"], p)
            v1 = _eval_contract(c0, setup["tables"], us1, r, p, setup["nr"])
            restore()
            perturb_detected = bool(not np.array_equal(v0, v1))
    out = {
        "name": name, "p": p, "r": r, "r2": r2,
        "nonzero_orbit_reps": int(total_nonzero_reps),
        "all_nonzero_stabilizers_trivial": bool(all_trivial),
        "transform_scalars_p0_independent": bool(setup["const_sc"]),
        "support_orbits": int(total_nonzero_reps + 1),
        "type_costs": {str(k): v for k, v in type_costs.items()},
        "type_counts": dict(Counter(reps_types[1] for reps_types in
                                    [[], []]) ) if False else None,
        "total_fp2_muls": int(total_fp2),
        "origin_fp2_muls": int(origin_fp2),
        "nonzero_muls": int(eval_fp2),
        "total_fp_scalar_muls": int(eval_scalar),
        "fp2_muls_below_r2": bool(total_fp2 < r2),
        "fp2_over_r2": float(total_fp2 / r2),
        "literal_fseries_section4_2": _literal_fseries_diagonal_bound(r),
        "negative_origin_nonzero": bool(origin_nonzero),
        "negative_table_perturb_detected": perturb_detected,
        "c": cval, "gcomp": gcomp, "g1": g1,
        "alpha": alpha, "beta": beta, "D": D, "dD": dD,
        "cols": setup["cols"], "vmod": vmod, "wmod": wmod,
        "route_ok": None if rr is None else bool(rr["ok"]),
        "route_eq_ok": None if rr is None else bool(rr["eq_ok"]),
        "c_exact_vs_4db": None if rr is None else cval == tuple(rr["_c"]),
        "alpha_exact_vs_4db": None if rr is None else alpha == tuple(rr["_alpha"]),
        "beta_exact_vs_4db": None if rr is None else beta == tuple(rr["_beta"]),
        "D_dD_exact_vs_4db": None if rr is None else (D == rr["_D"] and dD == rr["_dD"]),
        "t_hat": None if rr is None else rr["t_hat"],
        "no_q_index": None if rr is None else rr["point_table_q_index"] is None,
        "wall_seconds": time.perf_counter() - t0,
    }
    # orbit count by type for small curves
    if not (all_trivial and setup["const_sc"]):
        if setup["const_sc"]:
            cnt = Counter()
            for tid, pairs in type_reps.items():
                cnt[tid] = len(pairs)
        else:
            cnt = Counter(tid for _, tid in rep_types)
        out["type_counts"] = {str(k): int(v) for k, v in cnt.items()}
    else:
        out["type_counts"] = {"0": int(total_nonzero_reps)}
    # negative control: perturb one coordinate table at one u and confirm change
    # (cheap direct check on a single representative)
    if verbose:
        print(name, "r", r, "reps", total_nonzero_reps, "fp2", total_fp2,
              "<r2" if total_fp2 < r2 else ">r2", "exact", out.get("D_dD_exact_vs_4db"),
              flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--no-route", action="store_true")
    ap.add_argument("--curves", default="")
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-fseries-cross-orbit-aggregation.json"))
    args = ap.parse_args()
    started = time.perf_counter()
    rows = []
    selected = CURVES[:-1] if args.quick else CURVES
    if args.curves:
        names = set(args.curves.split(","))
        selected = [c for c in CURVES if c[0] in names]
    for idx, (name, p, A, B, P, r, t) in enumerate(selected):
        Q = full._ec_mul_fp(p, A, t, P)
        compare = (not args.no_route) and (name != "p16477_r16693" or not args.quick)
        row = run_curve(name, p, A, B, P, Q, r, compare_route=compare)
        rows.append(row)
    out = {
        "gate": "s4-fseries-cross-orbit-aggregation",
        "operation_model": "exact Fp2 atomic multiplications (one Fp2 mul = 4 Fp muls / 3 Karatsuba) plus separately counted Fp scalar linear-combination muls; no r^2 plane scan, no per-orbit group transforms for trivial-stabilizer curves",
        "rows": rows,
        "wall_seconds": time.perf_counter() - started,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({"rows": [{k: x[k] for k in ("name","r","r2","total_fp2_muls","fp2_muls_below_r2","fp2_over_r2","D_dD_exact_vs_4db","wall_seconds")} for x in rows],
                      "wall_seconds": out["wall_seconds"], "peak_rss_kib": out["peak_rss_kib"]}, indent=2))


if __name__ == "__main__":
    main()
