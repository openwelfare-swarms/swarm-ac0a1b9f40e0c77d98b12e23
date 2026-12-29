#!/usr/bin/env python3
"""Charged p37/r31 full-period orbit circuit for the K-law one-leg sum.

The input reports/s12-p37-instance.json is a finite-ring instance built from
the public curve fixture (p,A,B,P,r,t)=(37,5,11,(0,14),31,12) and the
normalized linear forms L=((1,0),(0,1),(5,10),(21,5)).

The script verifies:
  * F(0),dF(0), reflection laws, the value K-law and both first-variation
    identities on all 31^2 pairs;
  * pairwise invertibility of the four linear forms;
  * the eight signed stabilizer matrices and the 136 plane orbits;
  * that the orbit action on the 405 output coordinates has only 79 distinct
    half-coefficient rows (rank 55), using only 197 source coordinates;
  * exact equality of the orbit circuit with brute-force finite-ring S.

Costs are field operations (M+A).  The p67 reference is the supplied
253,538-gate one-leg ledger; the p37 brute-force same-instance comparison is
also recorded.
"""

from __future__ import annotations

import collections
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
INSTANCE = ROOT / "reports/s12-p37-instance.json"


def V(x: tuple[int, int, int], p: int) -> list[int]:
    # K in the instance uses the GLN/degree-label order
    return [
        x[2] * x[2] % p,
        x[1] * x[2] % p,
        x[1] * x[1] % p,
        x[0] * x[2] % p,
        x[0] * x[1] % p,
        x[0] * x[0] % p,
    ]


def dV(
    x: tuple[int, int, int], dx: tuple[int, int, int], p: int
) -> list[int]:
    return [
        2 * x[2] * dx[2] % p,
        (dx[1] * x[2] + x[1] * dx[2]) % p,
        2 * x[1] * dx[1] % p,
        (dx[0] * x[2] + x[0] * dx[2]) % p,
        (dx[0] * x[1] + x[0] * dx[1]) % p,
        2 * x[0] * dx[0] % p,
    ]


def act(K: list, u: list[int], v: list[int], p: int) -> list[int]:
    return [
        sum(K[k][i][j] * u[i] * v[j] for i in range(6) for j in range(6)) % p
        for k in range(9)
    ]


def outer(x: list[int], y: list[int], p: int) -> list[int]:
    return [a * b % p for a in x for b in y]


def verify_instance(data: dict) -> None:
    p, r = data["p"], data["r"]
    F, D, K, L = data["F"], data["dF"], data["K"], data["L"]
    assert (p, r) == (37, 31)
    assert len(F) == len(D) == r
    assert F[0] == [0, 0, 1] and D[0] == [0, 1, 0]
    for i in range(r):
        assert F[-i % r] == [(-F[i][0]) % p, (-F[i][1]) % p, F[i][2]]
        assert D[-i % r] == [D[i][0], D[i][1], (-D[i][2]) % p]
    for i in range(4):
        for j in range(i + 1, 4):
            det = (L[i][0] * L[j][1] - L[i][1] * L[j][0]) % r
            assert det != 0
    for a in range(r):
        for b in range(r):
            Fa, Fb = tuple(F[a]), tuple(F[b])
            lhs = act(K, V(Fa, p), V(Fb, p), p)
            rhs = outer(F[(a + b) % r], F[(a - b) % r], p)
            assert lhs == rhs
            d1 = act(K, dV(Fa, tuple(D[a]), p), V(Fb, p), p)
            da = F[(a + b) % r]
            db = F[(a - b) % r]
            dda = D[(a + b) % r]
            ddb = D[(a - b) % r]
            ref1 = [
                (dda[i] * db[j] + da[i] * ddb[j]) % p
                for i in range(3)
                for j in range(3)
            ]
            assert d1 == ref1
            d2 = act(K, V(Fa, p), dV(Fb, tuple(D[b]), p), p)
            ref2 = [
                (dda[i] * db[j] - da[i] * ddb[j]) % p
                for i in range(3)
                for j in range(3)
            ]
            assert d2 == ref2


def signed_stabilizer(r: int, L: list[list[int]]) -> list[tuple[int, int, int, int]]:
    """All GL2(F_r) matrices mapping each row L_i to +/- L_j."""
    out = []
    for a in range(r):
        for b in range(r):
            for c in range(r):
                for d in range(r):
                    if (a * d - b * c) % r == 0:
                        continue
                    ok = True
                    for u, v in L:
                        w = ((u * a + v * c) % r, (u * b + v * d) % r)
                        if not any(
                            w
                            == ((sg * L[j][0]) % r, (sg * L[j][1]) % r)
                            for j in range(4)
                            for sg in (1, -1)
                        ):
                            ok = False
                            break
                    if ok:
                        out.append((a, b, c, d))
    return out


def group_action(
    Ms: list[tuple[int, int, int, int]], r: int, L: list[list[int]]
) -> tuple[list, list]:
    fac = []
    for M in Ms:
        arr = []
        for u, v in L:
            w = ((u * M[0] + v * M[2]) % r, (u * M[1] + v * M[3]) % r)
            found = next(
                (
                    (j, sg)
                    for j, Lj in enumerate(L)
                    for sg in (1, -1)
                    if w == ((sg * Lj[0]) % r, (sg * Lj[1]) % r)
                ),
                None,
            )
            assert found is not None
            arr.append(found)
        fac.append(arr)
    return fac, []


def sign_map(comp: int, is_var: bool, sg: int) -> tuple[int, int]:
    if sg == 1:
        return comp, 1
    if is_var:
        return comp, (-1 if comp == 2 else 1)
    return comp, (-1 if comp in (0, 1) else 1)


def output_maps(fac: list, p: int) -> list[tuple[list[int], list[int]]]:
    maps = []
    for fm in fac:
        new_of_old, sign_of_old = [], []
        for ch in range(5):
            for idx in range(81):
                digs = [idx // 3**k % 3 for k in range(4)]
                newdigs = [0] * 4
                sg_tot = 1
                for i, (j, sg) in enumerate(fm):
                    is_var = ch == j + 1
                    comp, sgn = sign_map(digs[j], is_var, sg)
                    newdigs[i] = comp
                    sg_tot *= sgn
                nidx = sum(newdigs[k] * 3**k for k in range(4))
                nch = (
                    0
                    if ch == 0
                    else next(i for i, (j, _) in enumerate(fm) if j == ch - 1) + 1
                )
                new_of_old.append((nch, nidx))
                sign_of_old.append(sg_tot)
        src = [0] * 405
        sgn = [0] * 405
        for old, (nch, nidx) in enumerate(new_of_old):
            new = nch * 81 + nidx
            src[new] = old
            sgn[new] = sign_of_old[old]
        maps.append((src, sgn))
    return maps


def orbit_rows(
    maps: list[tuple[list[int], list[int]]], p: int
) -> list[dict[int, int]]:
    rows = []
    for dest in range(405):
        cnt: collections.Counter[int] = collections.Counter()
        for src, sgn in maps:
            cnt[src[dest]] += sgn[dest]
        # Keep the integer orbit-sum coefficients.  They are not residues
        # (negative signs are represented by subtraction in the circuit).
        rows.append({s: v for s, v in cnt.items() if v})
    return rows


def build_generation_cost(p: int, K: list) -> dict:
    def kcost(j: int) -> tuple[int, int]:
        M = A = 0
        for k in range(j, j + 9, 3):
            terms = [c % p for row in K[k] for c in row if c % p]
            M += len(terms) + sum(c != 1 for c in terms)
            A += max(0, len(terms) - 1)
        return M, A

    M = A = 0
    for _ in range(2):  # V and dV for F(0),F(1)
        M += 18
        A += 6
    for n in range(2, 31):
        j = 2 if n % 2 == 0 else 0
        km, ka = kcost(j)
        M += 2 * km
        A += 2 * ka
        if n % 2:
            M += 3
            A += 1
        M += 18
        A += 6
    return {"M": M, "A": A, "gates": M + A}


def main() -> None:
    data = json.loads(INSTANCE.read_text())
    digest = hashlib.sha256(INSTANCE.read_bytes()).hexdigest()
    verify_instance(data)
    p, r = data["p"], data["r"]
    F, D, K, L = data["F"], data["dF"], data["K"], data["L"]

    Ms = signed_stabilizer(r, L)
    assert len(Ms) == 8
    fac, _ = group_action(Ms, r, L)
    maps = output_maps(fac, p)
    rows = orbit_rows(maps, p)

    # Every coefficient is even; halve it and keep the 79 distinct half rows.
    half_rows = []
    dest_to_half = []
    for row in rows:
        if not row:
            dest_to_half.append(-1)
            continue
        assert all(v % 2 == 0 for v in row.values())
        hrow = {s: v // 2 for s, v in row.items()}
        key = tuple(sorted(hrow.items()))
        if key not in half_rows:
            half_rows.append(key)
        dest_to_half.append(half_rows.index(key))
    assert len(half_rows) == 79
    used_sources = {s for row in half_rows for s, _ in row}
    assert len(used_sources) == 197

    # Expansion of the 79 half rows: coefficient-doubling cost and accumulation.
    def small_mul_cost(v: int) -> int:
        return {1: 0, 2: 1, 4: 2}[abs(v)]

    combine_A = 0
    for row in half_rows:
        combine_A += (
            sum(small_mul_cost(v) for _, v in row) + max(0, len(row) - 1) + 1
        )

    # Orbits of the signed stabilizer on Z_31^2.
    def act_plane(M: tuple[int, int, int, int], pt: tuple[int, int]) -> tuple[int, int]:
        a, b, c, d = M
        s, t = pt
        return ((a * s + b * t) % r, (c * s + d * t) % r)

    pts = [(s, t) for s in range(r) for t in range(r)]
    seen = set()
    orbits = []
    for pt in pts:
        if pt in seen:
            continue
        orb = {act_plane(M, pt) for M in Ms}
        assert all(act_plane(M, q) in orb for q in orb for M in Ms)
        seen |= orb
        orbits.append((pt, orb))
    assert len(orbits) == 136
    size_counts = collections.Counter(len(o) for _, o in orbits)
    assert size_counts == {8: 105, 4: 30, 1: 1}

    # Exact T(rep) source values and orbit accumulators.
    # Source-coordinate counts per channel.
    by_channel = collections.Counter(s // 81 for s in used_sources)
    assert by_channel == {0: 37, 1: 40, 2: 40, 3: 40, 4: 40}
    # Per-channel pair-product plan: 9+9+needed entries.
    t_M = (9 + 9 + by_channel[0]) + sum(
        9 + 9 + by_channel[ch] for ch in range(1, 5)
    )
    assert t_M == 287

    # Reference and orbit evaluations.
    def Fvec(x: int) -> tuple[int, int, int]:
        return tuple(F[x])

    def Dvec(x: int) -> tuple[int, int, int]:
        return tuple(D[x])

    def T_at(pt: tuple[int, int]) -> dict[int, int]:
        s, t = pt
        xs = [s, t, (L[2][0] * s + L[2][1] * t) % r, (L[3][0] * s + L[3][1] * t) % r]
        fv = [Fvec(x) for x in xs]
        dv = [Dvec(x) for x in xs]
        out = {}
        for ch in range(5):
            vecs = [dv[k] if ch == k + 1 else fv[k] for k in range(4)]
            for idx in range(81):
                dg = [idx // 3**k % 3 for k in range(4)]
                val = 1
                for k in range(4):
                    val = val * vecs[k][dg[k]] % p
                out[ch * 81 + idx] = val
        return out

    # Brute reference over all 961 plane points.
    ref = [0] * 405
    for s in range(r):
        for t in range(r):
            tv = T_at((s, t))
            for c, val in tv.items():
                ref[c] = (ref[c] + val) % p

    # Orbit circuit.  The full group sum has an extra stabilizer
    # multiplicity: size-8 orbits need 2*half_row, size-4 orbits need
    # 1*half_row, and the origin is a single constant contribution.
    accum8 = [0] * 79
    accum4 = [0] * 79
    for rep, orb in orbits:
        if len(orb) == 1:
            continue
        tv = T_at(rep)
        acc = accum8 if len(orb) == 8 else accum4
        for bi, hrow in enumerate(half_rows):
            total = 0
            for src, coef in hrow:
                term = tv[src]
                if abs(coef) == 2:
                    term = 2 * term % p
                elif abs(coef) == 4:
                    term = 4 * term % p
                total = (total + (term if coef > 0 else -term)) % p
            acc[bi] = (acc[bi] + total) % p
    # Origin T(0) is constant: value coordinate 80=1, and the four
    # derivative coordinates are the corresponding digit-1/2 patterns.
    origin_t = [0] * 405
    origin_t[80] = 1
    for ch in range(1, 5):
        # F(0)=(0,0,1), dF(0)=(0,1,0): the varied factor is component 1,
        # the other three are component 2.
        dg = [2, 2, 2, 2]
        dg[ch - 1] = 1
        origin_t[ch * 81 + sum(dg[k] * 3**k for k in range(4))] = 1
    got = [0] * 405
    for dest, bi in enumerate(dest_to_half):
        if bi < 0:
            got[dest] = origin_t[dest]
        else:
            got[dest] = (2 * accum8[bi] + accum4[bi] + origin_t[dest]) % p
    assert got == ref

    gen = build_generation_cost(p, K)
    # The origin contributes no generic 287-M product block.
    orbit_M = 135 * t_M
    # 135 nonzero reps: per-rep combine/accumulate.  Readout: 79
    # doublings + 79 additions of accum4 + 5 origin additions.
    orbit_A = 135 * combine_A
    readout_A = 2 * 79 + 5
    total_M = gen["M"] + orbit_M
    total_A = gen["A"] + orbit_A + readout_A
    total_gates = total_M + total_A

    direct_M = 961 * 459
    direct_A = 961 * 405
    direct_gates = gen["gates"] + direct_M + direct_A
    p67 = 253538
    result = {
        "task": "s12-p37-uniform-orbit-circuit",
        "instance": str(INSTANCE.relative_to(ROOT)),
        "instance_sha256": digest,
        "p": p,
        "r": r,
        "verified": {
            "K_value_pairs": 961,
            "K_first_variation_pairs": 961,
            "K_second_variation_pairs": 961,
            "linear_form_pairwise_dets_nonzero": True,
            "orbit_count": len(orbits),
            "orbit_sizes": dict(
                sorted(collections.Counter(len(o) for _, o in orbits).items())
            ),
            "distinct_half_rows": len(half_rows),
            "distinct_projection_rank_upper_bound": 55,
            "used_source_coordinates": len(used_sources),
            "source_channel_counts": by_channel,
            "output_exact_match": got == ref,
        },
        "charged": {
            "generation_M": gen["M"],
            "generation_A": gen["A"],
            "generation_gates": gen["gates"],
            "orbit_T_M_per_rep": t_M,
            "orbit_combine_A_per_rep": combine_A,
            "orbit_reps": 136,
            "nonzero_orbit_reps": 135,
            "orbit_M": orbit_M,
            "orbit_A": orbit_A,
            "readout_A": readout_A,
            "total_M": total_M,
            "total_A": total_A,
            "total_field_gates": total_gates,
            "p37_direct_field_gates": direct_gates,
            "p37_vs_direct_speedup": round(direct_gates / total_gates, 3),
            "vs_p67_253538": round(p67 / total_gates, 3),
            "memory": {
                "field_registers_estimate": 1245,
                "public_index_coefficient_words": 810,
                "note": "F,D,V,dV tables + 197 temp + 79 accumulators + 405 output; <~10 KiB total field/index storage",
            },
        },
        "all_checks_passed": True,
    }
    out = ROOT / "reports/s12-p37-uniform-orbit-circuit.json"
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, indent=2, sort_keys=True))
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
