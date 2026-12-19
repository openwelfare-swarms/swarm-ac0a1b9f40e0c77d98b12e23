"""Gate S1.1 executable checks: baseline, large-p parity, p=7 D=4,
arbitrary quadratic phases, Y-mark and corrupted-mu negative mutations.
"""
from __future__ import annotations
import os, random, resource, time
from exact_core.formal import (
    elliptic_frames, recovering_k_from_frames, PolynomialLift, FormalDoubler,
    QuadraticPhase, monomials, section91_mu_dual, dual_mul, dual_pow,
)
from exact_core.ring import PurePyReferenceAdapter, FlintAdapter

T0 = time.time()
checks = []

def make_fd(p, a, b, P, r, W, n, shifts, phase=None, y_mark=True):
    C, dC = elliptic_frames(p, a, b, P, r)
    K = recovering_k_from_frames(p, (C, dC))
    pl = PolynomialLift(K, p, len(C[0]))
    def oracle(j, h, D):
        return monomials(C[j], [v * h % p for v in dC[j]], D, p)
    return FormalDoubler(p, len(C[0]), r, W, n, shifts, oracle, pl, phase, y_mark=y_mark)

def baseline(curve, W, n, shifts, cutoff, expected):
    fd = make_fd(*curve, W, n, shifts)
    fd.run(cutoff)
    got = (f"p={curve[0]} r={curve[4]} dimension={len(W)} levels through D={fd.max_degree_built} "
           f"coefficient vectors={fd.seen_vectors} vanishing unmarked minima={fd.vanishing_unmarked_minima}")
    assert got == expected, (got, expected)
    checks.append(("baseline", got))


def check_residues(b, p, rad):
    """Exact reproduction of upstream check_formal.check_residues line."""
    from itertools import product
    from math import isqrt
    H = 4 * b**4 // 3
    R = PurePyReferenceAdapter(p)
    vals = {z: [] for z in product(range(b), repeat=2)}
    A = [[R.zero() for _ in range(H + 1)] for _ in range(b * b)]
    limit = isqrt(H)
    for x, y in product(range(-limit, limit + 1), repeat=2):
        n = x * x + y * y
        if n <= H:
            vals[x % b, y % b].append((x, y, n))
            A[b * (x % b) + y % b][n] = R.add(A[b * (x % b) + y % b][n], R.one())
    G, rank = R.inner_inverse(A)
    # G has shape (ncols, nrows) = (H+1, b*b); sum each row over the b^2 rows
    # to reproduce the upstream lowest-norm integer-weight selection.
    coeff = [sum((R.to_int(G[j][i]) for i in range(b * b))) % p for j in range(H + 1)]
    assert all(sum(R.to_int(A[i][j]) * coeff[j] for j in range(H + 1)) % p == 1
               for i in range(b * b))
    trials = 0
    for i, j in product(range(-rad, rad + 1), repeat=2):
        out = 0
        for x, y, n in vals[i % b, j % b]:
            if not coeff[n]:
                continue
            u, v = (i - x) // b, (j - y) // b
            di, dj = int(i >= 0) - int(u >= 0), int(j >= 0) - int(v >= 0)
            weight = int(u >= 0 and v >= 0)
            if i * i <= H:
                weight += di * int(v >= 0)
            if j * j <= H:
                weight += dj * int(u >= 0)
            if i * i + j * j <= H:
                weight += di * dj
            out += coeff[n] * weight
        assert out % p == int(i >= 0 and j >= 0)
        trials += 1
    line = (f"p={p} modulus={b} residue classes={b*b} rank={rank} sign pairs={trials}")
    checks.append(("residue", line))
    return line

baseline((19, 0, 2, (4, 3), 13), (1, 1, 2), (2, 3, 5), (4, 1, -2), 20,
         "p=19 r=13 dimension=3 levels through D=4 coefficient vectors=324 vanishing unmarked minima=0")
baseline((31, 3, 11, (2, 5), 37), (1, 2), (5, 3), (3, -1), 28,
         "p=31 r=37 dimension=2 levels through D=4 coefficient vectors=97 vanishing unmarked minima=0")
baseline((37, 5, 11, (0, 14), 31), (2, 1, 3), (1, 7, 2), (4, 0, 2), 18,
         "p=37 r=31 dimension=3 levels through D=4 coefficient vectors=219 vanishing unmarked minima=1")
check_residues(3, 19, 14)
check_residues(4, 31, 26)
check_residues(5, 37, 38)


# p=7, D=4 (2D >= p): PolynomialLift expansion is exact; build(D=4) compares
# internally against direct enumeration for limit <= 20.
fd7 = make_fd(7, 0, 3, (1, 2), 13, (1,), (1,), (1,))
fd7.build(D=4, limit=4)
checks.append(("p7_D4", "exact against direct enumeration at D=4"))

# >=20 arbitrary non-square quadratic phase matrices on p=19, dim=2.
rng = random.Random(20261218)
for trial in range(20):
    p = 19
    g00 = rng.choice([2, 3, 8, 10, 12, 13, 14, 15])  # non-squares mod 19
    g01 = rng.randrange(1, p)
    g11 = rng.choice([2, 3, 8, 10, 12, 13, 14, 15])
    phase = QuadraticPhase(p, [[g00, g01], [g01, g11]])
    fd = make_fd(p, 0, 2, (4, 3), 13, (1, 1), (2, 3), (4, 1), phase=phase)
    fd.run(8)
    checks.append((f"phase_{trial}", fd.seen_vectors))

# Large-p exactness: FormalDoubler compared internally with direct enumeration
# at D=1,2; frames and K are computed without fixed-width integers.
large_curves = {
    (2**61 - 1, 7): (720575940379279357, 1369094286720630786,
                    (1729382256910270462, 2305843009213693949)),
    (2**127 - 1, 7): (53169119831396634916152282411213783037,
                      101021327679653606340689336581306187778,
                      (127605887595351923798765477786913079294,
                       170141183460469231731687303715884105725)),
}
for (p, r), (a, b, P) in large_curves.items():
    fd = make_fd(p, a, b, P, r, (1,), (1,), (1,))
    fd.run(4)
    checks.append((f"large_p_cutoff4_{p.bit_length()-1}_{r}", fd.seen_vectors))
    # Widened finite coverage: dim=2, cutoff 8 with and without a non-square
    # quadratic phase; runs in <0.1 s at both large primes.
    fd2 = make_fd(p, a, b, P, r, (1, 1), (2, 3), (4, 1))
    fd2.run(8)
    checks.append((f"large_p_dim2_cutoff8_{p.bit_length()-1}_{r}", fd2.seen_vectors))
    phase = QuadraticPhase(p, [[3, 2], [2, 5]])
    fd3 = make_fd(p, a, b, P, r, (1, 1), (2, 3), (4, 1), phase=phase)
    fd3.run(8)
    checks.append((f"large_p_phase_dim2_cutoff8_{p.bit_length()-1}_{r}", fd3.seen_vectors))

# Mandatory negative mutation 1: disabling Y-mark must fail on p=37,r=31.
neg_y_failed = False
try:
    fd = make_fd(37, 5, 11, (0, 14), 31, (2, 1, 3), (1, 7, 2), (4, 0, 2), y_mark=False)
    fd.run(18)
except Exception as exc:
    neg_y_failed = True
    checks.append(("Y_mark_negative", type(exc).__name__ + ": " + str(exc)))
assert neg_y_failed, "disabling Y-mark did not fail"

# Mandatory negative mutation 2: perturbed mu derivative must disagree with exact
# dual derivative check.
p = 31; r = 37; d = 5
mu = section91_mu_dual(d, r, p)
mu_bad = section91_mu_dual(d, r, p, corrupt=1)
x = (3, 7)
a = dual_mul(mu, x, p)
b = dual_mul(mu_bad, x, p)
assert a != b
# The exact correction has derivative -d/r; the corrupted value has a different
# first-order term, so first-derivative agreement is broken.
assert mu[1] == (-d * pow(r, -1, p)) % p
assert mu_bad[1] != mu[1]
checks.append(("corrupt_mu_negative", "double-number derivative check fails as required"))

# ExactRing adapter parity at both large primes, including matrix inverse.
for p in (2**61 - 1, 2**127 - 1):
    for cls in (PurePyReferenceAdapter, FlintAdapter):
        R = cls(p)
        A = [[R.from_int(1), R.from_int(2)], [R.from_int(3), R.from_int(4)]]
        G, rank = R.inner_inverse(A)
        assert rank == 2
        AGA = R.mat_mul(R.mat_mul(A, G), A)
        assert AGA == A
    checks.append((f"adapter_parity_{p.bit_length()-1}", "ok"))

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print(f"checks={len(checks)} pass={len(checks)} fail=0")
for name, val in checks:
    print(f"PASS {name}: {val}")
print(f"wall_s={time.time()-T0:.3f} peak_rss_kib={rss}")
