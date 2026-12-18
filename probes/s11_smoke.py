"""Minimal S1.1 regression probe after ExactRing tuple representation fix."""
from exact_core.formal import (
    elliptic_frames, recovering_k_from_frames, PolynomialLift, FormalDoubler,
    monomials,
)
from exact_core.ring import PurePyReferenceAdapter, FlintAdapter

# Direct regression for the referee finding: recovering_k_from_frames must
# consume ExactRing.inner_inverse rows (tuples), not raw ints.
p, a, b, P, r = 19, 0, 2, (4, 3), 13
C, dC = elliptic_frames(p, a, b, P, r)
K = recovering_k_from_frames(p, (C, dC))
pl = PolynomialLift(K, p, len(C[0]))

def oracle(j, h, D):
    return monomials(C[j], [v * h % p for v in dC[j]], D, p)

fd = FormalDoubler(p, len(C[0]), r, (1, 1, 2), (2, 3, 5), (4, 1, -2),
                   oracle, pl, None)
res = fd.run(20)
assert sum(len(v) for v in res.values()) == 324
assert fd.vanishing_unmarked_minima == 0

# Adapter parity and exact arbitrary-bit arithmetic.
for p0 in (2**61 - 1, 2**127 - 1):
    for adapter in (PurePyReferenceAdapter, FlintAdapter):
        R = adapter(p0)
        x, y = R.from_int(12345678901234567890), R.from_int(98765432109876543210)
        assert R.add(x, y) == R.from_int(12345678901234567890 + 98765432109876543210)
        assert R.mul(x, y) == R.from_int((12345678901234567890 * 98765432109876543210) % p0)
print('s11_smoke OK')
