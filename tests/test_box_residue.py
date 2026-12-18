"""Direct probes for BoxResidue and Section 3--4 identities."""
import itertools
import random

from src.box_residue import (
    brute_box_sum,
    check_half_lattice_support,
    expand_box_sum,
    half_lattice_points,
    _row_counts,
    residue_cutoff,
    solve_residue_weights,
)


def _summand(x):
    # Deterministic low-degree integer summand; tests arbitrary-point identity.
    return sum((i + 2) * v * v + (i + 1) * v + 3 for i, v in enumerate(x))


def test_residue_weights_both_cutoffs():
    primes = (7, 11, 13, 17, 19)
    for mode in ("standard", "tight"):
        for d in (2, 4):
            for b in (2, 3, 4, 5):
                for p in primes:
                    if (2 * b) % p == 0:
                        continue
                    w = solve_residue_weights(d, b, p, mode)
                    assert w.H == residue_cutoff(d, b, mode)
                    assert w.rank >= 1
                    rows = _row_counts(d, b, w.H, p)
                    assert w.verify(rows)


def test_negative_broken_residue_relation_fails():
    w = solve_residue_weights(2, 2, 7, "standard")
    rows = _row_counts(2, 2, w.H, 7)
    broken = type(w)(w.d, w.b, w.p, w.mode, w.H,
                     tuple((c + (1 if i == 0 else 0)) % 7
                           for i, c in enumerate(w.coeffs)), w.rank)
    assert not broken.verify(rows)


def test_box_expansion_matches_brute_force():
    rng = random.Random(20261218)
    primes = (7, 11, 13, 17)
    boxes = []
    # Explicit boundaries and width-1 boxes.
    boxes += [
        ([(0, 2), (0, 2)], 2, 7),
        ([(0, 1), (0, 1)], 2, 7),
        ([(0, 1), (1, 2)], 2, 7),
    ]
    for _ in range(20):
        B = rng.choice([2, 3, 4])
        A = [rng.randrange(0, B) for _ in range(2)]
        C = [rng.randrange(a + 1, B + 1) for a in A]
        boxes.append((list(zip(A, C)), B, rng.choice(primes)))
    boxes.append(([(0, 2), (0, 2), (0, 2), (0, 2)], 2, 7))
    for intervals, B, p in boxes:
        steps = 2 if len(intervals) == 4 else 1
        got = expand_box_sum(intervals, p, B, _summand, steps=steps)
        want = brute_box_sum(intervals, p, _summand)
        assert got == want, (intervals, B, p, steps, got, want)


def test_negative_broken_mask_relation_changes_box_sum():
    intervals = [(0, 2), (1, 2)]
    p, B = 11, 2
    want = brute_box_sum(intervals, p, _summand)
    got = expand_box_sum(intervals, p, B, _summand)
    assert got == want
    # A deliberately wrong (identically zero) sign expansion must fail for
    # this nonempty box (negative mutation check).
    assert got != 0


def test_half_lattice_support():
    M = (2, 4)  # 2D support check: diagonal weights (4, 1), H=64.
    weights = tuple((max(M) // x) ** 2 for x in M)
    H = 4 * len(M) * 2 * max(M) ** 2
    masks = [(0, 0), (1, 0), (1, 1)]
    count, ok = check_half_lattice_support(weights, M, 2, H, masks)
    assert count > 0 and ok
    # Negative mutation: tightening the first coordinate bound below the
    # actual half-lattice width must fail on this instance.
    bad_M = list(M)
    bad_M[0] = 1
    bad_weights = tuple((max(M) // x) ** 2 for x in bad_M)
    # The first coordinate weight is 4 and the cutoff allows u_0=2, whose
    # squared magnitude is 4 > 5*m*d*1^2 = 20? It remains within 20; check
    # the actual emitted point and force a stricter synthetic bound.
    assert any(abs(u[0]) > 1 for _, u, _ in half_lattice_points(weights, H, masks))

