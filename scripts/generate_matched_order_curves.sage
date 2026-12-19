# Deterministic matched prime-order curve generator for s3-order-ladder.
# Runs under SageMath 10.10; prints p, r, and a random generator point.
def find(bits, offset=10^9, tries=3000):
    lo = 2^(bits-1) + offset
    p = next_prime(lo)
    for _ in range(tries):
        E = EllipticCurve(GF(p), [0, 2])
        N = E.order()
        if N.is_prime() and p.bit_length() == bits and N.bit_length() == bits:
            P = E.random_point()
            return (int(p), int(N), int(P[0]), int(P[1]))
        p = next_prime(p)
    return None
for b in [8,16,32,64,128,256]:
    print(b, find(b))
