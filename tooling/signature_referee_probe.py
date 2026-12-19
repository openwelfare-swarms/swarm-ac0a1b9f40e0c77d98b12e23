"""Independent exact referee probe for wren-keel 9b13e995 signature model.

No candidate code is imported. Checks ECDSA sign/verify/transcript/forgery and
EdDSA generic prime-order equation on p=19, r=13, plus exact crossover values.
"""
from __future__ import annotations
import json
import math

p, A, B, P, Q_expected, r, t = 19, 0, 2, (4, 3), (8, 1), 13, 7


def inv(a, m): return pow(a % m, -1, m)


def ec_add(X, Y):
    if X is None: return Y
    if Y is None: return X
    x, y = X; u, v = Y
    if x == u:
        if (y + v) % p == 0: return None
        m = (3 * x * x + A) * inv(2 * y, p) % p
    else:
        m = (v - y) * inv(u - x, p) % p
    z = (m * m - x - u) % p
    return (z, (m * (x - z) - y) % p)


def ec_mul(k, X):
    out, q = None, X
    while k:
        if k & 1: out = ec_add(out, q)
        q = ec_add(q, q)
        k >>= 1
    return out


def ecdsa_sign(d, k, z):
    R = ec_mul(k, P)
    rr = R[0] % r
    s = inv(k, r) * (z % r + d * rr) % r
    return rr, s


def ecdsa_verify(Y, z, rr, s):
    w = inv(s, r)
    X = ec_add(ec_mul((z % r) * w % r, P), ec_mul(rr * w % r, Y))
    return X is not None and X[0] % r == rr


def main():
    out = {}
    Y = ec_mul(t, P)
    assert Y == Q_expected and ec_mul(r, P) is None
    out["public_key"] = {"Q": list(Y), "check": True}
    # ECDSA exact transcript, transcript inversion, and forged signature.
    k0, z0 = 5, 11
    rr0, s0 = ecdsa_sign(t, k0, z0)
    assert ecdsa_verify(Y, z0, rr0, s0)
    t_rec = (s0 * k0 - z0) * inv(rr0, r) % r
    assert t_rec == t
    k1, z1 = 8, 14
    rr1, s1 = ecdsa_sign(t_rec, k1, z1)
    assert rr1 != 0 and s1 != 0 and ecdsa_verify(Y, z1, rr1, s1)
    out["ecdsa"] = {"signature": [rr0, s0], "transcript_t": t_rec,
                    "forgery": [rr1, s1], "forgery_verify": True,
                    "validity": "nonzero r,s signature; verification reduces z mod r"}
    # Check nonexistence of a nonzero-nonce edge caveat: find a k with r_s=0
    # and note the signing function rejects it; p=19/r=13 has x(R)=13 for some R?
    zero_r_ks = [k for k in range(1, r) if ec_mul(k, P) is not None and ec_mul(k, P)[0] % r == 0]
    zero_s_examples = [(k, z) for k in range(1, r) for z in (0,) if
                       (inv(k, r) * (z + t * (ec_mul(k, P)[0] % r))) % r == 0 and
                       ec_mul(k, P)[0] % r != 0]
    out["ecdsa_nonce_edges"] = {"k_with_r_s_zero": zero_r_ks,
                                "s_zero_examples_z0": zero_s_examples[:3]}
    # EdDSA generic prime-order equation: S*P = R + k*A, A=a*P.
    a_key, nonce, kh = 6, 4, 9
    Akey, R = ec_mul(a_key, P), ec_mul(nonce, P)
    S = (nonce + kh * a_key) % r
    assert ec_add(ec_mul(S, P), ec_mul((-kh) % r, Akey)) == R
    nonce1, kh1 = 3, 12
    Akey = ec_mul(a_key, P)
    R1 = ec_mul(nonce1, P)
    S1 = (nonce1 + kh1 * a_key) % r
    assert ec_add(ec_mul(S1, P), ec_mul((-kh1) % r, Akey)) == R1
    out["eddsa_generic"] = {"checked": True, "A": list(Akey),
                            "first_S": S, "forge_S": S1}
    # Exact crossover arithmetic: draft exp(c sqrt(ln p ln ln p)) vs rho sqrt(pi r/2).
    sizes = [64, 128, 256, 384, 512, 1024]
    table = []
    for n in sizes:
        lp = n * math.log(2)
        lrho = 0.5 * (math.log(math.pi / 2) + n * math.log(2))
        row = {"bits": n, "log_rho": lrho, "log_draft": {}}
        for c in (0.5, 1, 2, 4, 8):
            ld = c * math.sqrt(lp * math.log(lp))
            row["log_draft"][str(c)] = ld
            row[f"beats_{c}"] = ld < lrho
        table.append(row)
    scan = {}
    for c in (0.5, 1, 2, 4, 8):
        first = None
        for n in range(16, 1024):
            lp = n * math.log(2)
            if c * math.sqrt(lp * math.log(lp)) < 0.5 * (math.log(math.pi / 2) + n * math.log(2)):
                first = n; break
        scan[str(c)] = first
    out["crossover"] = {"scan_16_1023": scan, "table": table,
                        "unit_caveat": "draft bit ops vs rho group ops; p=2^n proxy, not a strict homogeneous comparison"}
    print(json.dumps(out, sort_keys=True))

if __name__ == "__main__":
    main()
