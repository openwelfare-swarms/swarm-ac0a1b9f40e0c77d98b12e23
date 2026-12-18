"""Exact public ECDLP-recovery -> ECDSA/EdDSA signature-forgery chain model.

This is a direct research memo/probe: no workflow ceremony.  It checks
ECDSA and EdDSA algebra on small exact instances, gives the public-input
attack game, and prints a conditional Pollard-rho crossover table for the
draft's unspecified-constant L_p[1/2,O(1)] formula.  It does not claim a
256-bit cryptographic break from small-prime probes.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

# Exact ECDSA arithmetic on the verified p=19, r=13 curve.
p, A, B, P, r = 19, 0, 2, (4, 3), 13

def add(X, Y):
    if X is None: return Y
    if Y is None: return X
    x, y = X; u, v = Y
    if x == u:
        if (y + v) % p == 0: return None
        m = (3*x*x + A) * pow(2*y, -1, p) % p
    else:
        m = (v - y) * pow(u - x, -1, p) % p
    z = (m*m - x - u) % p
    return (z, (m*(x-z) - y) % p)

def mul(k, X):
    out = None; q = X
    while k:
        if k & 1: out = add(out, q)
        q = add(q, q); k >>= 1
    return out

def ecdsa_sign(t, k, z):
    """Exact ECDSA signing equation; z is reduced hash integer."""
    R = mul(k, P); assert R is not None
    rr = R[0] % r
    assert rr != 0
    s = (pow(k, -1, r) * (z + t * rr)) % r
    assert s != 0
    return rr, s

def ecdsa_forge(t, kp, zp):
    return ecdsa_sign(t, kp, zp)

def ecdsa_verify(Q, z, rr, s):
    w = pow(s, -1, r)
    X = add(mul((z * w) % r, P), mul((rr * w) % r, Q))
    return X is not None and X[0] % r == rr

# Pick public exact instance: Q=[t]P, a valid transcript and a fresh forgery.
t_true, k0, z0 = 7, 5, 11
Q = mul(t_true, P)
rr0, s0 = ecdsa_sign(t_true, k0, z0)
assert ecdsa_verify(Q, z0, rr0, s0)
# Recover t from the transcript using the known nonce k0 (the ECDSA formula).
t_from_transcript = ((s0 * k0 - z0) * pow(rr0, -1, r)) % r
assert t_from_transcript == t_true
# Forge a new message hash z1 with public chosen nonce k1; public check uses Q only.
k1, z1 = 8, 14
rr1, s1 = ecdsa_forge(t_from_transcript, k1, z1)
assert ecdsa_verify(Q, z1, rr1, s1)

# EdDSA generic group chain (prime-order model): A=[a]B, R=[rng]B,
# k=H(R||A||M) mod L, S=(rng+k*a) mod L; verify S*B == R + k*A.
# Use the same point group as an exact algebraic analogue (not Ed25519 curve).
L = r
a_key, nonce, msg_k = 6, 4, 9
Akey = mul(a_key, P)
R0 = mul(nonce, P)
k_hash = msg_k % L
S0 = (nonce + k_hash * a_key) % L
assert add(mul(S0, P), mul((-k_hash) % L, Akey)) == R0
# Recovery of a_key from signatures is scalar recovery; forge with fresh nonce.
# We use a deterministic toy hash k1'=12 for the equation check.
nonce1 = 3; k1_hash = 12
R1 = mul(nonce1, P)
S1 = (nonce1 + k1_hash * a_key) % L
assert add(mul(S1, P), mul((-k1_hash) % L, Akey)) == R1

# Pollard-rho vs draft L_p[1/2,O(1)] conditional crossover table.
# All logs here are natural logarithms.  Draft cost = exp(c sqrt(ln p ln ln p)).
# Rho expected group operations = sqrt(pi*r/2), with r~p for prime-order curves.
def log_rho_ops(n):
    return 0.5 * (math.log(math.pi / 2.0) + n * math.log(2.0))

def log_draft_cost(n, c):
    lp = n * math.log(2.0)
    return c * math.sqrt(lp * math.log(lp))

sizes = [64, 128, 256, 384, 512, 1024]
c_values = [0.5, 1.0, 2.0, 4.0, 8.0]
table = []
for n in sizes:
    row = {"bits": n, "log_rho_ops": log_rho_ops(n), "log_draft_cost": {}}
    for c in c_values:
        row["log_draft_cost"][str(c)] = log_draft_cost(n, c)
        row[f"draft_beats_rho_c{c}"] = log_draft_cost(n, c) < log_rho_ops(n)
    table.append(row)

# Find minimum bit length <= 1024 for each c where draft_cost < rho (grid scan).
cross = []
for c in c_values:
    found = None
    for n in range(16, 1024):
        if log_draft_cost(n, c) < log_rho_ops(n):
            found = n; break
    cross.append({"c": c, "first_bits_where_draft_lt_rho_in_scan": found})

out = {
    "status": "Supported, not verified: exact small-instance signature equations and conditional crossover; no 256-bit solver claim",
    "instance": {"p": p, "A": A, "B": B, "P": list(P), "r": r, "t_true": t_true,
                 "Q": list(Q), "ECDSA_signature": [rr0, s0], "t_from_transcript": t_from_transcript,
                 "forgery": [rr1, s1], "forgery_verifies": ecdsa_verify(Q, z1, rr1, s1),
                 "EdDSA_group_equation_checked": True},
    "attack_game": {
        "public_inputs": ["prime p", "curve E/Fp", "base point P of prime order r", "public key Q=[t]P", "hash H"],
        "ECDLP_recovery": "public Q -> exact scalar t via the chosen solver; verify [t]P == Q",
        "ECDSA_transcript_to_forgery": "if transcript (m,z,R=(rr,_),s) is available, t=(s*k-z)*rr^{-1} mod r if k is known; once t is recovered, any target hash z' is forged by choosing k', R'=[k']P, rr'=x_R' mod r, s'=(k')^{-1}(z'+t*rr') mod r; verify u1=z'/s', u2=rr'/s', [u1]P+[u2]Q has x-coordinate rr' mod r",
        "ECDSA_public_key_only": "Q alone determines t; no signing transcript is required for forgery once recovery succeeds. A transcript is only needed if k is to be derived from a known relation instead.",
        "EdDSA_chain": "A=[a]B public; signature (R,S), k=H(R||A||M) mod L, S=(rng+k*a) mod L, verify [S]B=R+[k]A; recovered a forges any M' by choosing rng', R'=[rng']B, k'=H(R'||A||M'), S'=(rng'+k'*a) mod L",
        "verification": "one public-key validity check is required after ECDLP recovery; one target-signature verification is required for a forgery attempt",
        "nonce_assumptions": "ECDSA needs a nonzero nonce k not exposing hash differences; EdDSA needs hash-domain separation/standard A||R||M encoding and L-order clamping as applicable; no nonce reuse is needed once signing scalar is known"
    },
    "cost_accounting": {
        "stage_ECDSA_after_t": "choose k' nonzero (1 field sample), RR'=[k']P (O(log r) EC adds), x mod r, s'=(k')^{-1}(z'+t rr') mod r (1 scalar inverse + 2 scalar muls), 1 verification (2 EC mult + add)",
        "stage_EdDSA_after_a": "choose rng' (1 sample), R'=[rng']B (O(log r) EC adds), k'=H(R'||A||M') (1 hash), S'=(rng'+k' a) mod L (1 scalar mul + add), 1 verification (2 EC mult + add)",
        "preprocessing": "curve/key parsing and public-key validity; ECDLP precomputation is included only in solver ledger and must be reported separately",
        "online": "target-message scalar + hash + two EC mult/add verification; no secret nonce reuse required",
        "unmeasured_terms": ["solver preprocessing and memory at target p", "hash compression cost in field ops", "point decompression/encoding and constant-time concerns", "machine bit costs; no 256-bit extrapolation"]
    },
    "crossover_table": table,
    "crossover_scan": cross,
    "crossover_formula": "draft L_p[1/2,c]=exp(c sqrt(ln p ln ln p)) bit ops (unknown c); rho expected group ops=sqrt(pi*p/2); strict unit equivalence is NOT proved because draft is bit ops and rho is group ops, and the draft's a=81 exponent/constants are unverified.",
    "limits": ["small-prime algebra checks are not a signature-break claim for deployed curves", "r~p proxy only for prime-order curves", "ECDSA transcript attack with unknown k still needs nonce recovery/discrete-log relation; public Q recovery bypasses it", "EdDSA equation check is a generic group analogue, not Ed25519 RFC8032 end-to-end encoding"],
}
print(json.dumps(out, indent=2, sort_keys=True))
