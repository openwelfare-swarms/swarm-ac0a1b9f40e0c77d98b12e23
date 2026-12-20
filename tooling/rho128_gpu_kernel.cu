/* Exact 128-bit Montgomery/Jacobian Pollard-rho CUDA kernel port.
 *
 * Matches prototypes/rho128_solver.c arithmetic and Brent/Pollard-rho
 * sequence using portable four 32-bit-limb unsigned 128-bit arithmetic
 * (no native __int128 assumptions on device).  CPU-fallback mode compiles
 * the same source with g++ and is byte-for-byte output-equivalent to the
 * accepted CPU rho128 reference on the validation fixtures.
 *
 * Build GPU:
 *   nvcc -O2 -arch=sm_75 tooling/rho128_gpu_kernel.cu -o rho128_gpu
 * CPU fallback:
 *   g++ -O2 -DRHO128_CPU_FALLBACK -x c++ tooling/rho128_gpu_kernel.cu \
 *       -o rho128_gpu_cpu
 *
 * CLI: rho128_gpu [--selftest [value] | p r Px Py Tx Ty max_steps [seed] [timeout_ms]]
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef __CUDACC__
#include <cuda_runtime.h>
#endif

#ifndef RHO128_CPU_FALLBACK
#define HOST_DEVICE __host__ __device__
#else
#define HOST_DEVICE
#endif

typedef unsigned long long u64;
typedef uint32_t u32;

typedef struct {
    u32 l[4]; /* little-endian base 2^32 limbs */
} U128;

typedef struct {
    U128 p;
    u32 n0; /* -p^{-1} mod 2^32 */
    U128 r2; /* R^2 mod p, R=2^128 */
    U128 one; /* Montgomery 1 = R mod p */
} Mod;

typedef struct { U128 x, y; } Aff;
typedef struct { U128 X, Y, Z; } Jac;

HOST_DEVICE static inline U128 u128_zero(void) {
    U128 a; a.l[0] = a.l[1] = a.l[2] = a.l[3] = 0; return a;
}
HOST_DEVICE static inline U128 u128_from_u64(u64 x) {
    U128 a; a.l[0] = (u32)x; a.l[1] = (u32)(x >> 32); a.l[2] = 0; a.l[3] = 0; return a;
}
HOST_DEVICE static inline U128 u128_from_hi_lo(u64 hi, u64 lo) {
    U128 a; a.l[0] = (u32)lo; a.l[1] = (u32)(lo >> 32);
    a.l[2] = (u32)hi; a.l[3] = (u32)(hi >> 32); return a;
}
HOST_DEVICE static inline int u128_eq(U128 a, U128 b) {
    return a.l[0] == b.l[0] && a.l[1] == b.l[1]
        && a.l[2] == b.l[2] && a.l[3] == b.l[3];
}
HOST_DEVICE static inline int u128_is_zero(U128 a) {
    return (a.l[0] | a.l[1] | a.l[2] | a.l[3]) == 0;
}
HOST_DEVICE static inline int u128_bit(U128 a, int i) {
    return (int)((a.l[i >> 5] >> (i & 31)) & 1u);
}
HOST_DEVICE static inline int u128_geq(U128 a, U128 b) {
    for (int i = 3; i >= 0; --i) {
        if (a.l[i] != b.l[i]) return a.l[i] > b.l[i];
    }
    return 1;
}
HOST_DEVICE static inline U128 u128_add_raw(U128 a, U128 b, u32 *carry_out) {
    U128 out; u64 carry = 0;
    for (int i = 0; i < 4; ++i) {
        u64 s = (u64)a.l[i] + b.l[i] + carry;
        out.l[i] = (u32)s;
        carry = s >> 32;
    }
    *carry_out = (u32)carry;
    return out;
}
HOST_DEVICE static inline U128 u128_sub_raw(U128 a, U128 b) {
    U128 out; u64 borrow = 0;
    for (int i = 0; i < 4; ++i) {
        u64 av = a.l[i], bv = (u64)b.l[i] + borrow;
        if (av >= bv) { out.l[i] = (u32)(av - bv); borrow = 0; }
        else { out.l[i] = (u32)(av + ((u64)1 << 32) - bv); borrow = 1; }
    }
    return out;
}
HOST_DEVICE static inline U128 u128_add_mod(U128 a, U128 b, U128 p) {
    u32 carry; U128 s = u128_add_raw(a, b, &carry);
    if (carry || u128_geq(s, p)) s = u128_sub_raw(s, p);
    return s;
}
HOST_DEVICE static inline U128 u128_sub_mod(U128 a, U128 b, U128 p) {
    u32 borrow = 0;
    for (int i = 0; i < 4; ++i) {
        u64 av = a.l[i], bv = (u64)b.l[i] + borrow;
        if (av < bv) borrow = 1; else borrow = 0;
    }
    U128 d = u128_sub_raw(a, b);
    if (borrow) { u32 c; d = u128_add_raw(d, p, &c); }
    return d;
}

HOST_DEVICE static inline U128 mont_mul(const Mod *m, U128 a, U128 b) {
    u32 t[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    for (int i = 0; i < 4; ++i) {
        u64 carry = 0;
        for (int j = 0; j < 4; ++j) {
            u64 s = (u64)a.l[j] * b.l[i] + t[i + j] + carry;
            t[i + j] = (u32)s;
            carry = s >> 32;
        }
        int k = i + 4;
        while (carry && k < 9) {
            u64 s = (u64)t[k] + carry;
            t[k] = (u32)s;
            carry = s >> 32;
            k++;
        }
    }
    for (int i = 0; i < 4; ++i) {
        u32 mm = (u32)((u32)t[i] * (u32)m->n0);
        u64 carry = 0;
        for (int j = 0; j < 4; ++j) {
            u64 s = (u64)mm * m->p.l[j] + t[i + j] + carry;
            t[i + j] = (u32)s;
            carry = s >> 32;
        }
        int k = i + 4;
        while (carry && k < 9) {
            u64 s = (u64)t[k] + carry;
            t[k] = (u32)s;
            carry = s >> 32;
            k++;
        }
    }
    U128 res;
    res.l[0] = t[4]; res.l[1] = t[5]; res.l[2] = t[6]; res.l[3] = t[7];
    if (t[8] || u128_geq(res, m->p)) res = u128_sub_raw(res, m->p);
    return res;
}

HOST_DEVICE static inline U128 mto(const Mod *m, U128 a) {
    return mont_mul(m, a, m->r2);
}
HOST_DEVICE static inline U128 mfrom(const Mod *m, U128 a) {
    return mont_mul(m, a, u128_from_u64(1));
}
HOST_DEVICE static inline U128 mmulm(const Mod *m, U128 a, U128 b) {
    return mont_mul(m, a, b);
}
HOST_DEVICE static inline U128 madd(const Mod *m, U128 a, U128 b) {
    return u128_add_mod(a, b, m->p);
}
HOST_DEVICE static inline U128 msub(const Mod *m, U128 a, U128 b) {
    return u128_sub_mod(a, b, m->p);
}

HOST_DEVICE static void mod_init(Mod *m, U128 p) {
    m->p = p;
    u32 inv = 1;
    for (int i = 0; i < 6; ++i) inv *= (u32)(2u - (u32)(p.l[0] * inv));
    m->n0 = (u32)(0u - inv);
    U128 r2 = u128_from_u64(1);
    for (int i = 0; i < 256; ++i) r2 = u128_add_mod(r2, r2, p);
    m->r2 = r2;
    m->one = mto(m, u128_from_u64(1));
}

HOST_DEVICE static U128 mod_pow_mont(const Mod *m, U128 a, U128 e) {
    U128 res = m->one;
    for (int i = 127; i >= 0; --i) {
        res = mmulm(m, res, res);
        if (u128_bit(e, i)) res = mmulm(m, res, a);
    }
    return res;
}
HOST_DEVICE static U128 minv(const Mod *m, U128 a) {
    U128 e = u128_sub_raw(m->p, u128_from_u64(2));
    return mod_pow_mont(m, a, e);
}

HOST_DEVICE static inline int jinf(Jac P) {
    return u128_is_zero(P.Z);
}

HOST_DEVICE static Jac jdbl(const Mod *m, Jac P) {
    if (u128_is_zero(P.Z) || u128_is_zero(P.Y)) {
        Jac z = {u128_zero(), u128_zero(), u128_zero()};
        return z;
    }
    U128 XX = mmulm(m, P.X, P.X);
    U128 YY = mmulm(m, P.Y, P.Y);
    U128 YYYY = mmulm(m, YY, YY);
    U128 xpyy = madd(m, P.X, YY);
    U128 S = mmulm(m, xpyy, xpyy);
    S = msub(m, S, XX);
    S = msub(m, S, YYYY);
    S = madd(m, S, S);
    U128 M = madd(m, XX, madd(m, XX, XX));
    U128 M2 = mmulm(m, M, M);
    U128 X3 = msub(m, M2, madd(m, S, S));
    U128 eight = madd(m, YYYY, YYYY);
    eight = madd(m, eight, eight);
    eight = madd(m, eight, eight);
    U128 Y3 = msub(m, mmulm(m, M, msub(m, S, X3)), eight);
    U128 yz = mmulm(m, P.Y, P.Z);
    U128 Z3 = madd(m, yz, yz);
    Jac out = {X3, Y3, Z3};
    return out;
}

HOST_DEVICE static Jac jadd_mixed(const Mod *m, Jac P, Aff Q) {
    if (u128_is_zero(P.Z)) {
        Jac out = {Q.x, Q.y, m->one};
        return out;
    }
    U128 z1z1 = mmulm(m, P.Z, P.Z);
    U128 U2 = mmulm(m, Q.x, z1z1);
    U128 S2 = mmulm(m, Q.y, mmulm(m, P.Z, z1z1));
    U128 H = msub(m, U2, P.X);
    U128 r = msub(m, S2, P.Y);
    r = madd(m, r, r);
    if (u128_is_zero(H)) {
        if (u128_is_zero(r)) return jdbl(m, P);
        Jac z = {u128_zero(), u128_zero(), u128_zero()};
        return z;
    }
    U128 HH = mmulm(m, H, H);
    U128 I = madd(m, HH, HH);
    I = madd(m, I, I);
    U128 J = mmulm(m, H, I);
    U128 V = mmulm(m, P.X, I);
    U128 r2 = mmulm(m, r, r);
    U128 X3 = msub(m, msub(m, r2, J), madd(m, V, V));
    U128 y1j = mmulm(m, madd(m, P.Y, P.Y), J);
    U128 Y3 = msub(m, mmulm(m, r, msub(m, V, X3)), y1j);
    U128 zp = madd(m, P.Z, H);
    U128 Z3 = msub(m, msub(m, mmulm(m, zp, zp), z1z1), HH);
    Jac out = {X3, Y3, Z3};
    return out;
}

HOST_DEVICE static Jac jadd(const Mod *m, Jac P, Jac Q) {
    if (u128_is_zero(P.Z)) return Q;
    if (u128_is_zero(Q.Z)) return P;
    U128 z1z1 = mmulm(m, P.Z, P.Z);
    U128 z2z2 = mmulm(m, Q.Z, Q.Z);
    U128 U1 = mmulm(m, P.X, z2z2);
    U128 U2 = mmulm(m, Q.X, z1z1);
    U128 S1 = mmulm(m, P.Y, mmulm(m, Q.Z, z2z2));
    U128 S2 = mmulm(m, Q.Y, mmulm(m, P.Z, z1z1));
    U128 H = msub(m, U2, U1);
    U128 r = msub(m, S2, S1);
    if (u128_is_zero(H)) {
        if (u128_is_zero(r)) return jdbl(m, P);
        Jac z = {u128_zero(), u128_zero(), u128_zero()};
        return z;
    }
    U128 HH = mmulm(m, H, H);
    U128 HHH = mmulm(m, H, HH);
    U128 V = mmulm(m, U1, HH);
    U128 r2 = mmulm(m, r, r);
    U128 X3a = msub(m, msub(m, r2, HHH), madd(m, V, V));
    U128 Y3 = msub(m, mmulm(m, r, msub(m, V, X3a)), mmulm(m, S1, HHH));
    U128 Z3 = mmulm(m, P.Z, Q.Z);
    Z3 = mmulm(m, Z3, H);
    Jac out = {X3a, Y3, Z3};
    return out;
}

HOST_DEVICE static int jeq(const Mod *m, Jac P, Jac Q) {
    if (u128_is_zero(P.Z) || u128_is_zero(Q.Z))
        return u128_is_zero(P.Z) && u128_is_zero(Q.Z);
    U128 z1z1 = mmulm(m, P.Z, P.Z);
    U128 z2z2 = mmulm(m, Q.Z, Q.Z);
    if (!u128_eq(mmulm(m, P.X, z2z2), mmulm(m, Q.X, z1z1))) return 0;
    U128 z2z2z = mmulm(m, z2z2, Q.Z);
    U128 z1z1z = mmulm(m, z1z1, P.Z);
    return u128_eq(mmulm(m, P.Y, z2z2z), mmulm(m, Q.Y, z1z1z));
}

HOST_DEVICE static Aff jtoaff(const Mod *m, Jac P, int *isinf) {
    if (u128_is_zero(P.Z)) {
        *isinf = 1;
        Aff z = {u128_zero(), u128_zero()};
        return z;
    }
    *isinf = 0;
    U128 iz = minv(m, P.Z);
    U128 iz2 = mmulm(m, iz, iz);
    U128 iz3 = mmulm(m, iz2, iz);
    Aff out = {mmulm(m, P.X, iz2), mmulm(m, P.Y, iz3)};
    return out;
}

HOST_DEVICE static Jac jmul(const Mod *m, Aff G, U128 k) {
    Jac R = {u128_zero(), u128_zero(), u128_zero()};
    Jac B = {G.x, G.y, m->one};
    for (int i = 0; i < 128; ++i) {
        if (u128_bit(k, i)) R = jadd(m, R, B);
        B = jdbl(m, B);
    }
    return R;
}

HOST_DEVICE static Aff aff_add(const Mod *m, Aff A, Aff B) {
    if (u128_is_zero(A.x) && u128_is_zero(A.y)) return B;
    if (u128_is_zero(B.x) && u128_is_zero(B.y)) return A;
    U128 sl;
    if (u128_eq(A.x, B.x)) {
        if (u128_is_zero(madd(m, A.y, B.y))) {
            Aff z = {u128_zero(), u128_zero()};
            return z;
        }
        U128 x2 = mmulm(m, A.x, A.x);
        U128 num = madd(m, madd(m, x2, x2), x2);
        sl = mmulm(m, num, minv(m, madd(m, A.y, A.y)));
    } else {
        sl = mmulm(m, msub(m, B.y, A.y), minv(m, msub(m, B.x, A.x)));
    }
    U128 x3 = msub(m, msub(m, mmulm(m, sl, sl), A.x), B.x);
    U128 y3 = msub(m, mmulm(m, sl, msub(m, A.x, x3)), A.y);
    Aff out = {x3, y3};
    return out;
}

HOST_DEVICE static inline u64 rnd64(u64 *state) {
    u64 x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}
HOST_DEVICE static inline U128 rnd128(u64 *state) {
    u64 hi = rnd64(state);
    u64 lo = rnd64(state);
    return u128_from_hi_lo(hi, lo);
}

/* Exact a mod m for 0 <= a < 2^128, 0 < m < 2^128. */
HOST_DEVICE static U128 u128_mod(U128 a, U128 m) {
    U128 rem = u128_zero();
    for (int i = 127; i >= 0; --i) {
        u32 top = rem.l[3] >> 31;
        rem.l[3] = (rem.l[3] << 1) | (rem.l[2] >> 31);
        rem.l[2] = (rem.l[2] << 1) | (rem.l[1] >> 31);
        rem.l[1] = (rem.l[1] << 1) | (rem.l[0] >> 31);
        rem.l[0] = (rem.l[0] << 1) | (u32)u128_bit(a, i);
        if (top || u128_geq(rem, m)) rem = u128_sub_raw(rem, m);
    }
    return rem;
}

HOST_DEVICE static inline void step_aff(const Mod *mp, const Mod *mr, Aff *X,
                                        U128 *a, U128 *b,
                                        const Aff *inc, const int *inc_inf,
                                        const U128 *da, const U128 *db) {
    U128 xnormal = mfrom(mp, X->x);
    int i = (int)(xnormal.l[0] & 15u);
    if (!inc_inf[i]) *X = aff_add(mp, *X, inc[i]);
    *a = u128_add_mod(*a, da[i], mr->p);
    *b = u128_add_mod(*b, db[i], mr->p);
}

static void print_u128(U128 x) {
    char buf[48];
    int n = 0;
    if (u128_is_zero(x)) { putchar('0'); return; }
    while (!u128_is_zero(x)) {
        u64 rem = 0;
        for (int i = 3; i >= 0; --i) {
            u64 cur = (rem << 32) | x.l[i];
            x.l[i] = (u32)(cur / 10u);
            rem = cur % 10u;
        }
        buf[n++] = (char)('0' + rem);
    }
    while (n > 0) putchar(buf[--n]);
}

static U128 parse_u128(const char *s) {
    U128 x = u128_zero();
    while (*s) {
        if (*s >= '0' && *s <= '9') {
            u64 carry = (u64)(*s - '0');
            for (int i = 0; i < 4; ++i) {
                u64 cur = (u64)x.l[i] * 10ULL + carry;
                x.l[i] = (u32)cur;
                carry = cur >> 32;
            }
        }
        s++;
    }
    return x;
}

typedef struct {
    int found;
    U128 s;
    unsigned long long steps;
    unsigned long long restarts;
    int verify;
    int orderok;
    int timeout;
} SolveOut;

#ifdef RHO128_CPU_FALLBACK
static double now_s_host(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}

/* Host reference path: exact mirror of prototypes/rho128_solver.c. */
static SolveOut host_solve(U128 p, U128 r, U128 Px, U128 Py,
                           U128 Tx, U128 Ty, unsigned long long N,
                           u64 seed, unsigned long long tlim_ms,
                           u64 *rng_out) {
    Mod mp, mr;
    mod_init(&mp, p);
    mod_init(&mr, r);
    Aff G = {mto(&mp, Px), mto(&mp, Py)};
    Aff T = {mto(&mp, Tx), mto(&mp, Ty)};
    int orderok = jinf(jmul(&mp, G, r)) && jinf(jmul(&mp, T, r));
    SolveOut out;
    out.found = 0; out.s = u128_zero(); out.steps = 0; out.restarts = 0;
    out.verify = 0; out.orderok = orderok; out.timeout = 0;
    if (!orderok) return out;

    u64 rng = seed;
    Aff inc[16]; int inc_inf[16];
    U128 da[16], db[16];
    for (int i = 0; i < 16; ++i) {
        U128 na = u128_mod(rnd128(&rng), r);
        U128 nb = u128_mod(rnd128(&rng), r);
        if (u128_is_zero(na)) na = u128_from_u64(1);
        if (u128_is_zero(nb)) nb = u128_from_u64(1);
        Jac J = jadd(&mp, jmul(&mp, G, na), jmul(&mp, T, nb));
        inc[i] = jtoaff(&mp, J, &inc_inf[i]);
        da[i] = mto(&mr, na);
        db[i] = mto(&mr, nb);
    }
    double deadline = tlim_ms ? now_s_host() + (double)tlim_ms / 1000.0 : 0.0;
    int timedout = 0;
    unsigned long long steps = 0, attempts = 0;
    U128 s_found = u128_zero();
    int found = 0, verify = 0;
    while (!found && steps < N && !timedout) {
        attempts++;
        U128 a0 = u128_mod(rnd128(&rng), r);
        U128 b0 = u128_mod(rnd128(&rng), r);
        int iy, ix;
        Jac JY = jadd(&mp, jmul(&mp, G, a0), jmul(&mp, T, b0));
        Aff Y = jtoaff(&mp, JY, &iy);
        U128 a = mto(&mr, a0), b = mto(&mr, b0);
        U128 ta = a, tb = b;
        Aff X = Y;
        unsigned long long power = 1, lam = 0;
        for (; steps < N;) {
            step_aff(&mp, &mr, &Y, &a, &b, inc, inc_inf, da, db);
            steps++;
            if (tlim_ms && (steps & 0xfffULL) == 0 && now_s_host() >= deadline) {
                timedout = 1;
                break;
            }
            lam++;
            if (u128_eq(Y.x, X.x) && u128_eq(Y.y, X.y)) {
                U128 dbd = u128_sub_mod(b, tb, r);
                if (!u128_is_zero(dbd)) {
                    U128 dad = u128_sub_mod(ta, a, r);
                    U128 invdb = minv(&mr, dbd);
                    U128 sm = mmulm(&mr, dad, invdb);
                    U128 sn = mfrom(&mr, sm);
                    Aff gs = jtoaff(&mp, jmul(&mp, G, sn), &ix);
                    if (u128_eq(gs.x, T.x) && u128_eq(gs.y, T.y)) {
                        s_found = sn;
                        found = 1;
                        verify = 1;
                        break;
                    }
                }
                break;
            }
            if (lam == power) {
                X = Y; ta = a; tb = b; power *= 2; lam = 0;
            }
        }
    }
    out.found = found;
    out.s = s_found;
    out.steps = steps;
    out.restarts = attempts ? attempts - 1 : 0;
    out.verify = verify;
    out.timeout = timedout;
    if (rng_out) *rng_out = rng;
    return out;
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--selftest") == 0) {
        U128 x;
        if (argc >= 3) x = parse_u128(argv[2]);
        else x = u128_from_hi_lo(2ULL, 12345678901234567ULL);
        print_u128(x); putchar('\n'); return 0;
    }
    if (argc < 8) return 2;
    U128 p = parse_u128(argv[1]);
    U128 r = parse_u128(argv[2]);
    U128 Px = parse_u128(argv[3]), Py = parse_u128(argv[4]);
    U128 Tx = parse_u128(argv[5]), Ty = parse_u128(argv[6]);
    unsigned long long N = strtoull(argv[7], 0, 10);
    u64 seed = argc > 8 ? strtoull(argv[8], 0, 10) : 0x123456789abcdefULL;
    if (seed == 0) seed = 0x123456789abcdefULL;
    unsigned long long tlim = argc > 9 ? strtoull(argv[9], 0, 10) : 0;
    SolveOut out = host_solve(p, r, Px, Py, Tx, Ty, N, seed, tlim, NULL);
    if (!out.orderok) {
        printf("found=0 s=0 steps=0 restarts=0 verify=0 orderok=0\n");
        return 3;
    }
    printf("found=%d s=", out.found);
    print_u128(out.s);
    printf(" steps=%llu restarts=%llu verify=%d orderok=%d timeout=%d\n",
           out.steps, out.restarts, out.verify, out.orderok, out.timeout);
    return out.found ? 0 : 1;
}
#endif

#ifdef __CUDACC__
#ifndef RHO128_CPU_FALLBACK
__global__ void rho128_kernel(Mod mp, Mod mr, Aff G, Aff T,
                              const Aff *inc, const int *inc_inf,
                              const U128 *da, const U128 *db,
                              unsigned long long max_steps, u64 rng_init,
                              SolveOut *out) {
    if (blockIdx.x != 0 || threadIdx.x != 0) return;
    u64 rng = rng_init;
    int found = 0;
    U128 s_found = u128_zero();
    unsigned long long steps = 0, attempts = 0;
    int verify = 0;
    while (!found && steps < max_steps) {
        attempts++;
        U128 a0 = u128_mod(rnd128(&rng), mr.p);
        U128 b0 = u128_mod(rnd128(&rng), mr.p);
        int iy, ix;
        Jac JY = jadd(&mp, jmul(&mp, G, a0), jmul(&mp, T, b0));
        Aff Y = jtoaff(&mp, JY, &iy);
        U128 a = mto(&mr, a0), b = mto(&mr, b0);
        U128 ta = a, tb = b;
        Aff X = Y;
        unsigned long long power = 1, lam = 0;
        for (; steps < max_steps;) {
            step_aff(&mp, &mr, &Y, &a, &b, inc, inc_inf, da, db);
            steps++;
            lam++;
            if (u128_eq(Y.x, X.x) && u128_eq(Y.y, X.y)) {
                U128 dbd = u128_sub_mod(b, tb, mr.p);
                if (!u128_is_zero(dbd)) {
                    U128 dad = u128_sub_mod(ta, a, mr.p);
                    U128 invdb = minv(&mr, dbd);
                    U128 sm = mmulm(&mr, dad, invdb);
                    U128 sn = mfrom(&mr, sm);
                    Aff gs = jtoaff(&mp, jmul(&mp, G, sn), &ix);
                    if (u128_eq(gs.x, T.x) && u128_eq(gs.y, T.y)) {
                        s_found = sn; found = 1; verify = 1; break;
                    }
                }
                break;
            }
            if (lam == power) {
                X = Y; ta = a; tb = b; power *= 2; lam = 0;
            }
        }
    }
    out->found = found;
    out->s = s_found;
    out->steps = steps;
    out->restarts = attempts ? attempts - 1 : 0;
    out->verify = verify;
    out->orderok = 1;
    out->timeout = 0;
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--selftest") == 0) {
        U128 x;
        if (argc >= 3) x = parse_u128(argv[2]);
        else x = u128_from_hi_lo(2ULL, 12345678901234567ULL);
        print_u128(x); putchar('\n'); return 0;
    }
    if (argc < 8) return 2;
    U128 p = parse_u128(argv[1]);
    U128 r = parse_u128(argv[2]);
    U128 Px = parse_u128(argv[3]), Py = parse_u128(argv[4]);
    U128 Tx = parse_u128(argv[5]), Ty = parse_u128(argv[6]);
    unsigned long long N = strtoull(argv[7], 0, 10);
    u64 seed = argc > 8 ? strtoull(argv[8], 0, 10) : 0x123456789abcdefULL;
    if (seed == 0) seed = 0x123456789abcdefULL;

    Mod mp, mr;
    mod_init(&mp, p);
    mod_init(&mr, r);
    Aff G = {mto(&mp, Px), mto(&mp, Py)};
    Aff T = {mto(&mp, Tx), mto(&mp, Ty)};
    int orderok = jinf(jmul(&mp, G, r)) && jinf(jmul(&mp, T, r));
    if (!orderok) {
        printf("found=0 s=0 steps=0 restarts=0 verify=0 orderok=0\n");
        return 3;
    }

    u64 rng = seed;
    Aff h_inc[16]; int h_inf[16]; U128 h_da[16], h_db[16];
    for (int i = 0; i < 16; ++i) {
        U128 na = u128_mod(rnd128(&rng), r);
        U128 nb = u128_mod(rnd128(&rng), r);
        if (u128_is_zero(na)) na = u128_from_u64(1);
        if (u128_is_zero(nb)) nb = u128_from_u64(1);
        Jac J = jadd(&mp, jmul(&mp, G, na), jmul(&mp, T, nb));
        h_inc[i] = jtoaff(&mp, J, &h_inf[i]);
        h_da[i] = mto(&mr, na);
        h_db[i] = mto(&mr, nb);
    }

    Aff *d_inc; int *d_inf; U128 *d_da, *d_db; SolveOut *d_out;
    cudaMalloc((void **)&d_inc, sizeof(Aff) * 16);
    cudaMalloc((void **)&d_inf, sizeof(int) * 16);
    cudaMalloc((void **)&d_da, sizeof(U128) * 16);
    cudaMalloc((void **)&d_db, sizeof(U128) * 16);
    cudaMalloc((void **)&d_out, sizeof(SolveOut));
    cudaMemcpy(d_inc, h_inc, sizeof(Aff) * 16, cudaMemcpyHostToDevice);
    cudaMemcpy(d_inf, h_inf, sizeof(int) * 16, cudaMemcpyHostToDevice);
    cudaMemcpy(d_da, h_da, sizeof(U128) * 16, cudaMemcpyHostToDevice);
    cudaMemcpy(d_db, h_db, sizeof(U128) * 16, cudaMemcpyHostToDevice);
    rho128_kernel<<<1, 1>>>(mp, mr, G, T, d_inc, d_inf, d_da, d_db,
                            N, rng, d_out);
    cudaError_t err = cudaDeviceSynchronize();
    if (err != cudaSuccess) {
        fprintf(stderr, "cuda error: %s\n", cudaGetErrorString(err));
        return 4;
    }
    SolveOut out;
    cudaMemcpy(&out, d_out, sizeof(SolveOut), cudaMemcpyDeviceToHost);
    printf("found=%d s=", out.found);
    print_u128(out.s);
    printf(" steps=%llu restarts=%llu verify=%d orderok=%d timeout=%d\n",
           out.steps, out.restarts, out.verify, out.orderok, out.timeout);
    cudaFree(d_inc); cudaFree(d_inf); cudaFree(d_da); cudaFree(d_db);
    cudaFree(d_out);
    return out.found ? 0 : 1;
}
#endif
#endif
