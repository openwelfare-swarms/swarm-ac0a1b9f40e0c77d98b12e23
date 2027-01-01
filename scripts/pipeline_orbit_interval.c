/*
 * Puzzle #70 interval walk with s60's 24-element endomorphism-orbit
 * canonicalization.
 *
 * The walking state stays in the secp256k1 70-bit interval:
 *
 *   tame:  X = a G,       L <= a < N
 *   wild:  X = a G + Q
 *
 * At each distinguished point the 24 orbit images
 *
 *   { +/- lambda^j mu^k : 0 <= j < 3, 0 <= k < 4 },  mu = 1 - lambda,
 *
 * are canonically ordered and the corresponding scaled scalar coefficients
 * are stored.  A tame/wild canonical collision gives the private scalar.
 *
 * This is a collision comparator, not the K-law algebraic circuit.
 */
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef unsigned __int128 u128;
typedef __int128 i128;

typedef struct { uint64_t v[4]; } Fp;
typedef struct { uint64_t v[4]; } Fn;

/* secp256k1 field modulus p = 2^256 - 2^32 - 977. */
static const Fp PMOD = {{
    0xFFFFFFFEFFFFFC2FULL,
    0xFFFFFFFFFFFFFFFFULL,
    0xFFFFFFFFFFFFFFFFULL,
    0xFFFFFFFFFFFFFFFFULL,
}};
static const uint64_t CHI = 0x1000003D1ULL;

/* secp256k1 group order. */
static const Fn NORDER = {{
    0xBFD25E8CD0364141ULL,
    0xBAAEDCE6AF48A03BULL,
    0xFFFFFFFFFFFFFFFEULL,
    0xFFFFFFFFFFFFFFFFULL,
}};

static inline int fzero(Fp a) {
    return !(a.v[0] | a.v[1] | a.v[2] | a.v[3]);
}
static inline int feq(Fp a, Fp b) {
    return a.v[0] == b.v[0] && a.v[1] == b.v[1] &&
           a.v[2] == b.v[2] && a.v[3] == b.v[3];
}
static inline int fcmp(Fp a, Fp b) {
    for (int i = 3; i >= 0; i--) {
        if (a.v[i] > b.v[i]) return 1;
        if (a.v[i] < b.v[i]) return -1;
    }
    return 0;
}
static inline Fp fu(uint64_t x) {
    Fp r = {{x, 0, 0, 0}};
    return r;
}
static inline Fp fone(void) { return fu(1); }
static int fge(Fp a) {
    for (int i = 3; i >= 0; i--) {
        if (a.v[i] > PMOD.v[i]) return 1;
        if (a.v[i] < PMOD.v[i]) return 0;
    }
    return 1;
}
static void fsubp(Fp *a) {
    uint64_t br = 0;
    for (int i = 0; i < 4; i++) {
        u128 x = (u128)a->v[i] - PMOD.v[i] - br;
        a->v[i] = (uint64_t)x;
        br = (x >> 127) & 1;
    }
}
static Fp fadd(Fp a, Fp b) {
    Fp r;
    u128 c = 0;
    for (int i = 0; i < 4; i++) {
        u128 x = (u128)a.v[i] + b.v[i] + c;
        r.v[i] = (uint64_t)x;
        c = x >> 64;
    }
    if (c || fge(r)) fsubp(&r);
    return r;
}
static Fp fsub(Fp a, Fp b) {
    Fp r;
    u128 br = 0;
    for (int i = 0; i < 4; i++) {
        u128 x = (u128)a.v[i] - b.v[i] - br;
        r.v[i] = (uint64_t)x;
        br = (x >> 127) & 1;
    }
    if (br) {
        u128 c = 0;
        for (int i = 0; i < 4; i++) {
            u128 x = (u128)r.v[i] + PMOD.v[i] + c;
            r.v[i] = (uint64_t)x;
            c = x >> 64;
        }
    }
    return r;
}
static Fp fneg(Fp a) {
    if (fzero(a)) return a;
    return fsub(fu(0), a);
}
static Fp fmul(Fp a, Fp b) {
    uint64_t r[8] = {0};
    for (int i = 0; i < 4; i++) {
        u128 c = 0;
        for (int j = 0; j < 4; j++) {
            u128 x = (u128)a.v[i] * b.v[j] + r[i + j] + c;
            r[i + j] = (uint64_t)x;
            c = x >> 64;
        }
        int k = i + 4;
        while (c) {
            u128 x = (u128)r[k] + c;
            r[k] = (uint64_t)x;
            c = x >> 64;
            k++;
        }
    }
    uint64_t s[5] = {r[0], r[1], r[2], r[3], 0}, prod[5];
    u128 c = 0;
    for (int i = 0; i < 4; i++) {
        u128 x = (u128)r[4 + i] * CHI + c;
        prod[i] = (uint64_t)x;
        c = x >> 64;
    }
    prod[4] = (uint64_t)c;
    u128 acc = 0;
    for (int i = 0; i < 5; i++) {
        u128 x = (u128)s[i] + prod[i] + acc;
        s[i] = (uint64_t)x;
        acc = x >> 64;
    }
    while (s[4]) {
        uint64_t top = s[4];
        s[4] = 0;
        u128 x = (u128)top * CHI;
        uint64_t lo = (uint64_t)x, hi = (uint64_t)(x >> 64);
        x = (u128)s[0] + lo;
        s[0] = (uint64_t)x;
        uint64_t cc = x >> 64;
        x = (u128)s[1] + hi + cc;
        s[1] = (uint64_t)x;
        cc = x >> 64;
        x = (u128)s[2] + cc;
        s[2] = (uint64_t)x;
        cc = x >> 64;
        x = (u128)s[3] + cc;
        s[3] = (uint64_t)x;
        s[4] = (uint64_t)(x >> 64);
    }
    Fp out = {{s[0], s[1], s[2], s[3]}};
    while (fge(out)) fsubp(&out);
    return out;
}
static inline Fp fsqr(Fp a) { return fmul(a, a); }
static Fp finv(Fp a) {
    Fp res = fone(), base = a;
    static const Fp E = {{
        0xFFFFFFFEFFFFFC2DULL,
        0xFFFFFFFFFFFFFFFFULL,
        0xFFFFFFFFFFFFFFFFULL,
        0xFFFFFFFFFFFFFFFFULL,
    }};
    for (int bit = 255; bit >= 0; bit--) {
        res = fsqr(res);
        if ((E.v[bit >> 6] >> (bit & 63)) & 1) res = fmul(res, base);
    }
    return res;
}

/* The cube-root automorphism beta and its matching scalar lambda. */
static const Fp BETA = {{
    0xC1396C28719501EEULL,
    0x9CF0497512F58995ULL,
    0x6E64479EAC3434E9ULL,
    0x7AE96A2B657C0710ULL,
}};
static const Fn LAMBDA = {{
    0xDF02967C1B23BD72ULL,
    0x122E22EA20816678ULL,
    0xA5261C028812645AULL,
    0x5363AD4CC05C30E0ULL,
}};
static Fn MU;

/* Scalar arithmetic modulo the secp256k1 group order. */
static inline int fneq(Fn a, Fn b) {
    return a.v[0] == b.v[0] && a.v[1] == b.v[1] &&
           a.v[2] == b.v[2] && a.v[3] == b.v[3];
}
static inline Fn fn_zero(void) {
    Fn r = {{0, 0, 0, 0}};
    return r;
}
static inline Fn fn_one(void) {
    Fn r = {{1, 0, 0, 0}};
    return r;
}
static int fnge(Fn a) {
    for (int i = 3; i >= 0; i--) {
        if (a.v[i] > NORDER.v[i]) return 1;
        if (a.v[i] < NORDER.v[i]) return 0;
    }
    return 1;
}
static void fnsubp(Fn *a) {
    uint64_t br = 0;
    for (int i = 0; i < 4; i++) {
        u128 x = (u128)a->v[i] - NORDER.v[i] - br;
        a->v[i] = (uint64_t)x;
        br = (x >> 127) & 1;
    }
}
static Fn fn_add(Fn a, Fn b) {
    Fn r;
    u128 c = 0;
    for (int i = 0; i < 4; i++) {
        u128 x = (u128)a.v[i] + b.v[i] + c;
        r.v[i] = (uint64_t)x;
        c = x >> 64;
    }
    if (c || fnge(r)) fnsubp(&r);
    return r;
}
static Fn fn_sub(Fn a, Fn b) {
    Fn r;
    u128 br = 0;
    for (int i = 0; i < 4; i++) {
        u128 x = (u128)a.v[i] - b.v[i] - br;
        r.v[i] = (uint64_t)x;
        br = (x >> 127) & 1;
    }
    if (br) {
        u128 c = 0;
        for (int i = 0; i < 4; i++) {
            u128 x = (u128)r.v[i] + NORDER.v[i] + c;
            r.v[i] = (uint64_t)x;
            c = x >> 64;
        }
    }
    return r;
}
static Fn fn_from_u128(u128 x) {
    Fn r = {{(uint64_t)x, (uint64_t)(x >> 64), 0, 0}};
    return r;
}
static Fn fn_mul(Fn a, Fn b) {
    Fn r = fn_zero(), base = a;
    for (int bit = 0; bit < 256; bit++) {
        if ((b.v[bit >> 6] >> (bit & 63)) & 1) r = fn_add(r, base);
        base = fn_add(base, base);
    }
    return r;
}
static Fn fn_pow(Fn a, Fn e) {
    Fn r = fn_one();
    for (int bit = 0; bit < 256; bit++) {
        if ((e.v[bit >> 6] >> (bit & 63)) & 1) r = fn_mul(r, a);
        a = fn_mul(a, a);
    }
    return r;
}
static Fn fn_inv(Fn a) {
    Fn e = fn_sub(NORDER, (Fn){{2, 0, 0, 0}});
    return fn_pow(a, e);
}

typedef struct { Fp x, y; } Aff;
typedef struct { Fp X, Y, Z; } Jac;

static Aff fadd_aff(Aff a, Aff b) {
    if (fzero(a.x) && fzero(a.y)) return b;
    if (fzero(b.x) && fzero(b.y)) return a;
    if (feq(a.x, b.x)) {
        if (fzero(fadd(a.y, b.y))) return (Aff){fu(0), fu(0)};
        Fp m = fmul(fmul(fmul(fu(3), fsqr(a.x)), finv(fadd(a.y, a.y))), fone());
        Fp x3 = fsub(fsub(fsqr(m), a.x), a.x);
        Fp y3 = fsub(fmul(m, fsub(a.x, x3)), a.y);
        return (Aff){x3, y3};
    }
    Fp m = fmul(fsub(b.y, a.y), finv(fsub(b.x, a.x)));
    Fp x3 = fsub(fsub(fsqr(m), a.x), b.x);
    Fp y3 = fsub(fmul(m, fsub(a.x, x3)), a.y);
    return (Aff){x3, y3};
}
static Aff faff_mul256(Aff a, Fn k) {
    Aff r = {fu(0), fu(0)};
    for (int bit = 0; bit < 256; bit++) {
        if ((k.v[bit >> 6] >> (bit & 63)) & 1) r = fadd_aff(r, a);
        a = fadd_aff(a, a);
    }
    return r;
}

static inline int jinf(Jac a) { return fzero(a.Z); }
static inline Jac jfrom(Aff a) { return (Jac){a.x, a.y, fone()}; }
static Aff jaff(Jac a) {
    if (jinf(a)) return (Aff){fu(0), fu(0)};
    Fp iz = finv(a.Z), z2 = fsqr(iz);
    return (Aff){fmul(a.X, z2), fmul(a.Y, fmul(z2, iz))};
}
static Jac jdbl(Jac a) {
    if (jinf(a)) return a;
    Fp y2 = fsqr(a.Y), y4 = fsqr(y2);
    Fp s = fmul(fadd(fadd(y2, y2), fadd(y2, y2)), a.X);
    Fp x2 = fsqr(a.X), m = fadd(fadd(x2, x2), x2);
    Fp x3 = fsub(fsqr(m), fadd(s, s));
    Fp e = fadd(fadd(y4, y4), fadd(y4, y4));
    e = fadd(e, e);
    Fp y3 = fsub(fmul(m, fsub(s, x3)), e);
    Fp z3 = fmul(fadd(a.Y, a.Y), a.Z);
    return (Jac){x3, y3, z3};
}
static Jac jadd_aff(Jac a, Aff b) {
    if (jinf(a)) return jfrom(b);
    Fp z1z1 = fsqr(a.Z), u2 = fmul(b.x, z1z1);
    Fp s2 = fmul(b.y, fmul(a.Z, z1z1));
    Fp h = fsub(u2, a.X), r = fsub(s2, a.Y);
    if (fzero(h)) {
        if (fzero(r)) return jdbl(a);
        return (Jac){fu(0), fu(0), fu(0)};
    }
    Fp hh = fsqr(h), hhh = fmul(h, hh), v = fmul(a.X, hh);
    Fp x3 = fsub(fsub(fsqr(r), hhh), fadd(v, v));
    Fp y3 = fsub(fmul(r, fsub(v, x3)), fmul(a.Y, hhh));
    Fp z3 = fmul(a.Z, h);
    return (Jac){x3, y3, z3};
}
static Jac jac_add(Jac a, Jac b) {
    if (jinf(a)) return b;
    if (jinf(b)) return a;
    Fp z1z1 = fsqr(a.Z), z2z2 = fsqr(b.Z);
    Fp u1 = fmul(a.X, z2z2), u2 = fmul(b.X, z1z1);
    Fp s1 = fmul(a.Y, fmul(b.Z, z2z2));
    Fp s2 = fmul(b.Y, fmul(a.Z, z1z1));
    Fp h = fsub(u2, u1), r = fsub(s2, s1);
    if (fzero(h)) {
        if (!fzero(r)) return (Jac){fu(0), fu(0), fu(0)};
        return jdbl(a);
    }
    Fp hh = fsqr(h), hhh = fmul(h, hh), v = fmul(u1, hh);
    Fp x3 = fsub(fsub(fsqr(r), hhh), fadd(v, v));
    Fp y3 = fsub(fmul(r, fsub(v, x3)), fmul(s1, hhh));
    Fp z3 = fmul(fmul(a.Z, b.Z), h);
    return (Jac){x3, y3, z3};
}

static Aff G, Q;
static Aff GB[70];
static u128 LVAL, NVAL, WIDTH;
static Fn ORBIT_FACTOR[24];

static Jac jmul_known(u128 k) {
    Jac r = {fu(0), fu(0), fu(0)};
    for (int i = 0; i < 70; i++)
        if ((k >> i) & 1) r = jadd_aff(r, GB[i]);
    return r;
}
static Aff jmulG_aff(u128 k) { return jaff(jmul_known(k)); }
static Jac jQplus(u128 k) {
    Jac r = jfrom(Q);
    for (int i = 0; i < 70; i++)
        if ((k >> i) & 1) r = jadd_aff(r, GB[i]);
    return r;
}

static void init_constants(void) {
    MU = fn_sub(fn_one(), LAMBDA);
    Fn lam[3], mu[4];
    lam[0] = fn_one();
    lam[1] = LAMBDA;
    lam[2] = fn_mul(LAMBDA, LAMBDA);
    mu[0] = fn_one();
    for (int k = 1; k < 4; k++) mu[k] = fn_mul(mu[k - 1], MU);
    int at = 0;
    for (int k = 0; k < 4; k++) {
        for (int j = 0; j < 3; j++) {
            Fn pos = fn_mul(lam[j], mu[k]);
            Fn neg = fn_sub(fn_zero(), pos);
            ORBIT_FACTOR[at++] = pos;
            ORBIT_FACTOR[at++] = neg;
        }
    }
}

static int orbit_factors_distinct(void) {
    for (int i = 0; i < 24; i++)
        for (int j = i + 1; j < 24; j++)
            if (fneq(ORBIT_FACTOR[i], ORBIT_FACTOR[j])) return 0;
    return 1;
}

/* Canonicalize an affine point under { +/-lambda^j mu^k }. */
static void canonicalize_orbit(
    Fp x, Fp y, Fp *cx, Fp *cy, Fn *factor) {
    Aff pk = {x, y};
    Fp best_x = fu(0), best_y = fu(0);
    int best = -1, at = 0;
    for (int k = 0; k < 4; k++) {
        Fp xj = pk.x;
        for (int j = 0; j < 3; j++) {
            Fp yp = pk.y, yn = fneg(pk.y);
            if (best < 0 || fcmp(xj, best_x) < 0 ||
                (fcmp(xj, best_x) == 0 && fcmp(yp, best_y) < 0)) {
                best_x = xj;
                best_y = yp;
                best = at;
            }
            at++;
            if (best < 0 || fcmp(xj, best_x) < 0 ||
                (fcmp(xj, best_x) == 0 && fcmp(yn, best_y) < 0)) {
                best_x = xj;
                best_y = yn;
                best = at;
            }
            at++;
            xj = fmul(xj, BETA);
        }
        if (k < 3) {
            Aff neg_phi = {fmul(pk.x, BETA), fneg(pk.y)};
            pk = fadd_aff(pk, neg_phi);
        }
    }
    *cx = best_x;
    *cy = best_y;
    *factor = ORBIT_FACTOR[best];
}

/* Canonicalize from the four already-affine mu^k images. */
static void canonicalize_images(
    const Fp xs[4], const Fp ys[4], Fp *cx, Fp *cy, Fn *factor) {
    Fp best_x = fu(0), best_y = fu(0);
    int best = -1, at = 0;
    for (int k = 0; k < 4; k++) {
        Fp xj = xs[k];
        for (int j = 0; j < 3; j++) {
            Fp yp = ys[k], yn = fneg(ys[k]);
            if (best < 0 || fcmp(xj, best_x) < 0 ||
                (fcmp(xj, best_x) == 0 && fcmp(yp, best_y) < 0)) {
                best_x = xj;
                best_y = yp;
                best = at;
            }
            at++;
            if (best < 0 || fcmp(xj, best_x) < 0 ||
                (fcmp(xj, best_x) == 0 && fcmp(yn, best_y) < 0)) {
                best_x = xj;
                best_y = yn;
                best = at;
            }
            at++;
            xj = fmul(xj, BETA);
        }
    }
    *cx = best_x;
    *cy = best_y;
    *factor = ORBIT_FACTOR[best];
}

static uint64_t now_ns(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (uint64_t)t.tv_sec * 1000000000ULL + t.tv_nsec;
}

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}
static uint64_t hash_point(Fp x, Fp y) {
    uint64_t h = 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        h ^= mix64(x.v[i] + 0x9e3779b97f4a7c15ULL * (uint64_t)(i + 1));
        h = (h << 17) | (h >> 47);
        h ^= mix64(y.v[i] + 0xbf58476d1ce4e5b9ULL * (uint64_t)(i + 1));
    }
    return h;
}

#define NW 256
#define NTHREAD 8
#define NDIR 1024
#define DPBITS 16
#define TABBITS 21
#define TSIZE (1ULL << TABBITS)

typedef struct {
    Fp x, y;
    Fn A, B;
    uint8_t typ, used;
} Entry;
static Entry *table;
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
static volatile int found = 0;
static volatile uint64_t dps_seen = 0, orbit_hits = 0, rejected = 0;
static volatile uint64_t live_steps[8], live_table_used = 0;
static volatile int monitor_stop = 0;
static u128 found_t = 0;

static uint64_t rng_state[64];
static u128 rnd128(int id) {
    uint64_t a = rng_state[id];
    a ^= a << 13;
    a ^= a >> 7;
    a ^= a << 17;
    rng_state[id] = a;
    uint64_t b = (uint64_t)(a * 0x9e3779b97f4a7c15ULL);
    b ^= b << 13;
    b ^= b >> 7;
    b ^= b << 17;
    return ((u128)b << 64) | a;
}

static uint64_t jumps[NDIR];
static Aff jpts[NDIR];

typedef struct { int id; double deadline; uint64_t steps; } Arg;

static void init_walk(
    Jac *X, u128 *ra, uint8_t *ty, int id) {
    *ty = (uint8_t)(rnd128(id) & 1);
    u128 s = rnd128(id) % WIDTH;
    if (*ty == 0) {
        *X = jmul_known(LVAL + s);
        *ra = LVAL + s;
    } else {
        *X = jQplus(s);
        *ra = s;
    }
}

static void batch_aff_add(
    const Aff *a, const Aff *b, Aff *out, int n,
    Fp *pref, Fp *invden) {
    for (int i = 0; i < n; i++)
        pref[i + 1] = fmul(pref[i], fsub(b[i].x, a[i].x));
    Fp ia = finv(pref[n]);
    for (int i = n; i-- > 0;) {
        invden[i] = fmul(ia, pref[i]);
        ia = fmul(ia, fsub(b[i].x, a[i].x));
    }
    for (int i = 0; i < n; i++) {
        Fp m = fmul(fsub(b[i].y, a[i].y), invden[i]);
        Fp x3 = fsub(fsub(fsqr(m), a[i].x), b[i].x);
        Fp y3 = fsub(fmul(m, fsub(a[i].x, x3)), a[i].y);
        out[i] = (Aff){x3, y3};
    }
}

static void mu_step(const Aff *in, Aff *out, int n) {
    for (int i = 0; i < n; i++) {
        out[i].x = fmul(in[i].x, BETA);
        out[i].y = fneg(in[i].y);
    }
}

static void try_collision(
    Fp x, Fp y, Fn A, Fn B, uint8_t typ) {
    pthread_mutex_lock(&lock);
    dps_seen++;
    uint64_t h = hash_point(x, y) & (TSIZE - 1);
    uint64_t k = 0;
    while (k < TSIZE && table[h].used) {
        Entry *e = &table[h];
        if (feq(e->x, x) && feq(e->y, y)) {
            if (e->typ != typ) {
                orbit_hits++;
                Fn den = fn_sub(e->B, B);
                if (!fneq(den, fn_zero())) {
                    Fn num = fn_sub(A, e->A);
                    Fn cand = fn_mul(num, fn_inv(den));
                    if (cand.v[2] == 0 && cand.v[3] == 0) {
                        u128 t = ((u128)cand.v[1] << 64) | cand.v[0];
                        if (t >= LVAL && t < NVAL) {
                            Aff chk = jmulG_aff(t);
                            if (feq(chk.x, Q.x) && feq(chk.y, Q.y)) {
                                found_t = t;
                                found = 1;
                            }
                        }
                    }
                }
                if (!found) rejected++;
            }
            break;
        }
        h = (h + 1) & (TSIZE - 1);
        k++;
    }
    if (!found && k < TSIZE && !table[h].used) {
        table[h] = (Entry){x, y, A, B, typ, 1};
        __sync_fetch_and_add(&live_table_used, 1);
    }
    pthread_mutex_unlock(&lock);
}

static void *worker(void *vp) {
    Arg *arg = vp;
    Aff P[NW], Pand[NW];
    Aff orb[4][NW];
    u128 ra[NW];
    uint8_t ty[NW];
    Fp pref[NW + 1], invden[NW];
    Aff qjump[NW];
    uint64_t steps = 0;
    for (int i = 0; i < NW; i++) {
        Jac X;
        init_walk(&X, &ra[i], &ty[i], arg->id);
        P[i] = jaff(X);
    }

    while (!found && (double)now_ns() / 1e9 < arg->deadline) {
        /*
         * Exact s60 orbit action: keep X[0], then apply
         * X[k] = X[k-1] - lambda X[k-1] = mu^k X three times.
         */
        for (int i = 0; i < NW; i++) orb[0][i] = P[i];
        for (int k = 1; k < 4; k++) {
            Aff negphi[NW];
            mu_step(orb[k - 1], negphi, NW);
            pref[0] = fone();
            batch_aff_add(orb[k - 1], negphi, orb[k], NW, pref, invden);
        }
        for (int i = 0; i < NW; i++) {
            Fp ox[4], oy[4];
            for (int k = 0; k < 4; k++) {
                ox[k] = orb[k][i].x;
                oy[k] = orb[k][i].y;
            }
            Fp cx, cy;
            Fn factor;
            canonicalize_images(ox, oy, &cx, &cy, &factor);
            if ((cx.v[0] & ((1ULL << DPBITS) - 1)) == 0) {
                Fn A = fn_mul(factor, fn_from_u128(ra[i]));
                Fn B = ty[i] ? factor : fn_zero();
                try_collision(cx, cy, A, B, ty[i]);
            }
            uint64_t dir =
                (cx.v[0] ^ cx.v[1] ^ cx.v[2] ^ cx.v[3] ^ cy.v[0]) &
                (NDIR - 1);
            qjump[i] = jpts[dir];
            ra[i] += jumps[dir];
            steps++;
            if ((steps & 65535) == 0) live_steps[arg->id] = steps;
            if (steps > 3000000000ULL) {
                Jac X;
                init_walk(&X, &ra[i], &ty[i], arg->id);
                P[i] = jaff(X);
            }
        }
        pref[0] = fone();
        batch_aff_add(P, qjump, Pand, NW, pref, invden);
        memcpy(P, Pand, sizeof(P));
    }
    live_steps[arg->id] = steps;
    arg->steps = steps;
    return NULL;
}

static void *monitor(void *vp) {
    double start = *(double *)vp;
    while (!monitor_stop) {
        struct timespec ts = {5, 0};
        nanosleep(&ts, NULL);
        if (monitor_stop) break;
        uint64_t ups = 0;
        for (int i = 0; i < NTHREAD; i++) ups += live_steps[i];
        double now = (double)now_ns() / 1e9;
        double wall = now - start;
        fprintf(stderr,
                "progress updates=%llu wall=%.3f updates_per_second=%.0f "
                "dps=%llu table_used=%llu\n",
                (unsigned long long)ups, wall,
                wall > 0 ? (double)ups / wall : 0.0,
                (unsigned long long)dps_seen,
                (unsigned long long)live_table_used);
        fflush(stderr);
    }
    return NULL;
}

static int check_constants(void) {
    if (!orbit_factors_distinct()) return 1;
    /* beta^3 = 1 mod p. */
    if (!feq(fmul(fmul(BETA, BETA), BETA), fone())) return 2;
    /* lambda^3 = 1 mod n, lambda != 1, mu = 1-lambda. */
    Fn l2 = fn_mul(LAMBDA, LAMBDA), l3 = fn_mul(l2, LAMBDA);
    if (!fneq(l3, fn_one()) || fneq(LAMBDA, fn_one())) return 3;
    /* The canonical orbit is stable on a point: applying it twice equals
       applying it directly to the selected orbit image. */
    u128 sample = 1234567890123ULL;
    Aff P = jmulG_aff(sample);
    Fp cx, cy;
    Fn factor;
    canonicalize_orbit(P.x, P.y, &cx, &cy, &factor);
    Aff C = {cx, cy};
    Aff back = faff_mul256(C, fn_inv(factor));
    if (!feq(back.x, P.x) || !feq(back.y, P.y)) return 4;
    return 0;
}

static void print_u128_hex(u128 x) {
    printf("%016llx%016llx",
           (unsigned long long)(uint64_t)(x >> 64),
           (unsigned long long)(uint64_t)x);
}

int main(int argc, char **argv) {
    G.x = (Fp){{0x59F2815B16F81798ULL, 0x29BFCDB2DCE28D9ULL,
                0x55A06295CE870B07ULL, 0x79BE667EF9DCBBACULL}};
    G.y = (Fp){{0x9C47D08FFB10D4B8ULL, 0xFD17B448A6855419ULL,
                0x5DA4FBFC0E1108A8ULL, 0x483ADA7726A3C465ULL}};
    Q.x = (Fp){{0x8665BC0121248483ULL, 0x4E7CBD3E5466AF95ULL,
                0xBC1097B5AED31F2EULL, 0x90E6900A58D33393ULL}};
    Q.y = (Fp){{0xF9A5443EF8E77CE0ULL, 0x3295722F28F07C95ULL,
                0xFD15E009B103B4A8ULL, 0xD7319F127105F492ULL}};
    LVAL = (u128)1 << 69;
    NVAL = (u128)1 << 70;
    WIDTH = NVAL - LVAL;
    GB[0] = G;
    for (int i = 1; i < 70; i++)
        GB[i] = jaff(jdbl(jfrom(GB[i - 1])));
    init_constants();

    if (argc > 1 && strcmp(argv[1], "check") == 0) {
        int rc = check_constants();
        u128 known = ((u128)0x34ULL << 64) | 0x9B84B6431A6C4EF1ULL;
        Aff chk = jmulG_aff(known);
        int eq = feq(chk.x, Q.x) && feq(chk.y, Q.y);
        printf("orbit_factors=24 distinct constants_rc=%d check_eq=%d\n", rc, eq);
        return (rc == 0 && eq) ? 0 : 1;
    }

    for (int i = 0; i < 64; i++)
        rng_state[i] = 0x9E3779B97F4A7C15ULL * (uint64_t)(i + 1);
    for (int i = 0; i < NDIR; i++) {
        jumps[i] = ((u128)1 << 37) +
                   (rnd128(0) % ((u128)1 << 38));
        jpts[i] = jmulG_aff(jumps[i]);
    }
    table = calloc(TSIZE, sizeof(Entry));
    if (!table) return 2;
    double timeout = argc > 1 ? atof(argv[1]) : 3600.0;
    double start = (double)now_ns() / 1e9, deadline = start + timeout;
    pthread_t th[NTHREAD], mon;
    pthread_create(&mon, NULL, monitor, &start);
    Arg args[NTHREAD];
    for (int i = 0; i < NTHREAD; i++) {
        args[i] = (Arg){i, deadline, 0};
        pthread_create(&th[i], NULL, worker, &args[i]);
    }
    for (int i = 0; i < NTHREAD; i++) pthread_join(th[i], NULL);
    monitor_stop = 1;
    pthread_join(mon, NULL);
    uint64_t updates = 0;
    for (int i = 0; i < NTHREAD; i++) updates += args[i].steps;
    double wall = (double)now_ns() / 1e9 - start;
    printf("found=%d t_hex=", found);
    if (found) print_u128_hex(found_t);
    printf(" updates=%llu dps=%llu orbit_hits=%llu rejected=%llu "
           "updates_per_second=%.0f wall=%.3f\n",
           (unsigned long long)updates,
           (unsigned long long)dps_seen,
           (unsigned long long)orbit_hits,
           (unsigned long long)rejected,
           wall > 0 ? (double)updates / wall : 0.0, wall);
    return found ? 0 : 1;
}
