/* Exact Pollard-rho/Brent collision solver for prime order r up to 128 bits.
 * Usage: p r Px Py Tx Ty max_steps seed
 *
 * Curve is y^2 = x^3 + 2.  Field and group-order arithmetic use exact
 * 128-bit limb Montgomery multiplication (no fixed-width overflow), and the
 * EC walk uses Jacobian coordinates to avoid an inversion per step.
 * O(1) memory; output is found/s/steps/restarts/verify/orderok. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <unistd.h>
#include <time.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;

typedef struct {
    u128 p;
    u64 p0, p1;
    u64 n0;
    u128 r2;
    u128 r3;
    u128 one;
} Mod;

static inline u128 addp(u128 a, u128 b, u128 p) {
    u128 c = a + b;
    if (c < a || c >= p) c -= p;
    return c;
}

static inline u128 subp(u128 a, u128 b, u128 p) {
    return a >= b ? a - b : a + p - b;
}

static inline u128 mmul(const Mod *m, u128 a, u128 b) {
    u64 al[2] = {(u64)a, (u64)(a >> 64)};
    u64 bl[2] = {(u64)b, (u64)(b >> 64)};
    u64 t[5] = {0, 0, 0, 0, 0};
    for (int i = 0; i < 2; i++) {
        u128 carry = 0;
        for (int j = 0; j < 2; j++) {
            u128 s = (u128)al[j] * bl[i] + t[i + j] + carry;
            t[i + j] = (u64)s;
            carry = s >> 64;
        }
        int k = i + 2;
        u128 s = (u128)t[k] + carry;
        t[k] = (u64)s;
        carry = s >> 64;
        k++;
        while (carry && k < 5) {
            s = (u128)t[k] + carry;
            t[k] = (u64)s;
            carry = s >> 64;
            k++;
        }
    }
    for (int i = 0; i < 2; i++) {
        u64 mm = (u64)((u128)t[i] * m->n0);
        u128 carry = 0;
        for (int j = 0; j < 2; j++) {
            u64 pj = j == 0 ? m->p0 : m->p1;
            u128 s = (u128)mm * pj + t[i + j] + carry;
            t[i + j] = (u64)s;
            carry = s >> 64;
        }
        int k = i + 2;
        u128 s = (u128)t[k] + carry;
        t[k] = (u64)s;
        carry = s >> 64;
        k++;
        while (carry && k < 5) {
            s = (u128)t[k] + carry;
            t[k] = (u64)s;
            carry = s >> 64;
            k++;
        }
    }
    u128 res = ((u128)t[3] << 64) | t[2];
    if (t[4] || res >= m->p) res -= m->p;
    return res;
}

static inline u128 mto(const Mod *m, u128 a) { return mmul(m, a, m->r2); }
static inline u128 mfrom(const Mod *m, u128 a) { return mmul(m, a, 1); }
static inline u128 madd(const Mod *m, u128 a, u128 b) { return addp(a, b, m->p); }
static inline u128 msub(const Mod *m, u128 a, u128 b) { return subp(a, b, m->p); }
static inline u128 mmulm(const Mod *m, u128 a, u128 b) { return mmul(m, a, b); }

static void mod_init(Mod *m, u128 p) {
    m->p = p;
    m->p0 = (u64)p;
    m->p1 = (u64)(p >> 64);
    u64 inv = 1;
    for (int i = 0; i < 6; i++) inv *= 2 - m->p0 * inv;
    m->n0 = -inv;
    u128 r2 = 1;
    for (int i = 0; i < 256; i++) r2 = addp(r2, r2, p);
    m->r2 = r2;
    m->r3 = mmul(m, r2, r2);
    m->one = mto(m, 1);
}

static u128 inv_mod_normal(u128 a, u128 p) {
    if (p < ((u128)1 << 126)) {
        __int128 t = 0, newt = 1;
        u128 r = p, newr = a;
        while (newr) {
            u128 q = r / newr;
            u128 rem = r - q * newr;
            r = newr; newr = rem;
            __int128 tt = t - (__int128)q * newt;
            t = newt; newt = tt;
        }
        if (t < 0) t += (__int128)p;
        return (u128)t;
    }
    u128 u = a, v = p, x1 = 1, x2 = 0;
    while (u != 1 && v != 1) {
        while ((u & 1) == 0) {
            u >>= 1;
            x1 = (x1 >> 1) + ((x1 & 1) ? (p >> 1) + 1 : 0);
        }
        while ((v & 1) == 0) {
            v >>= 1;
            x2 = (x2 >> 1) + ((x2 & 1) ? (p >> 1) + 1 : 0);
        }
        if (u >= v) {
            u -= v;
            x1 = x1 >= x2 ? x1 - x2 : x1 + (p - x2);
        } else {
            v -= u;
            x2 = x2 >= x1 ? x2 - x1 : x2 + (p - x1);
        }
    }
    return u == 1 ? x1 : x2;
}

static inline u128 minv(const Mod *m, u128 a) {
    u128 raw = inv_mod_normal(a, m->p);
    return mmul(m, raw, m->r3);
}

typedef struct { u128 x, y; } Aff;
typedef struct { u128 X, Y, Z; } Jac;

static inline int jinf(Jac P) { return P.Z == 0; }

static Jac jdbl(const Mod *m, Jac P) {
    if (P.Z == 0 || P.Y == 0) return (Jac){0, 0, 0};
    u128 XX = mmulm(m, P.X, P.X);
    u128 YY = mmulm(m, P.Y, P.Y);
    u128 YYYY = mmulm(m, YY, YY);
    u128 xpyy = madd(m, P.X, YY);
    u128 S = mmulm(m, xpyy, xpyy);
    S = msub(m, S, XX);
    S = msub(m, S, YYYY);
    S = madd(m, S, S);
    u128 M = madd(m, XX, madd(m, XX, XX));
    u128 M2 = mmulm(m, M, M);
    u128 X3 = msub(m, M2, madd(m, S, S));
    u128 eight = madd(m, YYYY, YYYY);
    eight = madd(m, eight, eight);
    eight = madd(m, eight, eight);
    u128 Y3 = msub(m, mmulm(m, M, msub(m, S, X3)), eight);
    u128 Z3 = madd(m, mmulm(m, P.Y, P.Z), mmulm(m, P.Y, P.Z));
    return (Jac){X3, Y3, Z3};
}

static Jac jadd_mixed(const Mod *m, Jac P, Aff Q) {
    if (P.Z == 0) return (Jac){Q.x, Q.y, m->one};
    u128 z1z1 = mmulm(m, P.Z, P.Z);
    u128 U2 = mmulm(m, Q.x, z1z1);
    u128 S2 = mmulm(m, Q.y, mmulm(m, P.Z, z1z1));
    u128 H = msub(m, U2, P.X);
    u128 r = msub(m, S2, P.Y);
    r = madd(m, r, r);
    if (H == 0) {
        if (r == 0) return jdbl(m, P);
        return (Jac){0, 0, 0};
    }
    u128 HH = mmulm(m, H, H);
    u128 I = madd(m, HH, HH);
    I = madd(m, I, I);
    u128 J = mmulm(m, H, I);
    u128 V = mmulm(m, P.X, I);
    u128 r2 = mmulm(m, r, r);
    u128 X3 = msub(m, msub(m, r2, J), madd(m, V, V));
    u128 y1j = mmulm(m, madd(m, P.Y, P.Y), J);
    u128 Y3 = msub(m, mmulm(m, r, msub(m, V, X3)), y1j);
    u128 zp = madd(m, P.Z, H);
    u128 Z3 = msub(m, msub(m, mmulm(m, zp, zp), z1z1), HH);
    return (Jac){X3, Y3, Z3};
}

static Jac jadd(const Mod *m, Jac P, Jac Q) {
    if (P.Z == 0) return Q;
    if (Q.Z == 0) return P;
    u128 z1z1 = mmulm(m, P.Z, P.Z);
    u128 z2z2 = mmulm(m, Q.Z, Q.Z);
    u128 U1 = mmulm(m, P.X, z2z2);
    u128 U2 = mmulm(m, Q.X, z1z1);
    u128 S1 = mmulm(m, P.Y, mmulm(m, Q.Z, z2z2));
    u128 S2 = mmulm(m, Q.Y, mmulm(m, P.Z, z1z1));
    u128 H = msub(m, U2, U1);
    u128 r = msub(m, S2, S1);
    if (H == 0) {
        if (r == 0) return jdbl(m, P);
        return (Jac){0, 0, 0};
    }
    u128 HH = mmulm(m, H, H);
    u128 HHH = mmulm(m, H, HH);
    u128 V = mmulm(m, U1, HH);
    u128 r2 = mmulm(m, r, r);
    u128 X3a = msub(m, msub(m, r2, HHH), madd(m, V, V));
    u128 Y3 = msub(m, mmulm(m, r, msub(m, V, X3a)), mmulm(m, S1, HHH));
    u128 Z3 = mmulm(m, P.Z, Q.Z);
    Z3 = mmulm(m, Z3, H);
    return (Jac){X3a, Y3, Z3};
}
static int jeq(const Mod *m, Jac P, Jac Q) {
    if (P.Z == 0 || Q.Z == 0) return P.Z == 0 && Q.Z == 0;
    u128 z1z1 = mmulm(m, P.Z, P.Z);
    u128 z2z2 = mmulm(m, Q.Z, Q.Z);
    if (mmulm(m, P.X, z2z2) != mmulm(m, Q.X, z1z1)) return 0;
    u128 z2z2z = mmulm(m, z2z2, Q.Z);
    u128 z1z1z = mmulm(m, z1z1, P.Z);
    return mmulm(m, P.Y, z2z2z) == mmulm(m, Q.Y, z1z1z);
}

static Aff jtoaff(const Mod *m, Jac P, int *isinf) {
    if (P.Z == 0) {
        *isinf = 1;
        return (Aff){0, 0};
    }
    *isinf = 0;
    u128 iz = minv(m, P.Z);
    u128 iz2 = mmulm(m, iz, iz);
    u128 iz3 = mmulm(m, iz2, iz);
    return (Aff){mmulm(m, P.X, iz2), mmulm(m, P.Y, iz3)};
}

static Jac jmul(const Mod *m, Aff G, u128 k) {
    Jac R = {0, 0, 0};
    Jac B = {G.x, G.y, m->one};
    for (int i = 0; i < 128; i++) {
        if ((k >> i) & 1) R = jadd(m, R, B);
        B = jdbl(m, B);
    }
    return R;
}

static void print_u128(u128 x){char b[40];int n=0;if(!x){putchar('0');return;}while(x){b[n++]='0'+(int)(x%10);x/=10;}while(n)putchar(b[--n]);}

static double now_s(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}

static u128 parse_u128(const char *s) {
    u128 x = 0;
    while (*s) {
        if (*s >= '0' && *s <= '9') x = x * 10 + (unsigned)(*s - '0');
        s++;
    }
    return x;
}

static u64 rng = 0x123456789abcdefULL;
static inline u64 rnd64(void) {
    rng ^= rng << 13;
    rng ^= rng >> 7;
    rng ^= rng << 17;
    return rng;
}
static inline u128 rnd128(void) {
    return ((u128)rnd64() << 64) | rnd64();
}

static int NINC = 16;
static Aff inc[16];
static int inc_inf[16];
static u128 da[16], db[16]; /* Montgomery form modulo R */

static Aff aff_add(const Mod *m, Aff A, Aff B) {
    if (A.x == 0 && A.y == 0) return B;
    if (B.x == 0 && B.y == 0) return A;
    u128 sl;
    if (A.x == B.x) {
        if (madd(m, A.y, B.y) == 0) return (Aff){0, 0};
        u128 x2 = mmulm(m, A.x, A.x);
        u128 num = madd(m, madd(m, x2, x2), x2);
        sl = mmulm(m, num, minv(m, madd(m, A.y, A.y)));
    } else {
        sl = mmulm(m, msub(m, B.y, A.y), minv(m, msub(m, B.x, A.x)));
    }
    u128 x3 = msub(m, msub(m, mmulm(m, sl, sl), A.x), B.x);
    u128 y3 = msub(m, mmulm(m, sl, msub(m, A.x, x3)), A.y);
    return (Aff){x3, y3};
}

static inline void step(const Mod *P, const Mod *R, Aff *X, u128 *a, u128 *b) {
    int i = (int)((u64)(X->x) & (NINC - 1));
    if (!inc_inf[i]) *X = aff_add(P, *X, inc[i]);
    *a = addp(*a, da[i], R->p);
    *b = addp(*b, db[i], R->p);
}

int main(int argc, char **argv) {
    if (argc < 12) return 2;
    u128 p = parse_u128(argv[1]);
    u128 r = parse_u128(argv[2]);
    u128 Px = parse_u128(argv[3]);
    u128 Py = parse_u128(argv[4]);
    u128 Tx = parse_u128(argv[5]);
    u128 Ty = parse_u128(argv[6]);
    unsigned int dpbits = (unsigned int)strtoul(argv[7], 0, 10);
    u64 worker_seed = strtoull(argv[8], 0, 10);
    u64 step_seed = strtoull(argv[9], 0, 10);
    const char *stop_path = argv[10];
    unsigned long long max_seg = strtoull(argv[11], 0, 10);
    if (worker_seed == 0) worker_seed = 1;
    if (step_seed == 0) step_seed = 1;
    if (dpbits > 32) dpbits = 32;

    Mod mp, mr;
    mod_init(&mp, p);
    mod_init(&mr, r);
    Aff G = {mto(&mp, Px), mto(&mp, Py)};
    Aff T = {mto(&mp, Tx), mto(&mp, Ty)};
    int orderok = jinf(jmul(&mp, G, r)) && jinf(jmul(&mp, T, r));
    printf("ORDEROK=%d\n", orderok);
    fflush(stdout);
    if (!orderok) return 3;

    /* All workers use the same point-only step function so colliding walks merge. */
    rng = step_seed;
    for (int i = 0; i < NINC; i++) {
        u128 na = rnd128() % r;
        u128 nb = rnd128() % r;
        if (na == 0) na = 1;
        if (nb == 0) nb = 1;
        Jac J = jadd(&mp, jmul(&mp, G, na), jmul(&mp, T, nb));
        inc[i] = jtoaff(&mp, J, &inc_inf[i]);
        da[i] = mto(&mr, na);
        db[i] = mto(&mr, nb);
    }
    rng = worker_seed;
    u64 mask = dpbits ? (((u64)1 << dpbits) - 1) : 0;
    unsigned long long total_steps = 0, dps = 0;
    int stop = 0;
    while (!stop) {
        if (access(stop_path, F_OK) == 0) break;
        u128 a0 = rnd128() % r;
        u128 b0 = rnd128() % r;
        Jac J = jadd(&mp, jmul(&mp, G, a0), jmul(&mp, T, b0));
        int inf = 0;
        Aff Y = jtoaff(&mp, J, &inf);
        if (inf) continue;
        u128 a = mto(&mr, a0), b = mto(&mr, b0);
        unsigned long long len = 0;
        int hit = 0;
        while (len < max_seg) {
            step(&mp, &mr, &Y, &a, &b);
            len++;
            total_steps++;
            if ((total_steps & 0xffffULL) == 0 && access(stop_path, F_OK) == 0) {
                stop = 1;
                break;
            }
            if ((((u64)Y.x) & mask) == 0) {
                hit = 1;
                break;
            }
        }
        if (stop) break;
        if (hit) {
            dps++;
            u128 xn = mfrom(&mp, Y.x);
            u128 yn = mfrom(&mp, Y.y);
            u128 an = mfrom(&mr, a);
            u128 bn = mfrom(&mr, b);
            printf("DP ");
            print_u128(xn); putchar(' ');
            print_u128(yn); putchar(' ');
            print_u128(an); putchar(' ');
            print_u128(bn);
            printf(" %llu\n", len);
            fflush(stdout);
        }
    }
    printf("TOTAL %llu %llu\n", total_steps, dps);
    fflush(stdout);
    return 0;
}
