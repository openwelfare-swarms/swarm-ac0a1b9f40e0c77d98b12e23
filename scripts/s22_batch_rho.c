/* S22 public-input 64-bit collision comparator.
 *
 * This is an independent benchmark, not the K-law algebraic circuit.  It
 * keeps Jacobian walk states and batch-inverts one Z value per 256 walks.
 * Completed distinguished points are stored with their exact G,T
 * coefficients, so a repeated terminal point gives
 * (a-a')P + (b-b')Q = 0 and therefore t = (a-a')/(b-b') mod r.
 */
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

typedef unsigned __int128 u128;
typedef __int128 i128;

static uint64_t PMOD, RMOD;
static inline uint64_t addm(uint64_t a, uint64_t b) {
  u128 c = (u128)a + b;
  if (c >= PMOD) c -= PMOD;
  return (uint64_t)c;
}
static inline uint64_t subm(uint64_t a, uint64_t b) {
  return a >= b ? a - b : (uint64_t)((u128)a + PMOD - b);
}
static inline uint64_t mulm(uint64_t a, uint64_t b) {
  return (uint64_t)((u128)a * b % PMOD);
}
static inline uint64_t sqm(uint64_t a) { return mulm(a, a); }
static uint64_t invm(uint64_t a) {
  i128 t = 0, newt = 1;
  uint64_t r = PMOD, newr = a;
  while (newr) {
    uint64_t q = r / newr;
    uint64_t tmp = r - q * newr;
    r = newr;
    newr = tmp;
    i128 tt = t - (i128)q * newt;
    t = newt;
    newt = tt;
  }
  if (t < 0) {
    u128 k = ((u128)(-t) + PMOD - 1) / PMOD;
    t += (i128)(k * (u128)PMOD);
  }
  return (uint64_t)((u128)t % PMOD);
}
static inline uint64_t addR(uint64_t a, uint64_t b) {
  u128 c = (u128)a + b;
  if (c >= RMOD) c -= RMOD;
  return (uint64_t)c;
}
static inline uint64_t subR(uint64_t a, uint64_t b) {
  return a >= b ? a - b : (uint64_t)((u128)a + RMOD - b);
}
static inline uint64_t mulR(uint64_t a, uint64_t b) {
  return (uint64_t)((u128)a * b % RMOD);
}
static uint64_t powR(uint64_t a, uint64_t e) {
  uint64_t r = 1;
  while (e) {
    if (e & 1) r = mulR(r, a);
    a = mulR(a, a);
    e >>= 1;
  }
  return r;
}
static uint64_t invR(uint64_t a) { return powR(a, RMOD - 2); }

typedef struct { uint64_t x, y; } Aff;
typedef struct { uint64_t X, Y, Z; } Jac;

static Aff aff_add(Aff A, Aff B) {
  if (A.x == 0 && A.y == 0) return B;
  if (B.x == 0 && B.y == 0) return A;
  if (A.x == B.x) {
    if (addm(A.y, B.y) == 0) return (Aff){0, 0};
    uint64_t m = mulm(addm(addm(sqm(A.x), sqm(A.x)), sqm(A.x)),
                      invm(addm(A.y, A.y)));
    uint64_t z = subm(subm(sqm(m), A.x), A.x);
    return (Aff){z, subm(mulm(m, subm(A.x, z)), A.y)};
  }
  uint64_t m = mulm(subm(B.y, A.y), invm(subm(B.x, A.x)));
  uint64_t z = subm(subm(sqm(m), A.x), B.x);
  return (Aff){z, subm(mulm(m, subm(A.x, z)), A.y)};
}
static Aff aff_mul(Aff A, uint64_t k) {
  Aff out = {0, 0};
  while (k) {
    if (k & 1) out = aff_add(out, A);
    A = aff_add(A, A);
    k >>= 1;
  }
  return out;
}
static inline Jac mixed_add(Jac A, Aff B) {
  if (A.Z == 0) return (Jac){B.x, B.y, 1};
  if (B.x == 0 && B.y == 0) return A;
  uint64_t z1z1 = sqm(A.Z), u2 = mulm(B.x, z1z1);
  uint64_t s2 = mulm(B.y, mulm(A.Z, z1z1));
  uint64_t h = subm(u2, A.X), r = subm(s2, A.Y);
  if (h == 0) {
    if (r != 0) return (Jac){0, 0, 1};
    uint64_t yy = sqm(A.Y), yyyy = sqm(yy);
    uint64_t s = mulm(4, mulm(A.X, yy));
    uint64_t m = mulm(3, sqm(A.X));
    uint64_t x3 = subm(sqm(m), mulm(2, s));
    uint64_t y3 = subm(mulm(m, subm(s, x3)), mulm(8, yyyy));
    uint64_t z3 = mulm(2, mulm(A.Y, A.Z));
    return (Jac){x3, y3, z3};
  }
  uint64_t hh = sqm(h), hhh = mulm(h, hh), v = mulm(A.X, hh);
  uint64_t x3 = subm(subm(sqm(r), hhh), mulm(2, v));
  uint64_t y3 = subm(mulm(r, subm(v, x3)), mulm(A.Y, hhh));
  uint64_t z3 = mulm(A.Z, h);
  return (Jac){x3, y3, z3};
}

static Aff G, TGT;
static uint64_t rng_state[64];
static uint64_t rnd(int id) {
  uint64_t x = rng_state[id];
  x ^= x << 13; x ^= x >> 7; x ^= x << 17;
  rng_state[id] = x;
  return x;
}
static Aff inc[16];
static uint64_t da[16], db[16];

#define NWALK 256
#define NTHREAD 8
#define HBITS 16
#define HSIZE (1 << HBITS)
typedef struct { uint64_t x, y, a, b; uint8_t used; } Entry;
static Entry table[HSIZE];
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
static volatile int found_flag = 0;
static uint64_t found_t = 0, found_iter = 0;

static uint64_t now_ns(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (uint64_t)t.tv_sec * 1000000000ULL + t.tv_nsec;
}
static uint64_t hashxy(uint64_t x, uint64_t y) {
  uint64_t h = (x ^ (y >> 1)) * 0x9e3779b97f4a7c15ULL;
  h ^= h >> 29; h *= 0xbf58476d1ce4e5b9ULL; h ^= h >> 32;
  return h & (HSIZE - 1);
}
typedef struct { int id; uint64_t max_steps; double deadline; uint64_t steps; } TArg;
static void *worker(void *vp) {
  TArg *arg = vp;
  int id = arg->id;
  Jac X[NWALK];
  uint64_t aa[NWALK], bb[NWALK], pref[NWALK + 1], invz[NWALK];
  for (int i = 0; i < NWALK; i++) {
    uint64_t a0 = rnd(id) % RMOD, b0 = rnd(id) % RMOD;
    Aff Y = aff_add(aff_mul(G, a0), aff_mul(TGT, b0));
    X[i] = (Jac){Y.x, Y.y, 1};
    aa[i] = a0; bb[i] = b0;
  }
  uint64_t step = 0;
  while (!found_flag && step < arg->max_steps) {
    pref[0] = 1;
    for (int i = 0; i < NWALK; i++) pref[i + 1] = mulm(pref[i], X[i].Z);
    uint64_t invall = invm(pref[NWALK]);
    for (int i = NWALK; i-- > 0;) {
      invz[i] = mulm(invall, pref[i]);
      invall = mulm(invall, X[i].Z);
    }
    uint64_t xs[NWALK], ys[NWALK];
    for (int i = 0; i < NWALK; i++) {
      uint64_t iz = invz[i], z2 = sqm(iz);
      xs[i] = mulm(X[i].X, z2);
      ys[i] = mulm(X[i].Y, mulm(z2, iz));
    }
    for (int i = 0; i < NWALK; i++) {
      uint64_t x = xs[i], y = ys[i];
      if ((x & ((1ULL << 20) - 1)) == 0) {
        pthread_mutex_lock(&lock);
        uint64_t h = hashxy(x, y);
        int k = 0;
        while (k < HSIZE && table[h].used) {
          if (table[h].x == x && table[h].y == y) {
            uint64_t bd = subR(bb[i], table[h].b);
            if (bd) {
              uint64_t t = mulR(subR(table[h].a, aa[i]), invR(bd));
              Aff chk = aff_mul(G, t);
              if (chk.x == TGT.x && chk.y == TGT.y) {
                found_t = t;
                found_flag = 1;
                found_iter = arg->steps + step;
              }
            }
            break;
          }
          h = (h + 1) & (HSIZE - 1);
          k++;
        }
        if (!found_flag && k < HSIZE && !table[h].used)
          table[h] = (Entry){x, y, aa[i], bb[i], 1};
        pthread_mutex_unlock(&lock);
        uint64_t a0 = rnd(id) % RMOD, b0 = rnd(id) % RMOD;
        Aff Y = aff_add(aff_mul(G, a0), aff_mul(TGT, b0));
        X[i] = (Jac){Y.x, Y.y, 1};
        aa[i] = a0; bb[i] = b0;
      } else {
        int ix = x & 15;
        X[i] = mixed_add(X[i], inc[ix]);
        aa[i] = addR(aa[i], da[ix]);
        bb[i] = addR(bb[i], db[ix]);
      }
    }
    step++;
    if ((step & 4095) == 0 && (double)now_ns() / 1e9 > arg->deadline) break;
  }
  arg->steps = step;
  return NULL;
}

int main(int argc, char **argv) {
  if (argc < 7) return 2;
  PMOD = strtoull(argv[1], 0, 10);
  RMOD = strtoull(argv[2], 0, 10);
  G = (Aff){strtoull(argv[3], 0, 10), strtoull(argv[4], 0, 10)};
  TGT = (Aff){strtoull(argv[5], 0, 10), strtoull(argv[6], 0, 10)};
  uint64_t max_steps = argc > 7 ? strtoull(argv[7], 0, 10) : 1000000000000ULL;
  unsigned seed = argc > 8 ? atoi(argv[8]) : 1;
  double timeout = argc > 9 ? strtod(argv[9], 0) : 3600;
  for (int i = 0; i < 64; i++)
    rng_state[i] = 0x9e3779b97f4a7c15ULL * (i + 1) ^
                   ((uint64_t)seed * 0xbf58476d1ce4e5b9ULL);
  for (int i = 0; i < 16; i++) {
    da[i] = rnd(0) % RMOD + 1;
    db[i] = rnd(1) % RMOD + 1;
    inc[i] = aff_add(aff_mul(G, da[i]), aff_mul(TGT, db[i]));
  }
  double start = (double)now_ns() / 1e9, deadline = start + timeout;
  pthread_t th[NTHREAD];
  TArg args[NTHREAD];
  for (int i = 0; i < NTHREAD; i++) {
    args[i] = (TArg){i, max_steps, deadline, 0};
    pthread_create(&th[i], NULL, worker, &args[i]);
  }
  for (int i = 0; i < NTHREAD; i++) pthread_join(th[i], NULL);
  double wall = (double)now_ns() / 1e9 - start;
  uint64_t updates = 0;
  for (int i = 0; i < NTHREAD; i++) updates += args[i].steps * NWALK;
  printf("found=%d t=%llu found_iter=%llu total_updates=%llu wall=%.6f\n",
         found_flag, (unsigned long long)found_t,
         (unsigned long long)found_iter, (unsigned long long)updates, wall);
  return found_flag ? 0 : 1;
}
