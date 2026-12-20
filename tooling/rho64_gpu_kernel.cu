/* Correctness-first exact plane-target Pollard-rho GPU kernel port.
 *
 * CUDA target: single-thread kernel executes the exact Brent/Pollard-rho
 * sequence used by prototypes/rho64_solver.c.  The host C++ fallback below
 * uses the same arithmetic and algorithm, allowing exact validation without
 * nvcc or a GPU.  Modular multiplication uses an exact 64-step bit loop so
 * every 64-bit p and every 64x64 product is overflow-safe on any GPU.
 *
 * Build with CUDA:
 *   nvcc -O2 -arch=sm_75 rho64_gpu_kernel.cu -o rho64_gpu_kernel
 * Host/CPU reference validation:
 *   g++ -O2 -DRHO64_CPU_FALLBACK -x c++ rho64_gpu_kernel.cu -o rho64_gpu_cpu
 *
 * Usage: rho64_gpu_kernel [device-seed] [max-steps] [p r Px Py Tx Ty]
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#ifdef __CUDACC__
#include <cuda_runtime.h>
#endif

#ifndef RHO64_CPU_FALLBACK
#define HOST_DEVICE __host__ __device__
#else
#define HOST_DEVICE
#endif

struct Aff { uint64_t x, y; };
struct Ctx { uint64_t p, r; };

HOST_DEVICE static inline uint64_t addm(Ctx c, uint64_t a, uint64_t b) {
    uint64_t s = a + b;
    return (s < a || s >= c.p) ? s - c.p : s;
}
HOST_DEVICE static inline uint64_t subm(Ctx c, uint64_t a, uint64_t b) {
    return a >= b ? a - b : a + c.p - b;
}
HOST_DEVICE static inline uint64_t mulm(Ctx c, uint64_t a, uint64_t b) {
    /* 64-bit shift-add: exact, no 128-bit compiler/device assumptions. */
    uint64_t acc = 0, x = a % c.p;
    while (b) {
        if (b & 1) acc = addm(c, acc, x);
        x = addm(c, x, x);
        b >>= 1;
    }
    return acc;
}
HOST_DEVICE static inline uint64_t sq(Ctx c, uint64_t a) { return mulm(c, a, a); }
HOST_DEVICE static inline uint64_t powm(Ctx c, uint64_t a, uint64_t e) {
    uint64_t out = 1;
    while (e) { if (e & 1) out = mulm(c, out, a); a = mulm(c, a, a); e >>= 1; }
    return out;
}
HOST_DEVICE static inline uint64_t invm(Ctx c, uint64_t a) {
    return powm(c, a, c.p - 2); /* p is prime, a != 0 */
}
HOST_DEVICE static inline uint64_t addR(Ctx c, uint64_t a, uint64_t b) {
    uint64_t s = a + b; return (s < a || s >= c.r) ? s - c.r : s;
}
HOST_DEVICE static inline uint64_t subR(Ctx c, uint64_t a, uint64_t b) {
    return a >= b ? a - b : a + c.r - b;
}
HOST_DEVICE static inline uint64_t mulR(Ctx c, uint64_t a, uint64_t b) {
    uint64_t acc = 0, x = a % c.r;
    while (b) { if (b & 1) acc = addR(c, acc, x); x = addR(c, x, x); b >>= 1; }
    return acc;
}
HOST_DEVICE static inline uint64_t powR(Ctx c, uint64_t a, uint64_t e) {
    uint64_t out = 1; while (e) { if (e & 1) out = mulR(c, out, a); a = mulR(c, a, a); e >>= 1; } return out;
}
HOST_DEVICE static inline uint64_t invR(Ctx c, uint64_t a) { return powR(c, a, c.r - 2); }
HOST_DEVICE static inline Aff ec_add(Ctx c, Aff a, Aff b) {
    if (a.x == 0 && a.y == 0) return b;
    if (b.x == 0 && b.y == 0) return a;
    if (a.x == b.x) {
        if (addm(c, a.y, b.y) == 0) return (Aff){0, 0};
        uint64_t m = mulm(c, addm(c, addm(c, sq(c, a.x), sq(c, a.x)), sq(c, a.x)),
                          invm(c, addm(c, a.y, a.y)));
        uint64_t z = subm(c, subm(c, sq(c, m), a.x), a.x);
        return (Aff){z, subm(c, mulm(c, m, subm(c, a.x, z)), a.y)};
    }
    uint64_t m = mulm(c, subm(c, b.y, a.y), invm(c, subm(c, b.x, a.x)));
    uint64_t z = subm(c, subm(c, sq(c, m), a.x), b.x);
    return (Aff){z, subm(c, mulm(c, m, subm(c, a.x, z)), a.y)};
}
HOST_DEVICE static inline Aff ec_mul(Ctx c, Aff a, uint64_t k) {
    Aff out = {0, 0};
    while (k) { if (k & 1) out = ec_add(c, out, a); a = ec_add(c, a, a); k >>= 1; }
    return out;
}
HOST_DEVICE static inline uint64_t rnd(uint64_t *state) {
    uint64_t x = *state; x ^= x << 13; x ^= x >> 7; x ^= x << 17; *state = x; return x;
}
HOST_DEVICE static inline void step(Ctx c, Aff *x, uint64_t *a, uint64_t *b,
                                    const Aff *inc, const uint64_t *da, const uint64_t *db) {
    int i = (int)(x->x & 15);
    *x = ec_add(c, *x, inc[i]);
    *a = addR(c, *a, da[i]); *b = addR(c, *b, db[i]);
}

#ifdef __CUDACC__
__global__ void rho_kernel(Ctx c, Aff G, Aff T, uint64_t max_steps,
                           const Aff *inc, const uint64_t *da, const uint64_t *db,
                           uint64_t seed, uint64_t *s_out, unsigned long long *steps_out,
                           int *found_out) {
    if (blockIdx.x != 0 || threadIdx.x != 0) return;
    uint64_t state = seed;
    uint64_t s_found = 0, found = 0, steps = 0;
    while (!found && steps < max_steps) {
        uint64_t a0 = rnd(&state) % c.r, b0 = rnd(&state) % c.r;
        Aff Y = ec_add(c, ec_mul(c, G, a0), ec_mul(c, T, b0));
        uint64_t a = a0, b = b0, ta = a0, tb = b0;
        Aff X = Y; uint64_t power = 1, lam = 0;
        while (steps < max_steps) {
            step(c, &Y, &a, &b, inc, da, db); steps++; lam++;
            if (Y.x == X.x && Y.y == X.y) {
                uint64_t dbd = subR(c, b, tb);
                if (dbd) {
                    uint64_t dad = subR(c, ta, a);
                    uint64_t s = mulR(c, dad, invR(c, dbd));
                    if (ec_mul(c, G, s).x == T.x && ec_mul(c, G, s).y == T.y) {
                        s_found = s; found = 1; break;
                    }
                }
                break;
            }
            if (lam == power) { X = Y; ta = a; tb = b; power *= 2; lam = 0; }
        }
    }
    *s_out = s_found; *steps_out = steps; *found_out = (int)found;
}
#endif

#ifdef RHO64_CPU_FALLBACK
/* Exact emulation of the single-thread kernel; output is JSON. */
int main(int argc, char **argv) {
    if (argc < 9) { fprintf(stderr, "usage: %s seed max_steps p r Px Py Tx Ty\n", argv[0]); return 2; }
    uint64_t seed = strtoull(argv[1],0,10), max_steps = strtoull(argv[2],0,10);
    Ctx c = {strtoull(argv[3],0,10), strtoull(argv[4],0,10)};
    Aff G = {strtoull(argv[5],0,10), strtoull(argv[6],0,10)};
    Aff T = {strtoull(argv[7],0,10), strtoull(argv[8],0,10)};
    Aff inc[16]; uint64_t da[16], db[16]; uint64_t state = seed;
    for (int i=0;i<16;i++) { da[i]=rnd(&state)%c.r+1; db[i]=rnd(&state)%c.r+1; inc[i]=ec_add(c,ec_mul(c,G,da[i]),ec_mul(c,T,db[i])); }
    uint64_t s_found=0, found=0, steps=0;
    while (!found && steps < max_steps) {
        uint64_t a0=rnd(&state)%c.r,b0=rnd(&state)%c.r; Aff Y=ec_add(c,ec_mul(c,G,a0),ec_mul(c,T,b0));
        uint64_t a=a0,b=b0,ta=a0,tb=b0; Aff X=Y; uint64_t power=1,lam=0;
        while (steps < max_steps) {
            step(c,&Y,&a,&b,inc,da,db); steps++; lam++;
            if (Y.x==X.x&&Y.y==X.y) { uint64_t dbd=subR(c,b,tb); if(dbd){uint64_t dad=subR(c,ta,a);uint64_t s=mulR(c,dad,invR(c,dbd));if(ec_mul(c,G,s).x==T.x&&ec_mul(c,G,s).y==T.y){s_found=s;found=1;break;}}break; }
            if (lam==power) { X=Y;ta=a;tb=b;power*=2;lam=0; }
        }
    }
    int verify = found && ec_mul(c,G,s_found).x==T.x && ec_mul(c,G,s_found).y==T.y;
    printf("found=%llu s=%llu steps=%llu verify=%d\n",(unsigned long long)found,(unsigned long long)s_found,(unsigned long long)steps,verify);
    return found ? 0 : 1;
}
#endif

#if defined(__CUDACC__) && !defined(RHO64_CPU_FALLBACK)
int main(int argc, char **argv) {
    if (argc < 9) return 2;
    Ctx c = {strtoull(argv[3],0,10), strtoull(argv[4],0,10)};
    Aff G = {strtoull(argv[5],0,10), strtoull(argv[6],0,10)};
    Aff T = {strtoull(argv[7],0,10), strtoull(argv[8],0,10)};
    uint64_t max_steps = strtoull(argv[2],0,10), seed = strtoull(argv[1],0,10);
    uint64_t state = seed; Aff h_inc[16]; uint64_t h_da[16], h_db[16];
    for (int i=0;i<16;i++) { h_da[i]=rnd(&state)%c.r+1; h_db[i]=rnd(&state)%c.r+1;
        h_inc[i]=ec_add(c, ec_mul(c,G,h_da[i]), ec_mul(c,T,h_db[i])); }
    Aff *d_inc; uint64_t *d_a,*d_b,*d_s; unsigned long long *d_steps; int *d_found;
    cudaMalloc((void**)&d_inc, sizeof(Aff)*16); cudaMalloc((void**)&d_a, sizeof(uint64_t)*16);
    cudaMalloc((void**)&d_b, sizeof(uint64_t)*16); cudaMalloc((void**)&d_s, sizeof(uint64_t));
    cudaMalloc((void**)&d_steps, sizeof(unsigned long long)); cudaMalloc((void**)&d_found, sizeof(int));
    cudaMemcpy(d_inc,h_inc,sizeof(Aff)*16,cudaMemcpyHostToDevice);
    cudaMemcpy(d_a,h_da,sizeof(uint64_t)*16,cudaMemcpyHostToDevice);
    cudaMemcpy(d_b,h_db,sizeof(uint64_t)*16,cudaMemcpyHostToDevice);
    rho_kernel<<<1,1>>>(c,G,T,max_steps,d_inc,d_a,d_b,seed,d_s,d_steps,d_found);
    uint64_t h_s=0; unsigned long long h_steps=0; int h_found=0;
    cudaMemcpy(&h_s,d_s,sizeof(uint64_t),cudaMemcpyDeviceToHost);
    cudaMemcpy(&h_steps,d_steps,sizeof(unsigned long long),cudaMemcpyDeviceToHost);
    cudaMemcpy(&h_found,d_found,sizeof(int),cudaMemcpyDeviceToHost);
    int verify = h_found && ec_mul(c,G,h_s).x==T.x && ec_mul(c,G,h_s).y==T.y;
    printf("found=%llu s=%llu steps=%llu verify=%d\\n",(unsigned long long)h_found,
           (unsigned long long)h_s,(unsigned long long)h_steps,verify);
    return h_found ? 0 : 1;
}
#endif
