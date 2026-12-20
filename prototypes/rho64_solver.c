/* Exact Pollard-rho/Brent collision solver for prime order r.
 * Usage: p r Px Py Tx Ty max_steps seed. Exact 64-bit Fp arithmetic,
 * 128-bit modular products, affine EC, O(1) memory (no BSGS table). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
typedef unsigned __int128 u128; typedef __int128 i128;
static uint64_t P,R;
static inline uint64_t addm(uint64_t a,uint64_t b){uint64_t c=a+b;if(c<a||c>=P)c-=P;return c;}
static inline uint64_t subm(uint64_t a,uint64_t b){return a>=b?a-b:a+P-b;}
static inline uint64_t mulm(uint64_t a,uint64_t b){return (u128)a*b%P;}
static inline uint64_t sq(uint64_t a){return mulm(a,a);}
static inline uint64_t invm(uint64_t a){i128 t=0,newt=1;uint64_t r=P,newr=a;while(newr){uint64_t q=r/newr;uint64_t tmp=r-q*newr;r=newr;newr=tmp;i128 tt=t-(i128)q*newt;t=newt;newt=tt;}if(t<0)t+=P;return (uint64_t)t;}
static uint64_t addR(uint64_t a,uint64_t b){uint64_t c=a+b;if(c<a||c>=R)c-=R;return c;}
static uint64_t subR(uint64_t a,uint64_t b){return a>=b?a-b:a+R-b;}
static uint64_t mulR(uint64_t a,uint64_t b){return (u128)a*b%R;}
static uint64_t powR(uint64_t a,uint64_t e){uint64_t r=1;while(e){if(e&1)r=mulR(r,a);a=mulR(a,a);e>>=1;}return r;}
static uint64_t invR(uint64_t a){return powR(a,R-2);}
typedef struct{uint64_t x,y;} Aff;
static Aff ec_add(Aff A,Aff B){
 if(A.x==0&&A.y==0)return B; if(B.x==0&&B.y==0)return A;
 if(A.x==B.x){ if((A.y+B.y)%P==0)return (Aff){0,0}; uint64_t m=mulm(addm(addm(sq(A.x),sq(A.x)),sq(A.x)),invm(addm(A.y,A.y))); uint64_t z=subm(subm(sq(m),A.x),A.x); return (Aff){z,subm(mulm(m,subm(A.x,z)),A.y)}; }
 uint64_t m=mulm(subm(B.y,A.y),invm(subm(B.x,A.x))); uint64_t z=subm(subm(sq(m),A.x),B.x); return (Aff){z,subm(mulm(m,subm(A.x,z)),A.y)};
}
static Aff ec_mul(Aff A,uint64_t k){Aff out={0,0};while(k){if(k&1)out=ec_add(out,A);A=ec_add(A,A);k>>=1;}return out;}
static Aff inc[16]; static uint64_t da[16],db[16]; static int NINC=16;
static inline void step(Aff*X,uint64_t*a,uint64_t*b){int i=X->x&(NINC-1);*X=ec_add(*X,inc[i]);*a=addR(*a,da[i]);*b=addR(*b,db[i]);}
static uint64_t rng=0x123456789abcdefULL;static uint64_t rnd(){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
static double now_s(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}
int main(int argc,char**argv){
 if(argc<8)return 2;
 P=strtoull(argv[1],0,10);R=strtoull(argv[2],0,10);
 Aff G={strtoull(argv[3],0,10),strtoull(argv[4],0,10)};
 Aff T={strtoull(argv[5],0,10),strtoull(argv[6],0,10)};
 uint64_t N=strtoull(argv[7],0,10); rng=argc>8?strtoull(argv[8],0,10):rng;
 unsigned long long tlim=argc>9?strtoull(argv[9],0,10):0; double deadline=tlim?now_s()+tlim/1000.0:0; int timedout=0;
 for(int i=0;i<NINC;i++){da[i]=rnd()%R+1;db[i]=rnd()%R+1;inc[i]=ec_add(ec_mul(G,da[i]),ec_mul(T,db[i]));}
 uint64_t s_found=0;int found=0;unsigned long long steps=0,attempts=0;
 while(!found&&steps<N&&!timedout){
  attempts++;
  uint64_t a0=rnd()%R,b0=rnd()%R;Aff Y=ec_add(ec_mul(G,a0),ec_mul(T,b0));uint64_t a=a0,b=b0;
  uint64_t ta=a,tb=b;Aff X=Y; unsigned long long power=1,lam=0;
  for(;steps<N;){
   step(&Y,&a,&b);steps++;lam++;
   if(tlim && (steps&0x3fff)==0 && now_s()>=deadline){timedout=1;break;}
   if(Y.x==X.x&&Y.y==X.y){
    uint64_t dbd=subR(b,tb);
    if(dbd){uint64_t dad=subR(ta,a);uint64_t s=mulR(dad,invR(dbd));
     if(ec_mul(G,s).x==T.x&&ec_mul(G,s).y==T.y){s_found=s;found=1;break;}}
    break;
   }
   if(lam==power){X=Y;ta=a;tb=b;power*=2;lam=0;}
  }
 }
 printf("found=%d s=%llu steps=%llu restarts=%llu verify=%d timeout=%d\n",found,(unsigned long long)s_found,steps,(unsigned long long)(attempts?attempts-1:0),found&&(ec_mul(G,s_found).x==T.x&&ec_mul(G,s_found).y==T.y),timedout);
 return found?0:1;
}
