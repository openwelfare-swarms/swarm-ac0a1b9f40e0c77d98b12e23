#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <time.h>
#ifndef DPBITS
#define DPBITS 30
#endif
typedef unsigned __int128 u128;
typedef __int128 i128;
typedef struct { uint64_t v[4]; } Fp;
static const Fp PMOD={{0xFFFFFFFEFFFFFC2FULL,0xFFFFFFFFFFFFFFFFULL,0xFFFFFFFFFFFFFFFFULL,0xFFFFFFFFFFFFFFFFULL}};
static const uint64_t CHI=0x1000003D1ULL;
static inline int fzero(Fp a){return !(a.v[0]|a.v[1]|a.v[2]|a.v[3]);}
static inline int feq(Fp a,Fp b){return a.v[0]==b.v[0]&&a.v[1]==b.v[1]&&a.v[2]==b.v[2]&&a.v[3]==b.v[3];}
static inline Fp fu(uint64_t x){Fp r={{x,0,0,0}};return r;}
static inline Fp fone(void){return fu(1);}
static int fge(Fp a){for(int i=3;i>=0;i--){if(a.v[i]>PMOD.v[i])return 1;if(a.v[i]<PMOD.v[i])return 0;}return 1;}
static void fsubp(Fp *a){uint64_t br=0;for(int i=0;i<4;i++){u128 x=(u128)a->v[i]-PMOD.v[i]-br;a->v[i]=(uint64_t)x;br=(x>>127)&1;}}
static Fp fadd(Fp a,Fp b){Fp r;u128 c=0;for(int i=0;i<4;i++){u128 x=(u128)a.v[i]+b.v[i]+c;r.v[i]=(uint64_t)x;c=x>>64;}if(c||fge(r))fsubp(&r);return r;}
static Fp fsub(Fp a,Fp b){Fp r;u128 br=0;for(int i=0;i<4;i++){u128 x=(u128)a.v[i]-b.v[i]-br;r.v[i]=(uint64_t)x;br=(x>>127)&1;}if(br){u128 c=0;for(int i=0;i<4;i++){u128 x=(u128)r.v[i]+PMOD.v[i]+c;r.v[i]=(uint64_t)x;c=x>>64;}}return r;}
static Fp fneg(Fp a){if(fzero(a))return a;return fsub(fu(0),a);}
static Fp fmul(Fp a,Fp b){
 uint64_t r[8]={0};
 for(int i=0;i<4;i++){u128 c=0;for(int j=0;j<4;j++){u128 x=(u128)a.v[i]*b.v[j]+r[i+j]+c;r[i+j]=(uint64_t)x;c=x>>64;}int k=i+4;while(c){u128 x=(u128)r[k]+c;r[k]=(uint64_t)x;c=x>>64;k++;}}
 uint64_t s[5]={r[0],r[1],r[2],r[3],0},prod[5];u128 c=0;
 for(int i=0;i<4;i++){u128 x=(u128)r[4+i]*CHI+c;prod[i]=(uint64_t)x;c=x>>64;}prod[4]=(uint64_t)c;
 u128 acc=0;for(int i=0;i<5;i++){u128 x=(u128)s[i]+prod[i]+acc;s[i]=(uint64_t)x;acc=x>>64;}
 while(s[4]){uint64_t top=s[4];s[4]=0;u128 x=(u128)top*CHI;uint64_t lo=(uint64_t)x,hi=(uint64_t)(x>>64);x=(u128)s[0]+lo;s[0]=(uint64_t)x;uint64_t cc=x>>64;x=(u128)s[1]+hi+cc;s[1]=(uint64_t)x;cc=x>>64;x=(u128)s[2]+cc;s[2]=(uint64_t)x;cc=x>>64;x=(u128)s[3]+cc;s[3]=(uint64_t)x;s[4]=(uint64_t)(x>>64);}
 Fp out={{s[0],s[1],s[2],s[3]}};while(fge(out))fsubp(&out);return out;
}
static inline Fp fsqr(Fp a){return fmul(a,a);} 
static Fp finv(Fp a){
 Fp res=fone(),base=a;static const Fp E={{0xFFFFFFFEFFFFFC2DULL,0xFFFFFFFFFFFFFFFFULL,0xFFFFFFFFFFFFFFFFULL,0xFFFFFFFFFFFFFFFFULL}};
 for(int bit=255;bit>=0;bit--){res=fsqr(res);if((E.v[bit>>6]>>(bit&63))&1)res=fmul(res,base);}return res;
}
typedef struct{Fp x,y;} Aff;typedef struct{Fp X,Y,Z;} Jac;
static inline int jinf(Jac a){return fzero(a.Z);}static inline Jac jfrom(Aff a){return (Jac){a.x,a.y,fone()};}
static Aff jaff(Jac a){if(jinf(a))return (Aff){fu(0),fu(0)};Fp iz=finv(a.Z),z2=fsqr(iz);return (Aff){fmul(a.X,z2),fmul(a.Y,fmul(z2,iz))};}
static Jac jdbl(Jac a){if(jinf(a))return a;Fp y2=fsqr(a.Y),y4=fsqr(y2),s=fmul(fadd(fadd(y2,y2),fadd(y2,y2)),a.X);Fp x2=fsqr(a.X),m=fadd(fadd(x2,x2),x2);Fp x3=fsub(fsqr(m),fadd(s,s));Fp e=fadd(fadd(y4,y4),fadd(y4,y4));e=fadd(e,e);Fp y3=fsub(fmul(m,fsub(s,x3)),e);Fp z3=fmul(fadd(a.Y,a.Y),a.Z);return (Jac){x3,y3,z3};}
static Jac jadd_aff(Jac a,Aff b){if(jinf(a))return jfrom(b);Fp z1z1=fsqr(a.Z),u2=fmul(b.x,z1z1),s2=fmul(b.y,fmul(a.Z,z1z1));Fp h=fsub(u2,a.X),r=fsub(s2,a.Y);if(fzero(h)){if(fzero(r))return jdbl(a);return (Jac){fu(0),fu(0),fu(0)};}Fp hh=fsqr(h),hhh=fmul(h,hh),v=fmul(a.X,hh);Fp x3=fsub(fsub(fsqr(r),hhh),fadd(v,v));Fp y3=fsub(fmul(r,fsub(v,x3)),fmul(a.Y,hhh));Fp z3=fmul(a.Z,h);return (Jac){x3,y3,z3};}
static Aff GB[70],G,Q;static u128 LVAL,NVAL;
static Jac jmul_known(u128 k){Jac r={fu(0),fu(0),fu(0)};for(int i=0;i<70;i++)if((k>>i)&1)r=jadd_aff(r,GB[i]);return r;}
static Aff jmulG_aff(u128 k){return jaff(jmul_known(k));}
static Jac jQplus(u128 k){Jac r=jfrom(Q);for(int i=0;i<70;i++)if((k>>i)&1)r=jadd_aff(r,GB[i]);return r;}
static uint64_t rst[64];static u128 rnd128(int id){uint64_t a=rst[id];a^=a<<13;a^=a>>7;a^=a<<17;rst[id]=a;uint64_t b=(uint64_t)(a*0x9e3779b97f4a7c15ULL);b^=b<<13;b^=b>>7;b^=b<<17;return ((u128)b<<64)|a;}
#define NW 1024
#define TABBITS 21
#define TSIZE (1<<TABBITS)
typedef struct{Fp x,y;u128 st,sm;uint8_t typ,used;} Entry;static Entry *table;static pthread_mutex_t lock=PTHREAD_MUTEX_INITIALIZER;
static volatile int found=0;static u128 found_t=0;static uint64_t total_updates=0;
static volatile uint64_t live_steps[8];static volatile uint64_t live_table_used=0;
static volatile int monitor_stop=0;
static uint64_t now_ns(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return (uint64_t)t.tv_sec*1000000000ULL+t.tv_nsec;}
static uint64_t hpt(Fp x,Fp y){uint64_t h=x.v[0]^(x.v[1]*0x9e3779b97f4a7c15ULL)^(y.v[0]<<1);h^=h>>29;h*=0xbf58476d1ce4e5b9ULL;h^=h>>32;return h&(TSIZE-1);}
static uint64_t jumps[16];static Aff jpts[16];
typedef struct{int id;double deadline;uint64_t steps;} Arg;
static void init_walk(Jac *X,u128 *st,u128 *sm,uint8_t *ty,int id){*ty=rnd128(id)&1;u128 s=rnd128(id)%NVAL;if(*ty==0){*X=jmul_known(LVAL+s);}else{*X=jQplus(s);}*st=s;*sm=0;}
static void *worker(void *vp){Arg *a=vp;Jac X[NW];u128 st[NW],sm[NW];uint8_t ty[NW];Fp pref[NW+1],invz[NW];uint64_t steps=0;
 for(int i=0;i<NW;i++)init_walk(&X[i],&st[i],&sm[i],&ty[i],a->id);
 while(!found && (double)now_ns()/1e9<a->deadline){
  pref[0]=fone();for(int i=0;i<NW;i++)pref[i+1]=fmul(pref[i],X[i].Z);Fp ia=finv(pref[NW]);
  for(int i=NW;i-->0;){invz[i]=fmul(ia,pref[i]);ia=fmul(ia,X[i].Z);}
  for(int i=0;i<NW;i++){
   Fp z2=fsqr(invz[i]),xx=fmul(X[i].X,z2),yy=fmul(X[i].Y,fmul(z2,invz[i]));
   if((xx.v[0]&((1ULL<<DPBITS)-1))==0){
    pthread_mutex_lock(&lock);uint64_t h=hpt(xx,yy);int k=0;
    while(k<TSIZE&&table[h].used){if(feq(table[h].x,xx)&&feq(table[h].y,yy)){if(table[h].typ!=ty[i]){u128 tame=(ty[i]==0)?(st[i]+sm[i]):(table[h].st+table[h].sm);u128 wild=(ty[i]==1)?(st[i]+sm[i]):(table[h].st+table[h].sm);i128 cc=(i128)LVAL+(i128)tame-(i128)wild;if(cc>=(i128)LVAL&&cc<(i128)NVAL){u128 cand=(u128)cc;Jac chk=jmul_known(cand);Aff cp=jaff(chk);if(feq(cp.x,Q.x)&&feq(cp.y,Q.y)){found=1;found_t=cand;total_updates=steps;}}}break;}h=(h+1)&(TSIZE-1);k++;}
   if(!found&&k<TSIZE&&!table[h].used){table[h]=(Entry){xx,yy,st[i],sm[i],ty[i],1};__sync_fetch_and_add(&live_table_used,1);}
    pthread_mutex_unlock(&lock);
   }
   int idx=(xx.v[0]^xx.v[1]^xx.v[2]^xx.v[3])&15;X[i]=jadd_aff(X[i],jpts[idx]);sm[i]+=jumps[idx];steps++;
   if((steps&65535)==0)live_steps[a->id]=steps;
   if(steps>3000000000ULL)init_walk(&X[i],&st[i],&sm[i],&ty[i],a->id);
  }
 }
 live_steps[a->id]=steps;a->steps=steps;return NULL;
}
static void *monitor(void *vp){
 double start=*(double*)vp;
 while(!monitor_stop){
  struct timespec ts={5,0};nanosleep(&ts,NULL);
  if(monitor_stop)break;
  uint64_t ups=0;for(int i=0;i<8;i++)ups+=live_steps[i];
  double now=(double)now_ns()/1e9,wall=now-start;
  fprintf(stderr,"progress updates=%llu wall=%.3f updates_per_second=%.0f table_used=%llu\n",(unsigned long long)ups,wall,wall>0?(double)ups/wall:0.0,(unsigned long long)live_table_used);
  fflush(stderr);
 }
 return NULL;
}
static void printhex(Fp a){printf("%016llx%016llx%016llx%016llx",(unsigned long long)a.v[3],(unsigned long long)a.v[2],(unsigned long long)a.v[1],(unsigned long long)a.v[0]);}
int main(int argc,char**argv){
 /* secp256k1 generator and Puzzle #70 Q */ if(argc>1&&strcmp(argv[1],"check")==0){
  u128 known=((u128)0x34ULL<<64)|0x9b84b6431a6c4ef1ULL;
  /* parser omitted; known scalar is 0x349b84b6431a6c4ef1 = 70-bit decimal */
 }
 G.x=(Fp){{0x59f2815b16f81798ULL,0x29bfcdb2dce28d9ULL,0x55a06295ce870b07ULL,0x79be667ef9dcbbacULL}};G.y=(Fp){{0x9c47d08ffb10d4b8ULL,0xfd17b448a6855419ULL,0x5da4fbfc0e1108a8ULL,0x483ada7726a3c465ULL}};
 Q.x=(Fp){{0x8665bc0121248483ULL,0x4e7cbd3e5466af95ULL,0xbc1097b5aed31f2eULL,0x90e6900a58d33393ULL}};Q.y=(Fp){{0xf9a5443ef8e77ce0ULL,0x3295722f28f07c95ULL,0xfd15e009b103b4a8ULL,0xd7319f127105f492ULL}};
 LVAL=(u128)1<<69;NVAL=(u128)1<<70;
 GB[0]=G;for(int i=1;i<70;i++)GB[i]=jaff(jdbl(jfrom(GB[i-1])));
 if(argc>1&&strcmp(argv[1],"check")==0){
  u128 tk=((u128)0x34ULL<<64)|0x9b84b6431a6c4ef1ULL;Aff chk=jaff(jmul_known(tk));printf("check_eq=%d\n",feq(chk.x,Q.x)&&feq(chk.y,Q.y));return feq(chk.x,Q.x)&&feq(chk.y,Q.y)?0:1;
 }
 for(int i=0;i<64;i++)rst[i]=0x9e3779b97f4a7c15ULL*(i+1);
 for(int i=0;i<16;i++){jumps[i]=((u128)1<<37)+ (rnd128(0)%((u128)1<<38));Aff jp=jmulG_aff(jumps[i]);jpts[i]=jp;}
 table=calloc(TSIZE,sizeof(Entry));if(!table)return 2;
 double timeout=argc>1?atof(argv[1]):3600.0;double start=(double)now_ns()/1e9,deadline=start+timeout;
 pthread_t th[8],mon;pthread_create(&mon,NULL,monitor,&start);
 Arg args[8];for(int i=0;i<8;i++){args[i]=(Arg){i,deadline,0};pthread_create(&th[i],NULL,worker,&args[i]);}for(int i=0;i<8;i++)pthread_join(th[i],NULL);
 monitor_stop=1;pthread_join(mon,NULL);
 uint64_t ups=0;for(int i=0;i<8;i++)ups+=args[i].steps;
 double wall=(double)now_ns()/1e9-start;printf("found=%d t=%llu hex=",found,(unsigned long long)found_t);if(found){printf("%llx%016llx",(unsigned long long)(uint64_t)(found_t>>64),(unsigned long long)found_t);}printf(" updates=%llu wall=%.3f\n",(unsigned long long)ups,wall);return found?0:1;
}
