#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m){ return (a*b)%m; }
static uint64_t powmod(uint64_t b, uint64_t e, uint64_t m){ uint64_t r=1; b%=m; while(e){ if(e&1) r=mulmod(r,b,m); b=mulmod(b,b,m); e>>=1;} return r; }
static uint64_t s[4]={1,2,3,4};
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static uint64_t xoshiro(void){ uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17; s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45); return r; }
int main(void){
  const uint32_t LIM=200000000; uint8_t *c=calloc(LIM/16+1,1);   /* solo impares */
  for(uint32_t i=3;(uint64_t)i*i<LIM;i+=2) if(!(c[i>>4]>>((i>>1)&7)&1)) for(uint32_t j=i*i;j<LIM;j+=2*i) c[j>>4]|=1<<((j>>1)&7);
  struct timespec a,b; double sum=0; uint64_t d=1, cnt=0;   /* d(1)=1 por el primo 2 */
  clock_gettime(CLOCK_MONOTONIC,&a);
  for(uint32_t p=3;p<LIM;p+=2) if(!(c[p>>4]>>((p>>1)&7)&1)){ uint32_t q=p; while(q){d++;q/=10;} d--; /* d acumula digitos */ sum+=(double)powmod(10,d,p)/p; cnt++; d++; }
  clock_gettime(CLOCK_MONOTONIC,&b);
  double t=(b.tv_sec-a.tv_sec)+(b.tv_nsec-a.tv_nsec)*1e-9;
  printf("Residuo (C, sin criba): %llu valores en %.2f s = %.1f M valores/s (media %.4f)\n",(unsigned long long)cnt,t,cnt/t/1e6,sum/cnt);
  uint64_t x=0; clock_gettime(CLOCK_MONOTONIC,&a); for(uint64_t i=0;i<400000000ULL;i++) x+=xoshiro(); clock_gettime(CLOCK_MONOTONIC,&b);
  t=(b.tv_sec-a.tv_sec)+(b.tv_nsec-a.tv_nsec)*1e-9; printf("xoshiro256** (C):       400000000 valores en %.2f s = %.1f M valores/s (%llu)\n",t,4e8/t/1e6,(unsigned long long)(x&1));
  return 0; }
