/* Familia del residuo nicoleano: r(n) = b^{d_b(n)} mod p_n, d_b(n) = digitos en base b de la concatenacion de los n primeros primos.
   modo 0: residuo (16 bits altos de r/p). modo 1: control b^n mod p_n.  modo 2: b^{d(n)} mod p_{n+1} (modulo desplazado).
   Salida: uint16 little-endian, 16 bits por valor.  Uso: gen base conteo modo salida.bin */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
typedef unsigned __int128 u128;
static uint64_t powmod(uint64_t b, uint64_t e, uint64_t m){ uint64_t r=1%m; b%=m; while(e){ if(e&1) r=(u128)r*b%m; b=(u128)b*b%m; e>>=1;} return r; }
static int digits_base(uint64_t p, int b){ int c=0; while(p){c++; p/=b;} return c; }
int main(int argc,char**argv){
  if(argc<5){fprintf(stderr,"uso\n");return 1;}
  int base=atoi(argv[1]); uint64_t count=strtoull(argv[2],0,10); int mode=atoi(argv[3]); FILE*out=strcmp(argv[4],"-")?fopen(argv[4],"wb"):stdout;
  double x=(double)count+3; uint64_t lim=(uint64_t)(x*(log(x)+log(log(x))+2));
  uint8_t*c=calloc(lim/16+2,1);
  for(uint64_t i=3;i*i<=lim;i+=2) if(!(c[i>>4]>>((i>>1)&7)&1)) for(uint64_t j=i*i;j<=lim;j+=2*i) c[j>>4]|=1<<((j>>1)&7);
  #define ISP(v) ((v)==2 || (((v)&1) && !(c[(v)>>4]>>(((v)>>1)&7)&1)))
  uint64_t n=0,d=0,prev=0; uint16_t *buf=malloc(1<<20); size_t nb=0; uint64_t pend_d=0;
  /* modo 2 necesita el primo siguiente: se procesa con un retardo de uno */
  uint64_t held=0, held_d=0;
  for(uint64_t v=2; v<=lim && n<count; v = (v==2)?3:v+2){
    if(!ISP(v)) continue;
    uint64_t r, m;
    if(mode==2){ if(held){ r=powmod(base,held_d,v); m=v; n++; goto emit; } held=v; held_d=d+digits_base(v,base); d=held_d; continue; }
    d += digits_base(v,base); n++;
    if(mode==0){ r=powmod(base,d,v); m=v; } else { r=powmod(base,n,v); m=v; }
    emit:
    buf[nb++]=(uint16_t)(((u128)r<<16)/m);
    if(nb==(1<<19)){ fwrite(buf,2,nb,out); nb=0; }
    if(mode==2){ held=v; held_d=d + digits_base(v,base)*0; } 
  }
  if(nb) fwrite(buf,2,nb,out); fclose(out); return 0; }
