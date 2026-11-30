#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "unif01.h"
#include "bbattery.h"
static FILE *f; static uint32_t buf[1<<16]; static size_t pos=0,len=0; static unsigned long long used=0;
static unsigned int getbits(void){ if(pos==len){ len=fread(buf,4,1<<16,f); pos=0; if(!len){ fprintf(stderr,"\n*** FIN DE ARCHIVO tras %llu palabras de 32 bits ***\n",used); exit(3);} } used++; return buf[pos++]; }
static double getu01(void){ return getbits()/4294967296.0; }
static void wr(void*p){ (void)p; }
int main(int argc,char**argv){
  if(argc<3){fprintf(stderr,"uso: tu archivo {small|crush|big}\n");return 1;}
  f=fopen(argv[1],"rb"); if(!f){perror("abrir");return 1;}
  unif01_Gen *g=unif01_CreateExternGenBits(argv[1],getbits);
  if(!strcmp(argv[2],"small")) bbattery_SmallCrush(g); else if(!strcmp(argv[2],"crush")) bbattery_Crush(g); else bbattery_BigCrush(g);
  fprintf(stderr,"palabras de 32 bits consumidas: %llu\n",used); return 0; }
