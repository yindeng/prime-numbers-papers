/* Exp 295 development program (scratch, run before pred295.txt): checkpoints from 1e4, 40 per decade, a <= 14; superseded by count295.c. Usage: ./dev 1000000000 40 */
#include <stdio.h>
#include "../../lib/primelab/omegaseg.h"
#define AM 40
int main(int argc,char**argv){ uint64_t X=strtoull(argv[1],0,10); int PER=atoi(argv[2]); uint64_t C=1ULL<<26;
 uint32_t *P; int np=omegaseg_primes(X+2,&P); uint8_t *O=malloc(C+1);
 int64_t S[AM]={0}, N[AM]={0}, L=1; /* L = sum_{m<=n+1} lambda(m), starts at lambda(1)+... */
 double next=1e4; L=1+(-1); /* lambda(1)+lambda(2) = 0 ; we start n=2 so n+1=3 */
 for(uint64_t x0=2;x0<=X;x0+=C){ uint64_t len=C; if(x0+len>X+1) len=X+1-x0; omegaseg_window(x0,len+1,O,P,np);
  for(uint64_t i=0;i<len;i++){ uint64_t n=x0+i; int a=O[i]; int l1=(O[i+1]&1)?-1:1; S[a]+=l1; N[a]++; L+=l1;
   if((double)n>=next){ printf("X %llu L %lld",(unsigned long long)n,(long long)L); for(int k=1;k<=14;k++) printf(" %lld %lld",(long long)S[k],(long long)N[k]); printf("\n"); next*=pow(10.0,1.0/PER);} } }
 return 0;}
