/* Exp 293, after review: null calibration of the serial-test statistics.  For NSIM pseudo-random bit sequences of length
   NBITS (splitmix64, seeds SEED0..), prints nabla psi^2_k for k = 1..K (same definitions as serial293.py).
   Usage: ./calib293 NBITS K NSIM SEED0 > part.txt  (seeds SEED0 .. SEED0+NSIM-1) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static uint64_t s; static uint64_t sm(void){ uint64_t z=(s+=0x9e3779b97f4a7c15ULL); z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL; z=(z^(z>>27))*0x94d049bb133111ebULL; return z^(z>>31); }
int main(int argc,char**argv){ long N=atol(argv[1]); int K=atoi(argv[2]); int NS=atoi(argv[3]); long S0=argc>4?atol(argv[4]):1000; long nb=1L<<K;
 double *c=malloc(nb*sizeof(double)), *m=malloc(nb*sizeof(double));
 for(int sim=0;sim<NS;sim++){ s=S0+sim; memset(c,0,nb*sizeof(double)); uint32_t w=0,mask=nb-1; uint64_t r=0; int left=0;
  for(long i=0;i<N;i++){ if(!left){r=sm();left=64;} int b=r&1; r>>=1; left--; w=((w<<1)|b)&mask; if(i+1>=K) c[w]+=1; }
  double n=0; for(long i=0;i<nb;i++) n+=c[i];
  double psi[64]; psi[0]=0; memcpy(m,c,nb*sizeof(double)); long sz=nb;
  for(int k=K;k>=1;k--){ double q=0; for(long i=0;i<sz;i++) q+=m[i]*m[i]; psi[k]=((double)sz/n)*q-n;
    long half=sz/2; for(long i=0;i<half;i++) m[i]=m[i]+m[i+half]; sz=half; }   /* drop the oldest (high) bit */
  printf("SIM %ld",S0+sim); for(int k=1;k<=K;k++) printf(" %.4f",psi[k]-psi[k-1]); printf("\n"); fflush(stdout); }
 return 0;}
