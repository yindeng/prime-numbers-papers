/* Exp 293, post hoc control: the same overlapping block counts for a pseudo-random bit sequence (splitmix64).
   Usage: ./control293 NBITS K SEED > raw ; then python3 serial293.py raw */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
static uint64_t s; static uint64_t sm(void){ uint64_t z=(s+=0x9e3779b97f4a7c15ULL); z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL; z=(z^(z>>27))*0x94d049bb133111ebULL; return z^(z>>31); }
int main(int argc,char**argv){ long N=atol(argv[1]); int K=atoi(argv[2]); s=strtoull(argv[3],0,10); long nb=1L<<K; long *c=calloc(nb,sizeof(long)); uint32_t w=0,mask=nb-1; uint64_t r=0; int left=0;
 for(long i=0;i<N;i++){ if(!left){r=sm();left=64;} int b=r&1; r>>=1; left--; w=((w<<1)|b)&mask; if(i+1>=K) c[w]++; }
 for(long i=0;i<nb;i++) printf("B%d %ld %ld\n",K,i,c[i]); return 0;}
