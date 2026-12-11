/* exp263: per-gap histograms of consecutive prime pairs and moment sums of consecutive triples,
   by residue classes.  Sieve core copied from lib/primelab/consres.c (exp255/256), unchanged.
   Pairs (p, p') with 17 <= p < x:  H line "H x q a b g count" for q in HQ, every g (even, < 800).
   Triples (p, p', p'') with 17 <= p < x: "T x q a b c N S1 S2 Q1 Q2 P PP" for q in TQ, where
   g1 = p'-p, g2 = p''-p', S1 = sum g1, S2 = sum g2, Q1 = sum g1^2, Q2 = sum g2^2, P = sum g1*g2, PP = sum (g1*g2)^2.
   usage: tri263 nthreads x1 x2 ... (increasing checkpoints, cumulative from 17) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>

#define M 27720
#define GB 400
#define SEG (1u<<19)
static const int HQ[] = {3,4,5,7,8,9,11,12,15,24};
#define NH (int)(sizeof(HQ)/sizeof(HQ[0]))
static const int TQ[] = {3,4,5,7,8,9,11,12};
#define NT (int)(sizeof(TQ)/sizeof(TQ[0]))
#define NS 7
static uint8_t modtab[NT][M];
static uint32_t *base; static size_t nbase;

typedef struct { uint64_t s, e; uint32_t *H; uint64_t *Tr[NT]; uint64_t npairs, ntrip; int bad; } job_t;

static void make_base(uint64_t lim) {
  char *c = calloc(lim+1,1); base = malloc(sizeof(uint32_t)*(lim/2+10)); nbase=0;
  for (uint64_t i=3;i<=lim;i+=2) if(!c[i]){ base[nbase++]=(uint32_t)i; for(uint64_t j=i*i;j<=lim;j+=2*i) c[j]=1; }
  free(c);
}
static void seg_sieve(uint64_t lo, unsigned char *flag) {
  memset(flag,1,SEG); uint64_t hi = lo + 2ULL*SEG;
  for (size_t k=0;k<nbase;k++){ uint64_t p=base[k]; if (p*p>=hi) break;
    uint64_t st = p*p; if (st<lo){ st = ((lo+p-1)/p)*p; if(!(st&1)) st+=p; }
    for (uint64_t m=(st-lo)/2; m<SEG; m+=p) flag[m]=0; }
  if (lo<=1) flag[0]=0;
}
/* job counts pairs and triples whose first prime p1 lies in [s, e), p1 >= 17 */
static void *work(void *arg) {
  job_t *J=arg; unsigned char *flag=malloc(SEG);
  uint64_t lo = J->s | 1; uint64_t p1=0, p2=0; uint32_t r1=0, r2=0;
  for (;;) {
    seg_sieve(lo, flag);
    for (uint32_t i=0;i<SEG;i++) if (flag[i]) {
      uint64_t p = lo+2ULL*i; uint32_t r = (uint32_t)(p % M);
      if (p2 && p2 < J->e) { uint64_t g=p-p2; if (g/2>=GB) J->bad=1; else { J->H[(size_t)r2*GB + g/2]++; J->npairs++; } }
      if (p1 && p1 < J->e) { uint64_t g1=p2-p1, g2=p-p2;
        for (int qi=0;qi<NT;qi++){ int q=TQ[qi]; int idx=(modtab[qi][r1]*q + modtab[qi][r2])*q + modtab[qi][r];
          uint64_t *A = J->Tr[qi] + (size_t)idx*NS; A[0]++; A[1]+=g1; A[2]+=g2; A[3]+=g1*g1; A[4]+=g2*g2; A[5]+=g1*g2; A[6]+=g1*g1*g2*g2; }
        J->ntrip++; }
      if (p2 && p2 >= J->e) { free(flag); return NULL; }
      p1 = p2; r1 = r2; if (p >= 17) { p2 = p; r2 = r; } else { p2 = 0; }
      if (p1 && p1 < 17) p1 = 0;
    }
    lo += 2ULL*SEG;
  }
}
int main(int argc, char **argv) {
  int T = atoi(argv[1]); int nck = argc-2; uint64_t ck[64];
  for (int i=0;i<nck;i++) ck[i]=(uint64_t)strtod(argv[2+i],NULL);
  for (int qi=0;qi<NT;qi++) for (int r=0;r<M;r++) modtab[qi][r]=(uint8_t)(r%TQ[qi]);
  make_base((uint64_t)sqrt((double)ck[nck-1]) + 2000000);
  uint32_t **H = malloc(sizeof(uint32_t*)*T); uint64_t *Tr[64][NT];
  for (int t=0;t<T;t++){ H[t]=calloc((size_t)M*GB,sizeof(uint32_t));
    for (int qi=0;qi<NT;qi++) Tr[t][qi]=calloc((size_t)TQ[qi]*TQ[qi]*TQ[qi]*NS,sizeof(uint64_t)); }
  uint64_t from=17, totp=0, tott=0;
  for (int c=0;c<nck;c++) {
    uint64_t to = ck[c]; job_t J[64]; pthread_t th[64];
    for (int t=0;t<T;t++){ J[t].s = from + (to-from)/T*t; J[t].e = (t==T-1)? to : from + (to-from)/T*(t+1);
      J[t].H=H[t]; for (int qi=0;qi<NT;qi++) J[t].Tr[qi]=Tr[t][qi]; J[t].npairs=J[t].ntrip=0; J[t].bad=0;
      pthread_create(&th[t],NULL,work,&J[t]); }
    int bad=0; for (int t=0;t<T;t++){ pthread_join(th[t],NULL); totp+=J[t].npairs; tott+=J[t].ntrip; bad|=J[t].bad; }
    if (bad) { fprintf(stderr,"gap overflow\n"); return 1; }
    printf("# checkpoint x=%.0f pairs=%llu triples=%llu\n",(double)to,(unsigned long long)totp,(unsigned long long)tott);
    for (int qi=0;qi<NH;qi++){ int q=HQ[qi];
      static double C[24][24][GB]; memset(C,0,sizeof C);
      for (int t=0;t<T;t++) for (uint32_t r=0;r<M;r++){ uint32_t *row=H[t]+(size_t)r*GB;
        for (int k=1;k<GB;k++) if (row[k]) C[r%q][(r+2*k)%q][k]+=row[k]; }
      for (int a=0;a<q;a++) for (int b=0;b<q;b++) for (int k=1;k<GB;k++) if (C[a][b][k]>0)
        printf("H %.0f %d %d %d %d %.0f\n",(double)to,q,a,b,2*k,C[a][b][k]);
    }
    for (int qi=0;qi<NT;qi++){ int q=TQ[qi];
      for (int idx=0; idx<q*q*q; idx++){ uint64_t s[NS]={0};
        for (int t=0;t<T;t++) for (int j=0;j<NS;j++) s[j]+=Tr[t][qi][(size_t)idx*NS+j];
        if (s[0]) { printf("T %.0f %d %d %d %d",(double)to,q,idx/(q*q),(idx/q)%q,idx%q);
          for (int j=0;j<NS;j++) printf(" %llu",(unsigned long long)s[j]); printf("\n"); } }
    }
    fflush(stdout); from = to;
  }
  return 0;
}
