/* primelab consres (moved from exp255 mirror255.c; option -f new, exp256).
   Consecutive primes by residue class, for the mirror test.
   For consecutive primes p < p' (p >= 17), histogram H[p mod M][g/2] with M = 27720, g = p'-p.
   Pairs are counted when p < x. At each checkpoint x, for each modulus q | M, writes
   per ordered class pair (a,b): N, sum g, sum g^2.
   usage: consres [-f x0] nthreads x1 x2 ... (increasing checkpoints)
   -f x0: count only pairs with p >= x0 (default 17); checkpoints are then cumulative from x0. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>

#define M 27720
#define GB 400                     /* g/2 bins: gaps up to 798 */
#define SEG (1u<<19)               /* odd numbers per segment */
static const int QS[] = {3,4,5,7,8,9,10,11,12,15,24,30};
#define NQ (int)(sizeof(QS)/sizeof(QS[0]))

static uint32_t *base; static size_t nbase;

typedef struct { uint64_t s, e; uint32_t *H; uint64_t npairs; int bad; } job_t;

static void make_base(uint64_t lim) {
  char *c = calloc(lim+1,1); base = malloc(sizeof(uint32_t)*(lim/2+10)); nbase=0;
  for (uint64_t i=3;i<=lim;i+=2) if(!c[i]){ base[nbase++]=(uint32_t)i; for(uint64_t j=i*i;j<=lim;j+=2*i) c[j]=1; }
  free(c);
}

/* sieve odd numbers in [lo, lo+2*SEG), lo odd; flag[i]=1 if lo+2i prime */
static void seg_sieve(uint64_t lo, unsigned char *flag) {
  memset(flag,1,SEG); uint64_t hi = lo + 2ULL*SEG;
  for (size_t k=0;k<nbase;k++){ uint64_t p=base[k]; if (p*p>=hi) break;
    uint64_t st = p*p; if (st<lo){ st = ((lo+p-1)/p)*p; if(!(st&1)) st+=p; }
    for (uint64_t m=(st-lo)/2; m<SEG; m+=p) flag[m]=0; }
  if (lo<=1) flag[0]=0;  /* 1 is not prime */
}

static void *work(void *arg) {
  job_t *J=arg; unsigned char *flag=malloc(SEG);
  uint64_t lo = J->s | 1; uint64_t prev=0;
  for (;;) {
    seg_sieve(lo, flag);
    for (uint32_t i=0;i<SEG;i++) if (flag[i]) {
      uint64_t p = lo+2ULL*i;
      if (prev) { uint64_t g=p-prev; if (g/2>=GB) { J->bad=1; } else { J->H[(prev%M)*GB + g/2]++; J->npairs++; } }
      if (p>=J->e) { free(flag); return NULL; }
      prev = (p>=17) ? p : 0;
    }
    lo += 2ULL*SEG;
  }
}

int main(int argc, char **argv) {
  uint64_t from = 17;
  if (argc > 2 && strcmp(argv[1], "-f") == 0) { from = (uint64_t)strtod(argv[2], NULL); if (from < 17) from = 17; argv += 2; argc -= 2; }
  int T = atoi(argv[1]); int nck = argc-2; uint64_t ck[64];
  for (int i=0;i<nck;i++) ck[i]=(uint64_t)strtod(argv[2+i],NULL);
  make_base((uint64_t)sqrt((double)ck[nck-1]) + 2000000);
  uint32_t **H = malloc(sizeof(uint32_t*)*T);
  for (int t=0;t<T;t++) H[t]=calloc((size_t)M*GB,sizeof(uint32_t));
  uint64_t tot=0;
  for (int c=0;c<nck;c++) {
    uint64_t to = ck[c]; job_t J[64]; pthread_t th[64];
    for (int t=0;t<T;t++){ J[t].s = from + (to-from)/T*t; J[t].e = (t==T-1)? to : from + (to-from)/T*(t+1);
      J[t].H=H[t]; J[t].npairs=0; J[t].bad=0; pthread_create(&th[t],NULL,work,&J[t]); }
    int bad=0; for (int t=0;t<T;t++){ pthread_join(th[t],NULL); tot+=J[t].npairs; bad|=J[t].bad; }
    /* note: each job counts pairs (prev,p) with s <= prev < e (prev >= 17) */
    if (bad) { fprintf(stderr,"gap overflow\n"); return 1; }
    /* overflow guard for uint32 cells */
    printf("# checkpoint x=%.0f pairs=%llu\n",(double)to,(unsigned long long)tot);
    for (int qi=0;qi<NQ;qi++){ int q=QS[qi];
      static double N[30][30],S1[30][30],S2[30][30];
      memset(N,0,sizeof N); memset(S1,0,sizeof S1); memset(S2,0,sizeof S2);
      for (int t=0;t<T;t++) for (uint32_t r=0;r<M;r++){ uint32_t *row=H[t]+(size_t)r*GB;
        for (int k=1;k<GB;k++) if (row[k]) { double n=row[k], g=2.0*k; int a=r%q, b=(r+2*k)%q;
          N[a][b]+=n; S1[a][b]+=n*g; S2[a][b]+=n*g*g; } }
      for (int a=0;a<q;a++) for (int b=0;b<q;b++) if (N[a][b]>0)
        printf("%.0f %d %d %d %.0f %.0f %.0f\n",(double)to,q,a,b,N[a][b],S1[a][b],S2[a][b]);
    }
    fflush(stdout); from = to;
  }
  return 0;
}
