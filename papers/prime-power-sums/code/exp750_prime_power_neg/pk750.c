/* exp 750: pi_k(x) = sum_{p<=x} p^k for fractional/negative k, versus li(x^{k+1}).
   Structure follows exp 644's pk644.c, but sums p^k in __float128 (powq) for a list K[] of real k.
   E_k(x) = (pi_k(x) - li(x^{k+1})) * log x / x^{k+1/2}. Below 1e6: exact, evaluated just-before and at
   each prime (captures every sign change of the sawtooth). 1e6..1e8: 1e4 sub-steps per 1e6 segment.
   Above 1e8: per 1e6 segment. Tracks per-decade positive log-measure (linear-in-log interpolation at
   crossings) and crossing counts, and prints a decimated table of E_k (NPD points/decade).
   build: gcc -O3 -fopenmp -o pk750 pk750.c -lquadmath -lm ;  run: ./pk750 X */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <quadmath.h>
typedef uint64_t u64; typedef __float128 Q;
#define SEG 1000000ULL
#define NK 5
static const double K[NK] = {-0.25, -0.40, -0.60, -0.75, -0.90};

static Q Ei(Q u){ Q s=0, t=1; for(int n=1;n<4000;n++){ t*=u/n; Q a=t/n; s+=a; if(fabsq(a)<fabsq(s)*1e-34Q && n>5) break; }
  return s + 0.5772156649015328606065120900824024Q + logq(u); }
static Q liq(Q x){ return Ei(logq(x)) - 1.0451637801174927848445888891946131Q; }

int main(int argc,char**argv){
  u64 X=atoll(argv[1]); u64 nseg=X/SEG; u64 R=(u64)sqrt((double)X)+2;
  char *c=calloc(R+1,1); u64 *P=malloc(8*R); int np=0;
  for(u64 i=2;i<=R;i++) if(!c[i]){ P[np++]=i; for(u64 j=i*i;j<=R;j+=i) c[j]=1; }
  Q (*Ssum)[NK]=malloc(sizeof(Q)*NK*nseg);
  u64 NSUB=100; Q (*Ssub)[100][NK]=calloc(100,sizeof(Q)*100*NK);
  #pragma omp parallel
  { char *b=malloc(SEG);
    #pragma omp for schedule(dynamic,4)
    for(u64 s=0;s<nseg;s++){ u64 L=s*SEG; for(u64 i=0;i<SEG;i++) b[i]=1; if(s==0){ b[0]=b[1]=0; }
      for(int t=0;t<np;t++){ u64 p=P[t]; if(p*p>=L+SEG) break; u64 st=p*p>L? p*p : ((L+p-1)/p)*p; for(u64 j=st;j<L+SEG;j+=p) b[j-L]=0; }
      Q acc[NK]={0}; for(u64 i=0;i<SEG;i++){
            if(b[i]){ Q pk; u64 n=L+i; for(int k=0;k<NK;k++){ pk=powq((Q)n,(Q)K[k]); acc[k]+=pk; } }
            if(s<100 && (i+1)%10000==0){ for(int k=0;k<NK;k++) Ssub[s][(i+1)/10000-1][k]=acc[k]; } }
      for(int k=0;k<NK;k++) Ssum[s][k]=acc[k]; }
    free(b);
  }
  Q S[NK]={0}; int sgn[NK]={0}; Q pos[NK][16]={{0}}; long ncross[NK][16]={{0}}; int first[NK]={0}; Q eprev[NK]={0}; Q lastx=0;
  int NPD=200; Q nextout=2, E[NK];
  #define EVAL(XX) do{ Q x=(XX), L=logq(x); \
      for(int k=0;k<NK;k++){ Q kk=(Q)K[k]; Q e=(S[k]-liq(powq(x,kk+1)))*L/powq(x,kk+0.5Q); int sg=e>0?1:-1; \
        if(lastx>0){ int dec=(int)floorq(log10q(x)); Q w=logq(x/lastx); \
          if(sgn[k]>0 && sg>0) pos[k][dec]+=w; else if(sgn[k]!=sg){ Q f=eprev[k]/(eprev[k]-e); pos[k][dec]+= sgn[k]>0 ? f*w : (1-f)*w; } \
          if(sg!=sgn[k]){ ncross[k][dec]++; if(sg>0 && !first[k]){ first[k]=1; printf("first positive k=%.2f between %.0f and %.0f\n",K[k],(double)lastx,(double)x);} } } \
        sgn[k]=sg; E[k]=e; eprev[k]=e; } \
      lastx=x; if(x>=nextout){ printf("x %.0f",(double)x); for(int k=0;k<NK;k++) printf(" %.6f",(double)E[k]); printf("\n"); nextout*=powq(10,1.0Q/NPD); } }while(0)
  { char *b=calloc(SEG,1); for(u64 i=2;i<SEG;i++) b[i]=1; for(u64 i=2;i*i<SEG;i++) if(b[i]) for(u64 j=i*i;j<SEG;j+=i) b[j]=0;
    for(u64 n=2;n<SEG;n++){ if(!b[n]) continue;
      if(n>=3){ EVAL((Q)n*(1-1e-25Q)); }
      for(int k=0;k<NK;k++) S[k]+=powq((Q)n,(Q)K[k]);
      EVAL((Q)n); }
    for(int k=0;k<NK;k++) S[k]=0; free(b); }
  for(u64 s=0;s<nseg;s++){
    if(s>=1 && s<100){ Q base[NK]; for(int k=0;k<NK;k++) base[k]=S[k];
      for(u64 j=0;j<NSUB-1;j++){ for(int k=0;k<NK;k++) S[k]=base[k]+Ssub[s][j][k]; EVAL((Q)(s*SEG+(j+1)*10000ULL)); }
      for(int k=0;k<NK;k++) S[k]=base[k]; }
    for(int k=0;k<NK;k++) S[k]+=Ssum[s][k]; EVAL((Q)((s+1)*SEG)); }
  int maxd=(int)log10((double)X);
  for(int k=0;k<NK;k++){ printf("posmeasure k=%.2f",K[k]); for(int d=0;d<=maxd;d++) printf(" %d:%.6f",d,(double)pos[k][d]); printf("\n");
    printf("crossings k=%.2f",K[k]); for(int d=0;d<=maxd;d++) printf(" %d:%ld",d,ncross[k][d]); printf("\n"); }
  return 0;
}
