/* exp 644: pi_k(x) = sum_{p<=x} p^k, k = 1,2,3, versus li(x^{k+1}).
   Segmented Eratosthenes; per 1e6-segment exact u128 sums, accumulated in __float128.
   Exact at every prime below 1e6, every 1e4 below 1e8, every 1e6 above computes E_k = (pi_k - li(x^{k+1})) log x / x^{k+1/2}
   in __float128 (li via Ei series, all terms positive).
   Positive log-measure: an interval whose end signs differ counts the positive part by linear interpolation of E
   in log x (fix after review: the left-endpoint rule overcounted within prime gaps below 1e6).
   Evaluation starts at x = 2 (fix after review: it started at 10, which hid the positive values at x = 2, 3).  Prints: a decimated table (about NPD points per
   decade, log-spaced) and, for each k, every sign change (bracketing grid points) and the log-measure of
   {E_k > 0} per decade.  build: gcc -O3 -fopenmp -o pk644 pk644.c -lquadmath -lm ; run: ./pk644 X */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <quadmath.h>
typedef unsigned __int128 u128; typedef uint64_t u64; typedef __float128 Q;
#define SEG 1000000ULL
static Q Ei(Q u){ /* u > 0 */ Q s=0, t=1; for(int n=1;n<2000;n++){ t*=u/n; Q a=t/n; s+=a; if(a<s*1e-36Q) break; }
  return s + 0.5772156649015328606065120900824024Q + logq(u); }
static Q liq(Q x){ return Ei(logq(x)) - 1.0451637801174927848445888891946131Q; }
int main(int argc,char**argv){
  u64 X=atoll(argv[1]); u64 nseg=X/SEG; u64 R=(u64)sqrt((double)X)+2;
  char *c=calloc(R+1,1); u64 *P=malloc(8*R); int np=0;
  for(u64 i=2;i<=R;i++) if(!c[i]){ P[np++]=i; for(u64 j=i*i;j<=R;j+=i) c[j]=1; }
  /* parallel: per segment sums S1,S2,S3 exact (u128), plus for segment 0 fine checkpoints */
  u128 (*Ssum)[3]=malloc(sizeof(u128)*3*nseg); u128 (*Ssub)[100][3]=calloc(100,sizeof(u128)*300); /* 1e4 sub-steps for x < 1e8 */
  #pragma omp parallel
  { char *b=malloc(SEG);
    #pragma omp for schedule(dynamic,4)
    for(u64 s=0;s<nseg;s++){ u64 L=s*SEG; for(u64 i=0;i<SEG;i++) b[i]=1; if(s==0){ b[0]=b[1]=0; }
      for(int k=0;k<np;k++){ u64 p=P[k]; if(p*p>=L+SEG) break; u64 st=p*p>L? p*p : ((L+p-1)/p)*p; for(u64 j=st;j<L+SEG;j+=p) b[j-L]=0; }
      u128 a=0,bb=0,cc=0; for(u64 i=0;i<SEG;i++){ if(b[i]){ u64 n=L+i; u128 n2=(u128)n*n; a+=n; bb+=n2; cc+=n2*n; }
        if(s<100 && (i+1)%10000==0){ Ssub[s][i/10000][0]=a; Ssub[s][i/10000][1]=bb; Ssub[s][i/10000][2]=cc; } }
      Ssum[s][0]=a; Ssum[s][1]=bb; Ssum[s][2]=cc; }
  }
  /* fine checkpoints below 1e6 from a direct sieve */
  Q S[3]={0,0,0}; int sgn[3]={0,0,0}; Q pos[3][16]={{0}}; long ncross[3][16]={{0}}; int first[3]={0,0,0}; Q eprev[3]={0,0,0}; Q lastx=0;
  int NPD=200; Q nextout=2;
  #define EVAL(XX) do{ Q x=(XX), L=logq(x); \
      for(int k=0;k<3;k++){ Q e=(S[k]-liq(powq(x,k+2)))*L/powq(x,k+1.5Q); int sg=e>0?1:-1; \
        if(lastx>0){ int dec=(int)floorq(log10q(x)); Q w=logq(x/lastx); \
          if(sgn[k]>0 && sg>0) pos[k][dec]+=w; else if(sgn[k]!=sg){ Q f=eprev[k]/(eprev[k]-e); pos[k][dec]+= sgn[k]>0 ? f*w : (1-f)*w; } \
          if(sg!=sgn[k]){ ncross[k][dec]++; if(sg>0 && !first[k]){ first[k]=1; printf("first positive k=%d between %.0f and %.0f\n",k+1,(double)lastx,(double)x);} \
            if(x>=1e6Q) printf("cross k=%d between %.0f and %.0f -> %s\n",k+1,(double)lastx,(double)x,sg>0?"positive":"negative"); } } \
        sgn[k]=sg; E[k]=e; eprev[k]=e; } \
      lastx=x; if(x>=nextout){ printf("x %.0f E1 %.6f E2 %.6f E3 %.6f\n",(double)x,(double)E[0],(double)E[1],(double)E[2]); nextout*=powq(10,1.0Q/NPD); } }while(0)
  Q E[3];
  /* below 1e6: exact, evaluating just before each prime (the minimum of the sawtooth) and at each
     prime (the maximum); between primes E decreases, so these points capture every sign change. */
  { char *b=calloc(SEG,1); for(u64 i=2;i<SEG;i++) b[i]=1; for(u64 i=2;i*i<SEG;i++) if(b[i]) for(u64 j=i*i;j<SEG;j+=i) b[j]=0;
    for(u64 n=2;n<SEG;n++){ if(!b[n]) continue;
      if(n>=3){ EVAL((Q)n*(1-1e-25Q)); }
      S[0]+=n; S[1]+=(Q)n*n; S[2]+=(Q)n*n*n;
      if(n>=2){ EVAL((Q)n); } }
    S[0]=S[1]=S[2]=0; }
  for(u64 s=0;s<nseg;s++){
    if(s>=1 && s<100){ Q base[3]={S[0],S[1],S[2]}; for(int j=0;j<99;j++){ for(int k=0;k<3;k++) S[k]=base[k]+(Q)Ssub[s][j][k]; EVAL((Q)(s*SEG+(j+1)*10000ULL)); } for(int k=0;k<3;k++) S[k]=base[k]; }
    for(int k=0;k<3;k++) S[k]+=(Q)Ssum[s][k]; EVAL((Q)((s+1)*SEG)); }
  for(int k=0;k<3;k++){ printf("posmeasure k=%d",k+1); for(int d=0;d<=(int)log10((double)X);d++) printf(" %d:%.6f",d,(double)pos[k][d]); printf("\n"); printf("crossings k=%d",k+1); for(int d=0;d<=(int)log10((double)X);d++) printf(" %d:%ld",d,ncross[k][d]); printf("\n"); }
}
