/* Exp 687: pi_k(x) = sum_{p<=x} p^k for k in KS[] = {1, 1/2, 4, 5} against li(x^{k+1}) (adapted from exp 644's pk644.c,
   which did k = 1, 2, 3). E_k = (pi_k - li(x^{k+1})) log x / x^{k+1/2}.
   Sums: k = 1 exact (u128 per segment); k = 1/2, 4, 5 in long double per 1e6-segment (relative error ~1e-18,
   far below the 1/sqrt(x) scale of E_k), accumulated across segments in __float128. li via the Ei series in __float128.
   Evaluation as in pk644 after its review fixes: from x = 2, exact just before and at every prime below 1e6, every 1e4
   below 1e8, every 1e6 above; positive log-measure by linear interpolation of E in log x across sign changes.
   Output: 'x X E(1) E(1/2) E(4) E(5)' at about NPD points per decade; 'posmeasure k=..' and 'crossings k=..' per decade.
   build: gcc -O3 -fopenmp -o pk687 pk687.c -lquadmath -lm ; run: ./pk687 X */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <quadmath.h>
typedef unsigned __int128 u128; typedef uint64_t u64; typedef __float128 Q;
#define SEG 1000000ULL
#define NK 4
static const double KS[NK]={1.0,0.5,4.0,5.0};
static Q Ei(Q u){ Q s=0, t=1; for(int n=1;n<5000;n++){ t*=u/n; Q a=t/n; s+=a; if(a<s*1e-36Q && n>u) break; }
  return s + 0.5772156649015328606065120900824024Q + logq(u); }
static Q liq(Q x){ return Ei(logq(x)) - 1.0451637801174927848445888891946131Q; }
static inline void addp(Q *S,u64 n){ long double r=sqrtl((long double)n), n2=(long double)n*(long double)n, n4=n2*n2; S[0]+=(Q)n; S[1]+=(Q)r; S[2]+=(Q)n4; S[3]+=(Q)n4*(Q)n; }
int main(int argc,char**argv){
  u64 X=atoll(argv[1]); u64 nseg=X/SEG; u64 R=(u64)sqrt((double)X)+2;
  char *c=calloc(R+1,1); u64 *P=malloc(8*R); int np=0;
  for(u64 i=2;i<=R;i++) if(!c[i]){ P[np++]=i; for(u64 j=i*i;j<=R;j+=i) c[j]=1; }
  Q (*Ssum)[NK]=malloc(sizeof(Q)*NK*nseg); Q (*Ssub)[100][NK]=calloc(100,sizeof(Q)*100*NK);
  #pragma omp parallel
  { char *b=malloc(SEG);
    #pragma omp for schedule(dynamic,4)
    for(u64 s=0;s<nseg;s++){ u64 L=s*SEG; for(u64 i=0;i<SEG;i++) b[i]=1; if(s==0){ b[0]=b[1]=0; }
      for(int k=0;k<np;k++){ u64 p=P[k]; if(p*p>=L+SEG) break; u64 st=p*p>L? p*p : ((L+p-1)/p)*p; for(u64 j=st;j<L+SEG;j+=p) b[j-L]=0; }
      u128 a=0; long double h=0,f4=0,f5=0;
      for(u64 i=0;i<SEG;i++){ if(b[i]){ u64 n=L+i; long double ln=(long double)n, n2=ln*ln, n4=n2*n2; a+=n; h+=sqrtl(ln); f4+=n4; f5+=n4*ln; }
        if(s<100 && (i+1)%10000==0){ Ssub[s][i/10000][0]=(Q)a; Ssub[s][i/10000][1]=(Q)h; Ssub[s][i/10000][2]=(Q)f4; Ssub[s][i/10000][3]=(Q)f5; } }
      Ssum[s][0]=(Q)a; Ssum[s][1]=(Q)h; Ssum[s][2]=(Q)f4; Ssum[s][3]=(Q)f5; }
  }
  Q S[NK]={0}; int sgn[NK]={0}; Q pos[NK][16]={{0}}; long ncross[NK][16]={{0}}; int first[NK]={0}; Q eprev[NK]={0}; Q lastx=0; Q E[NK];
  int NPD=200; Q nextout=2;
  #define EVAL(XX) do{ Q x=(XX), L=logq(x); \
      for(int k=0;k<NK;k++){ Q kk=(Q)KS[k]; Q e=(S[k]-liq(powq(x,kk+1)))*L/powq(x,kk+0.5Q); int sg=e>0?1:-1; \
        if(lastx>0){ int dec=(int)floorq(log10q(x)); Q w=logq(x/lastx); \
          if(sgn[k]>0 && sg>0) pos[k][dec]+=w; else if(sgn[k]!=sg){ Q f=eprev[k]/(eprev[k]-e); pos[k][dec]+= sgn[k]>0 ? f*w : (1-f)*w; } \
          if(sg!=sgn[k]){ ncross[k][dec]++; if(sg>0 && !first[k]){ first[k]=1; printf("first positive k=%g between %.0f and %.0f\n",KS[k],(double)lastx,(double)x);} } } \
        sgn[k]=sg; E[k]=e; eprev[k]=e; } \
      lastx=x; if(x>=nextout){ printf("x %.0f",(double)x); for(int k=0;k<NK;k++) printf(" %.6f",(double)E[k]); printf("\n"); nextout*=powq(10,1.0Q/NPD); } }while(0)
  { char *b=calloc(SEG,1); for(u64 i=2;i<SEG;i++) b[i]=1; for(u64 i=2;i*i<SEG;i++) if(b[i]) for(u64 j=i*i;j<SEG;j+=i) b[j]=0;
    for(u64 n=2;n<SEG;n++){ if(!b[n]) continue;
      if(n>=3){ EVAL((Q)n*(1-1e-25Q)); }
      addp(S,n); EVAL((Q)n); }
    for(int k=0;k<NK;k++) S[k]=0; }
  for(u64 s=0;s<nseg;s++){
    if(s>=1 && s<100){ Q base[NK]; for(int k=0;k<NK;k++) base[k]=S[k]; for(int j=0;j<99;j++){ for(int k=0;k<NK;k++) S[k]=base[k]+Ssub[s][j][k]; EVAL((Q)(s*SEG+(j+1)*10000ULL)); } for(int k=0;k<NK;k++) S[k]=base[k]; }
    for(int k=0;k<NK;k++) S[k]+=Ssum[s][k]; EVAL((Q)((s+1)*SEG)); }
  for(int k=0;k<NK;k++){ printf("posmeasure k=%g",KS[k]); for(int d=0;d<=(int)log10((double)X);d++) printf(" %d:%.6f",d,(double)pos[k][d]); printf("\n"); printf("crossings k=%g",KS[k]); for(int d=0;d<=(int)log10((double)X);d++) printf(" %d:%ld",d,ncross[k][d]); printf("\n"); }
}
