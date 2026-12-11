/* exp 750 post-hoc (post-review check): the limiting constant C_k = lim (pi_k - li(x^{k+1}))
   changes SIGN inside the constant-offset regime k<-1/2. Independent segmented sieve to 1e8,
   offset pi_k - li(x^{k+1}) at x=1e6,1e7,1e8 for k near -1/2, to confirm C_k<0 (share->0) for
   k in (~-0.544, -1/2) and C_k>0 (share->1) below. Compare to the RH finite-part formula
   C_k = li(2) + sum mu(m)/m log|zeta(-mk)| (see signcheck750.py).
   build: gcc -O3 -o signcheck750 signcheck750.c -lquadmath -lm ;  run: ./signcheck750 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <quadmath.h>
typedef uint64_t u64; typedef __float128 Q;
#define SEG 1000000ULL
#define NK 5
static const double K[NK] = {-0.52, -0.53, -0.544, -0.55, -0.60};
static const u64 CHK[3] = {1000000ULL, 10000000ULL, 100000000ULL};

static Q Ei(Q u){ Q s=0, t=1; for(int n=1;n<4000;n++){ t*=u/n; Q a=t/n; s+=a; if(fabsq(a)<fabsq(s)*1e-34Q && n>5) break; }
  return s + 0.5772156649015328606065120900824024Q + logq(u); }
static Q liq(Q x){ return Ei(logq(x)) - 1.0451637801174927848445888891946131Q; }

int main(void){
  u64 X=101000000ULL; u64 nseg=X/SEG; u64 R=(u64)sqrt((double)X)+2;
  char *c=calloc(R+1,1); u64 *P=malloc(8*R); int np=0;
  for(u64 i=2;i<=R;i++) if(!c[i]){ P[np++]=i; for(u64 j=i*i;j<=R;j+=i) c[j]=1; }
  Q S[NK]={0}; char *b=malloc(SEG);
  int ci=0;
  for(u64 s=0;s<nseg;s++){ u64 L=s*SEG; for(u64 i=0;i<SEG;i++) b[i]=1; if(s==0){ b[0]=b[1]=0; }
    for(int t=0;t<np;t++){ u64 p=P[t]; if(p*p>=L+SEG) break; u64 st=p*p>L? p*p : ((L+p-1)/p)*p; for(u64 j=st;j<L+SEG;j+=p) b[j-L]=0; }
    for(u64 i=0;i<SEG;i++){ if(b[i]){ u64 n=L+i; for(int k=0;k<NK;k++) S[k]+=powq((Q)n,(Q)K[k]);
        if(ci<3 && n>=CHK[ci]){ printf("x %llu", (unsigned long long)n);
          for(int k=0;k<NK;k++){ Q off=S[k]-liq(powq((Q)n,(Q)K[k]+1)); printf("  k=%.3f:%+.4f",K[k],(double)off); }
          printf("\n"); ci++; } } } }
  return 0;
}
