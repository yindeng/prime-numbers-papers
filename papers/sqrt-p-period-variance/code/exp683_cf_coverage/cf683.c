/* Exp 683: per prime p (every step-th prime in [lo,hi)): period length l of sqrt p, T = number of reduced states (P,Q) of discriminant 4p, D = log eps - lambda*l (same D as exp 639).
   usage: cf683 lo hi step > out (columns p l T D) */
/* per prime: l, D, and T = number of reduced (P,Q) states of discriminant 4p:
   reduced: 0 < P <= a0, a0 - P < Q <= a0 + P, Q | p - P^2  (Q>0), these are the states (P_i,Q_i) visited by CF cycles */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static int *spf;
int main(int argc,char**argv){ long lo=atol(argv[1]),hi=atol(argv[2]); int step=atoi(argv[3]); double lam=M_PI*M_PI/(12*log(2));
  spf=calloc(hi+1,sizeof(int)); for(long i=2;i<=hi;i++) if(!spf[i]) for(long j=i;j<=hi;j+=i) if(!spf[j]) spf[j]=i;
  int cnt=0;
  for(long p=lo|1;p<hi;p+=2){ if(spf[p]!=p) continue; if((cnt++)%step) continue;
    double s=sqrt((double)p); long a0=(long)s; while(a0*a0>p)a0--; while((a0+1)*(a0+1)<=p)a0++;
    long P=a0,Q=p-a0*a0; long l=0; double tot=0;
    if(Q==1){ l=1; tot=log(a0+s); } /* p = a0^2+1: period 1, the first state is already terminal */
    else while(1){ long a=(a0+P)/Q; tot+=log((P+s)/Q); l++; long Pn=a*Q-P; long Qn=(p-Pn*Pn)/Q; P=Pn;Q=Qn; if(Q==1){ tot+=log(P+s); l++; break;} }
    long T=0;
    for(long PP=1;PP<=a0;PP++){ long n=p-PP*PP; /* enumerate divisors of n */
      long ps[20]; int es[20], k=0; long t=n; while(t>1){ long q=spf[t]; int e=0; while(t%q==0){t/=q;e++;} ps[k]=q; es[k]=e; k++; }
      long ds[4096]; int nd=1; ds[0]=1; for(int i=0;i<k;i++){ int cur=nd; long pw=1; for(int e=1;e<=es[i];e++){ pw*=ps[i]; for(int j=0;j<cur;j++) ds[nd++]=ds[j]*pw; } }
      for(int j=0;j<nd;j++){ long d=ds[j]; if(d>a0-PP && d<=a0+PP) T++; } }
    printf("%ld %ld %ld %.6f\n",p,l,T,tot-lam*l); }
  return 0; }
