/* Exp 683 exploration: forward complete-quotient sums over each half of the period (corr 0.99996, Var(half)/h = 0.44 sigma^2 near 1e7). */
/* explore: halves of the period of sqrt p. Forward complete quotients x_i=(P_i+sqrt p)/Q_i, i=1..l.
   H1 = sum_{i<=l/2} log x_i, H2 = rest. Also log continuant of first half digits (q(u)). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int argc,char**argv){ long lo=atol(argv[1]),hi=atol(argv[2]); double lam=M_PI*M_PI/(12*log(2));
  char *c=calloc(hi+1,1); for(long i=2;i*i<=hi;i++) if(!c[i]) for(long j=i*i;j<=hi;j+=i) c[j]=1;
  for(long p=lo|1;p<hi;p+=2){ if(c[p]) continue; double s=sqrt((double)p); long a0=(long)s; while(a0*a0>p)a0--; while((a0+1)*(a0+1)<=p)a0++;
    long P=a0,Q=p-a0*a0; int l=0; static double lx[2000000]; static long dig[2000000];
    if(Q==1){ lx[0]=log(a0+s); dig[0]=2*a0; l=1; } /* p = a0^2+1: period 1 */
    else while(1){ long a=(a0+P)/Q; lx[l]=log((P+s)/Q); dig[l]=a; l++; long Pn=a*Q-P; long Qn=(p-Pn*Pn)/Q; P=Pn;Q=Qn; if(Q==1){ lx[l]=log(P+s); dig[l]=a0+P; l++; break;} }
    /* lx[0..l-1] are log x_1..x_l with x_l=a0+sqrt p (last) */
    double tot=0; for(int i=0;i<l;i++) tot+=lx[i];
    int h=(l-1)/2; double H1=0,H2=0; for(int i=0;i<h;i++) H1+=lx[i]; for(int i=l-1-h;i<l-1;i++) H2+=lx[i];
    /* log continuant of digits a_1..a_h */
    double lq=0, r=0; /* q_k/q_{k-1} ratio recursion */ double qq1=1,qq0=0; double lg=0;
    for(int i=0;i<h;i++){ double qn=dig[i]*qq1+qq0; qq0=qq1; qq1=qn; double sc=qq1; lg+=log(sc); qq0/=sc; qq1=1; }
    printf("%ld %d %.6f %.6f %.6f %.6f\n",p,l,tot-lam*l,H1-lam*h,H2-lam*h,lg-lam*h); }
  return 0; }
