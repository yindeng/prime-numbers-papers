/* primelab cfperiod: per prime p (every step-th prime in [lo,hi)), the continued-fraction period of
   sqrt(p): period length l, D = log eps - lambda*l (lambda = pi^2/(12 log 2)), and T = the number of
   reduced states (P,Q) of discriminant 4p.
   Moved unchanged from exp 683 cf683.c (whose period recursion and D are exp 639 cf639.c); the "cyc"
   option (a 4th argument) was added for exp 753 and leaves the default 3-argument output byte-identical.
   reduced state: 0 < P <= a0, a0 - P < Q <= a0 + P, Q | p - P^2 (Q>0) -- the states (P_i,Q_i) visited by
   continued-fraction cycles of discriminant 4p.
   usage: cfperiod lo hi step [cyc] > out
     columns: p l T D         (default)
              p l T D hc       (with the literal 4th arg "cyc": hc = number of orbits of the reduction
                                map on the reduced states = the reduced-form cycle count of disc 4p) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int *spf;
static long *keys; static int *succ; static char *vis; static long cap=0;
static int cmpl(const void*a,const void*b){ long x=*(const long*)a,y=*(const long*)b; return (x>y)-(x<y); }
static long bsearch_key(long *arr,long n,long k){ long lo=0,hi=n-1; while(lo<=hi){ long m=(lo+hi)/2; if(arr[m]<k)lo=m+1; else if(arr[m]>k)hi=m-1; else return m;} return -1; }

int main(int argc,char**argv){ long lo=atol(argv[1]),hi=atol(argv[2]); int step=atoi(argv[3]);
  int cyc = (argc>4 && strcmp(argv[4],"cyc")==0);
  double lam=M_PI*M_PI/(12*log(2));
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
      for(int j=0;j<nd;j++){ long d=ds[j]; if(d>a0-PP && d<=a0+PP){
        if(cyc){ if(T>=cap){ cap=cap?cap*2:65536; keys=realloc(keys,cap*sizeof(long)); succ=realloc(succ,cap*sizeof(int)); vis=realloc(vis,cap); } keys[T]=PP*(1L<<21)+d; }
        T++; } } }
    if(!cyc){ printf("%ld %ld %ld %.6f\n",p,l,T,tot-lam*l); continue; }
    /* cyc mode: count orbits of the reduction map on the T reduced states */
    qsort(keys,T,sizeof(long),cmpl);
    for(long i=0;i<T;i++){ long PP=keys[i]>>21, Qd=keys[i]&((1L<<21)-1);
      long a=(a0+PP)/Qd; long Pn=a*Qd-PP; long Qn=(p-Pn*Pn)/Qd; long sk=Pn*(1L<<21)+Qn;
      succ[i]=(int)bsearch_key(keys,T,sk); vis[i]=0; }
    long hc=0; for(long i=0;i<T;i++){ if(vis[i])continue; hc++; long j=i; while(j>=0 && !vis[j]){ vis[j]=1; j=succ[j]; } }
    printf("%ld %ld %ld %.6f %ld\n",p,l,T,tot-lam*l,hc); }
  return 0; }
