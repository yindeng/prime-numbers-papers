/* exp752 post-hoc: genuine reduced-form cycle count (= narrow class number h+(4p)).
   Review finding: h=round(T/l) is NOT the number of cycles when cycles have
   unequal lengths (e.g. p=1000037, l=499, T=658 is two cycles 499+159, yet round(658/499)=1).
   This recomputes, for each prime, the true number of orbits of the CF reduction map on the
   T reduced states of discriminant 4p, so the variance can be binned by the genuine cycle
   count. Enumeration and transition are identical to lib/primelab/cfperiod.c (unchanged);
   this adds only the orbit count. Columns: p l T D hc  (hc = genuine cycle count).
   usage: cyc752 lo hi step > out */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static int *spf;
/* state key: P*(2<<20) + Q, both < 2^20 for p < ~1e12 */
static long *keys; static int *succ; static char *vis; static long cap=0;

static int cmpl(const void*a,const void*b){ long x=*(const long*)a,y=*(const long*)b; return (x>y)-(x<y); }
static long bsearch_key(long *arr,long n,long k){ long lo=0,hi=n-1; while(lo<=hi){ long m=(lo+hi)/2; if(arr[m]<k)lo=m+1; else if(arr[m]>k)hi=m-1; else return m;} return -1; }

int main(int argc,char**argv){ long lo=atol(argv[1]),hi=atol(argv[2]); int step=atoi(argv[3]); double lam=M_PI*M_PI/(12*log(2));
  spf=calloc(hi+1,sizeof(int)); for(long i=2;i<=hi;i++) if(!spf[i]) for(long j=i;j<=hi;j+=i) if(!spf[j]) spf[j]=i;
  int cnt=0;
  for(long p=lo|1;p<hi;p+=2){ if(spf[p]!=p) continue; if((cnt++)%step) continue;
    double s=sqrt((double)p); long a0=(long)s; while(a0*a0>p)a0--; while((a0+1)*(a0+1)<=p)a0++;
    /* period length l and D (same as cfperiod) */
    long P=a0,Q=p-a0*a0; long l=0; double tot=0;
    if(Q==1){ l=1; tot=log(a0+s); }
    else while(1){ long a=(a0+P)/Q; tot+=log((P+s)/Q); l++; long Pn=a*Q-P; long Qn=(p-Pn*Pn)/Q; P=Pn;Q=Qn; if(Q==1){ tot+=log(P+s); l++; break;} }
    /* enumerate reduced states (same bounds as cfperiod's T loop), keyed */
    long T=0;
    for(long PP=1;PP<=a0;PP++){ long n=p-PP*PP;
      long ps[20]; int es[20], k=0; long t=n; while(t>1){ long q=spf[t]; int e=0; while(t%q==0){t/=q;e++;} ps[k]=q; es[k]=e; k++; }
      long ds[4096]; int nd=1; ds[0]=1; for(int i=0;i<k;i++){ int cur=nd; long pw=1; for(int e=1;e<=es[i];e++){ pw*=ps[i]; for(int j=0;j<cur;j++) ds[nd++]=ds[j]*pw; } }
      for(int j=0;j<nd;j++){ long d=ds[j]; if(d>a0-PP && d<=a0+PP){
        if(T>=cap){ cap = cap? cap*2 : 65536; keys=realloc(keys,cap*sizeof(long)); succ=realloc(succ,cap*sizeof(int)); vis=realloc(vis,cap); }
        keys[T]= PP*(1L<<21) + d; T++; } } }
    qsort(keys,T,sizeof(long),cmpl);
    /* successor of each state */
    for(long i=0;i<T;i++){ long PP=keys[i]>>21, Qd=keys[i]&((1L<<21)-1);
      long a=(a0+PP)/Qd; long Pn=a*Qd-PP; long Qn=(p-Pn*Pn)/Qd; long sk=Pn*(1L<<21)+Qn;
      long si=bsearch_key(keys,T,sk); succ[i]=(int)si; vis[i]=0; }
    /* count orbits */
    long hc=0; for(long i=0;i<T;i++){ if(vis[i])continue; hc++; long j=i; while(j>=0 && !vis[j]){ vis[j]=1; j=succ[j]; } }
    printf("%ld %ld %ld %.6f %ld\n",p,l,T,tot-lam*l,hc); }
  return 0; }
