/* exp754: palindrome-half decomposition of the sqrt(p) continued-fraction period sum.
   For each prime p (every step-th in [lo,hi)), compute the period length l, the reduction-map
   orbit count c (same enumeration as lib/primelab/cfperiod.c, exp 752), and the two half-sums of
   the per-step logs g_i = log((P_i+sqrt p)/Q_i):
      SL = sum_{i=1..floor(l/2)} g_i,   SR = sum_{i=floor(l/2)+1..l} g_i   (so log eps = SL+SR).
   The period recursion and orbit enumeration are the exp639/683 ones now in lib cfperiod; this adds
   only the half-split, for the exp-754 variance decomposition. D = log eps - lambda*l = SL+SR-lambda*l.
   usage: decomp754 lo hi step > out      (columns: p l c SL SR) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static int *spf;
static long *keys; static int *succ; static char *vis; static long cap=0;
static double g[262144];  /* per-step logs of one period (file scope: avoids a 2 MB stack frame) */
static int cmpl(const void*a,const void*b){ long x=*(const long*)a,y=*(const long*)b; return (x>y)-(x<y); }
static long bskey(long*arr,long n,long k){ long lo=0,hi=n-1; while(lo<=hi){ long m=(lo+hi)/2; if(arr[m]<k)lo=m+1; else if(arr[m]>k)hi=m-1; else return m;} return -1; }

int main(int argc,char**argv){ long lo=atol(argv[1]),hi=atol(argv[2]); int step=atoi(argv[3]);
  spf=calloc(hi+1,sizeof(int)); for(long i=2;i<=hi;i++) if(!spf[i]) for(long j=i;j<=hi;j+=i) if(!spf[j]) spf[j]=i;
  int cnt=0;
  for(long p=lo|1;p<hi;p+=2){ if(spf[p]!=p) continue; if((cnt++)%step) continue;
    double s=sqrt((double)p); long a0=(long)s; while(a0*a0>p)a0--; while((a0+1)*(a0+1)<=p)a0++;
    /* first pass: period length l and the per-step logs, accumulated so we can split at l/2 */
    long P=a0,Q=p-a0*a0; long l=0; int ok=1;
    if(Q==1){ l=1; g[0]=log(a0+s); }
    else { while(1){ long a=(a0+P)/Q; if(l<262144) g[l]=log((P+s)/Q); else {ok=0;} l++;
             long Pn=a*Q-P; long Qn=(p-Pn*Pn)/Q; P=Pn;Q=Qn; if(Q==1){ if(l<262144) g[l]=log(P+s); else {ok=0;} l++; break;} } }
    if(!ok){ fprintf(stderr,"period too long at p=%ld (l=%ld)\n",p,l); continue; }
    long h=l/2; double SL=0,SR=0; for(long i=0;i<l;i++){ if(i<h) SL+=g[i]; else SR+=g[i]; }
    /* orbit count c (reduction map on reduced states of disc 4p) */
    long T=0;
    for(long PP=1;PP<=a0;PP++){ long n=p-PP*PP;
      long ps[20]; int es[20], k=0; long t=n; while(t>1){ long q=spf[t]; int e=0; while(t%q==0){t/=q;e++;} ps[k]=q; es[k]=e; k++; }
      long ds[4096]; int nd=1; ds[0]=1; for(int i=0;i<k;i++){ int cur=nd; long pw=1; for(int e=1;e<=es[i];e++){ pw*=ps[i]; for(int j=0;j<cur;j++) ds[nd++]=ds[j]*pw; } }
      for(int j=0;j<nd;j++){ long d=ds[j]; if(d>a0-PP && d<=a0+PP){
        if(T>=cap){ cap=cap?cap*2:65536; keys=realloc(keys,cap*sizeof(long)); succ=realloc(succ,cap*sizeof(int)); vis=realloc(vis,cap); }
        keys[T]=PP*(1L<<21)+d; T++; } } }
    qsort(keys,T,sizeof(long),cmpl);
    for(long i=0;i<T;i++){ long PP=keys[i]>>21, Qd=keys[i]&((1L<<21)-1);
      long a=(a0+PP)/Qd; long Pn=a*Qd-PP; long Qn=(p-Pn*Pn)/Qd; succ[i]=(int)bskey(keys,T,Pn*(1L<<21)+Qn); vis[i]=0; }
    long c=0; for(long i=0;i<T;i++){ if(vis[i])continue; c++; long j=i; while(j>=0 && !vis[j]){ vis[j]=1; j=succ[j]; } }
    printf("%ld %ld %ld %.8f %.8f\n",p,l,c,SL,SR); }
  return 0; }
