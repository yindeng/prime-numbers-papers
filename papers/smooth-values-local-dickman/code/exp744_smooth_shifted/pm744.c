/* Exp 744: P+(p-1) and P+(p+1) for primes p in [LO, HI] (HI <= 4e9): histogram of a = ln P+ / ln p, bins 0.0005 on [0,1.0005].
   One block: sieve primes in [LO,HI]; for p-1 and p+1 values divide by primes <= sqrt(HI+1). usage: pm744 LO HI (checked against sympy for primes in [1e5, 2e5]) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
typedef unsigned long long u64;
int main(int argc,char**argv){
  u64 lo=strtoull(argv[1],0,10), hi=strtoull(argv[2],0,10), L=hi-lo+3;
  u64 R=(u64)sqrt((double)hi+2)+2; char*c=malloc(R+1); memset(c,1,R+1); c[0]=c[1]=0;
  for(u64 i=2;i*i<=R;i++) if(c[i]) for(u64 j=i*i;j<=R;j+=i) c[j]=0;
  /* values v[i] = lo-1+i for i=0..L-1 (covers p-1 and p+1) */
  u64 *v=malloc(L*8); uint32_t *mx=calloc(L,4); char *ip=malloc(L); memset(ip,1,L);
  for(u64 i=0;i<L;i++) v[i]=lo-1+i;
  for(u64 q=2;q<=R;q++){ if(!c[q]) continue;
    u64 st=(q-(lo-1)%q)%q;
    for(u64 i=st;i<L;i+=q){ if(lo-1+i!=q) ip[i]=0; while(v[i]%q==0) v[i]/=q; mx[i]=q; } }
  static long H[2][2100]; long np=0;
  for(u64 i=1;i+1<L;i++){ u64 p=lo-1+i; if(p<lo||p>hi||!ip[i]||p<2) continue; np++; double lp=log((double)p);
    for(int s=0;s<2;s++){ u64 j= s? i+1 : i-1; u64 P = v[j]>1 ? v[j] : mx[j]; if(P<mx[j]) P=mx[j];
      int b=(int)(log((double)P)/lp/0.0005); if(b>2099)b=2099; H[s][b]++; } }
  printf("# primes %ld\n",np);
  for(int s=0;s<2;s++) for(int b=0;b<2100;b++) if(H[s][b]) printf("%c %d %ld\n", s?'P':'M', b, H[s][b]);
}
