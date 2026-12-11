/* Exp 747: counts of n in [N0, N1] with n-1, n+1 (and both, = n^2-1) y-smooth, for y = sqrt(N0 N1)^a, a from the command line.
   Segmented: blocks of 1e7, divide by primes <= sqrt(N1 + 1); the cofactor > 1 is prime. usage: ps746 N0 N1 a1 a2 ... */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
typedef unsigned long long u64;
int main(int argc,char**argv){
  u64 N0=strtoull(argv[1],0,10), N1=strtoull(argv[2],0,10); int na=argc-3; double y[32], nm=sqrt((double)N0*N1);
  for(int i=0;i<na;i++) y[i]=pow(nm,atof(argv[3+i]));
  u64 R=(u64)sqrt((double)N1+1)+2; char*c=malloc(R+1); memset(c,1,R+1); c[0]=c[1]=0;
  for(u64 i=2;i*i<=R;i++) if(c[i]) for(u64 j=i*i;j<=R;j+=i) c[j]=0;
  u64 *pr=malloc(R*8), np=0; for(u64 i=2;i<=R;i++) if(c[i]) pr[np++]=i;
  /* keep P+ for all m in [N0-1, N1+1] in a ring of the last two blocks is awkward; instead store P+ of m indexed by
     m-(N0-1) in one big array (range ~1.1e8 longs = 0.9 GB). */
  u64 span=(N1+1)-(N0-1)+1; u64 *Pp=malloc(span*8); if(!Pp){fprintf(stderr,"oom\n");return 1;}
  const u64 B=10000000; u64 *v=malloc((B+1)*8), *mx=malloc((B+1)*8);
  for(u64 lo=N0-1; lo<=N1+1; lo+=B){ u64 hi=lo+B-1; if(hi>N1+1) hi=N1+1; u64 L=hi-lo+1;
    for(u64 i=0;i<L;i++){ v[i]=lo+i; mx[i]=1; }
    for(u64 k=0;k<np;k++){ u64 p=pr[k]; u64 st=(p-lo%p)%p; for(u64 i=st;i<L;i+=p){ do v[i]/=p; while(v[i]%p==0); mx[i]=p; } }
    for(u64 i=0;i<L;i++) Pp[(lo+i)-(N0-1)] = v[i]>1? v[i] : mx[i]; }
  long J[32]={0},M0[32]={0},M1[32]={0}; u64 cnt=0;
  for(u64 n=N0;n<=N1;n++){ cnt++; u64 Pm=Pp[(n-1)-(N0-1)], Pp2=Pp[(n+1)-(N0-1)];
    for(int a=0;a<na;a++){ int s0=Pm<=y[a], s1=Pp2<=y[a]; M0[a]+=s0; M1[a]+=s1; J[a]+=s0&&s1; } }
  printf("# n in [%llu, %llu], %llu values\n",N0,N1,cnt);
  for(int a=0;a<na;a++) printf("%s %.6g %ld %ld %ld\n",argv[3+a],y[a],J[a],M0[a],M1[a]);
}
