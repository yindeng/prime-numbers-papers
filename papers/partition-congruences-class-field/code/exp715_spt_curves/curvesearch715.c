// list curves [a1,a2,a3,a4,a6] with |a4|,|a6|<=B whose discriminant has primes only 2,3,l and multiplicative reduction (p∤c4) at 2,3,l; print a_p for p=2..43
#include <stdio.h>
#include <stdlib.h>
int P[]={2,3,5,7,11,13,17,19,23,29,31,37,41,43};
long ap(long a1,long a2,long a3,long a4,long a6,int p){ long c=0; for(long x=0;x<p;x++) for(long y=0;y<p;y++){ long L=(y*y+a1*x*y+a3*y), R=(x*x*x+a2*x*x+a4*x+a6); if((((L-R)%p)+p)%p==0) c++; } return p-c; }
int main(int argc,char**argv){ int l=atoi(argv[1]); int B=atoi(argv[2]);
 for(long a1=0;a1<=1;a1++) for(long a2=-1;a2<=1;a2++) for(long a3=0;a3<=1;a3++) for(long a4=-B;a4<=B;a4++) for(long a6=-B;a6<=B;a6++){
  long b2=a1*a1+4*a2,b4=2*a4+a1*a3,b6=a3*a3+4*a6,b8=a1*a1*a6+4*a2*a6-a1*a3*a4+a2*a3*a3-a4*a4; long c4=b2*b2-24*b4;
  __int128 D=-(__int128)b2*b2*b8-8*(__int128)b4*b4*b4-27*(__int128)b6*b6+9*(__int128)b2*b4*b6; if(D==0) continue;
  __int128 d=D<0?-D:D; int e2=0,e3=0,el=0; while(d%2==0){d/=2;e2++;} while(d%3==0){d/=3;e3++;} while(d%l==0){d/=l;el++;} if(d!=1||!e2||!e3||!el) continue;
  if(c4%2==0||c4%3==0||c4%l==0) continue;
  printf("[%ld,%ld,%ld,%ld,%ld]",a1,a2,a3,a4,a6); for(int i=0;i<14;i++) printf(" %ld",ap(a1,a2,a3,a4,a6,P[i])); printf("\n");
 } }
