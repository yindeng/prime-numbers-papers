// lib ecap: moved unchanged from exp718 ap718.c (exp719); usage: ecap a1 a2 a3 a4 a6 X
// Exp 718. ap a1 a2 a3 a4 a6 X : print a_p for primes p <= X (p odd: Legendre sum; p=2 by point count)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main(int c,char**v){ long a1=atol(v[1]),a2=atol(v[2]),a3=atol(v[3]),a4=atol(v[4]),a6=atol(v[5]),X=atol(v[6]);
 char*comp=calloc(X+1,1); signed char*leg=malloc(X+1);
 long b2=a1*a1+4*a2,b4=2*a4+a1*a3,b6=a3*a3+4*a6;
 for(long p=2;p<=X;p++){ if(comp[p]) continue; for(long q=p*p;q<=X;q+=p) comp[q]=1;
  long ap;
  if(p==2){ long cnt=0; for(long x=0;x<2;x++)for(long y=0;y<2;y++){ long L=(y*y+a1*x*y+a3*y), R=(x*x*x+a2*x*x+a4*x+a6); if((((L-R)%2)+2)%2==0)cnt++;} ap=2-cnt; }
  else { memset(leg,-1,p); leg[0]=0; for(long x=1;x<p;x++) leg[x*x%p]=1;
   long s=0; for(long x=0;x<p;x++){ long f=((4*(x*x%p)%p*x%p + b2%p*(x*x%p) + 2*b4%p*x + b6)%p+p)%p; f=((f%p)+p)%p; s+=leg[f]; } ap=-s; }
  printf("%ld %ld\n",p,ap); } }
