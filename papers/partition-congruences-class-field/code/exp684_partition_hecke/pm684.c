/* Exp 684: p(n) mod l for 0 <= n <= N by Euler's pentagonal recurrence (same recurrence as exp 633's pml633.c,
   rewritten here as a single-modulus tool). Output: N+1 bytes, byte n = p(n) mod l.
   usage: pm684 N l > p<l>.bin */
#include <stdio.h>
#include <stdlib.h>
int main(int argc,char**argv){ long N=atol(argv[1]); int l=atoi(argv[2]); unsigned char *p=malloc(N+1); p[0]=1;
  for(long n=1;n<=N;n++){ long s=0; for(long k=1;;k++){ long g1=k*(3*k-1)/2, g2=k*(3*k+1)/2; if(g1>n) break; int sg=(k&1)?1:l-1; s+=sg*p[n-g1]; if(g2<=n) s+=sg*p[n-g2]; } p[n]=s%l; }
  fwrite(p,1,N+1,stdout); return 0; }
