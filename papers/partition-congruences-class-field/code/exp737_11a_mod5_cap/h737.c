/* Exp 737: h(-N) for squarefree N = 3 mod 4 (fundamental discriminant -N) by counting reduced forms; reads N per line, prints N h */
#include <stdio.h>
#include <stdlib.h>
/* h(-N) for N = 3 mod 4 squarefree (fundamental disc -N): count reduced forms */
int main(){ long N; while(scanf("%ld",&N)==1){ long h=0; for(long a=1;3*a*a<=N;a++) for(long b=-a+1;b<=a;b++){ if(((b%2)+2)%2!=1) continue; long t=b*b+N; if(t%(4*a)) continue; long c=t/(4*a); if(c<a) continue; if(c==a && b<0) continue; h++; } printf("%ld %ld\n",N,h);} }
