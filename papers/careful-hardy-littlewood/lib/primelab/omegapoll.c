/* primelab omegapoll: print Omega(v) for each v read from stdin (test driver for pollard.h). */
#include <stdio.h>
#include <stdlib.h>
#include "pollard.h"
int main(void) { pollard_init(); unsigned long long v; while (scanf("%llu", &v) == 1) printf("%d %d\n", Omega(v), isprime(v)); return 0; }
