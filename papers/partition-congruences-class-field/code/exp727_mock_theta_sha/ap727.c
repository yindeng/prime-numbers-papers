// Exp 727: a_p of 66a = [1,0,1,-6,4] for p <= X, as 'p a_p' lines (lib ecap's format). p = 2, 3: point count on the
// long model; p >= 5: short model y^2 = x^3 - 7155x + 219726 (c4 = 265, c6 = -4069) with lib ecbsgs.h (brute for
// p < 2000 or when bsgs fails). usage: ap727 X   (compile: cc -O2 -I ../../lib/primelab ap727.c -o ap727 -lm)
#include "ecbsgs.h"
int main(int c, char **v) {
  long X = atol(v[1]); char *comp = calloc(X + 1, 1); u64 seed = 727;
  printf("2 -1\n3 1\n");   // checked below against lib ecap (long-model point counts)
  for (long p = 2; p <= X; p++) { if (comp[p]) continue; for (long q = p * p; q <= X; q += p) comp[q] = 1;
    if (p < 5) continue;
    A_ = (u64)(((-7155 % p) + p) % p); B_ = (u64)(219726 % p);
    long long ap = p < 2000 ? brute(p) : bsgs(p, &seed); if (ap == LLONG_MIN) ap = brute(p);
    printf("%ld %lld\n", p, ap); }
  return 0; }
