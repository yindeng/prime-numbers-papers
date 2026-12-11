// lib ecapbsgs: moved unchanged from exp728 ap728.c (exp729).
// Exp 728: a_p for p <= X of a curve given by its short model y^2 = x^3 + A x + B (p >= 5, lib ecbsgs.h; brute force
// below 2000 or when bsgs fails) and the values a_2, a_3 supplied on the command line (from the minimal model).
// usage: ecapbsgs A B a2 a3 X   (build: make -C lib primelab/ecapbsgs)
// 66a: -7155 219726 -1 1 ; 37a: -1296 11664 -2 -3
#include "ecbsgs.h"
int main(int c, char **v) {
  long long A = atoll(v[1]), B = atoll(v[2]); long X = atol(v[5]); char *comp = calloc(X + 1, 1); u64 seed = 728;
  printf("2 %s\n3 %s\n", v[3], v[4]);
  for (long p = 2; p <= X; p++) { if (comp[p]) continue; for (long q = p * p; q <= X; q += p) comp[q] = 1;
    if (p < 5) continue;
    A_ = (u64)(((A % p) + p) % p); B_ = (u64)(((B % p) + p) % p);
    long long ap = p < 2000 ? brute(p) : bsgs(p, &seed); if (ap == LLONG_MIN) ap = brute(p);
    printf("%ld %lld\n", p, ap); }
  return 0; }
