/* Exp 639: one period of the continued fraction of sqrt(p), p an odd prime in [A, B).
   sqrt p = [a0; a1, ..., a_{l-1}, 2 a0] (a1..a_{l-1} a palindrome); complete quotients alpha_i = (P_i + sqrt p)/Q_i,
   eps = prod_{i=1..l} alpha_i (the unit p_{l-1} + q_{l-1} sqrt p), so log q_{l-1} = log eps - log(2 sqrt p) + O(1/eps^2).
   Per prime: l, G = log eps - log(2 sqrt p), D = log eps - lambda l (lambda = pi^2/(12 ln 2); log eps = sum log alpha_i is
   the Birkhoff sum whose mean per step is Levy's constant), Z = D / sqrt(l).
   Output per quarter decade j of p ("j = floor(4 log10 p)"):
     "S j n sum_l sum_G sum_D sum_D2_over_l nZ(l>=50) sumZ sumZ2"
     "Z j h(-6..6 in 0.25)"  histogram of Z for l >= 50 (48 cells, outside clipped)
     "A j c1 .. c50 c>50"   partial quotients a1..a_{l-1} (the last, 2 a0, excluded)
   With "dump": lines "p l G" per prime.   Usage: cf639 A B [dump]                                        */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef long long ll;
enum { NB = 40, NH = 48, NA = 51 };
int main(int argc, char **argv) {
  ll A = atoll(argv[1]), B = atoll(argv[2]); int dump = argc > 3;
  const double lam = M_PI * M_PI / (12 * log(2.0));
  char *c = calloc(B + 1, 1); for (ll i = 2; i * i < B; i++) if (!c[i]) for (ll j = i * i; j < B; j += i) c[j] = 1;
  static double S[NB][8], H[NB][NH], AC[NB][NA + 1];
  #pragma omp parallel
  { double lS[NB][8] = {{0}}, lH[NB][NH] = {{0}}; double (*lA)[NA + 1] = calloc(NB, sizeof(*lA));
    #pragma omp for schedule(dynamic, 4096)
    for (ll p = (A < 3 ? 3 : A); p < B; p++) {
      if (c[p] || !(p & 1)) continue;
      ll a0 = (ll)sqrt((double)p); while (a0 * a0 > p) a0--; while ((a0 + 1) * (a0 + 1) <= p) a0++;
      double sp = sqrt((double)p); ll P = 0, Q = 1, l = 0; double lg = 0, prod = 1; int j = (int)floor(4 * log10((double)p) + 1e-12);
      ll a;
      do { // step: alpha = (P + sqrt p)/Q, a = floor(alpha)
        a = (a0 + P) / Q; ll Pn = a * Q - P; ll Qn = (p - Pn * Pn) / Q;
        P = Pn; Q = Qn; l++;
        prod *= (P + sp) / Q; if (prod > 1e200) { lg += log(prod); prod = 1; }
        ll an = (a0 + P) / Q;                 // next partial quotient a_l
        if (an != 2 * a0) { int k = an <= NA - 1 ? (int)an : NA; lA[j][k]++; }
        a = an;
      } while (a != 2 * a0);
      double G = lg + log(prod) - log(2 * sp), D = lg + log(prod) - lam * l;
      if (dump) {
        #pragma omp critical
        printf("%lld %lld %.10f\n", p, l, G);
        continue; }
      lS[j][0] += 1; lS[j][1] += l; lS[j][2] += G; lS[j][3] += D; lS[j][4] += D * D / l;
      if (l >= 50) { double Z = D / sqrt((double)l); lS[j][5] += 1; lS[j][6] += Z; lS[j][7] += Z * Z;
        int h = (int)floor((Z + 6) * 4); if (h < 0) h = 0; if (h >= NH) h = NH - 1; lH[j][h]++; } }
    #pragma omp critical
    for (int j = 0; j < NB; j++) { for (int k = 0; k < 8; k++) S[j][k] += lS[j][k]; for (int h = 0; h < NH; h++) H[j][h] += lH[j][h]; for (int k = 0; k <= NA; k++) AC[j][k] += lA[j][k]; }
    free(lA); }
  if (dump) return 0;
  printf("# cf639 [%lld, %lld): S j n sum_l sum_G sum_D sum_D2/l nZ sumZ sumZ2 | Z j hist(-6..6 step .25) | A j c1..c50 c>50\n", A, B);
  for (int j = 0; j < NB; j++) if (S[j][0] > 0) { printf("S %d", j); for (int k = 0; k < 8; k++) printf(" %.6f", S[j][k]); printf("\n"); }
  for (int j = 0; j < NB; j++) if (S[j][0] > 0) { printf("Z %d", j); for (int h = 0; h < NH; h++) printf(" %.0f", H[j][h]); printf("\n"); }
  for (int j = 0; j < NB; j++) if (S[j][0] > 0) { printf("A %d", j); for (int k = 1; k <= NA; k++) printf(" %.0f", AC[j][k]); printf("\n"); }
  return 0; }
