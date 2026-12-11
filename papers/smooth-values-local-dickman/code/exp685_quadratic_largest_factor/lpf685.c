/* Exp 685: largest prime factor P+ of f(n) = n^2+n+1 for n in [NLO, NHI] (adapted from exp 658's lpf658.c for n^2+1).
   Usage: lpf685 NLO NHI   (memory 12 bytes per n plus a byte sieve to NHI)
   f(n) is odd; 3 || f(n) iff n = 1 mod 3 (9 never divides f). For p = 1 mod 3, f has the two roots w, w^2 mod p
   (w = g^((p-1)/3) != 1, w^2 = p-1-w). Primes p = 2 mod 3 never divide f. Every prime p <= NHI is sieved with full
   powers divided out, so the cofactor left is 1 or a single prime > NHI (f(n) < (NHI+1)^2).
   Output:
     H a_bin count   for a = ln P+ / ln n, 4000 bins of width 0.0005 on [0, 2] (a slightly > 2: last bin)
     G count_Pplus_gt_n
     M m count       cofactor m = f(n)/P+ for n with P+ > n, m <= 2000 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned long long u64; typedef unsigned __int128 u128;
static u64 pw(u64 a, u64 e, u64 m) { u64 r = 1; a %= m; while (e) { if (e & 1) r = (u128)r * a % m; a = (u128)a * a % m; e >>= 1; } return r; }
int main(int argc, char **argv) {
  u64 lo = strtoull(argv[1], 0, 10), hi = strtoull(argv[2], 0, 10), L = hi - lo + 1;
  u64 *v = malloc(L * sizeof(u64)); uint32_t *mx = calloc(L, sizeof(uint32_t));
  for (u64 i = 0; i < L; i++) { u64 n = lo + i; v[i] = n * n + n + 1; }
  char *c = malloc(hi + 1); for (u64 i = 0; i <= hi; i++) c[i] = 1; c[0] = c[1] = 0;
  for (u64 i = 2; i * i <= hi; i++) if (c[i]) for (u64 j = i * i; j <= hi; j += i) c[j] = 0;
  /* p = 3: n = 1 mod 3 */
  for (u64 i = (1 + 3 - lo % 3) % 3; i < L; i += 3) { while (v[i] % 3 == 0) v[i] /= 3; mx[i] = 3; }
  for (u64 p = 7; p <= hi; p += 6) {
    if (!c[p]) continue;
    u64 g = 2, w; while ((w = pw(g, (p - 1) / 3, p)) == 1) g++;
    u64 rr[2] = { w, p - 1 - w };
    for (int k = 0; k < 2; k++) {
      u64 st = lo % p <= rr[k] ? rr[k] - lo % p : rr[k] + p - lo % p;
      for (u64 i = st; i < L; i += p) { do v[i] /= p; while (v[i] % p == 0); mx[i] = (uint32_t)p; }
    }
  }
  static u64 H[4001], M[2001]; u64 G = 0;
  for (u64 i = 0; i < L; i++) {
    u64 n = lo + i; u64 f = n * n + n + 1; double P = v[i] > 1 ? (double)v[i] : (double)mx[i];
    if (n < 2) continue;
    double a = log(P) / log((double)n); int b = (int)(a / 0.0005); if (b > 4000) b = 4000; if (b < 0) b = 0; H[b]++;
    if (P > (double)n) { G++; u64 m = v[i] > 1 ? f / v[i] : f / mx[i]; if (m <= 2000) M[m]++; }
  }
  for (int b = 0; b <= 4000; b++) if (H[b]) printf("H %d %llu\n", b, H[b]);
  printf("G %llu\n", G);
  for (int m = 1; m <= 2000; m++) if (M[m]) printf("M %d %llu\n", m, M[m]);
  return 0;
}
