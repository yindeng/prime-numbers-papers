/* Exp 658: largest prime factor P+ of n^2+1 for n in [NLO, NHI].
   Usage: lpf658 NLO NHI   (NHI <= 4e9; memory 12 bytes per n plus a byte sieve to NHI)
   Sieves n^2+1 by p = 2 and by both roots of x^2 = -1 mod p for every prime p = 1 mod 4, p <= NHI,
   dividing out full powers. The cofactor left is 1 or a single prime > NHI (n^2+1 < (NHI+1)^2).
   Output:
     H a_bin count   for a = ln P+ / ln n, 4000 bins of width 0.0005 on [0, 2]  (P+ = n^2+1 gives a slightly > 2: last bin)
     G count_Pplus_gt_n
     M m count       cofactor m = (n^2+1)/P+ for n with P+ > n, m <= 2000 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned long long u64; typedef unsigned __int128 u128;
static u64 pw(u64 a, u64 e, u64 m) { u64 r = 1; a %= m; while (e) { if (e & 1) r = (u128)r * a % m; a = (u128)a * a % m; e >>= 1; } return r; }
int main(int argc, char **argv) {
  u64 lo = strtoull(argv[1], 0, 10), hi = strtoull(argv[2], 0, 10), L = hi - lo + 1;
  u64 *v = malloc(L * sizeof(u64)); uint32_t *mx = calloc(L, sizeof(uint32_t));
  for (u64 i = 0; i < L; i++) { u64 n = lo + i; v[i] = n * n + 1; }
  char *c = malloc(hi + 1); for (u64 i = 0; i <= hi; i++) c[i] = 1; c[0] = c[1] = 0;
  for (u64 i = 2; i * i <= hi; i++) if (c[i]) for (u64 j = i * i; j <= hi; j += i) c[j] = 0;
  /* p = 2: n odd */
  for (u64 i = (lo % 2 ? 0 : 1); i < L; i += 2) { while (v[i] % 2 == 0) v[i] /= 2; mx[i] = 2; }
  for (u64 p = 5; p <= hi; p += 4) {
    if (!c[p]) continue;
    u64 g = 2; while (pw(g, (p - 1) / 2, p) != p - 1) g++;
    u64 r = pw(g, (p - 1) / 4, p), rr[2] = { r, p - r };
    for (int k = 0; k < 2; k++) {
      u64 st = lo % p <= rr[k] ? rr[k] - lo % p : rr[k] + p - lo % p;
      for (u64 i = st; i < L; i += p) { do v[i] /= p; while (v[i] % p == 0); mx[i] = (uint32_t)p; }
    }
  }
  static u64 H[4001], M[2001]; u64 G = 0;
  for (u64 i = 0; i < L; i++) {
    u64 n = lo + i; double P = v[i] > 1 ? (double)v[i] : (double)mx[i];
    if (n < 2) continue;
    double a = log(P) / log((double)n); int b = (int)(a / 0.0005); if (b > 4000) b = 4000; if (b < 0) b = 0; H[b]++;
    if (P > (double)n) { G++; u64 m; if (v[i] > 1) m = (n * n + 1) / v[i]; else m = (n * n + 1) / mx[i]; if (m <= 2000) M[m]++; }
  }
  for (int b = 0; b <= 4000; b++) if (H[b]) printf("H %d %llu\n", b, H[b]);
  printf("G %llu\n", G);
  for (int m = 1; m <= 2000; m++) if (M[m]) printf("M %d %llu\n", m, M[m]);
  return 0;
}
