/* Exp 694 (from exp 690's lpf690.c, generalised to a non-monic leading coefficient): largest prime factor P+ of
   f(n) = a n^2 + b n + c (irreducible, f(n) > 1 on the range) for n in [NLO, NHI], discriminant D = b^2 - 4ac.
   Usage: lpf694 a b c NLO NHI    (memory 12 bytes per n plus a byte sieve to PM = isqrt(f(NHI)) + 1)
   Every prime p <= PM is sieved (roots of f mod p: (-b +- sqrt D)/(2a), Tonelli-Shanks; p | 2aD by direct search
   of residues), with full powers divided out, so the cofactor left is 1 or a single prime > PM.
   Output (as lpf685):
     H a_bin count   for a = ln P+ / ln n, 4000 bins of width 0.0005 on [0, 2] (a slightly > 2: last bin)
     G count_Pplus_gt_n
     M m count       cofactor m = f(n)/P+ for n with P+ > n, m <= 2000 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned long long u64; typedef long long i64; typedef unsigned __int128 u128;
static u64 pw(u64 a, u64 e, u64 m) { u64 r = 1; a %= m; while (e) { if (e & 1) r = (u128)r * a % m; a = (u128)a * a % m; e >>= 1; } return r; }
static u64 tsqrt(u64 a, u64 p) { /* sqrt of a QR a mod odd prime p */
  if (a == 0) return 0;
  u64 Q = p - 1; int S = 0; while (!(Q & 1)) { Q >>= 1; S++; }
  if (S == 1) return pw(a, (p + 1) / 4, p);
  u64 z = 2; while (pw(z, (p - 1) / 2, p) != p - 1) z++;
  u64 M = S, cc = pw(z, Q, p), t = pw(a, Q, p), R = pw(a, (Q + 1) / 2, p);
  while (t != 1) { u64 i = 0, tt = t; while (tt != 1) { tt = (u128)tt * tt % p; i++; }
    u64 bb = cc; for (u64 j = 0; j + 1 < M - i; j++) bb = (u128)bb * bb % p;
    M = i; cc = (u128)bb * bb % p; t = (u128)t * cc % p; R = (u128)R * bb % p; }
  return R;
}
static i64 A, B, C; static u64 lo, L; static u64 *v; static uint32_t *mx;
static void sieve_root(u64 p, u64 r) { u64 st = lo % p <= r ? r - lo % p : r + p - lo % p;
  for (u64 i = st; i < L; i += p) if (v[i] % p == 0) { do v[i] /= p; while (v[i] % p == 0); mx[i] = (uint32_t)p; } }
int main(int argc, char **argv) {
  A = atoll(argv[1]); B = atoll(argv[2]); C = atoll(argv[3]); lo = strtoull(argv[4], 0, 10); u64 hi = strtoull(argv[5], 0, 10); L = hi - lo + 1;
  i64 D = B * B - 4 * A * C;
  if (A < 1 || A > 3 || llabs(B) > 6 || llabs(C) > 30 || lo < 3 || hi > 2200000000ULL) { fprintf(stderr, "need 1 <= a <= 3, |b| <= 6, |c| <= 30, NLO >= 3, NHI <= 2.2e9\n"); return 1; }
  u64 PM = (u64)sqrtl((long double)(A * (u128)hi * hi + B * (i64)hi + C)) + 1;
  v = malloc(L * sizeof(u64)); mx = calloc(L, sizeof(uint32_t));
  for (u64 i = 0; i < L; i++) { i64 n = lo + i; v[i] = (u64)(A * (u128)n * n + B * n + C); }
  char *c = malloc(PM + 1); for (u64 i = 0; i <= PM; i++) c[i] = 1; c[0] = c[1] = 0;
  for (u64 i = 2; i * i <= PM; i++) if (c[i]) for (u64 j = i * i; j <= PM; j += i) c[j] = 0;
  for (u64 p = 2; p <= PM; p++) {
    if (!c[p]) continue;
    u64 Dm = (u64)(((D % (i64)p) + (i64)p) % (i64)p);
    if (p == 2 || Dm == 0 || A % (i64)p == 0) {           /* direct search of roots mod p */
      for (u64 r = 0; r < p; r++) { i64 fr = (A * (i64)(r * r) + B * (i64)r + C) % (i64)p; if (fr == 0) sieve_root(p, r); }
      continue;
    }
    if (pw(Dm, (p - 1) / 2, p) != 1) continue;   /* inert */
    u64 s = tsqrt(Dm, p), inv2 = pw((u64)(2 * A) % p, p - 2, p), bm = (u64)(((-B) % (i64)p + (i64)p) % (i64)p);
    u64 r1 = (u128)((bm + s) % p) * inv2 % p, r2 = (u128)((bm + p - s) % p) * inv2 % p;
    sieve_root(p, r1); sieve_root(p, r2);
  }
  static u64 H[4001], M[2001]; u64 G = 0;
  for (u64 i = 0; i < L; i++) {
    i64 n = lo + i; u64 f = (u64)(A * (u128)n * n + B * n + C); double P = v[i] > 1 ? (double)v[i] : (double)mx[i];
    double a = log(P) / log((double)n); int b = (int)(a / 0.0005); if (b > 4000) b = 4000; if (b < 0) b = 0; H[b]++;
    if (P > (double)n) { G++; u64 m = v[i] > 1 ? f / v[i] : f / mx[i]; if (m <= 2000) M[m]++; }
  }
  for (int b = 0; b <= 4000; b++) if (H[b]) printf("H %d %llu\n", b, H[b]);
  printf("G %llu\n", G);
  for (int m = 1; m <= 2000; m++) if (M[m]) printf("M %d %llu\n", m, M[m]);
  return 0;
}
