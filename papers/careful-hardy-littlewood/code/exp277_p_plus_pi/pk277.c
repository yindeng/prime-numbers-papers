/* Exp 277: is p_k + k prime?  All primes p_k <= X (k = 2.. ; k = 1 (p = 2) excluded).
   Two passes over an odd-only segmented sieve: (1) prime counts per segment -> index of the first prime;
   (2) per segment: factor-sieve the k-range for S(k) = 2 C2 prod_{odd l | k} (l-1)/(l-2), test p_k + k
   (k even) by deterministic Miller-Rabin, accumulate observed and HL-predicted counts by block of k
   (1e8) and by k mod 30; also the joint tables (p_k mod l, k mod l) for l = 3, 5, 7.
   Usage: ./pk277 X > pk277_out.txt */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>
typedef unsigned __int128 u128;
#define SEG (1u << 24)
#define KB 100000000ULL
static uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) { return (u128)a * b % m; }
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) { uint64_t r = 1; a %= m; while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; } return r; }
static int isprime(uint64_t n) {            /* deterministic for n < 3.47e12 */
    static const uint64_t sp[] = {2,3,5,7,11,13};
    if (n < 2) return 0;
    for (int i = 0; i < 6; i++) { if (n == sp[i]) return 1; if (n % sp[i] == 0) return 0; }
    uint64_t d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 6; i++) { uint64_t x = powmod(sp[i], d, n); if (x == 1 || x == n - 1) continue;
        int ok = 0; for (int r = 1; r < s; r++) { x = mulmod(x, x, n); if (x == n - 1) { ok = 1; break; } } if (!ok) return 0; }
    return 1;
}
static uint32_t *spr; static int nspr;        /* odd primes up to 1e6 */
static void sieve_seg(uint64_t i0, unsigned char *s, uint64_t X) {   /* s[j] = 1 iff 2(i0+j)+1 is prime */
    memset(s, 1, SEG); uint64_t lo = 2 * i0 + 1, hi = 2 * (i0 + SEG) + 1;
    for (int t = 0; t < nspr; t++) { uint64_t p = spr[t]; if (p * p >= hi) break;
        uint64_t st = p * p; if (st < lo) { st = ((lo + p - 1) / p) * p; if (!(st & 1)) st += p; }
        for (uint64_t j = (st - 1) / 2 - i0; j < SEG; j += p) s[j] = 0; }
    if (i0 == 0) s[0] = 0;
    for (uint64_t j = 0; j < SEG; j++) if (2 * (i0 + j) + 1 > X) s[j] = 0;
}
int main(int argc, char **argv) {
    uint64_t X = strtoull(argv[1], 0, 10);
    const double C2 = 0.66016181584686957;
    int LIM = 1000000; char *c = calloc(LIM + 1, 1); spr = malloc(sizeof(uint32_t) * LIM); 
    for (int i = 3; i <= LIM; i += 2) if (!c[i]) { spr[nspr++] = i; for (long j = (long)i * i; j <= LIM; j += 2L * i) c[j] = 1; }
    uint64_t nseg = (X / 2 + SEG) / SEG;
    uint64_t *cnt = calloc(nseg, 8);
    #pragma omp parallel
    { unsigned char *s = malloc(SEG);
      #pragma omp for schedule(dynamic, 4)
      for (uint64_t g = 0; g < nseg; g++) { sieve_seg(g * SEG, s, X); uint64_t n = 0; for (uint64_t j = 0; j < SEG; j++) n += s[j]; cnt[g] = n; }
      free(s); }
    uint64_t *kst = malloc(8 * nseg); uint64_t k = 2;        /* p = 3 has index 2 */
    for (uint64_t g = 0; g < nseg; g++) { kst[g] = k; k += cnt[g]; }
    uint64_t K = k - 1; int nb = (int)(K / KB) + 1;
    double *obs = calloc(nb, 8), *hl = calloc(nb, 8), *cobs = calloc(30, 8), *chl = calloc(30, 8);
    double *ccnt = calloc(30, 8);
    uint64_t T3[3][3] = {{0}}, T5[5][5] = {{0}}, T7[7][7] = {{0}};
    #pragma omp parallel
    { unsigned char *s = malloc(SEG); double *ob = calloc(nb, 8), *hb = calloc(nb, 8), co[30] = {0}, ch[30] = {0}, cc[30] = {0};
      uint64_t t3[3][3] = {{0}}, t5[5][5] = {{0}}, t7[7][7] = {{0}};
      uint64_t *rem = NULL; double *prod = NULL; uint64_t cap = 0;
      #pragma omp for schedule(dynamic, 4)
      for (uint64_t g = 0; g < nseg; g++) {
          if (!cnt[g]) continue;
          uint64_t k0 = kst[g], m = cnt[g];
          if (m > cap) { free(rem); free(prod); cap = m; rem = malloc(8 * cap); prod = malloc(8 * cap); }
          for (uint64_t i = 0; i < m; i++) { rem[i] = k0 + i; prod[i] = 1; while (!(rem[i] & 1)) rem[i] >>= 1; }
          for (int t = 0; t < nspr; t++) { uint64_t l = spr[t]; if (l * l > k0 + m) break;
              uint64_t first = ((k0 + l - 1) / l) * l;
              for (uint64_t kk = first; kk < k0 + m; kk += l) { uint64_t i = kk - k0; prod[i] *= (double)(l - 1) / (l - 2); while (rem[i] % l == 0) rem[i] /= l; } }
          for (uint64_t i = 0; i < m; i++) if (rem[i] > 1) prod[i] *= (double)(rem[i] - 1) / (rem[i] - 2);
          sieve_seg(g * SEG, s, X);
          uint64_t i = 0;
          for (uint64_t j = 0; j < SEG; j++) if (s[j]) {
              uint64_t p = 2 * (g * SEG + j) + 1, kk = k0 + i; 
              t3[p % 3][kk % 3]++; t5[p % 5][kk % 5]++; t7[p % 7][kk % 7]++;
              int cl = kk % 30; cc[cl] += 1;
              if (!(kk & 1)) {
                  double w = 2 * C2 * prod[i] / log((double)(p + kk));
                  int b = (int)(kk / KB); hb[b] += w; ch[cl] += w;
                  if (isprime(p + kk)) { ob[b] += 1; co[cl] += 1; }
              }
              i++;
          }
      }
      #pragma omp critical
      { for (int b = 0; b < nb; b++) { obs[b] += ob[b]; hl[b] += hb[b]; }
        for (int q = 0; q < 30; q++) { cobs[q] += co[q]; chl[q] += ch[q]; ccnt[q] += cc[q]; }
        for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) T3[a][b] += t3[a][b];
        for (int a = 0; a < 5; a++) for (int b = 0; b < 5; b++) T5[a][b] += t5[a][b];
        for (int a = 0; a < 7; a++) for (int b = 0; b < 7; b++) T7[a][b] += t7[a][b]; }
      free(s); free(ob); free(hb); free(rem); free(prod); }
    printf("# X=%llu K=%llu\n", (unsigned long long)X, (unsigned long long)K);
    for (int b = 0; b < nb; b++) printf("B %d %.0f %.6f\n", b, obs[b], hl[b]);
    for (int q = 0; q < 30; q++) printf("C %d %.0f %.6f %.0f\n", q, cobs[q], chl[q], ccnt[q]);
    for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) printf("T3 %d %d %llu\n", a, b, (unsigned long long)T3[a][b]);
    for (int a = 0; a < 5; a++) for (int b = 0; b < 5; b++) printf("T5 %d %d %llu\n", a, b, (unsigned long long)T5[a][b]);
    for (int a = 0; a < 7; a++) for (int b = 0; b < 7; b++) printf("T7 %d %d %llu\n", a, b, (unsigned long long)T7[a][b]);
    return 0;
}
