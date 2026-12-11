/* Exp 283: is N = p + rev(p) prime as often as HL predicts?  rev = decimal digit reversal.
   For primes A < p <= B, per class (D = number of digits, d1 = leading digit):
     n (primes), S = sum 1/ln N, and over a subsample (every STRIDE-th prime of the class) the counts of l | N
     for primes l <= 1000 (the numeric local densities; no primality test of N).
   MODE 1 also counts N prime (deterministic Miller-Rabin).
   MODE 2 (random-model densities): iterate over all integers in (A, B] with no prime factor <= 1000 instead of over
   primes (the Cramer-Granville model population; no primality information at all), and record the same densities.
   Usage: ./rev283 A B STRIDE MODE */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define MAXD 20   /* digit lengths 1..19 (all 64-bit p); the first version had 13 slots, too few for 13-digit p (review) */
#define SEG (1 << 24)
#define NL 199   /* 168 primes < 1000 and the 31 primes in (1000, 2^31) dividing 10^k +- 1, k <= 24 */
typedef unsigned __int128 u128;
static uint64_t mulm(uint64_t a, uint64_t b, uint64_t m) { return (u128)a * b % m; }
static uint64_t powm(uint64_t a, uint64_t e, uint64_t m) { uint64_t r = 1; a %= m; while (e) { if (e & 1) r = mulm(r, a, m); a = mulm(a, a, m); e >>= 1; } return r; }
static int isprime(uint64_t n) {
    if (n < 2) return 0; static const uint64_t sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (int i = 0; i < 12; i++) { if (n == sp[i]) return 1; if (n % sp[i] == 0) return 0; }
    uint64_t d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) { uint64_t x = powm(sp[i], d, n); if (x == 1 || x == n - 1) continue; int ok = 0;
        for (int r = 1; r < s; r++) { x = mulm(x, x, n); if (x == n - 1) { ok = 1; break; } } if (!ok) return 0; }
    return 1; }
typedef struct { double n, S, obs, samp, surv, SW, survW, M1w, div[NL]; } Cls;   /* SW = sum over samples of 1/ln N, survW = same over surviving samples, M1w = sum over all p of the exact lock factor / ln N (post hoc: size-weighted shares) */   /* surv: sampled N with no prime factor in the list (joint) */
static Cls cls[MAXD][10];
int main(int argc, char **argv) {
    uint64_t A = strtoull(argv[1], 0, 10), B = strtoull(argv[2], 0, 10); int stride = atoi(argv[3]), mode = atoi(argv[4]);
    uint64_t R = (uint64_t)sqrtl((long double)B) + 1; char *bs = calloc(R + 1, 1); int nb = 0; uint32_t *base = malloc(sizeof(uint32_t) * (R + 1));
    for (uint64_t i = 2; i <= R; i++) if (!bs[i]) { base[nb++] = i; for (uint64_t j = i * i; j <= R; j += i) bs[j] = 1; }
    int L[NL]; { int k = 0; for (int i = 2; i < 1000; i++) { int pr = 1; for (int t = 2; t * t <= i; t++) if (i % t == 0) pr = 0; if (pr) L[k++] = i; }
      static const int ex[31] = {1409,1933,2161,2531,2689,3541,4013,4093,4649,8779,9091,9901,21649,27961,52579,69857,333667,459691,513239,909091,1676321,2071723,2906161,5882353,10838689,99990001,121499449,265371653,1052788969,1056689261,1058313049}; for (int i = 0; i < 31; i++) L[k++] = ex[i]; }
    uint64_t s0 = A / SEG, s1 = B / SEG;
    #pragma omp parallel
    {
        Cls (*loc)[10] = calloc(MAXD * 10, sizeof(Cls)); unsigned char *cmp = malloc(SEG); uint64_t cnt[MAXD][10] = {{0}};
        #pragma omp for schedule(dynamic, 1)
        for (uint64_t s = s0; s <= s1; s++) {
            uint64_t lo = s * SEG, hi = lo + SEG; memset(cmp, 0, SEG);
            for (uint64_t i = lo; i < 2 && i < hi; i++) cmp[i - lo] = 1;
            for (int i = 0; i < nb; i++) { uint64_t q = base[i], st = q * q; if (st >= hi) break; if (mode == 2 && q > 1000) break;
                if (st < lo) st = ((lo + q - 1) / q) * q; for (uint64_t j = st; j < hi; j += q) cmp[j - lo] = 1; }
            uint64_t a = lo > A ? lo : A + 1, b = hi; if (b > B + 1) b = B + 1; if (a < 11) a = 11; if (mode == 2 && a < 1001) a = 1001;
            for (uint64_t p = a; p < b; p++) {
                if (cmp[p - lo]) continue;
                uint64_t r = 0, t = p; int D = 0, d1 = 0; while (t) { d1 = t % 10; r = r * 10 + d1; t /= 10; D++; }
                if (D >= MAXD) { fprintf(stderr, "digit length %d not supported\n", D); exit(1); }
                uint64_t N = p + r; Cls *c = &loc[D][d1];
                double w = 1.0 / log((double)N); c->n += 1; c->S += w;
                c->M1w += (N % 2 ? 2.0 : 0) * (N % 5 ? 1.25 : 0) * 1.5 * (N % 11 ? 1.1 : 0) * w;
                if (cnt[D][d1]++ % stride == 0) { c->samp += 1; int any = 0; for (int i = 0; i < NL; i++) if (N % L[i] == 0) { c->div[i] += 1; any = 1; } c->surv += !any; c->SW += w; if (!any) c->survW += w; }
                if (mode == 1 && (D & 1) && !(d1 & 1)) c->obs += isprime(N);
            }
        }
        #pragma omp critical
        for (int D = 0; D < MAXD; D++) for (int d = 0; d < 10; d++) { double *x = (double *)&cls[D][d], *y = (double *)&loc[D][d]; for (size_t k = 0; k < sizeof(Cls) / sizeof(double); k++) x[k] += y[k]; }
        free(loc); free(cmp);
    }
    printf("# A=%llu B=%llu stride=%d mode=%d\n", (unsigned long long)A, (unsigned long long)B, stride, mode);
    for (int D = 1; D < MAXD; D++) for (int d = 1; d < 10; d++) { Cls *c = &cls[D][d]; if (!c->n) continue;
        printf("D=%d d1=%d n=%.0f S=%.4f samp=%.0f surv=%.0f SW=%.6f survW=%.6f M1w=%.4f", D, d, c->n, c->S, c->samp, c->surv, c->SW, c->survW, c->M1w); if (mode == 1) printf(" obs=%.0f", c->obs);
        printf(" div="); for (int i = 0; i < NL; i++) printf("%s%.0f", i ? "," : "", c->div[i]); printf("\n"); }
    return 0;
}
