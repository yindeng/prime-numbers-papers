/* Exp 283 (post hoc): size-matched calibration of the normalisation.  For sampled primes p of each graded class,
   M = N + U with N = p + rev(p) and U uniform in [-1e6, 1e6] (same size as N, generic small-prime residues).
   Among M free of the primes <= 1000 and the 31 listed primes: observed primes vs 1/(ln M * prod (1 - 1/l)).
   The ratio is the normalisation error of M2jw/M3jw at the size distribution of N.  Usage: ./calib2_283 A B STRIDE */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define SEG (1 << 24)
typedef unsigned __int128 u128;
static uint64_t mulm(uint64_t a, uint64_t b, uint64_t m) { return (u128)a * b % m; }
static uint64_t powm(uint64_t a, uint64_t e, uint64_t m) { uint64_t r = 1; a %= m; while (e) { if (e & 1) r = mulm(r, a, m); a = mulm(a, a, m); e >>= 1; } return r; }
static int isprime(uint64_t n) { static const uint64_t sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (int i = 0; i < 12; i++) { if (n == sp[i]) return 1; if (n % sp[i] == 0) return 0; }
    uint64_t d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) { uint64_t x = powm(sp[i], d, n); if (x == 1 || x == n - 1) continue; int ok = 0;
        for (int r = 1; r < s; r++) { x = mulm(x, x, n); if (x == n - 1) { ok = 1; break; } } if (!ok) return 0; } return 1; }
static const uint32_t listed[31] = {1409,1933,2161,2531,2689,3541,4013,4093,4649,8779,9091,9901,21649,27961,52579,69857,333667,459691,513239,909091,1676321,2071723,2906161,5882353,10838689,99990001,121499449,265371653,1052788969,1056689261,1058313049};
int main(int argc, char **argv) {
    uint64_t A = strtoull(argv[1], 0, 10), B = strtoull(argv[2], 0, 10); int stride = atoi(argv[3]);
    uint64_t R = (uint64_t)sqrtl((long double)B) + 1; char *bs = calloc(R + 1, 1); uint32_t *base = malloc(4 * (R + 1)); int nb = 0;
    for (uint64_t i = 2; i <= R; i++) if (!bs[i]) { base[nb++] = i; for (uint64_t j = i * i; j <= R; j += i) bs[j] = 1; }
    int ns = 0; while (base[ns] < 1000) ns++;
    double prod = 1; for (int i = 0; i < ns; i++) prod *= 1 - 1.0 / base[i]; for (int i = 0; i < 31; i++) prod *= 1 - 1.0 / listed[i];
    double obs[10] = {0}, pred[10] = {0}; uint64_t s0 = A / SEG, s1 = B / SEG;
    #pragma omp parallel
    {
        double lo_[10] = {0}, lp[10] = {0}; unsigned char *cmp = malloc(SEG); uint64_t cnt[10] = {0}, x = 0x2545F4914F6CDD1DULL;
        #pragma omp for schedule(dynamic, 1)
        for (uint64_t s = s0; s <= s1; s++) {
            uint64_t lo = s * SEG, hi = lo + SEG; memset(cmp, 0, SEG); x ^= (s + 1) * 0x9E3779B97F4A7C15ULL;
            for (int i = 0; i < nb && (uint64_t)base[i] * base[i] < hi; i++) { uint64_t q = base[i], st = q * q; if (st < lo) st = ((lo + q - 1) / q) * q; for (uint64_t j = st; j < hi; j += q) cmp[j - lo] = 1; }
            uint64_t a = lo > A ? lo : A + 1, b = hi; if (b > B + 1) b = B + 1;
            for (uint64_t p = a; p < b; p++) {
                if (cmp[p - lo] || p < 2) continue;
                uint64_t r = 0, t = p; int D = 0, d1 = 0; while (t) { d1 = t % 10; r = r * 10 + d1; t /= 10; D++; }
                if (!(D & 1) || (d1 & 1) || cnt[d1]++ % stride) continue;
                x ^= x << 13; x ^= x >> 7; x ^= x << 17; uint64_t M = p + r + (x % 2000001) - 1000000;
                int ok = 1; for (int i = 0; i < ns && ok; i++) if (M % base[i] == 0) ok = 0; for (int i = 0; i < 31 && ok; i++) if (M % listed[i] == 0) ok = 0;
                if (!ok) continue; lp[d1] += 1 / (log((double)M) * prod); lo_[d1] += isprime(M);
            }
        }
        #pragma omp critical
        for (int d = 0; d < 10; d++) { obs[d] += lo_[d]; pred[d] += lp[d]; }
        free(cmp);
    }
    for (int d = 2; d < 10; d += 2) printf("A=%llu d1=%d generic(size-matched): primes=%.0f model=%.1f ratio-1=%+.3f%% (se %.3f%%)\n", (unsigned long long)A, d, obs[d], pred[d], 100 * (obs[d] / pred[d] - 1), 100 / sqrt(obs[d]));
    return 0;
}
