/* Exp 283 (post hoc): calibration of the normalisation used by M2j/M3j.  For uniform pseudo-random integers M in
   [lo, hi]: among M free of the primes <= 1000 and the 31 listed short-cycle primes, is the prime share equal to
   1/(ln M * prod_{l in list} (1 - 1/l))?  Prints observed primes, predicted, and the ratio.  Usage: ./calib283 lo hi n */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>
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
    uint64_t lo = strtoull(argv[1], 0, 10), hi = strtoull(argv[2], 0, 10); double n = atof(argv[3]);
    int sp[200], ns = 0; for (int i = 2; i < 1000; i++) { int pr = 1; for (int t = 2; t * t <= i; t++) if (i % t == 0) pr = 0; if (pr) sp[ns++] = i; }
    double base = 1; for (int i = 0; i < ns; i++) base *= 1 - 1.0 / sp[i]; for (int i = 0; i < 31; i++) base *= 1 - 1.0 / listed[i];
    double obs = 0, pred = 0, plain = 0;
    #pragma omp parallel reduction(+:obs,pred,plain)
    { uint64_t x = 0x9E3779B97F4A7C15ULL * (omp_get_thread_num() + 1); int nt = omp_get_num_threads();
      for (double k = 0; k < n / nt; k++) { x ^= x << 13; x ^= x >> 7; x ^= x << 17; uint64_t M = lo + x % (hi - lo + 1);
          double lm = log((double)M); plain += 1 / lm; int ok = 1;
          for (int i = 0; i < ns && ok; i++) if (M % sp[i] == 0) ok = 0; for (int i = 0; i < 31 && ok; i++) if (M % listed[i] == 0) ok = 0;
          if (!ok) continue; pred += 1 / (lm * base); obs += isprime(M); } }
    printf("[%.3e, %.3e] n=%.0f primes=%.0f  sum 1/lnM=%.1f (obs/that-1=%+.3f%%)  filtered model=%.1f (obs/model-1=%+.3f%%, se %.3f%%)\n",
           (double)lo, (double)hi, n, obs, plain, 100 * (obs / plain - 1), pred, 100 * (obs / pred - 1), 100 / sqrt(obs));
    return 0;
}
