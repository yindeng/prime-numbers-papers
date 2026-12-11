/* primelab pollard.h (header-only): 64-bit primality and prime-factor counting.
   From exp297 classes297.c (functions mulm, powm, isprime, gcd64, rho, Omega_big, Omega; unchanged), wrapped in a header.
   isprime: deterministic Miller-Rabin (bases up to 37; exact below 3.3e24).  Omega(n): prime factors with multiplicity
   (trial division by the first 168 primes, then Pollard-Brent).  Call pollard_init() once before Omega().
   Values must be < 2^63 for the (y*y + c) % n steps to stay exact; callers use n < 9.2e18. */
#ifndef PRIMELAB_POLLARD_H
#define PRIMELAB_POLLARD_H
#include <stdint.h>
typedef unsigned __int128 u128;
static inline uint64_t mulm(uint64_t a, uint64_t b, uint64_t m) { return (u128)a * b % m; }
static uint64_t powm(uint64_t a, uint64_t e, uint64_t m) { uint64_t r = 1; a %= m; while (e) { if (e & 1) r = mulm(r, a, m); a = mulm(a, a, m); e >>= 1; } return r; }
static int isprime(uint64_t n) {
    if (n < 2) return 0; static const uint64_t B[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (int i = 0; i < 12; i++) { if (n == B[i]) return 1; if (n % B[i] == 0) return 0; }
    uint64_t d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) { uint64_t x = powm(B[i], d, n); if (x == 1 || x == n - 1) continue; int ok = 0;
        for (int r = 1; r < s; r++) { x = mulm(x, x, n); if (x == n - 1) { ok = 1; break; } } if (!ok) return 0; }
    return 1;
}
static uint64_t gcd64(uint64_t a, uint64_t b) { while (b) { uint64_t t = a % b; a = b; b = t; } return a; }
static uint64_t rho(uint64_t n) {            /* Pollard-Brent, returns a nontrivial factor of composite n */
    if (!(n & 1)) return 2;
    for (uint64_t cc = 1;; cc++) {
        uint64_t y = 2, x, g = 1, q = 1, ys = 0; uint64_t r = 1, m = 64;
        while (g == 1) { x = y; for (uint64_t i = 0; i < r; i++) y = (mulm(y, y, n) + cc) % n;
            uint64_t k = 0; while (k < r && g == 1) { ys = y; uint64_t lim = (m < r - k) ? m : r - k;
                for (uint64_t i = 0; i < lim; i++) { y = (mulm(y, y, n) + cc) % n; q = mulm(q, x > y ? x - y : y - x, n); }
                g = gcd64(q, n); k += m; } r <<= 1; }
        if (g == n) { do { ys = (mulm(ys, ys, n) + cc) % n; g = gcd64(x > ys ? x - ys : ys - x, n); } while (g == 1); }
        if (g != n) return g;
    }
}
static int Omega_big(uint64_t n) { if (n == 1) return 0; if (isprime(n)) return 1; uint64_t d = rho(n); return Omega_big(d) + Omega_big(n / d); }
static int SP[200]; static int nsp = 0;
static void pollard_init(void) { for (int p = 2; nsp < 168; p++) { int ok = 1; for (int d = 2; d * d <= p; d++) if (p % d == 0) { ok = 0; break; } if (ok) SP[nsp++] = p; } }
static int Omega(uint64_t n) {
    int c = 0; for (int i = 0; i < nsp; i++) { uint64_t p = SP[i]; if (p * p > n) break; while (n % p == 0) { n /= p; c++; } }
    if (n > 1) c += Omega_big(n); return c;
}
/* factor64 (added exp326, from exp325 dil325.c's code(): trial division by the first 168 primes, then Pollard-Brent):
   writes the prime factors of n (2 <= n < 2^63) with multiplicity to f (room for 64), unsorted; returns their number.
   Call pollard_init() first. */
static int factor64_big(uint64_t n, uint64_t *f, int k) { if (n == 1) return k; if (isprime(n)) { f[k++] = n; return k; }
    uint64_t d = rho(n); k = factor64_big(d, f, k); return factor64_big(n / d, f, k); }
static int factor64(uint64_t n, uint64_t *f) {
    int k = 0; for (int i = 0; i < nsp; i++) { uint64_t p = SP[i]; if (p * p > n) break; while (n % p == 0) { n /= p; f[k++] = p; } }
    if (n > 1) k = factor64_big(n, f, k); return k;
}
#endif
