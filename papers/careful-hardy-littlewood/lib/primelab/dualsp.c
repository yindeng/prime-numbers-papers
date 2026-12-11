/* Exp 278: stationary-phase constant C_p for c = 1 + 1/b:
   #{n<=N : p | floor(n^c)} = N/p + C_p N^{c/2} + ...
   C_p = 2 Re sum_{h>=1} c_h (2/(b+1)) sqrt(h(b+1)/p) mu_h e(1/8),  c_h = (1 - e(-h/p))/(2 pi i h),
   mu_h = mean over nu mod D of e(-A nu^{b+1}/D), A = p^b b^b, D = h^b (b+1)^{b+1} (reduced by gcd).
   The complete sum is factorised by CRT into prime powers: the reduction S(a/p^e) = p^{k-1} S(a/p^{e-k})
   for e > k, Hua's S = p^{e-1} for 2 <= e <= k when p does not divide k, brute force otherwise (q <= p^k).
   b = 2 reproduces exp 276's series.  Usage: ./sp278 b p HMAX  (prints partial sums at powers of 2 and HMAX) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
typedef unsigned __int128 u128;
static long long gcdll(long long a, long long b) { while (b) { long long t = a % b; a = b; b = t; } return a < 0 ? -a : a; }
static long long ipow(long long x, int e) { long long r = 1; while (e--) r *= x; return r; }
static long long powmodll(long long a, long long e, long long m) { u128 r = 1, x = ((a % m) + m) % m; while (e) { if (e & 1) r = r * x % m; x = x * x % m; e >>= 1; } return (long long)r; }
static long long inv(long long a, long long m) { long long g = m, x = 0, x1 = 1, a1 = ((a % m) + m) % m; long long b = a1;
    while (b) { long long q = g / b, t = g - q * b; g = b; b = t; t = x - q * x1; x = x1; x1 = t; } return ((x % m) + m) % m; }
/* sum_{x mod p^e} e(a x^k / p^e) / p^e  (mean) */
static double complex localmean(long long a, int k, long long p, int e) {
    long long q = ipow(p, e);
    /* e > k: x = p y gives p^{k-1} S(p^{e-k}); the unit sum vanishes (e > k >= gamma). Mean: S'/p. */
    if (e > k) return localmean(a, k, p, e - k) / (double)p;
    if (e >= 2 && k % p != 0) return 1.0 / p;                  /* Hua: S = p^{e-1} for 2 <= e <= k */
    double complex s = 0;                                       /* q <= p^k: brute force */
    for (long long x = 0; x < q; x++) { long long r = (long long)((u128)(((u128)a % q) * powmodll(x, k, q)) % q); s += cexp(2 * M_PI * I * (double)r / q); }
    return s / q;
}
int main(int argc, char **argv) {
    int b = atoi(argv[1]), P = atoi(argv[2]); long H = atol(argv[3]); int k = b + 1;
    if (pow((double)H, b) * pow(b + 1, b + 1) > 9e18) { fprintf(stderr, "H too large: h^b (b+1)^(b+1) overflows\n"); return 1; }
    double complex S = 0;
    for (long h = 1; h <= H; h++) {
        long long A = ipow(P, b) * ipow(b, b), D = ipow(h, b) * ipow(b + 1, b + 1), g = gcdll(A, D); A /= g; D /= g;
        A = -A;                                                  /* phase -A nu^k / D */
        double complex mu = 1; long long Dr = D;
        for (long long p = 2; p * p <= Dr || Dr > 1; p++) {
            if (p * p > Dr) p = Dr;
            if (Dr % p) continue;
            int e = 0; long long q = 1; while (Dr % p == 0) { Dr /= p; e++; q *= p; }
            long long a = (long long)((u128)(((A % q) + q) % q) * inv((D / q) % q, q) % q);
            mu *= localmean(a, k, p, e);
        }
        double complex ch = (1 - cexp(-2 * M_PI * I * (double)h / P)) / (2 * M_PI * I * h);
        S += ch * (2.0 / (b + 1)) * sqrt((double)h * (b + 1) / P) * mu * cexp(2 * M_PI * I / 8);
        if ((h & (h - 1)) == 0 || h == H) printf("b=%d p=%d H=%ld C_p(partial)=%+.5f\n", b, P, h, 2 * creal(S));
    }
    return 0;
}
