/* Exp 284: Liouville's function along a_n = floor(n^c):  S(N) = sum_{n<=N} lambda(a_n).
   SEQ 0: c = 3/2 exactly (a_n = isqrt(n^3)); SEQ 1: c = sqrt(2) (control; quad precision, values within 1e-9 of an
   integer are counted as "guard" and resolved by rounding down, their number is reported).
   lambda(a) = (-1)^Omega(a): trial division by primes p with p^3 <= remaining cofactor (fast divisibility by modular
   inverse), then the cofactor c is 1, prime, a prime square, or a product of two primes (> c^{1/3}): decided by a
   square test and deterministic Miller-Rabin.
   Also splits S into n in the main stretch windows |n - m^2| <= 2 sqrt(m) (m = round(sqrt n)) and the rest, and
   (after review) reports the exact forced subset: n = m^2 + t with t even and a_n == m (m^2 + 3t/2) exactly
   (SEQ 0 only; t may be negative).
   Usage: ./liou284 SEQ [sSTART] N1 N2 ... (increasing checkpoints; sSTART starts at n = START, for checks) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <quadmath.h>
typedef unsigned __int128 u128;
static uint64_t mulm(uint64_t a, uint64_t b, uint64_t m) { return (u128)a * b % m; }
static uint64_t powm(uint64_t a, uint64_t e, uint64_t m) { uint64_t r = 1; a %= m; while (e) { if (e & 1) r = mulm(r, a, m); a = mulm(a, a, m); e >>= 1; } return r; }
static int isprime(uint64_t n) { static const uint64_t sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    if (n < 2) return 0; for (int i = 0; i < 12; i++) { if (n == sp[i]) return 1; if (n % sp[i] == 0) return 0; }
    uint64_t d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) { uint64_t x = powm(sp[i], d, n); if (x == 1 || x == n - 1) continue; int ok = 0;
        for (int r = 1; r < s; r++) { x = mulm(x, x, n); if (x == n - 1) { ok = 1; break; } } if (!ok) return 0; } return 1; }
static uint64_t isq(u128 v) { uint64_t x = (uint64_t)sqrtl((long double)v); while ((u128)(x + 1) * (x + 1) <= v) x++; while ((u128)x * x > v) x--; return x; }
static int np; static uint32_t *P; static uint64_t *INV, *LIM;
static int lambda(uint64_t a) {
    int om = 0; while (!(a & 1)) { a >>= 1; om++; }
    for (int i = 1; i < np; i++) { uint64_t p = P[i]; if ((u128)p * p * p > a) break;
        while (a * INV[i] <= LIM[i]) { a *= INV[i]; om++; } }   /* a*inv mod 2^64 = a/p when p | a */
    if (a > 1) { uint64_t r = isq(a); if ((u128)r * r == a) om += 2; else om += isprime(a) ? 1 : 2; }
    return (om & 1) ? -1 : 1; }
int main(int argc, char **argv) {
    int seq = atoi(argv[1]);
    int R = 40000; char *c = calloc(R + 1, 1); P = malloc(4 * R); INV = malloc(8 * R); LIM = malloc(8 * R);
    for (int i = 2; i <= R; i++) if (!c[i]) { P[np] = i; if (i > 2) { uint64_t x = i; for (int k = 0; k < 6; k++) x *= 2 - (uint64_t)i * x; INV[np] = x; LIM[np] = UINT64_MAX / i; } np++; for (int j = 2 * i; j <= R; j += i) c[j] = 1; }
    __float128 cq = sqrtq(2.0Q);
    double S = 0, Sw = 0, nw = 0, guard = 0, Sf = 0, nf = 0; uint64_t lo = 1; int k = 2; if (argv[2][0] == 's') { lo = strtoull(argv[2] + 1, 0, 10); k = 3; }
    printf("# seq=%d (%s)\n", seq, seq ? "floor(n^sqrt2)" : "floor(n^{3/2})");
    while (k < argc) {
        uint64_t hi = strtoull(argv[k], 0, 10); double s = 0, sw = 0, w = 0, gd = 0, sf = 0, wf = 0;
        #pragma omp parallel for schedule(dynamic, 65536) reduction(+:s,sw,w,gd,sf,wf)
        for (uint64_t n = lo; n <= hi; n++) {
            uint64_t a;
            if (seq == 0) a = isq((u128)n * n * n);
            else { __float128 v = powq((__float128)n, cq), f = v - floorq(v); if (f < 1e-9Q || f > 1 - 1e-9Q) gd += 1; a = (uint64_t)floorq(v); }
            if (a < 1) continue;
            int L = lambda(a); s += L;
            uint64_t m = (uint64_t)llround(sqrt((double)n)); double dd = fabs((double)n - (double)m * m);
            if (dd <= 2 * sqrt((double)m)) { sw += L; w += 1; }
            if (seq == 0) { int64_t t = (int64_t)n - (int64_t)(m * m);
                if (!(t & 1)) { __int128 f = (__int128)m * ((__int128)m * m + 3 * (t / 2)); if (f == (__int128)a) { sf += L; wf += 1; } } }
        }
        S += s; Sw += sw; nw += w; guard += gd; Sf += sf; nf += wf; lo = hi + 1;
        printf("N=%llu S=%.0f S/sqrtN=%+.4f S/N^0.75=%+.6f  window: n=%.0f S=%.0f S/sqrt(n)=%+.3f  rest: S=%.0f S/sqrt(n)=%+.3f  forced: n=%.0f S=%.0f S/sqrt(n)=%+.3f  guard=%.0f\n",
               (unsigned long long)hi, S, S / sqrt((double)hi), S / pow((double)hi, 0.75), nw, Sw, Sw / sqrt(nw), S - Sw, (S - Sw) / sqrt(hi - nw), nf, Sf, nf > 0 ? Sf / sqrt(nf) : 0.0, guard);
        fflush(stdout); k++;
    }
    return 0;
}
