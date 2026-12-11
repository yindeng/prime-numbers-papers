/* Exp 276: stationary-phase (van der Corput B-process) constant for #{n<=N: p | floor(n^{3/2})}.
   1_{[0,1/p)}({x/p}) = sum_h c_h e(h x/p), c_h = (1 - e(-h/p))/(2 pi i h).  For h >= 1, f(n) = h n^{3/2}/p,
   stationary points sqrt(n_nu) = 2 p nu/(3h); B-process: sum_n e(f(n)) ~ (2/3) sqrt(3h/p) mu_h e(1/8) N^{3/4},
   mu_h = mean over one period of e(-4 p^2 nu^3/(27 h^2)).  C_p = 2 Re sum_{h>=1} c_h (2/3) sqrt(3h/p) mu_h e(1/8).
   Usage: ./sp276 p HMAX  (prints partial sums every so often) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
static long gcdl(long a, long b) { while (b) { long t = a % b; a = b; b = t; } return a; }
int main(int argc, char **argv) {
    int p = atoi(argv[1]); long H = atol(argv[2]); double complex S = 0;
    for (long h = 1; h <= H; h++) {
        long num = 4L * p * p, den = 27L * h * h, g = gcdl(num, den); num /= g; den /= g;   /* phase -num nu^3/den */
        double complex mu = 0;
        for (long nu = 0; nu < den; nu++) { long r = (long)(((__int128)num * nu % den * nu % den * nu) % den); mu += cexp(-2 * M_PI * I * (double)r / den); }
        mu /= den;
        double complex ch = (1 - cexp(-2 * M_PI * I * (double)h / p)) / (2 * M_PI * I * h);
        S += ch * (2.0 / 3) * sqrt(3.0 * h / p) * mu * cexp(2 * M_PI * I / 8);
        if (h == H || (h & (h - 1)) == 0 || h % 100 == 0) printf("p=%d H=%ld  C_p(partial) = %+.5f\n", p, h, 2 * creal(S));
    }
    return 0;
}
