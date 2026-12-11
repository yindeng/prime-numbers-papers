/* Exp 701 (pc701, copied from exp 700's pc700.c; l = 5, 7, 11, 13; dump mode only is used):
   Exp 700 (pc700, copied from exp 699's pc699.c with the form count restricted to D in (24*N0, 24*N1]):
   Exp 699: p(n) mod 5, 7, 13 against the class number h(-N), N = 24n - 1, on squarefree N.
   usage: pc701 N0 N1 [dump]
   p(n) mod l by Euler's pentagonal recurrence (as exp 684's pm684.c, rewritten here); h(-D) for all D <= 24*N1 by
   counting reduced positive definite forms (a, b, c), |b| <= a <= c, b >= 0 if |b| = a or a = c, 4ac - b^2 = D
   (for squarefree N = 24n - 1, -N is a fundamental discriminant, so every form is primitive).
   Output for n in (N0, N1], N squarefree: per l and class e = ((1 - 24n)/l), counts and zeros of p(n) mod l split
   by l | h(-N); the joint table (h mod l, p mod l); the same split in four equal n-blocks.
   With "dump": lines "n h p5 p7 p13" instead. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int leg(long a, int l) { a %= l; if (a < 0) a += l; if (!a) return 0; long r = 1, b = a; for (int e = (l - 1) / 2; e; e >>= 1, b = b * b % l) if (e & 1) r = r * b % l; return r == 1 ? 1 : -1; }
int main(int argc, char **argv) {
  long N0 = atol(argv[1]), N1 = atol(argv[2]), X = 24 * N1; int dump = argc > 3;
  if (!dump) { fprintf(stderr, "pc701: only dump mode is supported (summary tables assume three moduli)\n"); return 1; }
  long X0 = 24 * N0; int *hh = calloc(X - X0 + 1, sizeof(int)); int *h = hh - X0;   /* h[D] valid for D > X0 */
  long A = (long)sqrt(X / 3.0) + 1;
  #pragma omp parallel for schedule(dynamic, 1)
  for (long a = 1; a <= A; a++) for (long b = -a + 1; b <= a; b++) {
    long c0 = (X0 + b * b) / (4 * a) + 1; if (c0 < a) c0 = a;
    for (long c = c0;; c++) {
    long D = 4 * a * c - b * b; if (D > X) break; if (D <= X0) continue; if (b < 0 && a == c) continue;
    __atomic_fetch_add(&h[D], 1, __ATOMIC_RELAXED); } }
  int L[4] = {5, 7, 11, 13}; unsigned char *p[4];
  #pragma omp parallel for
  for (int i = 0; i < 4; i++) { p[i] = malloc(N1 + 1); int l = L[i]; p[i][0] = 1;
    for (long n = 1; n <= N1; n++) { long s = 0;
      for (long k = 1;; k++) { long g1 = k * (3 * k - 1) / 2; if (g1 > n) break; int sg = (k & 1) ? 1 : -1;
        s += sg * p[i][n - g1]; long g2 = k * (3 * k + 1) / 2; if (g2 <= n) s += sg * p[i][n - g2]; }
      s %= l; if (s < 0) s += l; p[i][n] = s; } }
  unsigned char *sf = malloc(X + 1); memset(sf, 1, X + 1);
  for (long q = 2; q * q <= X; q++) for (long m = q * q; m <= X; m += q * q) sf[m] = 0;
  static long T[3][2][2][2], J[3][2][13][13], B[4][3][2][2][2];
  for (long n = N0 + 1; n <= N1; n++) { long t = 24 * n - 1; if (!sf[t]) continue;
    if (dump) { printf("%ld %d %d %d %d %d\n", n, h[t], p[0][n], p[1][n], p[2][n], p[3][n]); continue; }
    int blk = (int)((n - N0 - 1) * 4 / (N1 - N0));
    for (int i = 0; i < 3; i++) { int l = L[i], e = leg(1 - 24 * n, l); if (!e) continue; int ei = e > 0, hd = h[t] % l == 0, z = p[i][n] == 0;
      T[i][ei][hd][z]++; B[blk][i][ei][hd][z]++; J[i][ei][h[t] % l][p[i][n]]++; } }
  if (dump) return 0;
  printf("# pc701 n in (%ld, %ld], squarefree N = 24n - 1; zero share x l = l * zeros / count\n", N0, N1);
  for (int i = 0; i < 3; i++) for (int ei = 0; ei < 2; ei++) for (int hd = 1; hd >= 0; hd--) {
    long c = T[i][ei][hd][0] + T[i][ei][hd][1], z = T[i][ei][hd][1]; double s = (double)z / c, se = sqrt(s * (1 - s) / c);
    printf("T l=%d e=%+d %s count %ld zeros %ld share*l %.4f se %.4f\n", L[i], ei ? 1 : -1, hd ? "l|h " : "l!|h", c, z, L[i] * s, L[i] * se); }
  for (int bk = 0; bk < 4; bk++) for (int i = 0; i < 3; i++) for (int ei = 0; ei < 2; ei++) for (int hd = 1; hd >= 0; hd--) {
    long c = B[bk][i][ei][hd][0] + B[bk][i][ei][hd][1], z = B[bk][i][ei][hd][1];
    printf("B %d l=%d e=%+d %s count %ld share*l %.4f\n", bk, L[i], ei ? 1 : -1, hd ? "l|h " : "l!|h", c, c ? L[i] * (double)z / c : 0); }
  for (int i = 0; i < 3; i++) for (int ei = 0; ei < 2; ei++) for (int hm = 0; hm < L[i]; hm++) {
    printf("J l=%d e=%+d h%%l=%d:", L[i], ei ? 1 : -1, hm); for (int a = 0; a < L[i]; a++) printf(" %ld", J[i][ei][hm][a]); printf("\n"); }
  return 0; }
