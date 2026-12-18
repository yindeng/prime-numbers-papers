// primelab/ecbsgs.h: a_p of y^2 = x^3 + A x + B over F_p by x-only baby-step giant-step (Montgomery ladder and
// differential addition; small-order points skipped, ambiguity resolved with quadratic-twist points), brute force
// a_p = -sum_x (f(x)/p), Miller-Rabin for n < 3.4e14. Moved unchanged from exp611 kob611.c (lines 14-98) by exp612;
// exp 611's constants CA = 6, CB = -2 come along unused. Callers set the thread-local A_, B_ to A mod p, B mod p
// before calling bsgs(p, &seed) or brute(p). Include in one C file; OpenMP-safe (thread-local state).
#ifndef PRIMELAB_ECBSGS_H
#define PRIMELAB_ECBSGS_H
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <limits.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static const long long CA = 6, CB = -2;
static inline u64 mm(u64 a, u64 b, u64 p) { return (u64)((u128)a * b % p); }
static inline u64 ad(u64 a, u64 b, u64 p) { u64 c = a + b; return c >= p ? c - p : c; }
static inline u64 sb(u64 a, u64 b, u64 p) { return a >= b ? a - b : a + p - b; }
static u64 pw(u64 a, u64 e, u64 p) { u64 r = 1; while (e) { if (e & 1) r = mm(r, a, p); a = mm(a, a, p); e >>= 1; } return r; }
static u64 inv(u64 a, u64 p) { return pw(a, p - 2, p); }
static int isprime(u64 n) {
  if (n < 2) return 0; static const u64 B[7] = {2, 3, 5, 7, 11, 13, 17};
  for (int i = 0; i < 7; i++) { if (n == B[i]) return 1; if (n % B[i] == 0) return 0; }
  u64 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
  for (int i = 0; i < 7; i++) { u64 x = pw(B[i], d, n); if (x == 1 || x == n - 1) continue; int ok = 0;
    for (int r = 1; r < s; r++) { x = mm(x, x, n); if (x == n - 1) { ok = 1; break; } } if (!ok) return 0; }
  return 1; }   // deterministic for n < 3.4e14 with these bases
typedef struct { u64 X, Z; } pt;
static __thread u64 A_, B_;   // per thread (OpenMP)
static pt dbl(pt P, u64 p) { u64 X2 = mm(P.X, P.X, p), Z2 = mm(P.Z, P.Z, p), XZ = mm(P.X, P.Z, p);
  u64 t = sb(X2, mm(A_, Z2, p), p); u64 X = sb(mm(t, t, p), mm(mm(8 % p * B_ % p, XZ, p), Z2, p), p);
  u64 f = ad(ad(mm(X2, P.X, p), mm(mm(A_, P.X, p), Z2, p), p), mm(B_, mm(Z2, P.Z, p), p), p);
  pt R = { X, mm(4 % p, mm(P.Z, f, p), p) }; return R; }
static pt dadd(pt P, pt Q, pt D, u64 p) {     // P + Q given D = P - Q (D not O, x(D) != 0)
  if (P.Z == 0) return Q; if (Q.Z == 0) return P;
  u64 XX = mm(P.X, Q.X, p), ZZ = mm(P.Z, Q.Z, p), XZ = mm(P.X, Q.Z, p), ZX = mm(Q.X, P.Z, p);
  u64 t = sb(XX, mm(A_, ZZ, p), p); u64 u = sb(mm(t, t, p), mm(mm(4 % p * B_ % p, ZZ, p), ad(XZ, ZX, p), p), p);
  u64 v = sb(XZ, ZX, p); pt R = { mm(D.Z, u, p), mm(D.X, mm(v, v, p), p) }; return R; }
static pt mul(pt P, u64 k, u64 p) {           // x(kP), k >= 1, ladder
  pt R0 = P, R1 = dbl(P, p); int b = 63; while (!((k >> b) & 1)) b--;
  for (b--; b >= 0; b--) { if ((k >> b) & 1) { R0 = dadd(R1, R0, P, p); R1 = dbl(R1, p); } else { R1 = dadd(R1, R0, P, p); R0 = dbl(R0, p); } }
  return R0; }
static long long brute(u64 p) { long long s = 0; for (u64 x = 0; x < p; x++) { long long f = ((long long)((u128)x * x % p * x % p) + (long long)(A_ * x % p) + (long long)B_) % (long long)p;
    if (f == 0) continue; s += (pw((u64)f, (p - 1) / 2, p) == 1) ? 1 : -1; } return -s; }   // a_p = -sum legendre
#define HS (1 << 14)
static long long bsgs(u64 p, u64 *seed) {     // returns a_p or LLONG_MIN on failure
  double sq = sqrt((double)p); u64 lo = p + 1 - (u64)floor(2 * sq), hi = p + 1 + (u64)ceil(2 * sq);
  u64 W = hi - lo + 1, s = (u64)ceil(sqrt((double)W / 2)) + 1;
  u64 cand[64]; int nc = -1;
  for (int tries = 0; tries < 8; tries++) {
    u64 x0; do { *seed = *seed * 6364136223846793005ULL + 1442695040888963407ULL; x0 = (*seed >> 20) % p; }
      while (x0 == 0 || ({ u64 f = ad(ad(mm(mm(x0, x0, p), x0, p), mm(A_, x0, p), p), B_, p); f == 0 || pw(f, (p - 1) / 2, p) != 1; }));
    pt P = { x0, 1 }; u64 *bx = malloc(8 * (s + 2)); int bad = 0;
    static __thread u64 hk[HS]; static __thread int hv[HS]; memset(hv, 0, sizeof(hv));
    pt Bm = P, Bp = dbl(P, p);                 // j = 1, 2
    pt prev = P, cur = Bp;
    for (u64 j = 1; j <= s + 1; j++) {
      pt Q = (j == 1) ? P : (j == 2) ? Bp : cur;
      if (j >= 3) { pt nx = (prev.Z == 0 || prev.X == 0) ? mul(P, j, p) : dadd(cur, P, prev, p); prev = cur; cur = nx; Q = cur; }
      if (Q.Z == 0) { bad = 1; break; }
      u64 xn = mm(Q.X, inv(Q.Z, p), p); bx[j] = xn;
      if (j <= s) { u64 h = (xn * 0x9E3779B97F4A7C15ULL) >> 50; while (hv[h & (HS - 1)]) h++; hk[h & (HS - 1)] = xn; hv[h & (HS - 1)] = (int)j; }
    }
    (void)Bm;
    if (bad) { free(bx); continue; }
    u64 G = 2 * s + 1; u64 L = lo + s;       // giant points (L + i G) P, cover [L + iG - s, L + iG + s]
    pt H = mul(P, G, p); if (H.Z == 0 || H.X == 0) { free(bx); continue; }
    pt Q0 = mul(P, L, p), Qm = mul(P, L - G, p); int found = 0; u64 cl[64]; int ncl = 0;
    pt Qi = Q0, Qprev = Qm;
    for (u64 i = 0; L + i * G <= hi + s && ncl < 60; i++) {
      u64 M0 = L + i * G;
      if (Qi.Z == 0) { cl[ncl++] = M0; }
      else { u64 xn = mm(Qi.X, inv(Qi.Z, p), p); u64 h = (xn * 0x9E3779B97F4A7C15ULL) >> 50;
        while (hv[h & (HS - 1)]) { if (hk[h & (HS - 1)] == xn) { u64 j = hv[h & (HS - 1)]; cl[ncl++] = M0 + j; if (M0 > j) cl[ncl++] = M0 - j; } h++; } }
      pt nx = (Qprev.Z == 0 || Qprev.X == 0) ? mul(P, L + (i + 1) * G, p) : dadd(Qi, H, Qprev, p); Qprev = Qi; Qi = nx;
    }
    free(bx); (void)found;
    if (ncl >= 60) continue;                 // small-order point: candidate list truncated, skip this point
    // keep candidates in [lo, hi] that kill P (verify by ladder)
    u64 ok[64]; int nok = 0;
    for (int c = 0; c < ncl; c++) { u64 M = cl[c]; if (M < lo || M > hi) continue; int dup = 0; for (int d = 0; d < nok; d++) if (ok[d] == M) dup = 1; if (dup) continue;
      pt R = mul(P, M, p); if (R.Z == 0) ok[nok++] = M; }
    if (nc < 0) { nc = nok; for (int c = 0; c < nok; c++) cand[c] = ok[c]; }
    else { int k = 0; for (int c = 0; c < nc; c++) for (int d = 0; d < nok; d++) if (cand[c] == ok[d]) { cand[k++] = cand[c]; break; } nc = k; }
    if (nc == 1) return (long long)(p + 1) - (long long)cand[0];
  }
  // still ambiguous (group exponent below the Hasse width): filter by points of the quadratic twist, whose order
  // is 2p + 2 - N; x-only arithmetic works there unchanged (x with f(x) a non-residue).
  for (int tries = 0; tries < 16 && nc > 1; tries++) {
    u64 x0, f; do { *seed = *seed * 6364136223846793005ULL + 1442695040888963407ULL; x0 = (*seed >> 20) % p;
      f = ad(ad(mm(mm(x0, x0, p), x0, p), mm(A_, x0, p), p), B_, p); } while (x0 == 0 || f == 0 || pw(f, (p - 1) / 2, p) == 1);
    pt Q = { x0, 1 }; int k = 0;
    for (int c = 0; c < nc; c++) if (mul(Q, 2 * p + 2 - cand[c], p).Z == 0) cand[k++] = cand[c];
    nc = k;
  }
  if (nc == 1) return (long long)(p + 1) - (long long)cand[0];
  return LLONG_MIN;
}
#endif
