"""Lemma rs:lem:E: random real H, x; integer n.  Floats (mpmath not needed).  Also probes H<1."""
import random, math
random.seed(12345)

def w(h, H): return max(0.0, 1 - abs(h)/H)
def N(x, n, H):
    k0 = math.floor((-H - x)/n) - 1; k1 = math.ceil((H - x)/n) + 1
    return math.fsum(w(x + k*n, H) for k in range(k0, k1+1))
def E(x, n, H): return N(x, n, H) - H/n
def eps(m, H):
    if m <= H:
        t = (H/m) % 1.0
        return t*(1-t)*m/H
    return 1 - H/m
def sinc2(u): return 1.0 if u == 0 else (math.sin(u)/u)**2

viol = []
worst = dict(E1hi=-9, E1lo=-9, E2=-9, E3a=-9, E3b=-9, tail=-9, fourier=0)
for trial in range(60000):
    H = random.choice([random.uniform(1, 50), random.uniform(0.05, 1), float(random.randint(1, 60)), random.randint(2, 200)/2.0, 10**random.uniform(0, 3)])
    n = random.choice([random.randint(1, 10), random.randint(1, max(1, int(3*H))), random.randint(1, 5000)])
    x = random.choice([0.0, float(random.randint(-3*n, 3*n)), random.uniform(-3*n, 3*n), n/2.0])
    e = E(x, n, H); e0 = E(0, n, H)
    tol = 1e-9
    # E0
    if abs(e0 - eps(n, H)) > tol: viol.append(('E0', H, n, x))
    m = random.uniform(0.01, 3*H)
    S = math.fsum(w(k*m, H) for k in range(-int(H/m)-2, int(H/m)+3))
    if abs(S - H/m - eps(m, H)) > 1e-7*max(1, H/m): viol.append(('E0m', H, m))
    # E1
    lo = eps(n/2, H) - eps(n, H)
    if e > e0 + tol: viol.append(('E1hi', H, n, x, e, e0))
    if e < lo - tol: viol.append(('E1lo', H, n, x, e, lo))
    if lo < -e0 - tol: viol.append(('E1lo2', H, n))
    if not (0 <= e0 + tol and e0 < 1): viol.append(('E1range', H, n, e0))
    # E2
    if abs(e) > n/(4*H) + tol: viol.append(('E2', H, n, x, e))
    if n <= H and abs(e) > 0.25 + tol: viol.append(('E2b', H, n, x, e))
    worst['E2'] = max(worst['E2'], abs(e)/(n/(4*H)))
    # E3
    if n >= H:
        if abs(N(0, n, H) - 1) > tol: viol.append(('E3N0', H, n))
        Nx = N(x, n, H)
        if Nx < -tol or Nx > 1 + tol: viol.append(('E3N', H, n, x, Nx))
        cnt = sum(1 for k in range(-10, 11) if w(x + k*n, H) > 0)
        if cnt > 2: viol.append(('E3cnt', H, n, x, cnt))
    s1 = math.fsum(w(k*n, H) for k in range(1, int(H/n)+3))
    if s1 > H/(2*n) + tol: viol.append(('E3a', H, n, s1))
    snz = N(x, n, H) - w(x, H)
    if snz > (2*H + abs(x))/n + tol: viol.append(('E3b', H, n, x, snz))
    if n >= H + abs(x) and snz > tol: viol.append(('E3c', H, n, x, snz))
    # E4 (subset: expensive)
    if trial % 40 == 0 and n/H < 400:
        Jmax = int(2000*max(1, n/H)) + 10
        coef = [H/n*sinc2(math.pi*H*j/n) for j in range(1, Jmax+1)]
        for j, cj in enumerate(coef, 1):
            if cj > min(H/n, n/(math.pi**2*H*j*j)) + 1e-12: viol.append(('E4coef', H, n, j))
        full = 2*math.fsum(c*math.cos(2*math.pi*j*x/n) for j, c in enumerate(coef, 1))
        resid_bound = 2*n/(math.pi**2*H*Jmax)
        if abs(full - e) > resid_bound + 1e-9: viol.append(('E4', H, n, x, full, e, resid_bound))
        worst['fourier'] = max(worst['fourier'], abs(full - e)/resid_bound)
        for J in (1, 2, 5, 17):
            tail = 2*math.fsum(c*math.cos(2*math.pi*j*x/n) for j, c in enumerate(coef, 1) if j > J)
            # true tail = e - partial sum
            part = 2*math.fsum(c*math.cos(2*math.pi*j*x/n) for j, c in enumerate(coef[:J], 1))
            ttail = e - part
            bd = 2*n/(math.pi**2*H*J)
            worst['tail'] = max(worst['tail'], abs(ttail)/bd)
            if abs(ttail) > bd + 1e-9: viol.append(('E4tail', H, n, x, J, ttail, bd))
print("violations:", len(viol)); print(viol[:10]); print("worst ratios (should be <=1):", worst)
# sharpness of E2: n<=H with {H/n}=1/2, and n=2H
print("E2 sharp: H=7.5,n=5:", E(0,5,7.5)/(5/(4*7.5)), "  H=3,n=6:", E(0,6,3.0)/(6/(4*3.0)))
# E(0;1) for non-integer H
for H in (1.5, 2.25, 10.75): print("E(0;1)", H, E(0,1,H), (H%1)*(1-H%1)/H)
