# Lemma K0 in the configuration of Prop. mi:prop:u as it is used for Sigma_0: q = r v, a = v a'', with v >> N
# (v up to ~ H^{1/2}, interval length down to ~ H^{1/4}).  Check
#   | S(a; rv; I) - N phi(v) c_r(j)/(r v) |  <=  2^{omega(rv)} (r/(j,r))^{1/2} (1 + ln rv)
# and the centred version of Prop. u (ii) on every initial segment.
import random
from common import *
random.seed(7)
ODDP = [p for p in primes_upto(400) if p % 2]
worst = worst2 = 0.0
for trial in range(4000):
    kr = random.randint(1, 3)
    rp = random.sample(ODDP[:12], kr)
    r = 1
    for p in rp: r *= p
    kv = random.randint(1, 4)
    vp = random.sample([p for p in ODDP if p not in rp], kv)
    v = 1
    for p in vp: v *= p
    q = r * v
    j = random.choice([1, 2, 3, 5, 7, 15, 21, 33, r, random.randint(1, 60)])
    a1 = random.choice([x for x in range(1, r + 1) if gcd(x, r) == 1])
    mm = random.choice([1, 2, 4])
    app = (j * a1 * pow(mm, -1, r)) % r
    a = v * app
    assert gcd(a, q) == v * gcd(j, r)
    lo = random.randint(1, 5000)
    N = random.randint(1, 300)
    S = 0; cnt = 0
    cr = ramanujan(r, j)
    Eerr = 2 ** omega(q) * sqrt(r / gcd(j, r)) * (1 + log(q))
    for n in range(lo, lo + N + 1):
        if gcd(n, q) == 1:
            S += e(a * pow(n, -1, q) / q)
            cnt += 1
        L = n - lo
        worst = max(worst, abs(S - L * phi(v) * cr / q) / Eerr)
        worst2 = max(worst2, abs(S - cr / phi(r) * cnt) / (2 ** (omega(q) + 1) * sqrt(r) * (1 + log(q))))
print(f"K0 with q=rv, a=v a'':  max |S - main| / E(a;q) = {worst:.4f};  centred (Prop u(ii)) max ratio = {worst2:.4f}")
assert worst <= 1 and worst2 <= 1
