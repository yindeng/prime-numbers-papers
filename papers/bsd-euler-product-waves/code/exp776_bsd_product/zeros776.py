"""Exp 776: for each curve in curves776.txt, PARI's analytic rank r, L^(r)(E,1), local factors L_p(1)^{-1} for
p = 2, 3 and the bad primes, and the zero ordinates 0 < gamma <= 300 of L(E,s) (central zeros removed).
Output: lvals776.txt and zeros776.txt (one line per curve: N then the ordinates)."""
import cypari2, sys
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9); pari.set_real_precision(38)
T = 300
out1, out2 = open("lvals776.txt", "w"), open("zeros776.txt", "w")
out1.write("# N rank Lr(=L^(r)(1)) then p:localfactor(L_p(1)^-1) for p in {2,3} u bad\n")
for line in open("curves776.txt"):
    if line.startswith("#"): continue
    f = line.split(); r, N, ain = int(f[0]), int(f[1]), [int(c) for c in f[2:7]]
    bad = [int(c) for c in f[9].split(",")]
    E = pari.ellinit(ain); rr, Lr = pari.ellanalyticrank(E); assert int(rr) == r
    loc = []
    for p in sorted(set([2, 3] + bad)):
        a = int(pari.ellap(E, p))
        fac = (1 - a / p) if N % p == 0 else (1 - a / p + 1 / p)
        loc.append(f"{p}:{fac:.17g}")
    out1.write(f"{N} {r} {str(Lr)} {' '.join(loc)}\n"); out1.flush()
    z = [float(x) for x in pari.lfunzeros(pari.lfuncreate(E), T) if float(x) > 1e-8]
    out2.write(f"{N} " + " ".join(f"{x:.12f}" for x in z) + "\n"); out2.flush()
    print(N, r, len(z), z[:2], file=sys.stderr)
