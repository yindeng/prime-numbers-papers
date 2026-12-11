"""For p <= l+1 and p∤h_1...h_l the set {-t_A} covers F_p, so W(alpha,beta;p;T) is an EMPTY sum (=0).
Also: sizes of |W| in the degenerate case p | h_j (R == 0): W(alpha,0) = p - #{t_A mod p}."""
import itertools
for l in range(1, 6):
    for p in (2, 3, 5, 7):
        bad = 0; tot = 0; minadm = p
        for h in itertools.product(range(1, p), repeat=l):
            tA = {sum(x for x, s in zip(h, sub) if s) % p for sub in itertools.product([0, 1], repeat=l)}
            adm = p - len(tA); tot += 1; minadm = min(minadm, adm)
            if p <= l + 1 and adm != 0: bad += 1
        print("l=%d p=%d: tuples=%d  max #admissible m (p∤h) = %d  %s" % (l, p, tot, max(0, p - min(l + 1, p)), "ALL EMPTY" if p <= l + 1 and bad == 0 else ("min admissible=%d" % minadm)))
