"""Exp 702 (heuristic, post hoc): limiting forced share F and squarefree Z = 1 + (l - 1) F if the classes above 2 and 3
behave like two independent uniform random elements of a Cohen-Lenstra class group (imaginary quadratic: l-rank r with
probability eta_inf(l) l^(-r^2) / prod_{i<=r} (1 - l^-i)^2; Klagsbrun's / Wood's model for split-prime classes).
Forced = the two elements do not span Cl/Cl^l = F_l^r: probability 1 - prod_{i=0}^{r-1} (1 - l^(i-2)) (1 for r >= 3)."""
def eta(l, k=200):
    p = 1.0
    for i in range(1, k): p *= 1 - l ** -i
    return p
for l in (5, 7, 13):
    e = eta(l); F = 0; Pr = []
    for r in range(0, 8):
        d = 1.0
        for i in range(1, r + 1): d *= (1 - l ** -i) ** 2
        pr = e * l ** (-r * r) / d; Pr.append(pr)
        span = 1.0
        for i in range(r): span *= max(0.0, 1 - l ** (i - 2))
        F += pr * (1 - span) if r >= 1 else 0
    print(f"l = {l}: P(l | h) = {1-Pr[0]:.4f}, P(rank 1) = {Pr[1]:.4f}, P(rank 2) = {Pr[2]:.5f}; forced share F = {F:.5f}; "
          f"squarefree Z limit = {1 + (l-1)*F:.4f}; among l || h-like rank-1 cases 1/l^2 = {1/l**2:.4f}")
