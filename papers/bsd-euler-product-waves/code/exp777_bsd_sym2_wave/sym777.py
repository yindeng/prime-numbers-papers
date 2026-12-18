"""Exp 777: zeros of L(Sym^2 E, s) (PARI lfunsympow(E, 2)) with 0 < gamma <= T for exp 776's 48 curves, and of zeta.
Reads ../exp776_bsd_product/curves776.txt (data only).  One curve per process: `sym777.py T N` writes symz/N.txt;
`sym777.py T all` runs every curve with 3 parallel processes (largest conductors first), then joins sym777.txt and
writes zeta777.txt.  (A 4-process Pool with 3 GB PARI stacks each ran out of memory on the 15 GB container.)"""
import sys, os, subprocess
T = sys.argv[1]
curves = {}
for l in open("../exp776_bsd_product/curves776.txt"):
    if l[0] == "#": continue
    f = l.split(); curves[int(f[1])] = [int(c) for c in f[2:7]]
if sys.argv[2] != "all":
    import cypari2
    N = int(sys.argv[2]); pari = cypari2.Pari(); pari.allocatemem(5 * 10**8, int(float(os.environ.get("SYM777_STACK", "3e9")))); pari.set_real_precision(30)
    if os.environ.get("SYM777_STACK"): pari.default("nbthreads", 1)   # retries of overflowed curves: one thread, larger stack
    z = [float(x) for x in pari.lfunzeros(pari.lfunsympow(pari.ellinit(curves[N]), 2), float(T)) if float(x) > 1e-8]
    os.makedirs("symz", exist_ok=True)
    open(f"symz/{N}.txt.tmp", "w").write(f"{N} " + " ".join(f"{x:.10f}" for x in z) + "\n")
    os.replace(f"symz/{N}.txt.tmp", f"symz/{N}.txt")
else:
    todo = [N for N in sorted(curves, reverse=True) if not os.path.exists(f"symz/{N}.txt")]
    subprocess.run(["xargs", "-P", "3", "-I", "{}", sys.executable, sys.argv[0], T, "{}"], input="\n".join(map(str, todo)), text=True)
    # graded set (pred777.txt amendment): N <= 40,000; curves whose zeros overflowed PARI's stack are left out
    # (ana777.py skips them), and the aggregate is written atomically so a failed run cannot truncate it
    missing = [N for N in sorted(curves) if N <= 40000 and not os.path.exists(f"symz/{N}.txt")]
    if missing: print("no Sym^2 zeros (left out):", *missing, file=sys.stderr)
    with open("sym777.txt.tmp", "w") as f:
        for N in sorted(curves):
            if N <= 40000 and N not in missing: f.write(open(f"symz/{N}.txt").read())
    os.replace("sym777.txt.tmp", "sym777.txt")
    import cypari2
    pari = cypari2.Pari()
    open("zeta777.txt", "w").write(" ".join(f"{float(x):.10f}" for x in pari.lfunzeros(pari.lfuncreate(1), float(T))) + "\n")
