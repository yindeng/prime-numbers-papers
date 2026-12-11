"""Exp 757: is exp 701's class-field rule EXACT at l = 13 (Delta in weight 12) at larger scale?
usage: grade757.py DUMP   (DUMP lines "n h p5 p7 p11 p13" from ./pc701 N0 N1 dump)

For each l in {5,7,13}, in the non-square class ((1-24n)/l) = -1:
  - l | h: (r,s) = binforms.split_rank(N,h,l); FORCED iff s < r. Among forced cases count exceptions
    (p(n) != 0 mod l). Among unforced (s == r) cases track the zero share.
  - l does not divide h: track the zero share (uniform control).
Reports per l: forced count, forced exceptions, unforced(l|h) zero share, l-nmid-h zero share, None count.
split_rank is run in parallel (one task per l|h, e=-1 case). Method = exp 701 posthoc701b.py (via lib)."""
import sys, os
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "lib"))
from primelab.binforms import split_rank

LS = [(5, 2), (7, 3), (13, 5)]  # (l, column index of p_l in n h p5 p7 p11 p13)

def leg(a, l):
    a %= l
    if a < 0: a += l
    if a == 0: return 0
    return 1 if pow(a, (l - 1) // 2, l) == 1 else -1

def rank_task(args):
    n, h, l = args
    N = 24 * n - 1
    rs = split_rank(N, h, l)
    return (n, l, rs)

def main():
    rows = []
    with open(sys.argv[1]) as f:
        for line in f:
            p = line.split()
            if len(p) < 6: continue
            n = int(p[0]); h = int(p[1]); pl = {5: int(p[2]), 7: int(p[3]), 13: int(p[5])}
            rows.append((n, h, pl))
    print(f"# exp 757: {len(rows)} squarefree N in the dump")
    # uniform controls (l nmid h, e=-1) and collect split_rank tasks (l|h, e=-1)
    tasks = []
    nmid = {l: [0, 0] for l, _ in LS}   # [count, zeros]
    for n, h, pl in rows:
        for l, _ in LS:
            if leg(1 - 24 * n, l) != -1: continue
            if h % l == 0:
                tasks.append((n, h, l))
            else:
                nmid[l][0] += 1; nmid[l][1] += (pl[l] == 0)
    with Pool() as pool:
        res = pool.map(rank_task, tasks, chunksize=2000)
    phat = {n: pl for n, h, pl in rows}
    forced = {l: [0, 0] for l, _ in LS}     # [forced count, forced exceptions (p!=0)]
    unforced = {l: [0, 0] for l, _ in LS}   # [count, zeros]  (l|h, s==r)
    none_cnt = {l: 0 for l, _ in LS}
    for n, l, rs in res:
        pl = phat[n][l]
        if rs is None:
            none_cnt[l] += 1; continue
        r, s = rs
        if s < r:
            forced[l][0] += 1
            if pl != 0: forced[l][1] += 1
        else:
            unforced[l][0] += 1; unforced[l][1] += (pl == 0)

    def share_line(tag, l, cnt, zeros):
        if cnt == 0:
            print(f"  {tag} l={l}: n=0"); return
        s = zeros / cnt; import math; se = math.sqrt(s * (1 - s) / cnt) if 0 < s < 1 else 0.0
        print(f"  {tag} l={l}: n={cnt} zeros={zeros} l*share={l*s:.4f} +- {l*se:.4f}")

    print("## forced cases (s < r): rule predicts p(n) = 0 mod l")
    for l, _ in LS:
        fc, fx = forced[l]
        print(f"  l={l}: forced={fc}  EXCEPTIONS (p!=0)={fx}   none(ungenerated)={none_cnt[l]}")
    print("## unforced l|h cases (s == r): rule predicts uniform")
    for l, _ in LS:
        share_line("unforced", l, unforced[l][0], unforced[l][1])
    print("## l does not divide h, e=-1 (uniform control)")
    for l, _ in LS:
        share_line("nmid", l, nmid[l][0], nmid[l][1])

    print("## GRADE")
    p1 = forced[13][1] == 0
    p2 = forced[5][1] == 0 and forced[7][1] == 0
    import math
    c, z = nmid[13]; sh = 13 * z / c; se = 13 * math.sqrt((z / c) * (1 - z / c) / c)
    p3 = abs(sh - 1.0) <= 3 * se
    p4 = forced[13][0] >= 500
    print(f"  P1 (l=13 forced: 0 exceptions): {forced[13][1]} -> {'PASS' if p1 else 'FAIL'}")
    print(f"  P2 (l=5,7 forced: 0 exceptions): {forced[5][1]},{forced[7][1]} -> {'PASS' if p2 else 'FAIL'}")
    print(f"  P3 (l=13 nmid-h uniform, |13*share-1|<=3SE): {sh:.4f} +- {se:.4f} -> {'PASS' if p3 else 'FAIL'}")
    print(f"  P4 (l=13 forced count >= 500): {forced[13][0]} -> {'PASS' if p4 else 'FAIL'}")

if __name__ == "__main__":
    main()
