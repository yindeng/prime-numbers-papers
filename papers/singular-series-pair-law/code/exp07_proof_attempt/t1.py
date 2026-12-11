from an import *
N=1<<26
for D in [(0,2),(0,6)]:
    S=Series("s",N,D)
    print(D, "T-1 =", mp.nstr(S.T-1,5))
    for H in Hgrid(N)[::16][1:]:
        F=F_excl(S,H); P,det=principal(N,D,H,parts=True)
        print(H, mp.nstr(F,10), mp.nstr(P,10), "R=",mp.nstr(F-P,6), {h:mp.nstr(v,8) for h,v in det.items()})
