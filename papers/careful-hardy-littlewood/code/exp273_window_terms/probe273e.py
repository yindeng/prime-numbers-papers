"""Exp 273 probe e: split the window excess sum (w - 1) into the m-prime part
w_m = prod_{p | m} lambda_p and the small-prime part w_s = prod_{p <= 100, p not dividing m} lambda_p,
for the q = 3 windows (|t -+ 2m/3| < 4 sqrt m) and the q = 2 ends (|t| > m - 4 sqrt m).
Per stretch, units of sqrt m."""
import math, sys
M0,K=int(sys.argv[1]),int(sys.argv[2])
SP=[p for p in range(2,101) if all(p%d for d in range(2,int(p**.5)+1))]
def fac(v):
    out=set(); d=2
    while d*d<=v:
        while v%d==0: out.add(d); v//=d
        d+=1
    if v>1: out.add(v)
    return out
res={"q3":[0,0,0],"q2":[0,0,0]}
for m in range(M0,M0+K):
    Pm=fac(m); Ps=[p for p in SP if p not in Pm]; W=int(4*math.isqrt(m)); sm=math.sqrt(m)
    win={"q3":[t for s in (1,-1) for t in range(round(s*2*m/3)-W, round(s*2*m/3)+W+1)],
         "q2":list(range(-m+1,-m+1+W))+list(range(m-W+1,m+1))}
    for lab,ts in win.items():
        a1=a2=a3=0.0
        for t in ts:
            a=math.isqrt((m*m+t)**3)
            wm=1.0
            for p in Pm:
                if a%p==0: wm=0.0; break
                wm/=(1-1/p)
            ws=1.0
            for p in Ps:
                if a%p==0: ws=0.0; break
                ws/=(1-1/p)
            a1+=wm-1; a2+=ws-1; a3+=wm*ws-1
        r=res[lab]; r[0]+=a1/sm; r[1]+=a2/sm; r[2]+=a3/sm
for lab,(a1,a2,a3) in res.items():
    print(f"{lab}: m-primes part {a1/K:+.4f}  small-primes part {a2/K:+.4f}  total {a3/K:+.4f}  (interaction {(a3-a1-a2)/K:+.4f})")
