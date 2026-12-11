import mpmath as mp, sys, time
mp.mp.dps=20
N=int(sys.argv[1]); out=open(sys.argv[2],'a')
done=sum(1 for _ in open(sys.argv[2])) if True else 0
t=time.time()
for n in range(done+1,N+1):
    out.write(f"{n} {mp.nstr(mp.zetazero(n).imag,18)}\n"); out.flush()
