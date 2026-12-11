# Exp 723 exploration (scratch, before pred723.txt). usage: python3 explore723.py NMAX, run in a directory holding apb.txt (57.2.a.b), apc.txt (57.2.a.c) from lib ecap and a19.bin from lib mockf.
import sys, math, numpy as np
sys.path.insert(0,'lib')
from primelab import twistl as TW
l=19
anb=TW.an_from_ap(TW.read_ap('apb.txt'),{3,19}); anc=TW.an_from_ap(TW.read_ap('apc.txt'),{3,19})
alpha=np.fromfile('a19.bin',np.uint8).astype(int)
rows=[]
for N in range(23,int(sys.argv[1]),24):
    if N%19==0 or not TW.sqfree(N) or TW.jacobi((-N)%19,19)!=-1: continue
    rb=TW.central_twist(anb,57,N); rc=TW.central_twist(anc,57,N)
    if rb is None or rc is None: break
    rows.append((N,int(alpha[(N+1)//24]),rb,rc))
Ob=min(r[2] for r in rows if r[2]>1e-6); Oc=min(r[3] for r in rows if r[3]>1e-6)
print('Omega',Ob,Oc)
B=[]
for N,a,rb,rc in rows:
    xb,xc=rb/Ob,rc/Oc
    print(N,a,f'{xb:.4f}',f'{xc:.4f}')
    B.append((N,a,round(math.sqrt(max(xb,0))),round(math.sqrt(max(xc,0))),abs(xb-round(math.sqrt(max(xb,0)))**2),abs(xc-round(math.sqrt(max(xc,0)))**2)))
print('max square dev', max(b[4] for b in B), max(b[5] for b in B))
# fit: N*a^2 = (c1 b1 + s c2 b2)^2 mod l with per-N sign s; search c1,c2
best=[]
for c1 in range(l):
    for c2 in range(l):
        ok=sum(any((N*a*a - (c1*b1+s*c2*b2)**2)%l==0 for s in (1,-1)) for N,a,b1,b2,_,_ in B)
        best.append((ok,c1,c2))
best.sort(reverse=True); print(len(B),best[:6])
