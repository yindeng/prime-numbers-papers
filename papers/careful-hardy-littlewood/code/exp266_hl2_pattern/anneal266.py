"""Exp 266: greedy start + annealed local search at one y. Usage: python3 anneal266.py y seed iters T"""
import sys, time; sys.path.insert(0,'.')
from tuples266 import *
y=int(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2]))
best=(0,)
for B in [p for p in PR if p<60]:
    for s in range(-y//2-40, -y//2+41):
        A=greedy(s,y,B)
        if len(A)>best[0]: best=(len(A),int(B),s)
k0,B,s=best; A=greedy(s,y,B); print('greedy',y,pi(y),k0,B,s,flush=True)
t=time.time()
A=local_search(A,s,y,int(sys.argv[3]),rng,temp=float(sys.argv[4]),log_every=20000)
print('final',len(A),'pi',pi(y),'adm',is_admissible(A),round(time.time()-t),flush=True)
