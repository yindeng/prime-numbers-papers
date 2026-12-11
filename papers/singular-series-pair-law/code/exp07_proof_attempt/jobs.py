from an import *
N=1<<30
pats=[(0,2),(0,6),(0,4),(0,2,6),(0,10),(0,30),(0,6,12),(0,2,6,8),(0,4,6)]
jobs=[]
for D in pats:
    jobs.append(("s",D,0))
    for a in sorted({abs(h) for h in diffs(D)}):
        jobs.append(("f",D,a))
with open("jobs.txt","w") as f:
    for mode,D,a in jobs:
        fn=fname(mode,N,D,a)
        if os.path.exists(fn): continue
        f.write(" ".join(cmd(mode,N,D,a))+" > "+fn+".tmp && mv "+fn+".tmp "+fn+"\n")
print(len(jobs))
