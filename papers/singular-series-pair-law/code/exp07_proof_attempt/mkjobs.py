from an import *
N=1<<30
pats=[(0,2),(0,6),(0,2,6),(0,10),(0,30),(0,6,12),(0,2,6,8),(0,4)]
n=0
with open("jobs.txt","w") as f:
    for D in pats:
        js=[("s",D,0)]+[("f",D,a) for a in sorted({abs(h) for h in diffs(D)})]
        for mode,D,a in js:
            fn=fname(mode,N,D,a)
            if os.path.exists(fn): continue
            f.write(" ".join(cmd(mode,N,D,a))+" > "+fn+".tmp && mv "+fn+".tmp "+fn+"\n"); n+=1
print(n,"jobs")
