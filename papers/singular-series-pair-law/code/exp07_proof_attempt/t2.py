from cusp import *
import time
t=time.time()
for D in [(0,),(0,2),(0,4),(0,6),(0,10),(0,30)]:
    S=singular(D); tp=total_poly(D); k=len(D)
    # -S * F_doc = L^k/k! + c L^(k-1)/(k-1)! + ... + K
    b=[-S*x for x in tp]
    print(D,"S=",mp.nstr(S,10),"lead*k!=",mp.nstr(b[k]*factorial(k),12),"c=",mp.nstr(b[k-1]*factorial(k-1),10),"K=",mp.nstr(b[0],10))
print(time.time()-t)
