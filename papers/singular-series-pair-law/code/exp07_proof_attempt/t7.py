from cusp import *
for D in [(0,2,6),(0,4,6),(0,6,12),(0,2,6,8)]:
    S=singular(D); k=len(D); ap=all_polys(D); tp=total_poly(D)
    b=[-S*x for x in tp]
    print(D,"S=",mp.nstr(S,10)," -S*F_doc coefficients of L^j/j!:",[mp.nstr(b[j]*factorial(j),9) for j in range(k,-1,-1)])
    for h0,p in ap.items():
        print("    cusp",h0,"m",mult(D,h0),"deg",len(p)-1,[mp.nstr(x,8) for x in p])
