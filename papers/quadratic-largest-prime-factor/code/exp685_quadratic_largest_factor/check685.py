"""Exp 685: check lpf685 against sympy factorisation for n in [2, NMAX]. usage: check685.py NMAX (runs ./lpf685 2 NMAX)"""
import sys, subprocess, math
from sympy import factorint
N=int(sys.argv[1]); out=subprocess.run(["./lpf685","2",str(N)],capture_output=True,text=True).stdout.split("\n")
H={};G=0;M={}
for l in out:
    t=l.split()
    if not t: continue
    if t[0]=='H': H[int(t[1])]=int(t[2])
    elif t[0]=='G': G=int(t[1])
    elif t[0]=='M': M[int(t[1])]=int(t[2])
H2={};G2=0;M2={}
for n in range(2,N+1):
    f=n*n+n+1; P=max(factorint(f)); b=min(4000,int(math.log(P)/math.log(n)/0.0005)); H2[b]=H2.get(b,0)+1
    if P>n:
        G2+=1; m=f//P
        if m<=2000: M2[m]=M2.get(m,0)+1
print("H match",H==H2,"G",G,G2,"M match",M==M2)
