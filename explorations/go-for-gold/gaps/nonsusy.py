"""No supersymmetry: Leech elements with an eigenvalue order M (phi(M)>=4), flipping one complex direction at each of two different places 1/M and u/M.
usage: nonsusy.py all_shapes.json (written by conway8.py)"""
import json,sys
from fractions import Fraction as F
from math import gcd,lcm
from conway8 import kof,phi
# rebuild every shape list from file of all shapes
shapes=json.load(open(sys.argv[1]));best=[]
for f in shapes:
    m=dict((a,c) for a,c in f);N=1
    for a in m:N=lcm(N,a)
    e={d:sum(c for a,c in m.items() if a%d==0) for d in range(1,N+1) if N%d==0};e={d:c for d,c in e.items() if c}
    for M in e:
        if phi(M)<4: continue
        for u in range(2,M//2+1):
            if gcd(u,M)>1: continue
            L={F(0)}
            for d,c in e.items():
                for i in range(d):
                    if gcd(i,d)==1 and c-(d==M and i in (1,M-1,u,M-u))>0: L.add(F(i,d))
            x,y=F(1,M),F(u,M)
            for s in (F(0),F(1,2)):
                R={F(0),x,-x,y,-y}|{z+s for z in ((x+y)/2,-(x+y)/2,(x-y)/2,(y-x)/2)}
                Nn=1
                for z in L|R:Nn=lcm(Nn,z.denominator)
                Sx={int(((a+b)%1)*Nn) for a in L for b in R};best.append((kof(Sx,Nn),Nn,str(F(Nn-len(Sx),Nn)),M,u,str(s),'.'.join(f'{a}^{c}' for a,c in sorted(m.items()))))
best.sort(key=lambda r:(-r[0],-r[1]))
for r in best[:6]: print(r)
