from math import gcd,pi,log,sqrt,cos,factorial
import numpy as np
from sympy.utilities.iterables import partitions
from mpmath import mp,mpf,mpc,expjpi
mp.dps=60
def parts(n): return [dict(p) for p in partitions(n)]
def zl(p):
    r=1
    for i,m in p.items(): r*=i**m*factorial(m)
    return r
def Z(m,k,z):
    P=parts(m);Q=parts(k);pw={r:1+z**r for r in range(1,m*k+1)}
    zp=[zl(p) for p in P]; zq=[zl(q) for q in Q]; t=mpc(0)
    for p,a in zip(P,zp):
        for q,b in zip(Q,zq):
            v=mpc(1)
            for i,mi in p.items():
                for j,mj in q.items():
                    g=gcd(i,j); v*=pw[i*j//g]**(g*mi*mj)
            t+=v/(mpf(a)*b)
    return t
# brute check 2x2,3x2
from itertools import permutations,product
def brute(m,k,z):
    seen=set()
    for bits in product((0,1),repeat=m*k):
        M=[bits[i*k:(i+1)*k] for i in range(m)]
        seen.add(min(tuple(sorted(tuple(r[c] for c in pc) for r in M)) for pc in permutations(range(k))))
    return sum(z**sum(map(sum,M)) for M in seen)
z=expjpi(mpf('0.77'))
print("brute vs Burnside",mp.nstr(brute(3,3,z),12),mp.nstr(Z(3,3,z),12))
def rate(b):  # b=beta/pi ; max over r of (1/r)log2|2cos(r beta)|
    return max((log(abs(2*cos(r*b*pi))+1e-300,2)/r,r) for r in range(1,40))
bs=np.linspace(0,1,200001); R=np.array([max(np.log2(np.abs(2*cos(0)*0+2*np.cos(r*bs*pi))+1e-300)/r for r in [1]) ]) if 0 else np.max([np.log2(np.abs(2*np.cos(r*bs*pi))+1e-300)/r for r in range(1,40)],0)
i=R.argmin(); print("min rate over beta",R[i],"at beta/pi",bs[i],"-> |Z|>=2^(%.4f n^2)"%(R[i]/4))
print("l/lp at beta=pi/3,2pi/3,4pi/3:",[round(sqrt(x*pi/sqrt(2/3)),4) for x in (1/3,2/3,4/3)],"their bound",round(sqrt(np.arctan(sqrt(27/4*np.exp(-.5)-1))/sqrt(2/3)),4))
for b in ('0.30','0.36','0.4','0.45','0.5'):
    zz=expjpi(-2*mpf(b)); print("beta/pi",b,"pred rate",tuple(round(x,3) for x in rate(float(b))),"weighted 1/Aut rate",round(log(abs(2*cos(float(b)*pi))+1e-300,2),3),
      [(m,mp.nstr(mp.log(abs(Z(m,m,zz)),2),5), ) for m in (6,10,14,18)], "count log2",[mp.nstr(mp.log(Z(m,m,mpf(1)),2),5) for m in (10,18)])
