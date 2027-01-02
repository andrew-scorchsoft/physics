"""Exact checks of the slice ambiguity. a=|w0|^2,b=|w1|^2, N=a+b, F along z, F.M=f(a-b).
rho = N exp(-N^2/2+f(a-b)) is the SWY density after fermions (N^4) and chi (N^-3). g=1."""
import sympy as sp, sys
from sympy import sqrt,pi,Rational as Q
import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','blind'))
a,b,f,N,m=sp.symbols('a b f N m',positive=True)
mom=lambda n: sp.integrate(N**n*sp.exp(-N**2/2),(N,0,sp.oo))
# T-flux Z = int da db rho ; f^4/4! coefficient
Z4=sp.integrate((a-b).subs(b,N-a)**4,(a,0,N)); Z4=sum(c*mom(k[0]+1) for k,c in sp.Poly(Z4,N).terms())
# K = c eps w* wbar*: rate on w0 is -d/d|w0|^2 -> flux through arg w0 = const is  -int da db d_a rho = int db rho(0,b)
V0=mom(5); V1=mom(5)        # vortex at w0=0 (M=-N z) and at w1=0 (M=+N z), f^4 coefficient (+-N)^4*N
perp=0                      # u such that M.F=0 on the vortex
avg=Q(1,5)*mom(5)
print('relative f^4 coefficient shift per unit c:  u||F',sp.nsimplify(V0/Z4),float(V0/Z4),' u perp F',perp,' u-average',float(avg/Z4))
assert abs(float(avg/Z4)-0.42554)<1e-4 and V0/Z4==5*avg/Z4 and perp!=V0
# explicit numerical flux for the slice arg w0, generic f, versus vortex boundary value
import numpy as np
from scipy.integrate import dblquad,quad
ff=0.7; rho=lambda A,B:(A+B)*np.exp(-(A+B)**2/2+ff*(A-B))
dr=lambda A,B:np.exp(-(A+B)**2/2+ff*(A-B))*(1-(A+B)**2+ff*(A+B))
lhs=-dblquad(lambda A,B:dr(A,B),0,9,0,9)[0]; rhs=quad(lambda B:rho(0,B),0,9)[0]
print('flux',lhs,'vortex boundary',rhs); assert abs(lhs-rhs)<1e-7
# Higgs branch: keep the vortex away from the vacuum M=+F: relative effect is exponentially small in f^2
for x in (2,4,6):
    z=dblquad(lambda A,B:(A+B)*np.exp(-(A+B)**2/2+x*(A-B)),0,20,0,20)[0]; v=quad(lambda B:B*np.exp(-B*B/2-x*B),0,20)[0]
    print('f',x,'vortex/Z',v/z,' times exp(f^2/2)',v/z*np.exp(x*x/2))
# spectator slice: V=(T_w+T_z)+eps*omega dS ; d(arg z)(omega dS)=0 identically, flux = Z for every f. Nothing to integrate.
# forgetting J: K = N c c* gives O0 = gN; its integral without the compensating rate:
print('insertion <N> f^4 ratio (error made if J is dropped)',float(Q(1,5)*mom(7)*5/(5*Q(1,5)*mom(6))) , float(mom(7)/mom(6)))
# strict -> strict bosonic counterexample, done with the a2 engine on w,wbar,c only
from alg import *
import action as ac
S=add(sc(Fraction(1,2),mul(ac.N,ac.N)),*[mul(V('c'),t) for t in
   ([mul(V(f'w{i}'),V(f'ws{i}')) for i in(0,1)]+[sc(-1,mul(V(f'b{i}'),V(f'bs{i}'))) for i in(0,1)])])
assert Delta(S)=={} and brS(S,S)=={}
d=lambda p: add(brS(S,p),sc(-1,mul(V('g'),Delta(p))))
K1=mul(V('c'),add(mul(V('ws0'),V('bs1')),sc(-1,mul(V('ws1'),V('bs0'))))); K2=mul(mul(ac.N,V('cs')),V('c'))
hit=None
for s in (1,-1):
    r=d(add(K1,sc(s,K2)))
    if all(VID['c'][1] not in k[1] for k in r): hit=(s,{name(k):v for k,v in r.items()})
print('bosonic toy, F=0: K = c w* wb* + s N c c*, image =',hit); assert hit
Fdep=add(S,sc(-1,ac.dot(ac.F,ac.M)))
r=add(brS(Fdep,add(K1,sc(hit[0],K2))),sc(-1,mul(V('g'),Delta(add(K1,sc(hit[0],K2))))))
print('same K with F on: leftover c-linear terms',{name(k):str(v) for k,v in r.items() if VID['c'][1] in k[1]})
