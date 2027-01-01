#!/usr/bin/env python3
"""Charge/exponent checks and a finite radial subtraction for the projected disk."""
from fractions import Fraction as F
from itertools import product
import mpmath as mp
import sympy as sp

half = F(1,2)
dot = lambda a,b: sum(x*y for x,y in zip(a,b))
vec = lambda vals: tuple(half*x for x in vals)
normal = [vec(s) for s in product((-1,1), repeat=3) if s[0]*s[1]*s[2]==-1]
count=0
for d in (vec((1,-1)), vec((-1,1))):
    for n1,n2 in product(normal, repeat=2):
        if n1==n2:
            continue
        normal_p = tuple(-a-b for a,b in zip(n1,n2))
        assert sum(v*v for v in normal_p)==1
        states = [d+n1,d+n2,tuple(-x for x in d)+(0,0,0),
                  tuple(-x for x in d)+(0,0,0),(0,0)+normal_p]
        q = [-half,-half,-1,-1,1]
        assert tuple(map(sum,zip(*states)))==(0,0,0,0,0)
        assert sum(q)==-2
        exp=lambda i,j:dot(states[i],states[j])-q[i]*q[j]
        assert exp(0,1)==0
        assert all(exp(i,j)==-1 for i,j in product((0,1),(2,3)))
        assert exp(2,3)==-half
        assert all(exp(i,4)==0 for i in (0,1))
        assert all(exp(i,4)==1 for i in (2,3))
        count+=1
assert count==24
p,y,z,u,v=sp.symbols('p y z u v')
assert sp.cancel((p-y)*(p-z)*(1/(p-y)-1/(p-z))-(y-z))==0
assert sp.cancel((y-z)*(y-u)*(z-u)/((u-y)*(u-z))-(y-z))==0

mp.mp.dps=65
for a,b in ((mp.mpf('0.63'),mp.mpf('1.7')),(mp.mpf('3.9'),mp.mpf('-.7'))):
    for h in map(mp.mpf,('1e-4','1e-6','1e-8')):
        whole=a**h/h*mp.hyp2f1(-h,h,1+h,-b)
        remainder=whole-a**h/h
        target=-mp.polylog(2,-b)
        assert abs(remainder/h-target)<mp.mpf('4')*h
        L=mp.mpf('2.3')
        finite=whole-a**h*mp.exp(-L*h)/h
        assert abs(finite-L)<mp.mpf('20')*h
        bare=whole-1/h
        assert abs(bare-mp.log(a))<mp.mpf('10')*h
print(f'{count} neutral spin choices, exact PCO cancellation, matched subtraction PASS')
