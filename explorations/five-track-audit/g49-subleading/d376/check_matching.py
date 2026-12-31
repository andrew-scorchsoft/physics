#!/usr/bin/env python3
"""D376 conditional exact paired cone, ribbon orientations and actual strip profiles."""
import sympy as s
from fractions import Fraction as F
from itertools import product
from collections import Counter
from scipy.integrate import quad
from scipy.special import zeta
from math import pi,exp,log,sqrt
import mpmath as mp
r,x,q=s.symbols('r x q',positive=True)
B=s.exp(q)/(2*r)
D=s.simplify(s.det(s.Matrix([[r*r+x*x,x],[x,1]])*B))
assert D==s.exp(2*q)/4
jac=s.factor(s.Matrix([(r*r+x*x)*B,B,x*B]).jacobian([r,q,x]).det())
assert s.simplify(jac**2-s.exp(6*q)/(16*r**4))==0
P=s.symbols('P',positive=True);lam=s.symbols('lam',positive=True)
l0=1/(2*s.sqrt(P))
val=s.integrate(1/P,(lam,0,l0))+s.integrate(1/(2*P**2*lam**2)-1/(16*P**3*lam**4),(lam,l0,s.oo))
assert s.simplify(val-4/(3*P**s.Rational(3,2)))==0
t=s.symbols('t',positive=True)
# inner integration in shape using v=sqrt(1-x)
v=s.symbols('v',nonnegative=True)
A=t*(1-t)
assert s.simplify(s.diff(2*v/s.sqrt(1-(1-A)*v*v),v)-2/(1-(1-A)*v*v)**s.Rational(3,2))==0
assert abs(quad(lambda t:2/sqrt(t*(1-t)),0,1)[0]-2*pi)<1e-10
assert s.simplify((4*s.pi**2/3)*(s.pi/3)-4*s.pi**3/9)==0
# Cubic double-box: two trivalent core vertices (0,1), 4
# external attachments (2..5) along two of 3 theta paths.
# Each edge has two half-edge labels; include 4 external leaf caps.
edges=[(0,2),(2,3),(3,1),(0,4),(4,5),(5,1),(0,1),(2,6),(3,7),(4,8),(5,9)]
at=[[] for _ in range(10)]
flip={}
for j,(a,b) in enumerate(edges):
    at[a].append(2*j);at[b].append(2*j+1);flip[2*j]=2*j+1;flip[2*j+1]=2*j
# At both core endpoints at-list orders correspond same theta edge labels.
def faces(bits):
    sig={}
    for i,ls in enumerate(at):
        if i<6 and bits[i]:ls=ls[::-1]
        for j,k in enumerate(ls):sig[k]=ls[(j+1)%len(ls)]
    seen=set();f=0
    for k in flip:
        if k in seen:continue
        f+=1
        while k not in seen:
            seen.add(k);k=sig[flip[k]]
    return f
C=Counter()
for bits in product((0,1),repeat=6):C[(faces(bits),(-1)**sum(bits))]+=1
assert C=={(1,1):16,(1,-1):16,(3,1):16,(3,-1):16}
for side in product((0,1),repeat=4):
    assert faces((0,0)+side)==faces((1,1)+side)==1
    assert faces((0,1)+side)==faces((1,0)+side)==3
print('ribbon assignments',dict(C))
# Real oscillator logarithmic profiles and first moments
def bm(d):return -np_log1p(-exp(-2*pi*d))
def bp(d):return np_log1p(exp(-2*pi*d))
from numpy import log1p as np_log1p
for fn,w0,w1 in ((bm,pi/12,zeta(3)/(4*pi*pi)),(bp,pi/24,3*zeta(3)/(16*pi*pi))):
    a=quad(fn,0,10)[0];b=quad(lambda d:d*fn(d),0,10)[0]
    assert abs(a-w0)<1e-10 and abs(b-w1)<1e-10
    for z in (.01,.05,.1):
        j=quad(lambda d:(exp(z*fn(d))-1),0,10)[0]
        bound=z*quad(lambda d:fn(d)*exp(.2*fn(d)),0,10)[0]
        assert j<=bound*(1+1e-10)
# Actual abelian tree gamma expansion pole and first regular powers
s0,t0=s.symbols('s0 t0');u0=-s0-t0
pairs=[(s0,t0),(s0,u0),(t0,u0)]
assert s.simplify(sum(1/(a*b) for a,b in pairs))==0
assert s.simplify(sum((a*a+b*b-(a+b)**2)/(a*b) for a,b in pairs))==-6
assert s.simplify(sum((a**3+b**3-(a+b)**3)/(a*b) for a,b in pairs))==0
mp.mp.dps=40
for ep in (mp.mpf('.01'),mp.mpf('.001')):
    p1,p2,p3=ep*mp.mpf('.3'),ep*mp.mpf('.4'),ep*mp.mpf('-.7')
    beta=sum(mp.gamma(-a)*mp.gamma(-b)/mp.gamma(1-a-b) for a,b in ((p1,p2),(p1,p3),(p2,p3)))
    assert abs(beta+mp.pi**2/2)<10*ep**2
print('PASS paired period cone and ribbon sign, actual strip log moments, SWY tree cap')
