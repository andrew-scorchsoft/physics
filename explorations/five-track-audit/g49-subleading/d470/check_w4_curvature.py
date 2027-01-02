#!/usr/bin/env python3
"""Reproduce D470 geometric selected horizontal normal derivative. Not full OSFT."""
import sympy as S
import mpmath as m
from itertools import permutations
m.mp.dps = 60

# B.8 Grassmann grouping parity, two cyclic words and 2!2! action factor.
order = [0,2,3,1,3,0,2,3,0,1,3]
inv = sum(a>b for i,a in enumerate(order) for b in order[i+1:])
assert inv == 19
sign = (-1)**inv * (-1)*(-1)*(-1)*(-1)*(-1)
assert sign == 1
h,u,C,I=S.symbols('h u C I')
word=sign*h*u**2*I/(2*C)
assert S.simplify((-2*word/(2*2))/(u**2/(16*C))) == -4*h*I

# B.5-7 actual cross ratio; cyclic counterpart at x=1.
a,q=S.symbols('a q', positive=True)
X3=(a+q)/(a-q); X4=(a-q)/(a+q)
x=S.factor(1-X4/X3)
assert S.simplify(x-4*a*q/(a+q)**2) == 0
assert S.simplify(q*S.diff(S.log(x),q)-(a-q)/(a+q)) == 0
# K elliptic integral uses parameter, not modulus.
R=lambda x: m.ellipk(1-x)/m.ellipk(x)
G=lambda x: (m.pi/(2*m.ellipk(x)))**2/(x*(1-x))
for t in ['.001','.1','.23','.49','.8','.999']:
    x=m.mpf(t)
    assert abs(m.diff(R,x) + G(x)/m.pi) < m.mpf('1e-50')
for l,r in [('.001','.7'),('.07','.95'),('.25','.75')]:
    l,r=map(m.mpf,(l,r))
    assert abs(m.quad(G,[l,(l+r)/2,r])-m.pi*(R(l)-R(r))) < m.mpf('1e-50')
for alpha in [2,3,5,8]:
    a=m.mpf(4*alpha*alpha); xa=4*a/(a+1)**2
    ell=m.log(4*a)
    Q=lambda T: m.exp(-T)
    z=lambda T: 4*a*Q(T)/(a+Q(T))**2
    dz=lambda T: z(T)*(a-Q(T))/(a+Q(T)) # positive absolute derivative
    DD=lambda T: G(z(T))*dz(T)
    D3=lambda T: G(1-z(T))*dz(T)
    # finite DD tail minus entire retained q^-1 measure
    t=m.mpf(45)
    dd=m.quad(lambda T: DD(T)-1,[0,5,15,t])
    assert abs(dd-(ell-m.pi*R(xa))) < m.mpf('1e-16')
    # D3 elliptic asymptotic and finite integral independently at T=45
    assert abs(D3(t)-m.pi**2/(t+ell)**2) < m.mpf('1e-19')
    d3=m.quad(D3,[0,5,15,t])
    assert abs(d3-m.pi*(R(1-xa)-R(1-z(t)))) < m.mpf('1e-35')
    compact=m.pi*(R(xa)-R(1-xa))
    d3_restored=m.pi*R(1-xa)
    assert abs(dd+compact+d3_restored-ell)<m.mpf('1e-16')
    # Gaussian integral in R^4 and full projection
    norm=m.quad(lambda rho: 2*m.pi**2*rho**3*m.exp(-ell*rho**2),[0,1,m.inf])
    assert abs(norm-m.pi**2/ell**2)<m.mpf('1e-50')
    retained=m.quad(lambda T: m.pi**2/(T+ell)**2,[0,1,m.inf])
    assert abs(retained-m.pi**2/ell)<m.mpf('1e-50')
    print(f'alpha={alpha}: DD massive={float(dd):.12g}, D3 level0={float(retained):.12g}, ordinary hard={float(ell-retained):.12g}')

# Double-pole primitive of actual oriented boundary current, endpoint limits.
y,z,b,s,delta,x,Rbig=S.symbols('y z b s delta x Rbig', positive=True)
d,ap=S.symbols('d ap', real=True)
primitive=1/(z-y)
assert S.diff(primitive,y)==1/(z-y)**2
arc=lambda lo,hi: primitive.subs(y,hi)-primitive.subs(y,lo)
assert S.simplify(arc(x,1)+arc(Rbig,0)-(1/z-1/(z-x)+1/(z-1)-1/(z-Rbig)))==0
factor=s*(1/(z-(b-delta))).subs(z,b+s)
assert S.simplify(factor-s/(s+delta))==0
assert S.limit(S.limit(factor,delta,0,dir='+'),s,0,dir='+')==1
assert S.limit(S.limit(factor,s,0,dir='+'),delta,0,dir='+')==0
c=S.symbols('c',positive=True)
assert S.simplify(factor.subs(delta,c*s)-1/(1+c))==0
assert len(list(permutations([0,1])))/2==1
# Two normal PCO coefficients validate h/2 independent of alpha-prime.
r=S.symbols('r',real=True)
assert S.simplify((S.sqrt(ap/8)*d).subs(d,2*r/S.sqrt(ap))**2-r**2/2)==0
print('PASS: absolute sign combinatorics, elliptic/cut/continuum identities and oriented geometric endpoint contact')
