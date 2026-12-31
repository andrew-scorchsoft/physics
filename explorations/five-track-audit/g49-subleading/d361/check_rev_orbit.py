#!/usr/bin/env python3
"""Independent residue, clip, cusp and degenerate-level checks for ORBIT."""
from fractions import Fraction as F
import math
import mpmath as m
m.mp.dps=70
pi=m.pi
L=1-(F(1,25)+F(1,49))/2
D=F(1,25)-F(1,49)
assert L==F(1188,1225) and D==F(24,1225)
# Reproduce the cyclic gamma residue at arbitrary complex angles.
# Test the sign on poles (N-a)^-1, not the mathematical residue (a-N)^-1.
def G(a,b):
    c=-a-b
    return -sum(m.gamma(-p)*m.gamma(-q)/m.gamma(1-p-q) for p,q in [(a,b),(b,c),(c,a)])
for n in range(1,13):
    step=m.mpf('1e-23')
    for b in [m.mpf('-.35'),m.mpc('-.21','.18'),m.mpf('-1.18')]:
        v=-step*(G(n+step,b)-G(n-step,b))/2
        r=(1+(-1)**(n-1))*m.fprod(b+k for k in range(1,n))/math.factorial(n)
        assert abs(v-r)<m.mpf('1e-36'),(n,b,v,r)
print('All odd/even cyclic disk residues at non-real and real angles pass.')
def clip(z,e):
    a,b=m.sqrt(z*z+e*e),m.sqrt((z-1)**2+e*e)
    return (1+(2*z-1)/(a+b))/2
for e in map(m.mpf,['.001','.03','.7','10']):
    for z in map(m.mpf,['-10','-.1','0','.00001','.05','.5','.97','1','1.3','20']):
        v=clip(z,e)
        assert 0<v<1
        if 0<=z<=1:
            assert abs(v-z)<=e
print('Clipping checks pass for interior, exterior and near endpoints.')
# Exact coincident physical level: τ=5i, x_F=5,x_D=1/5.
assert F(5*5,5)==1/F(1,5)
# Gaussian row bound and μ asymptotic via independent direct sum scaled by F weight.
for y in map(m.mpf,['1','1.5','2','3','8']):
    for x in map(m.mpf,['0','.3','.5']):
        # Compute neutral correction as ratio, avoiding difference of nearly equal floats.
        q=m.mpf(0); loss=m.mpf(0)
        for n in range(1,4):
            for p in range(-30,31):
                if math.gcd(p,n)!=1:continue
                xx=y/((p+n*x)**2+(n*y)**2)
                w=m.exp(-8*pi/xx+8*pi/y)
                q+=w; loss+=w*(1-xx/y)
        deficit=loss/(1+q)
        # uniform analytic Gaussian bound: sum per row <=2+sqrt(y/8);
        # n²>=n hence sum over n>=1 <= exp(-8πy)/(1-exp(-8πy)).
        ub=m.exp(8*pi/y)*(2+m.sqrt(y/8))*m.exp(-8*pi*y)/(1-m.exp(-8*pi*y))
        assert 0<=deficit<=ub
        if y>=3:
            print('cusp y,x',float(y),float(x),'mu deficit upper bound',m.nstr(ub,6))
print('Uniform cusp loss and accidental intertower degeneracy checks pass.')
