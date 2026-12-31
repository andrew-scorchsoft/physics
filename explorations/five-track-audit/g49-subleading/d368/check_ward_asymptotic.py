"""All-open-scalar soft completion: exact polynomial certificate.

q=x01*x23-x02*x13+x03*x12; D=∂01∂23-∂02∂13+∂03∂12.
The polynomials here are DIAGONAL symmetric tensors, not products of
Grassmann variables on the same leg. Polarize before substituting theta.
"""
from fractions import Fraction as F
from math import comb
import sympy as sp

def D_coeff(n):
    """P_n = sum c_j pf(V)^j q^(j+2) W^(n-4-2j)."""
    m=n-4
    c=[]
    for j in range(m//2+1):
        k=j+2
        s=m-2*j
        a=k*(k-1)*(k+s+2)*(k+s+1)
        u=F(4608*comb(n,4)) if j==0 else F(0)
        if j>=1:
            k1,s1=k-1,s+2
            u-=2*k1*s1*(s1-1)*(k1+s1+1)*c[j-1]
        if j>=2:
            s2=s+4
            u-=s2*(s2-1)*(s2-2)*(s2-3)*c[j-2]
        c.append(u/a)
    return c

# Exact coefficient recurrence tested well beyond the previously checked n=5,6.
for n in range(4,81):
    m=n-4
    C=D_coeff(n)
    out=[F(0) for _ in C]
    for j,c in enumerate(C):
        k,s=j+2,m-2*j
        out[j]+=c*k*(k-1)*(k+s+2)*(k+s+1)
        if j+1<len(C):
            out[j+1]+=c*2*k*s*(s-1)*(k+s+1)
        if j+2<len(C):
            out[j+2]+=c*s*(s-1)*(s-2)*(s-3)
    assert out==[4608*comb(n,4)]+[0]*(len(C)-1)
assert D_coeff(4)==[192]
assert D_coeff(5)==[576]
assert D_coeff(6)==[1152,-384]
print("diagonal coefficients n=4..8:",[D_coeff(n) for n in range(4,9)])
print("exact transformed coefficient rows tested n=4..80")

# Independent derivative check in six actual variables, not by using D_coeff's
# transition formula. Test two nonparallel physical V representatives, including
# a rank-two null two-form and nonzero Pfaffian two-form.
x=sp.symbols('x01 x02 x03 x12 x13 x23')
q=x[0]*x[5]-x[1]*x[4]+x[2]*x[3]
def D(p):
    return sp.diff(p,x[0],x[5])-sp.diff(p,x[1],x[4])+sp.diff(p,x[2],x[3])
def Vpf(v):
    return v[0]*v[5]-v[1]*v[4]+v[2]*v[3]
def make(n,v):
    W=sum(a*b for a,b in zip(v,x))
    return sp.Poly(sum(sp.Rational(c.numerator,c.denominator)
                       *Vpf(v)**j*q**(j+2)*W**(n-4-2*j)
                       for j,c in enumerate(D_coeff(n))),x).as_expr()
for v in [(1,0,0,0,0,0),(1,2,0,0,3,-1)]:
    W=sum(a*b for a,b in zip(v,x))
    p0=make(4,v)
    for n in range(4,9):
        p=make(n,v)
        assert sp.Poly(D(D(p))-4608*comb(n,4)*W**(n-4),x).is_zero
        if n>4:
            for i,xi in enumerate(x):
                rhs=sp.diff(p,xi)/n-v[i]*p0
                assert sp.Poly(D(D(rhs)),x).is_zero
        p0=p
print("explicit six-variable derivatives and all soft directions n=4..8 pass")
