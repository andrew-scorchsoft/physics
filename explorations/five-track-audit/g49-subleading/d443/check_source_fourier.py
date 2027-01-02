"""D443 marked winding Gaussian and normalized free Fourier determinants."""
import cmath
import math
from fractions import Fraction
from itertools import product
import sympy as S

h,j1,j2,j3=S.symbols("h j1 j2 j3",real=True)
tau=[S.Matrix([[0,1],[1,0]]),S.Matrix([[0,-S.I],[S.I,0]]),S.diag(1,-1)]
J=sum((j*t for j,t in zip((j1,j2,j3),tau)),S.zeros(2))
assert S.expand((h*S.eye(2)+S.I*J/S.sqrt(2)).det())==h*h+(j1*j1+j2*j2+j3*j3)/2
a,b,d,x=S.symbols("a b d x")
assert S.expand(S.series(S.exp(-(a+b)*x*x+d*x**4),x,0,5).removeO()).coeff(x,4)==(a*a+2*a*b+b*b)/2+d

def closest(phi):
    n0=min((-1,0,1),key=lambda n:abs(2*math.pi*n+phi))
    return n0,2*math.pi*n0+phi

for N in (4,16,64,256,1024):
    maxerr=maxerr_trace=0.
    for i in range(401):
        a0=-2*math.pi+4*math.pi*i/400
        n0,delta=closest(a0)
        # around the closest frequency
        vals=[delta+2*math.pi*n for n in range(-N,N+1) if n]
        pairlog=-2*sum(math.log1p(-delta**2/(4*math.pi**2*n*n)) for n in range(1,N+1))
        ratio=math.exp(pairlog)
        target=1. if delta==0 else (delta/(2*math.sin(delta/2)))**2
        targettrace=0. if delta==0 else 1/(2*math.tan(delta/2))-1/delta
        trace=sum(1/x for x in vals)
        maxerr=max(maxerr,abs(ratio-target))
        maxerr_trace=max(maxerr_trace,abs(trace-targettrace))
        assert ratio<=target+1e-12
        assert sum(1/x**2 for x in vals)<.2
    assert maxerr*N<2.1 and maxerr_trace*N<.4
print('D443 Pauli determinant, marked fourth coefficient, Euler product and paired inverse sums passed')
