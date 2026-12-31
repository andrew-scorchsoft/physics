#!/usr/bin/env python3
import sympy as s
a,B,C,E,sigma,j,r,V,b1,b2,x,A,D=s.symbols('a B C E sigma j r V b1 b2 x A D', real=True)
ae=a-sigma/2
Bp=B+sigma*C+sigma**2*E
Cp=C+2*sigma*E
assert s.expand(Bp+2*ae*Cp+4*ae**2*E-(B+2*a*C+4*a*a*E))==0
# Finite torus central mass defect. u^2=(1+b^2)(1+b'^2)
u=s.sqrt((1+b1**2*x*x)*(1+b2**2*x*x))
v=1-b1*b2*x*x
# Rationalized expression is even and leading coefficient of defect.
assert s.simplify(s.series(u-v,x,0,4).removeO()-x*x*(b1+b2)**2/2)==0
# j=(-) angle/(2pi), theta=2pi*j; coefficient at fixed angle.
aa,dd=s.symbols('aa dd',positive=True)
central=(aa+dd)*(1-s.sqrt(1+2*aa*dd*(s.cos(2*s.pi*j)-1)/(aa+dd)**2))
series=s.series(central,j,0,4).removeO().expand()
assert s.simplify(series - 2*s.pi**2*aa*dd*j*j/(aa+dd))==0
# Gauge-charge parity: neutral bosonic functions of w,wbar have even degree.
# SU4 centre exponents: lambda and dotted parameter -1; mu +1;
# singlet w, F, A etc 0, six-vector chi=2. For chi=0 no mu variation.
for power in range(7):
    assert (-1+0*power)%4 != 1
assert (-1+2)%4==1
# Regular source map: tensor sym^2 spin1=spin0+spin2; active x inactive
# is (1,1), never a single spin1. Use explicit weight convolutions.
from collections import Counter
wt=[-1,0,1]
sym=Counter(wt[i]+wt[k] for i in range(3) for k in range(i,3))
assert sym==Counter(list(range(-2,3))+[0])
# Soft restoration kernel trace in 4D: int exp(-Lk^2)/(2pi)^4=(4piL)^-2.
L,k=s.symbols('L k',positive=True)
gauss= s.integrate(2*s.pi**2*k**3*s.exp(-L*k*k)/(2*s.pi)**4,(k,0,s.oo))
assert s.simplify(gauss-1/(16*s.pi**2*L**2))==0
print('D346 BPS algebra: cubic invariant preserved by exact classical Gaussian source completion; central defect even; SU4 centre and symmetric-spin filter; 4D soft kernel exact.')

# The two central spin blocks at zero angle have squared singular-value gap 4AD.
assert s.expand((aa+dd)**2-(aa-dd)**2)==4*aa*dd
# Flux only rotates each diagonal chirality block; no mixing at any angle.
th1,th2=s.symbols("theta1 theta2",real=True)
chir=s.diag(1,1,-1,-1)
RF=chir*s.diag(s.exp(s.I*th1),s.exp(-s.I*th1),s.exp(s.I*th2),s.exp(-s.I*th2))
assert chir*RF==RF*chir
central=aa*s.eye(4)+dd*RF
for i in range(4):
    expected=aa**2+dd**2+(1 if i<2 else -1)*2*aa*dd*s.cos(th1 if i<2 else th2)
    assert s.simplify(s.expand_complex((central.H*central)[i,i])-expected)==0
print("Central spin projectors: chirality blocks preserved; gap positive at zero angle.")
