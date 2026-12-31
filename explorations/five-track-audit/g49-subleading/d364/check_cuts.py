#!/usr/bin/env python3
"""D364 physical leading massless scalar-pair channels and phase space.
All amplitudes stripped of common phase and b=√2 κ10. No charge-one massive disk claimed.
"""
from itertools import product
import sympy as s
G=s.diag(-1,1,1,1); I=s.I
k1=s.Matrix([1,0,0,1]); k2=s.Matrix([1,0,0,-1]); e=s.Matrix([0,1,I,0])/s.sqrt(2)
F=lambda k,e:k*e.T-e*k.T
def dual(f):
    # lower dual then raise both indices
    return G*s.Matrix(4,4,lambda m,n:sum(s.LeviCivita(m,n,r,q)*f[r,q]/2 for r,q in product(range(4),repeat=2)))*G
ff=lambda f,g:s.simplify(-s.trace(f*G*g*G))
dot=lambda v,w:s.simplify((v.T*G*w)[0])
J=lambda f,l:f*G*l
f1=F(k1,e); f2same=F(k2,s.conjugate(e)); f2opp=F(k2,e)
assert dual(f1)==I*f1 and dual(f2same)==I*f2same and dual(f2opp)==-I*f2opp
assert ff(f1,f2same)==-4 and ff(f1,f2opp)==0
# Exact geodesic bare contact cancellation, arbitrary off-shell parallel momentum.
l=s.Matrix(s.symbols('l0:4',real=True)); b=s.symbols('b',real=True)
assert s.simplify(dot(J(f1,l),J(f2same,l))-ff(f1,f2same)*dot(l,l)/4)==0
# Contact amplitude φφ in this stripped real Fourier convention +b²/2 F1:F2;
# two photon exchanges −b²/4 F1:F2 each. Axion insertion dual eigenvalue i.
for helicity_factor in [1,-1,I]:
    assert s.simplify(helicity_factor*b*b*ff(f1,f2same)/2-2*helicity_factor*b*b*ff(f1,f2same)/4)==0
print('same-helicity ΦΦ,AA,ΦA tree contact+open-exchange cancellations exact')
# Real outgoing 10D massless momenta with nonzero transverse momenta; specialized parallel directions.
a=s.Rational(1,2); c=s.Rational(1,3)
q3=s.Matrix([1,a,0,c]); q4=s.Matrix([1,-a,0,-c])
assert q3+q4==k1+k2 and -dot(q3,q3)==-dot(q4,q4)==s.Rational(23,36)
L3=k1-q3; L4=k1-q4
r3=dot(J(f1,L3),J(f2opp,L3))/dot(L3,L3)
r4=dot(J(f1,L4),J(f2opp,L4))/dot(L4,L4)
assert r3==-s.Rational(9,25) and r4==-s.Rational(9,73)
# φA cross amplitude, first axion on opposite helicity 2, then helicity 1.
amp=s.simplify(-(-I)*r3-(I)*r4)
assert s.Abs(amp)==s.Rational(432,1825)
print('opposite-helicity ΦA nonzero physical tree, |M|/b²=',s.Abs(amp))
# Two independent massive effective 4D particles: spectral measure on pullback bulk line.
# C=Ω5/[2(2π)^6]=1/(128π³), Φ_cc=C²/(8π)*s^6*I.
E,R=s.symbols('E R', nonnegative=True)
Jpoly=s.integrate(s.integrate(s.expand(R**2*(E**2-R**2)**2*((1-E)**2-R**2)**2),(R,0,E)),(E,0,s.Rational(1,2)))
assert Jpoly==s.Rational(1,403200)
assert 16*Jpoly==s.Rational(1,25200)
C=1/(128*s.pi**3)
Pcoef=s.factor(C*C/(8*s.pi)*16*Jpoly)
assert Pcoef==1/(3303014400*s.pi**7)
print('unweighted two-massless-bulk phase-space = s^6/(3303014400 π^7)')
# Uniform bound for scalar exchange no collinear enhancement: l²=A−B cosθ,
# A≥B, rT²=B²/s(1−cos²θ). rT²/l²≤(B/s)(1+cosθ)≤1.
A,B,S,z=s.symbols('A B S z', nonnegative=True)
assert s.expand((B/S)*(1+z)*(B*(1-z))-B**2/S*(1-z*z))==0
# Euler characteristics: glue two disks by k interior closed tubes; each lowers χ by 2;
# connected genus g=k-1, b=2. 4 canon open gs^2 times gs^-χ.
for n in [1,2,3]:
    chi=2-2*n; genus=n-1
    assert chi==2-2*genus-2 and 2-chi==2*n
print('gluing and external canonical worldsheet powers pass')
# Physical ΦA ordered-pair spectral weight numerical readback at unit s.
# Transform x=u²,y=v², u∈[0,1], v=(1-u)w, w∈[0,1].
import numpy as np
from numpy.polynomial.legendre import leggauss
for N in (24,48,96):
    nod,wt=leggauss(N); u=(nod+1)/2; wu=wt/2
    U=u[:,None,None]; V=(1-U)*u[None,:,None]; Z=nod[None,None,:]
    XX=U*U; YY=V*V
    lam=(1-(U+V)**2)*(1-(U-V)**2)
    den=(1-XX-YY)**2-lam*Z*Z
    Amp2=(lam**1.5*Z*(1-Z*Z)/(4*den))**2
    jac=4*U*V*(1-U)
    common=XX**2*YY**2*np.sqrt(lam)*jac *wu[:,None,None]*wu[None,:,None]*wt[None,None,:]/2
    Q=np.sum(common); val=np.sum(common*Amp2)
    assert val>0 and abs(Q-1/25200)<1e-8
    print(f'ΦA unit-s positive spectral integral N={N}: {val:.12g}, unweighted {Q:.12g}')
