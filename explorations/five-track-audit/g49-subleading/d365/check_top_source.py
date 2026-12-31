#!/usr/bin/env python3
"""Exact D365 scalar sew, free mixed source, and leading SWY marked cumulants."""
import sympy as s
b,y,K2=s.symbols('b y K2', positive=True)
T,B=s.symbols('T B')
I=s.I
# Physical scalar sigma model in old linear tangents.
a=(T+B)/s.sqrt(2);phi=(T-B)/(I*s.sqrt(2))
dtau=s.expand(b*y*a+I*y*(-b*phi+b*b*phi**2/2))
dbar=s.expand(b*y*a-I*y*(-b*phi+b*b*phi**2/2))
assert dtau.coeff(T,1).subs(B,0)==0
assert dtau.coeff(T,2).subs(B,0)==-I*b*b*y/4
assert dbar.coeff(T,1).subs(B,0)==s.sqrt(2)*b*y
assert dbar.coeff(T,2).subs(B,0)==I*b*b*y/4
# Expand cubic B,T terms, calculate momentum space vertex derivatives by all permutations.
# U*∂V∂W in Euclidean Fourier has factor -p_V.p_W.
from itertools import permutations
# L3= -i b/(2sqrt2) (T-B)(dT+dB)^2, ordered derivative pair.
terms=[]
for U,sg in [('T',1),('B',-1)]:
 for V in ['T','B']:
  for W in ['T','B']:
   terms.append((U,V,W,-I*b*sg/(2*s.sqrt(2))))
pdot={(0,1):K2/2,(0,2):-K2/2,(1,2):-K2/2}
def cubic(labels):
 z=0
 for U,V,W,c in terms:
  for m in permutations(range(3)):
   if (labels[m[0]],labels[m[1]],labels[m[2]])==(U,V,W):
    z-=c*pdot[tuple(sorted((m[1],m[2])))]
 return s.simplify(z)
TTT=cubic(('T','T','T'));TTB=cubic(('T','T','B'))
assert TTT==-I*b*K2/(2*s.sqrt(2))
assert TTB==-3*I*b*K2/(2*s.sqrt(2))
fbar,ftau,fbb,fbt,ftt=s.symbols('fbar ftau fbb fbt ftt')
poly=ftau*dtau+fbar*dbar+fbb*dbar**2/2+fbt*dtau*dbar+ftt*dtau**2/2
direct=s.expand(poly).coeff(T,2).subs(B,0)*2
assert s.simplify(direct-(2*b*b*y*y*fbb+I*b*b*y*(fbar-ftau)/2))==0
sew=s.simplify(-TTT/K2*s.sqrt(2)*b*y*ftau-TTB/K2*s.sqrt(2)*b*y*fbar)
assert s.simplify(direct+sew-2*b*b*(y*y*fbb+I*y*fbar))==0
q=s.symbols('q')
assert s.simplify(direct.subs({fbb:0,fbar:0,ftau:2*s.pi*I*q})-s.pi*b*b*y*q)==0
assert s.simplify(sew.subs({fbb:0,fbar:0,ftau:2*s.pi*I*q})+s.pi*b*b*y*q)==0
print('IIB actual cubic soft exchange and classical instanton cancellation PASS')
# Free stretched fields, fixed Einstein separation: h~y^-1/2 and M~y^-1/4.
D=lambda f:y*s.diff(f,y)
B2=lambda f:(D(D(f))+D(f))/4
h=y**(-s.Rational(1,2));m=y**(-s.Rational(1,4))
assert s.simplify(-2*b*b*B2(h)-b*b*h/8)==0
assert s.simplify(-2*b*b*B2(m)-3*b*b*m/32)==0
# Single top: T derivative i b /sqrt2 times D. Fermionic Gaussian has E[S_m]=−4, cov(S_m,S_m)=−4.
B_dir=-b*b/8*2;B_cov=(-I*b/(2*s.sqrt(2)))**2*2
F_dir=-(3*b*b/32)*(-4);F_cov=(-I*b/(4*s.sqrt(2)))**2*(-4)
assert s.simplify(B_dir+B_cov+b*b/2)==0
assert s.simplify(F_dir+F_cov-b*b/2)==0
assert s.simplify(B_dir+F_dir-b*b/8)==0
assert s.simplify(B_cov+F_cov+b*b/8)==0
print('mixed free two-top background Hessians, covariance and partition cancellation PASS')
# Actual SWY normalized saturated radial integral in fixed Einstein separation.
# X=aR² Gamma(k=7/2), Z=hR Gamma(3), independent.
X,Z=s.symbols('X Z')
k=s.Rational(7,2);M1=X+Z/2-5

def expectation(poly,k,m):
 p=s.Poly(poly,X,Z)
 return s.simplify(sum(c*s.rf(k,i)*s.rf(m,j) for (i,j),c in p.terms()))
contact= -X-Z/4+M1
assert expectation(M1,k,3)==0
assert expectation(contact/4,k,3)==-s.Rational(17,16)
assert expectation(M1**2/4,k,3)==s.Rational(17,16)
assert expectation((M1**2+contact)/4,k,3)==0
# Regular monomial t^nu r^p H^j: H fixed in Einstein separation, r~y^-1/2 at fixed w.
nu,p,j=s.symbols('nu p j')
M1p=M1-(nu+p)/2
kp=k+(p-j)/2;mp=3+j
expect=expectation((M1p**2-X-Z/4+M1p)/4,kp,mp)
assert s.simplify(expect-nu*(nu-2)/16)==0
# Grade four radial body countermodel (not physical mixed mass chart).
for n,w in enumerate([0,0,4]):
 assert 6*(n+2)-24+12/s.Integer(n+1)==w
print('actual leading SWY contact/pair moments, shifted radial powers and parity counterexample PASS')
