#!/usr/bin/env python3
"""D403 independent peer check of XI2-MIXED's local contour and action units.
No import of its code.  Does not recalculate the ghost determinants."""
import sympy as s
x,r=s.symbols('x r',positive=True)
p=(r+1)*(x-1)/(2*(r*x-1))
y=(r+1)**2/(4*r)
V1=s.factor(y/(y-1)+y/(p*(p-y)))
V2=s.factor(1/(y-1)+p*p/(p-y))
# x=w3/(2alpha); |x|=r^-1/2. Positive local contour surrounds
# x=0, ±1/r, excludes ±1. p has its infinity at +1/r.
res=[[s.factor(s.residue(v/x,x,j)) for j in [0,1/r,-1/r]] for v in [V1,V2]]
avg=[s.factor(sum(row)) for row in res]
assert s.factor(avg[0]-(r**3-3*r*r+11*r-1)/((r-1)**2*(r+1)))==0
assert s.factor(avg[1]-(3*r*r+1)/(r*(r-1)**2))==0
print('direct LOCAL coordinate residues (0,+1/r,-1/r):',res)
print('local X0 averages:',avg)
a=2*r/(r*r-1)
tau=(r-1)/(r+1)
G=(y+1)/(y-1)
F=s.factor(G*(tau+2*a)-2*avg[0]*(tau+a)-2*avg[1]*a)
assert s.limit(F,r,s.oo)==-1
tail=16*r/(r*r-1)+2*s.log(1-1/r)
assert s.factor(-r*s.diff(tail,r)-(F+1))==0
assert s.limit(tail,r,s.oo)==0
# Heavy remainder is strictly positive in physical r>1: numerator
# 2(7r³-r²+9r+1)>0, rearrange first terms r²(7r-1).
assert s.factor(F+1-2*(7*r**3-r*r+9*r+1)/(r*r-1)**2)==0
print('same signed retained pole and positive heavy-tail derivative:',s.factor(F+1))
# Mixed Gaussian on one complex retained w channel, with J normalized
# after contraction of its spin indices.  No extra factor 1/2 for complex w.
w,bw,w0,bw0,J,mu,xi,R=s.symbols('w bw w0 bw0 J mu xi R',nonzero=True)
S=mu*bw*w+J*xi*(bw0*w+bw*w0)
sol=s.solve([s.diff(S,w),s.diff(S,bw)],(w,bw))
assert s.factor(S.subs(sol)+J**2*xi**2*w0*bw0/mu)==0
assert s.factor(S.subs(sol).subs(J,s.Rational(1,4))+xi**2*w0*bw0/(16*mu))==0
# Gaussian loop conversion: SWY aux S=-C xi²/4, imaginary contour
# xi=i t. Relative v term in exp(-S) -> +2vR/C.
C,v,t=s.symbols('C v t',positive=True)
variance=s.integrate(-t*t*s.exp(-C*t*t/4),(t,-s.oo,s.oo))/s.integrate(s.exp(-C*t*t/4),(t,-s.oo,s.oo))
assert s.simplify(variance+2/C)==0
assert s.simplify(-v*R*variance-2*v*R/C)==0
# A stretched-field coordinate change changes raw coefficient but its
# physical canonical mass is the coefficient divided by the R frame.
h,A,B,beta,L,K=s.symbols('h A B beta L K')
frame=(1+beta*(A*h+B*h*h))**2
raw=s.series((L*h+K*h*h)*frame,h,0,3).removeO()
assert raw.coeff(h,2)==K+2*A*L*beta
physical=s.series(raw/frame,h,0,3).removeO()
assert s.factor(physical-(L*h+K*h*h))==0
print('complex exchange -J²/mu; auxiliary loop +2v/C; raw h² slope corrected by 2 beta A L.')
print('PASS; no claim of complete cyclic/physical matching.')
