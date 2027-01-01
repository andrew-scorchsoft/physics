"""Independent exact checks of source-labelled reference factor bookkeeping.
No D3 physical identification is assumed. Python 3 + SymPy.
"""
import sympy as S
b,m,q,y,s,x=S.symbols('b m q y s x', real=True)
mu=S.symbols('mu1:5', real=True)
eps=(S.I*b,S.I/b,m-S.I*(b+1/b)/2,-m-S.I*(b+1/b)/2)
P=S.simplify(S.prod(eps))
N=S.simplify(eps[0]**2+eps[0]*eps[1]+eps[1]**2-eps[2]*eps[3])
point={b:1,m:0}
assert S.simplify(P.subs(point)-1)==0
assert S.simplify(N.subs(point)+2)==0
# arXiv:2612.02647 v1 (4.2a), q0=16q per (4.3).
F1=-16*q*S.prod(mu)/(2*P)
assert F1.subs(dict.fromkeys(mu,0))==0
assert S.diff(F1,*mu).subs(point)==-8*q
# (4.2b,d) mass-quadratic terms only; independent differentiation
F2_mass2=16**2*q**2*N*sum(v*v for v in mu)/(512*P)
F4_mass2=16**4*q**4*3*N*sum(v*v for v in mu)/(262144*P)
row=S.simplify(S.diff(F2_mass2+F4_mass2,mu[0],2))
assert S.simplify(row-N/P*(q**2+S.Rational(3,2)*q**4))==0
assert S.simplify(S.diff(row,m,2).subs(point)-(6*q**2+9*q**4))==0
assert S.simplify(S.diff(row,b,2).subs(point)-(-2*q**2-3*q**4))==0
print('Billò et al. (4.2a,b,d) independently reproduce marked (4.4c,d,e) through q^4 where shown.')
# Exact abstract two-jet product and quotient laws using generic functions
D=lambda A:y*S.diff(A,y)
R1=lambda A:S.diff(A,s)-D(A)
R2=lambda A:S.diff(A,s,2)-S.diff(A,s)-D(D(A))+D(A)
B,C=S.Function('B')(y,s), S.Function('C')(y,s)
assert S.simplify(R1(B*C)-B*R1(C)-C*R1(B))==0
assert S.simplify(R2(B*C)-B*R2(C)-C*R2(B)-2*(S.diff(B,s)*S.diff(C,s)-D(B)*D(C)))==0
A=S.Function('A')(y,s)
assert S.simplify(R1(A/B)-(R1(A)-(A/B)*R1(B))/B)==0
assert S.simplify(R2(A/B)-(R2(A)-(A/B)*R2(B)-2*S.diff(B,s)*S.diff(A/B,s)+2*D(B)*D(A/B))/B)==0
# Physical fixed-background exponential y-> y exp(s) gives R1,R2 zero at s=0
Q=S.exp(2*S.pi*S.I*x-2*S.pi*y)
C=S.exp(2*S.pi*S.I*x-2*S.pi*y*S.exp(s))
assert S.simplify(R1(C))==0
assert S.simplify(R2(C))==0
alpha,beta,gamma=S.symbols('alpha beta gamma')
B=1+beta/S.sqrt(y)+alpha*s/S.sqrt(y)+gamma*s*s*S.sqrt(y)/2
r=S.simplify(R2(B*C).subs(s,0)/Q)
assert S.simplify(r-((gamma-4*S.pi*alpha-2*S.pi*beta)*S.sqrt(y)-(alpha+S.Rational(3,4)*beta)/S.sqrt(y)))==0
print('Neutral source-only mark produces enhanced defect coefficient gamma-4*pi*alpha; frozen beta adds -2*pi*beta.')
# Connected log expansion cannot cancel a universal charge fugacity merely by dividing.
u1,u2,u3,v1,v2,v3,H=S.symbols('u1 u2 u3 v1 v2 v3 H')
U=1+u1*q+u2*q**2+u3*q**3
V=1+v1*q+v2*q**2+v3*q**3
for k in (1,2,3):
    c=S.expand(S.series(S.log(U)-S.log(V),q,0,4).removeO()).coeff(q,k)
    cH=S.expand(S.series(S.log(U.subs(q,H*q))-S.log(V.subs(q,H*q)),q,0,4).removeO()).coeff(q,k)
    assert S.simplify(cH-H**k*c)==0
assert S.expand(S.series(U/V,q,0,3).removeO()).coeff(q,1)==u1-v1
print('Universal charge fugacity survives quotient/log by H^k; NOT cancelled by common reference subtraction.')
# 1105.1869 (4.8)-(4.12) lowest multipole connected mark
M=S.series(q*S.diff(U,q)/U,q,0,4).removeO()
F=S.series(S.log(U),q,0,4).removeO()
assert S.simplify(S.expand(M-q*S.diff(F,q)))==0
assert S.expand(M).coeff(q,2)==2*u2-u1**2
assert S.expand(M).coeff(q,3)==3*u3-3*u2*u1+u1**3
print('Fixed charge lowest multipole mark becomes q*d_q log Z, including connected terms.')
