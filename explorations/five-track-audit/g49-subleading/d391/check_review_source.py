"""Independent D391 lower-disk curvature and reference-jet audit."""
import sympy as S
import mpmath as mp
x,y,s,q,t,lam=S.symbols('x y s q t lam',real=True)
A=lambda f:y*S.diff(f,x)
D=lambda f:y*S.diff(f,y)
# Hyperbolic metric Levi Civita connection and helicity line curvature.
g=S.diag(y**-2,y**-2); coords=(x,y)
Gamma=lambda a,b,c:S.simplify(sum(g.inv()[a,d]*(S.diff(g[d,b],coords[c])+S.diff(g[d,c],coords[b])-S.diff(g[b,c],coords[d]))/2 for d in range(2)))
Avec=S.Matrix([y,0]); Dvec=S.Matrix([0,y]); U=Avec+S.I*Dvec; V=Avec-S.I*Dvec
nabla=lambda W,Z:S.Matrix([S.simplify(sum(W[j]*S.diff(Z[a],coords[j]) for j in range(2))+sum(Gamma(a,b,c)*W[b]*Z[c] for b in range(2) for c in range(2))) for a in range(2)])
assert nabla(U,V)==S.I*V and nabla(V,U)==-S.I*U
assert nabla(Avec,U)==-S.I*U and nabla(Avec,V)==S.I*V
Ssum=S.symbols('Ssum')
NA=lambda f:A(f)+S.I*Ssum*f/2
NU=lambda f:NA(f)+S.I*D(f)
NV=lambda f:NA(f)-S.I*D(f)
f=S.Function('f')(x,y)
UV=NU(NV(f))-S.I*NV(f); VU=NV(NU(f))+S.I*NU(f)
assert S.simplify(UV-VU-Ssum*f)==0
assert S.simplify((UV+VU)/2-y*y*(S.diff(f,x,2)+S.diff(f,y,2))-S.I*Ssum*A(f)+Ssum*Ssum*f/4)==0
# Independent gamma log expansion and numerical exact comparison.
logratio=sum((2**n-2)*S.zeta(n)*t**n/n for n in range(2,6))
rt=S.series(S.exp(logratio),t,0,6).removeO().expand()
assert rt.coeff(t,2)==S.pi**2/6 and rt.coeff(t,3)==2*S.zeta(3) and rt.coeff(t,4)==19*S.pi**4/360
mp.mp.dps=70
for z in [mp.mpf('0.001'),mp.mpf('-0.001'),mp.mpf('0.00017')]:
    direct=mp.gamma(1-2*z)/mp.gamma(1-z)**2
    check=mp.exp(sum((mp.mpf(2)**n-2)*mp.zeta(n)*z**n/n for n in range(2,24)))
    assert abs(direct-check)<mp.mpf('1e-61')
# D379 convention: B=4π⁴ summed open+closed coefficient per weighted log, same cut shift all channels.
B=4*S.pi**4; eps=S.Function('eps')(x,y); FM=S.Function('FM')(x,y); logp=S.symbols('L')
Fnew=FM-B*eps
assert S.simplify(Fnew-B*(logp-eps)-(FM-B*logp))==0
# D3 dimension weight r/2 at fixed Planck, from g_B alpha'^(2+r).
a,r=S.symbols('a r',positive=True)
P=a**(2+r)/y
assert S.simplify((D(P)+a*S.diff(P,a)/2)/P-r/2)==0

# Billò et al. 2612.02647v1 (4.2 a-e), all displayed marked mass/squash rows (4.4a-e).
b,m=S.symbols('b m',real=True); mu=S.symbols('mu1:5',real=True)
e1,e2,e3,e4=(S.I*b,S.I/b,m-S.I*(b+1/b)/2,-m-S.I*(b+1/b)/2)
P=S.simplify(e1*e2*e3*e4); N=S.simplify(e1**2+e1*e2+e2**2-e3*e4)
mu4=sum(v**4 for v in mu); mu22=sum(mu[i]**2*mu[j]**2 for i in range(4) for j in range(i+1,4)); mu2=sum(v**2 for v in mu); pf=S.prod(mu)
# Retain all mass-dependent terms; mass-independent terms irrelevant to checked marked rows.
ref=-pf/P*(16*q/2+16**3*q**3/384+3*16**5*q**5/327680)
ref+=-(4*mu22-N*mu2)/P*(16**2*q**2/512)
ref+=-(2*mu4+8*mu22-3*N*mu2)/P*(16**4*q**4/262144)
pt={b:1,m:0,**dict.fromkeys(mu,0)}
assert S.simplify(S.diff(ref,mu[0],4).subs(pt)+12*q**4)==0
assert S.simplify(S.diff(ref,mu[0],2,mu[1],2).subs(pt)+8*q**2+8*q**4)==0
assert S.simplify(S.diff(ref,*mu).subs(pt)+8*q+S.Rational(32,3)*q**3+S.Rational(48,5)*q**5)==0
assert S.simplify(S.diff(ref,m,2,mu[0],2).subs(pt)-6*q**2-9*q**4)==0
assert S.simplify(S.diff(ref,b,2,mu[0],2).subs(pt)+2*q**2+3*q**4)==0
# Quotient inversion, including the cross-square term missed by differentiating only unmarked reference.
R1=lambda f:S.diff(f,s)-D(f)
R2=lambda f:S.diff(f,s,2)-S.diff(f,s)-D(D(f))+D(f)
B=S.Function('B')(y,s)
assert S.simplify(R1(1/B)+R1(B)/B**2)==0
assert S.simplify(R2(1/B)+R2(B)/B**2-2*(S.diff(B,s)**2-D(B)**2)/B**3)==0
alpha,beta,gamma=S.symbols('alpha beta gamma')
C=S.exp(2*S.pi*S.I*x-2*S.pi*y*S.exp(s)); Q=C.subs(s,0)
Bfield=1+beta/S.sqrt(y)+alpha*s/S.sqrt(y)+gamma*s*s*S.sqrt(y)/2
Bb=Bfield.subs(s,0)
assert S.simplify(R2(Bfield*C).subs(s,0)/Q-((gamma-4*S.pi*alpha-2*S.pi*beta)*S.sqrt(y)-(alpha+3*beta/4)/S.sqrt(y)))==0
# For denominator the exact reciprocal law gives minus sign at enhanced coefficient, but extra lower orders.
invexpr=S.simplify(R2(C/Bfield).subs(s,0)/Q)
z=S.symbols('z',positive=True)
assert S.simplify(S.limit(invexpr.subs(y,z**-2)*z,z,0)-(4*S.pi*alpha+2*S.pi*beta-gamma))==0
# Fixed-charge connected source D7 formula for arbitrary first three sectors.
u1,u2,u3,H=S.symbols('u1 u2 u3 H')
Z=1+u1*q+u2*q**2+u3*q**3
qmark=S.series(q*S.diff(Z,q)/Z,q,0,4).removeO().expand()
assert qmark.coeff(q,2)==2*u2-u1**2 and qmark.coeff(q,3)==3*u3-3*u1*u2+u1**3
assert S.simplify(S.series(S.log(Z.subs(q,H*q)),q,0,4).removeO()-S.series(S.log(Z),q,0,4).removeO().subs(q,H*q))==0
print('D391 independent source audit: all exact and numerical checks passed')
