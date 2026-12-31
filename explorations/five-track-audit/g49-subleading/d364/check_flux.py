#!/usr/bin/env python3
"""Exact/numerical checks of the selected mixed closed-pair disk."""
import sympy as s
import mpmath as m
from math import factorial
from itertools import permutations
m.mp.dps=130
# Mixed on-shell momentum, arbitrary n,w positive, magnetic f, general
# transverse angle in two noncompact transverse directions.
n,w,R,al,f,kx,ky,q=s.symbols('n w R alpha f kx ky q',positive=True)
K=n/R; W=w*R/al; N=n*w
E=s.sqrt(kx*kx+ky*ky+q*q+(K+W)**2)
g=s.diag(-1,1,1,1,1,1,1,1,1,1)
a=s.Matrix([E,kx,ky,0,q,0,0,0,0,K+W])
pR=s.Matrix([E,kx,ky,0,q,0,0,0,0,K-W])
c=s.Matrix([-E,-kx,-ky,0,0,q,0,0,0,-K-W])
rR=s.Matrix([-E,-kx,-ky,0,0,q,0,0,0,-K+W])
D=-s.eye(10);D[0,0]=D[3,3]=1
D[1:3,1:3]=s.Matrix([[(1-f*f)/(1+f*f),-2*f/(1+f*f)],[2*f/(1+f*f),(1-f*f)/(1+f*f)]])
b=D*pR;d=D*rR
dot=lambda p,q:s.simplify((p.T*g*q)[0])
assert dot(a,a)==dot(c,c)==0
assert s.simplify(dot(b,b)+4*N/al)==s.simplify(dot(d,d)+4*N/al)==0
assert all(s.simplify(v)==0 for v in a+b+c+d)
assert s.simplify(D.T*g*D-g)==s.zeros(10)
AA=al/2*dot(a,c);BB=al/2*dot(a,b)
kGk=-E**2+(kx*kx+ky*ky)/(1+f*f)
assert s.simplify(BB-(al*kGk+N+al*W**2))==0
assert s.simplify(al/2*dot(b,d)-AA-2*N)==0
assert s.simplify(al/2*dot(c,d)-BB)==0
for pp,qq in [(a,d),(c,b)]:assert s.simplify(al/2*dot(pp,qq)+AA+BB)==0
assert s.simplify(BB.subs({f:0,kx:0,ky:0,q:0})+N+al*n*n/R**2)==0
# Three spectator directions: e real, u/v conjugate null.
e=s.eye(10)[:,6];u=(s.eye(10)[:,7]+s.I*s.eye(10)[:,8])/s.sqrt(2);v=s.conjugate(u)
assert dot(e,e)==dot(u,v)==1 and dot(u,u)==dot(v,v)==dot(e,u)==dot(e,v)==0
assert all(dot(pol,mom)==0 for pol in [e,u,v] for mom in [a,b,c,d])
assert D*u==-u and D*v==-v
# Normalized derivative contractions, right phase cancellation at level N.
for level in range(1,16):
    assert s.simplify((s.I*s.sqrt(2/al))**(2*level)*(-al/2)**level*factorial(level)/factorial(level))==1
    assert (-1)**level*(-1)**level==1
print('Mass-shell, lattice/gluing, spectator normalization/exponent checks pass.')

# Gauge fixed exact integral versus beta (Re A>1,Re B>-1).
for a0,b0 in [('1.3','.4'),('2.6','-.2'),('3.75','1.4'),('1.9','2.1')]:
    a0,b0=m.mpf(a0),m.mpf(b0)
    I=m.quad(lambda y:(1-a0)*(1-y*y)*(1-y)**(2*a0-4)*(1+y)**(-2*a0-2*b0)*(4*y)**b0,[0,.5,1])
    ex=-m.gamma(a0)*m.gamma(b0+1)/(4*m.gamma(a0+b0))
    assert abs(I-ex)<m.mpf('1e-42')*max(1,abs(ex)),(a0,b0,I,ex)
print('Independent y-integral/Beta reduction checks pass.')

def G(A,B):return m.gamma(A)*m.gamma(B+1)/m.gamma(A+B)
def r(N,A):return -N*m.fprod(1-A/j for j in range(1,N+1))
def hard(N,A,d):return G(A,-N+d)-(-N+d)/A-r(N,A)/d
def hard0(N,d):
    return 1+(N-d)*(m.fsum(1/(j-d) for j in range(1,N+1))+m.digamma(1+d)+m.euler)
for N0 in [1,2,4,10,30,120]:
    h1=m.fsum(1/m.mpf(j) for j in range(1,N0+1))
    h2=m.fsum(1/m.mpf(j)**2 for j in range(1,N0+1))
    ex=1+N0*h1
    derA=-h1-N0/2*(h1*h1-2*m.zeta(2)-3*h2)
    derB=-h1+N0*(m.zeta(2)+h2)
    eps=m.mpf('1e-24')
    assert abs(hard(N0,eps,2*eps)-ex)<m.mpf('1e-18')*ex
    assert abs(hard0(N0,eps)-hard(N0,eps**2,eps))<m.mpf('1e-12')*ex
    z=m.mpf('1e-14'); zz=z**3
    assert abs((hard(N0,z,zz)-hard(N0,-z,zz))/(2*z)-derA)<m.mpf('1e-20')*max(1,abs(derA))
    assert abs((hard0(N0,z)-hard0(N0,-z))/(2*z)-derB)<m.mpf('1e-20')*max(1,abs(derB))
    for d0 in map(m.mpf,['-.5','-.14','-.001','.001','.24','.5']):
        bound=abs(d0)*(h1+4*m.zeta(2)*(N0+m.mpf('.5')))
        assert abs(hard0(N0,d0)-ex)<=bound
    print('N=',N0,'hard at double pole=',m.nstr(ex,12))
print('Two-pole analytic subtraction, derivatives, uniform bound pass.')

# Magnetic raw and finite expansion via symbolic independent Taylor.
f0,U,D0=s.symbols('f0 U delta0')
df=-U*f0**2/(1+f0**2)
Q0,Q1,Q2=s.symbols('Q0 Q1 Q2')
S=s.series(s.sqrt(1+f0*f0)*(Q0+Q1*df+Q2*df**2/2),f0,0,6).removeO().expand()
assert S.coeff(f0,2)==Q0/2-U*Q1
assert s.simplify(S.coeff(f0,4)-(-Q0/8+U*Q1/2+U**2*Q2/2))==0
J=s.series(s.sqrt(1+f0*f0)/(D0+df),f0,0,6).removeO().expand()
assert J.coeff(f0,2)==1/(2*D0)+U/D0**2
assert s.simplify(J.coeff(f0,4)-(-1/(8*D0)-U/(2*D0**2)+U**2/D0**3))==0
# Garousi N=0 kinematics: a1=B,a2=-B (α'=2), t/2=-A.
A,B=s.symbols('A B')
assert s.simplify(B*B+(-A)*(-B)-B*(A+B))==0
print('Flux expansion and normalized massless comparison pass.')

# Independent D4 stress factorization audit.
M=s.symbols('m',real=True);g5=s.diag(-1,1,1,1,1)
p=s.Matrix([1,1,1,s.I,0]);rr=s.Matrix([1,1,-1,-s.I,0])
eps=s.Matrix([1,0,1,0,0]);eta=s.Matrix([1,0,-1,0,0])
kin=s.Matrix([-1,-1,s.I*M,0,M]);ell=s.Matrix([-1,-1,-s.I*M,0,-M])
dp=lambda v,w:s.expand((v.T*g5*w)[0])
assert p+rr+kin+ell==s.zeros(5,1)
assert all(dp(v,v)==0 for v in [p,rr,kin,ell])
assert dp(p,eps)==dp(rr,eta)==dp(kin,ell)==0
F1=p*eps.T-eps*p.T; F2=rr*eta.T-eta*rr.T
X=s.trace(F1*g5*F2.T*g5)
T=F1*g5*F2.T+F2*g5*F1.T-g5*X/2
U=kin*ell.T+ell*kin.T-g5*dp(kin,ell)
assert s.expand(X)==-8
assert s.expand(s.trace(T*g5))==4 and s.expand(s.trace(U*g5))==0
assert s.expand(s.trace(T*g5*U.T*g5))==-8*M*M
assert dp(p+kin,p+kin)==2*s.I*M
print('Independent exact D4 massless gravitational residue passes.')
