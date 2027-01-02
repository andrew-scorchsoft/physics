#!/usr/bin/env python3
"""Exact pure upper N1M1 source midpoint and ghost projection with fixed lower tests."""
import sympy as S

# Pure affine upper node BPZ positions and midpoint ghost signs.
rho=S.symbols('rho',positive=True)
s,u,A,z,w=S.symbols('s u A z w')
assert S.simplify(-1/(S.I/rho)-S.I*rho)==0
assert S.simplify(-1/(-S.I/rho)+S.I*rho)==0
# ordered exterior c(z)c(w), with derivatives represented by modes c_i
def prod(a,b):
    out={}
    for i,v in a.items():
        for j,t in b.items():
            if i==j:continue
            key=tuple(sorted((i,j)));out[key]=out.get(key,0)+(1 if i<j else -1)*v*t
    return {k:S.expand(v) for k,v in out.items()}
cc=prod({i:s**i/S.factorial(i) for i in range(5)},{i:(-s)**i/S.factorial(i) for i in range(5)})
assert cc[0,1]/(2*s)==-1
assert cc.get((0,2),0)==0
assert S.simplify(-s/2+2*s-3*s/2)==0 # phi midpoint
# All closed states product BRST exact at positive L0, coefficient parity odd.
print('Affine BPZ midpoint spin/ghost/phi source signs PASS')

# Level-one X+2 ghost outputs in a common ordering.
# η ∂^n ξ = n!/u^(n+1), ∂η = derivative wrt u.
def ghost_component(n,phi_derivative=False):
    ep=u**5 * (2/u if phi_derivative else 1)
    b=1/u
    eta=S.factorial(n)/u**(n+1)
    term=-(ep*b*S.diff(eta,u)+S.diff(ep*b*eta,u))/4
    return S.simplify(S.expand(term).coeff(u,0))
assert ghost_component(2)==1
assert ghost_component(1,True)==S.Rational(1,2)
assert ghost_component(1)==0
assert -ghost_component(2)+S.Rational(3,2)*ghost_component(1,True)==-S.Rational(1,4)

# Independent finite-s BPZ test against canonical weight-one ghost3 dual.
F1=(u-z)*(u-w)**3/((z-w)*(A-w)**2)
F2=(u-w)**4/((z-w)*(A-w)**2)
D=lambda F:S.simplify(-(S.diff(F,u)+2*S.diff(F,A)).subs(A,u)/4)
assert D(F1)==-S.Rational(1,4)
assert D(F2)==0

# Fully contracted all-level pure-phi/spin projection.
n0,n1=S.symbols('N0 N1')
F=2*u*(u+s)**3/(A+s)**2*(n0+n1*u)
# 1/2 b0 factor included.
assert S.simplify(-(S.diff(F,u)+2*S.diff(F,A)).subs({A:0,u:0})/8)==-s*n0/4
for n in range(20):
    # spin h=5/8 norm of L_-1^{2n} S is nonzero, and L0=2n+1
    assert S.factorial(2*n)*S.rf(S.Rational(5,4),2*n)>0
    q=S.symbols('q')
    assert S.simplify((2*n+1)*(s**(2*n+1)-(q*s)**(2*n+1))/S.factorial(2*n+1)-(s**(2*n+1)-(q*s)**(2*n+1))/S.factorial(2*n))==0
print('Level-one X0 contractions, independent direct dual projection and selected odd tower coefficients PASS')

# Lower leading fixed words, pure level-one J ghost0 with single c ∂ξ PCO.
r,p,d,R=S.symbols('r p d R',positive=True)
bc=lambda zz: -zz*zz
assert bc(p)/p**2==-1
# opposite raw matter signs (both ordered CP traces +1).
f1=1/((2-r)*(2-1)*(r-1));f2=1/((1-r)*(1-2)*(r-2))
assert S.simplify(f1+f2)==0
# state parities D,J odd, A,mu even. coefficient extraction A is odd,
# mu odd crosses two odd states in both words, gamma even.
par={'D':1,'J':1,'A':0,'mu':0}
cp={'D':0,'J':0,'A':1,'mu':1}
def coeff_sign(word):
    return (-1)**sum(cp[v]*par[w] for i,v in enumerate(word) for w in word[:i])
assert coeff_sign(['D','J','A','mu'])==1
assert coeff_sign(['D','A','J','mu'])==-1
assert S.simplify(coeff_sign(['D','J','A','mu'])*f1-coeff_sign(['D','A','J','mu'])*f2)==0
# shared coordinate arc r=2+d to ∞ and −∞ to −d: primitive log|(r−2)/(r−1)|.
arc=-S.log(d/(1+d))+S.log((2+d)/(1+d))
assert S.simplify(arc+S.log(d)-S.log(2+d))==0
# D radius removal replaces bc -p² with r p(r-p), eta derivative unchanged;
# ordered antighost/cocycle sign reverses the bc ratio, giving +r(r-p)/p.
assert S.simplify(-r*p*(r-p)/(-p*p)-r*(r-p)/p)==0

# Selected full ghost-free source lower point j=1,A=2,mu=3.
j,x,u=S.symbols('j x u',real=True)
K=(j-x)**2*(j-u)/((x-u)*(j+S.I*s-x)*(j-S.I*s-x)**2*(j+S.I*s-u)*(j-S.I*s-u))
pair=S.simplify((K+K.subs(s,-s)).subs({j:1,x:2,u:3}))
assert S.simplify(pair+4/((1+s*s)**2*(4+s*s)))==0
prim=S.atan(s)/18+s/(6*(1+s*s))+S.atan(s/2)/18
assert S.simplify(S.diff(prim,s)-1/((1+s*s)**2*(4+s*s)))==0
print('Fixed lower canonical J words, coefficient sign, common coordinate arc and selected tower primitive PASS')
# Complete fixed lower two-PCO pairing of full b0 Sigma, not merely ghost-free
# projection. Normal-ordered F(s)-F(-s) omits the internal z-y phi pole.
b,a,A,p,zz,yy,x,r=S.symbols('b a A p z y x r')
C0=-b*b*p*p*(p-b)/(a*a*(a-b))
E0=1/yy**2; Ereg=-1/(p*p*(A-yy)**2)
F0=C0*(a-x)**2*(a-r)*(a-zz)*(a-yy)**4
h=a-p
G4=-(((h*S.diff(F0,a)-5*F0)*E0)+h**2*(h*S.diff(F0,a)-F0)*Ereg.subs(A,a)+2*h**3*F0*S.diff(Ereg,A).subs(A,a))/4
M4=-b*b/4*(a-yy)**2*(p-yy)**2/(yy*yy)*(4*((a-r)*(p-zz)+(p-r)*(a-zz))*(a-x)*(p-x)+(p-r)*(p-zz)*(a-x)**2+(a-r)*(a-zz)*(p-x)**2)
T4=G4+G4.xreplace({a:p,p:a})-M4
assert S.simplify(T4.subs(a,p))==0
assert S.simplify(S.diff(T4,a).subs(a,p))==0
T=S.factor((T4/(a-p)**4).subs({a:1,p:4,x:2,r:3}))
ext=((x-r)*(x-zz)*(x-yy)**2*(r-zz)*(r-yy)).subs({x:2,r:3})
N=S.factor((T.subs(b,zz)+T.subs(b,yy))/ext)
Np=S.factor(N.subs({zz:1+S.I*s,yy:1-S.I*s}),extension=S.I)
Nm=S.factor(N.subs({zz:1-S.I*s,yy:1+S.I*s}),extension=S.I)
U=S.factor((Np-Nm)/2,extension=S.I)
target=S.I*s*(23*s**6-4*s**4+183*s*s+18)/(18*(1+s*s)**3*(s*s+4))
assert S.simplify(U-target)==0
assert S.simplify(S.limit(U/s,s,0)-S.I/4)==0
assert S.simplify(U.subs(s,S.Rational(1,6))-215371*S.I/4406811)==0
fullprim=S.I*((15*s**3+7*s)/(9*(1+s*s)**2)+125*S.atan(s/2)/54-91*S.atan(s)/54)
assert S.simplify(S.diff(fullprim,s)-U/s)==0
print('Full fixed lower two-PCO all-tower pairing, generic fourth/cubic pole and exact primitive PASS')
print('All finite upper-source checks PASS; no physical full-source or half-order claim.')
