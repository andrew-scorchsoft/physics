import sympy as s
p,q,x,A,B=s.symbols('p q x A B')
N= -p**3*q**2 + p**3*q*x**2 + p**3*q*x - p**3*x**2 - p**2*q**3 - 2*p**2*q**2*x**2 + 4*p**2*q**2*x + 2*p**2*q**2 - 2*p**2*q*x**2 - 3*p**2*q*x + 2*p**2*x**2 + p*q**3*x**2 + p*q**3*x - 2*p*q**2*x**2 - 3*p*q**2*x + 2*p*q*x**3 + 2*p*q*x**2 - p*x**3 - q**3*x**2 + 2*q**2*x**2 - q*x**3
Z=-N/(4*p*q*x*(p-q)**2*(x-1))
L=s.factor(s.limit(s.cancel(Z.subs({p:A,q:x*B})),x,0))
# right x'=1−x, p'=1−x/A, q'=1−1/B
R=s.factor(s.limit(s.cancel(Z.subs({x:1-x,p:1-x/A,q:1-1/B},simultaneous=True)),x,0))
print('L=',L,'R=',R)
vals=[s.Integer(-1),s.Rational(1,2),s.Integer(2)]
arrL=[L.subs({A:a,B:b}) for a in vals for b in vals];arrR=[R.subs({A:a,B:b}) for a in vals for b in vals]
assert s.simplify(sum(arrL)/9)==s.Rational(-1,8)
assert s.simplify(sum(arrR)/9)==s.Rational(-1,8)
print(arrL,arrR,'retained residue means -1/8 both')

import sympy as s
x,p,q,A,B=s.symbols('x p q A B')
Z=lambda z:z*(z-x)*(z-1)
Zp=lambda z:3*z*z-2*(x+1)*z+x
Delta=1/(q-p)-1/q
DDelta=-1/(q-p)**2+1/q**2
Del2=-1/q+1
F=s.factor(-(Zp(q)*Delta+2*Z(q)*DDelta+Zp(0)*Del2)/4)
print('F',F)
L=s.factor(s.limit(s.cancel(F.subs({p:A,q:x*B})/x),x,0))
R=s.factor(s.limit(s.cancel(F.subs({x:1-x,p:1-x/A,q:1-1/B},simultaneous=True)/x),x,0))
print('L',L,'R',R)
vals=[s.Integer(-1),s.Rational(1,2),s.Integer(2)]
arrL=[L.subs({A:a,B:b}) for a in vals for b in vals];arrR=[R.subs({A:a,B:b}) for a in vals for b in vals]
assert s.factor(sum(arrL)/9)==s.Rational(-1,8)
assert s.factor(sum(arrR)/9)==s.Rational(1,8)
print(arrL,arrR,'W4 endpoint means -1/8,+1/8')

import sympy as s
u,v,r,p,a,d,b,r2,rx=s.symbols('u v r p a d b r2 rx')
def phi(lst):return s.prod((x-y)**(-qx*qy) for i,(x,qx) in enumerate(lst) for y,qy in lst[i+1:])
def vand(lst):return s.prod(x-y for i,x in enumerate(lst) for y in lst[i+1:])
# odd regroup sign from list c_u c_v c_r c_r2 xi_rx eta_a b_b = + (ξ before η + before b,η before b =>3, minus); Cauchy sign included below.
# Numerically calibrated direct vertical formula gives -1/4 at p→W; derive same raw sign:
F=-phi([(u,-1),(v,-1),(r,-2),(d,2)])*vand([u,v,r,r2])/s.prod(x-b for x in [u,v,r,r2])/(a-rx)
H=s.factor((2*s.diff(F,a,r2,rx)+s.diff(F,d,r2,rx)+s.diff(F,b,r2,rx)).subs({a:p,d:p,b:p,r2:r,rx:r})*(-s.Rational(1,4))/(u-v))
print(H)
print(s.factor(s.limit(H.subs({u:0,v:1}),r,s.oo)))

assert s.factor(H-(2*p*r-p*u-p*v-r*u-r*v+2*u*v)/(4*(p-r)*(u-v)))==0
cubic=s.factor(s.limit(H.subs({u:0,v:1}),r,s.oo))
assert cubic==(2*p-1)/4 or s.simplify(cubic-(2*p-1)/4)==0
assert sum(cubic.subs(p,t) for t in vals)==0
assert cubic.subs(p,0)==-s.Rational(1,4)
print("exact lower4, W4 and exceptional cubic assertions pass")