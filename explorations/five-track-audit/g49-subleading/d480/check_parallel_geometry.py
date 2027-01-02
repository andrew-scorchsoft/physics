import sympy as s
a,q,y,T,R=s.symbols('a q y T R',positive=True)
# old normal labels [0,1,R,∞,T] -> second normalization old W position R
# here T can be formally any real, determinant sign R>1.
N=lambda z:(1-R)*z/(z-R)
rr=N(T);tt=1-R
jac=s.factor(s.det(s.Matrix([[s.diff(rr,R),s.diff(rr,T)],[s.diff(tt,R),s.diff(tt,T)]])))
assert jac==R*(R-1)/(R-T)**2
# first and second tail local radii
f1=s.Matrix([[2,0],[1,2*a]]);f2=s.Matrix([[1,2*a],[-1,2*a]]);f3=s.Matrix([[1,-2*a],[2,0]])
G=f2*s.Matrix([[0,-q],[1,0]])*f2.adjugate();T0=s.Matrix([[1,-s.cancel(G[0,0]/G[1,0])],[1,0]])
maps=[T0*G*f3,T0*G*f1,T0*f3,T0*f1];x=s.factor(maps[1][0,1]/maps[1][1,1]);C=s.Matrix([[1,-x],[1,0]]);mr=[C*m for m in maps];mr=mr[1:]+mr[:1]
rad=lambda m:s.factor(m.det()/m[1,1]**2)
firstL=s.factor(rad(maps[1])/(x*(1-x)));firstR=s.factor(rad(mr[1])/(x*(1-x)))
assert s.factor(firstL-firstR)==0
assert s.factor(firstL-(4*a*a+q)/(a*(4*a*a-q)))==0
apL=s.factor(rad(maps[0])*(1-x)/x);apR=s.factor(rad(mr[0])*x/(1-x))
assert s.factor(apL-rad(mr[0]))==0 and s.factor(apR-rad(maps[0]))==0
assert s.factor(rad(maps[2])-apL)==0 and s.factor(rad(mr[2])-apR)==0
# second normal surplus -1/32 log(a'_R/a'_L), q->0
ratio=s.factor(apR/apL)
assert s.limit(ratio/q,q,0)==1/a**2
# i3/i4 paired radius normalized at s*, modulo constant q factor
a1=s.symbols('a1',positive=True)
a0p=a1/y;yp=1-y
assert s.factor(a0p*(1-yp)/yp-a1/(1-y))==0
t3=-y/(1-y);t4=(yp-1)/yp
assert s.factor(t3-t4)==0
# first parent i1/i2 cyclic control local ratio can be checked as same pullback
# CP trace enumeration: exactly two cyclic words with s* fixed first
from itertools import permutations
E=lambda i,j:s.eye(3)[:,i]*s.eye(3)[j,:]
Sstar=E(0,1);others={'s':E(1,0),'Y':E(0,0),'W':E(0,2),'Wbar':E(2,0)}
nonzero=[]
for perm in permutations(others):
 M=Sstar
 for key in perm:M=M*others[key]
 if s.trace(M)!=0:nonzero.append(perm);assert s.trace(M)==1
assert set(nonzero)=={('s','Y','W','Wbar'),('s','W','Wbar','Y')}
print("orientation, first/second radius, cyclic t and CP trace exact PASS")
