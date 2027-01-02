import sympy as s
a,q,y,T,R=s.symbols('a q y T R',positive=True)
# old normal labels [0,1,R,∞,T] -> second normalization old W position R
# here T can be formally any real, determinant sign R>1.
N=lambda z:(1-R)*z/(z-R)
rr=1-R;tt=N(T)
jac=s.factor(s.det(s.Matrix([[s.diff(rr,R),s.diff(rr,T)],[s.diff(tt,R),s.diff(tt,T)]])))
assert jac==-R*(R-1)/(R-T)**2
# first and second tail local radii
f1=s.Matrix([[2,0],[1,2*a]]);f2=s.Matrix([[1,2*a],[-1,2*a]]);f3=s.Matrix([[1,-2*a],[2,0]])
G=f2*s.Matrix([[0,-q],[1,0]])*f2.adjugate();T0=s.Matrix([[1,-s.cancel(G[0,0]/G[1,0])],[1,0]])
maps=[T0*G*f3,T0*G*f1,T0*f3,T0*f1];x=s.factor(maps[1][0,1]/maps[1][1,1]);C=s.Matrix([[1,-x],[1,0]]);mr=[C*m for m in maps];mr=mr[1:]+mr[:1]
rad=lambda m:s.factor(m.det()/m[1,1]**2)
thirdL=s.factor(rad(maps[0])/x);thirdR=s.factor(rad(mr[0])/(1-x))
assert thirdL==thirdR
assert s.cancel(thirdL-(4*a*a+q)/(a*(4*a*a-q)))==0
# i2/i3 cyclic normalized radius and t
a2=s.symbols('a2',positive=True)
yp=1-y;a1p=y*a2
assert s.cancel(a1p/(1-yp)-a2)==0
assert s.cancel((y-1)/y+yp/(1-yp))==0
from itertools import permutations
E=lambda i,j:s.eye(3)[:,i]*s.eye(3)[j,:]
Sstar=E(0,1);others={'s':E(1,0),'Y':E(2,2),'W':E(0,2),'Wbar':E(2,0)}
nonzero=[]
for perm in permutations(others):
 M=Sstar
 for key in perm:M=M*others[key]
 if s.trace(M)!=0:nonzero.append(perm);assert s.trace(M)==1
assert nonzero==[('s','W','Y','Wbar')]
# odd coefficient extraction through previous odd CFT states
parity={'s*':0,'s':1,'Y':0,'W':1,'Wbar':1}
def coeffsign(word):
 return (-1)**sum(parity[w] for w in word[:word.index('Y')])
assert coeffsign(['s*','s','Y','W','Wbar'])==-1
assert coeffsign(['s*','s','W','Wbar','Y'])==-1
assert coeffsign(['s*','s','W','Y','Wbar'])==1
print("third CP, Jacobian, tail radii, cyclic t and coefficient extraction PASS")
