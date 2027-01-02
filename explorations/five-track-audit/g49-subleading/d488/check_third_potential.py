import sympy as s
p,q,x,A,B=s.symbols('p q x A B')
N= -p**3*q**2 + p**3*q*x**2 + p**3*q*x - p**3*x**2 - p**2*q**3 - 2*p**2*q**2*x**2 + 4*p**2*q**2*x + 2*p**2*q**2 - 2*p**2*q*x**2 - 3*p**2*q*x + 2*p**2*x**2 + p*q**3*x**2 + p*q**3*x - 2*p*q**2*x**2 - 3*p*q**2*x + 2*p*q*x**3 + 2*p*q*x**2 - p*x**3 - q**3*x**2 + 2*q**2*x**2 - q*x**3
Z=-N/(4*p*q*x*(p-q)**2*(x-1))

y=s.symbols('y')
V3=s.factor(s.cancel(Z.subs({x:1/y,p:p/y,q:q/y},simultaneous=True)))
W0=(p-x)**2*(q-x)**2*(p+q-2)/(4*p*q*x*x*(p-q)**2*(x-1)**2)
W3=s.factor(s.cancel(-W0.subs({x:1/y,p:p/y,q:q/y},simultaneous=True)/y**2))
print('V3',V3,'W3',W3)
L=s.factor(s.limit(s.cancel(V3.subs({p:A,q:y*B})),y,0))
R=s.factor(s.limit(s.cancel(V3.subs({y:1-x,p:1-x/A,q:1-1/B},simultaneous=True)),x,0))
vals=[s.Rational(1,2),2,-1];print('Vends',L,R,'means',s.factor(sum(L.subs({A:a,B:b}) for a in vals for b in vals)/9),s.factor(sum(R.subs({A:a,B:b}) for a in vals for b in vals)/9))
Vs=[];Ws=[]
for k in range(4):
 z=1-y if k%2 else y;ps=[s.Integer(-1),s.Integer(2)]
 for j in range(k):ps=[s.cancel(1-z/w) for w in ps];z=1-z
 Vs.append(s.cancel(V3.subs({p:ps[0],q:ps[1]},simultaneous=True)));Ws.append(s.cancel(W3.subs({p:ps[0],q:ps[1]},simultaneous=True)))
v=s.factor(sum(Vs)/4);w=s.factor(sum(Ws)/4);print('central V',v,'W',w)
assert s.factor(sum(L.subs({A:a,B:b}) for a in vals for b in vals)/9)==-s.Rational(1,8)
assert s.factor(sum(R.subs({A:a,B:b}) for a in vals for b in vals)/9)==-s.Rational(1,8)
JC=s.factor(-w)

import sympy as s
y,p,q,z=s.symbols('y p q z')
V=(-p**3*q**2*y+p**3*q*y+p**3*q-p**3*y-p**2*q**3*y+2*p*p*q*q*y*y+4*p*p*q*q*y-2*p*p*q*q-3*p*p*q*y*y-2*p*p*q*y+2*p*p*y*y+p*q**3*y+p*q**3-3*p*q*q*y*y-2*p*q*q*y+2*p*q*y*y+2*p*q*y-p*y*y-q**3*y+2*q*q*y*y-q*y*y)/(4*p*q*(p-q)**2*(y-1))
W=y*(p-1)**2*(q-1)**2*(-p-q+2*y)/(4*p*q*(p-q)**2*(y-1)**2)
assert s.cancel(V-V3)==0 and s.cancel(W-W3)==0
X=4*z/(1+z)**2
vals=[s.Rational(1,2),2,-1]
Js=[]
for side in ['L','R']:
 vs=[];ws=[]
 for p0 in vals:
  for q0 in vals:
   P=1-(1-z)/((1+z)*p0);Q=4*z/((1+z)*(1+z-(1-z)*q0));Y=X
   if side=='R':P,Q,Y=1-X/P,1-X/Q,1-X
   vs.append(s.cancel(V.subs({p:P,q:Q,y:Y},simultaneous=True)));ws.append(s.cancel(W.subs({p:P,q:Q,y:Y},simultaneous=True)))
 v=s.factor(sum(vs)/9);w=s.factor(sum(ws)/9)
 ar=(1+z)/(1-z);Y=X if side=='L' else 1-X
 j=s.factor(-(v+s.Rational(1,8))*s.diff(ar,z)/ar-w*s.diff(Y,z));Js.append(j)
 print(side,'V0',s.limit(v,z,0),'W0',s.limit(w,z,0),'J',j,flush=True)
 assert s.limit(v,z,0)==-s.Rational(1,8) and s.limit(w,z,0)==-s.Rational(7,32)
J=s.factor(Js[0]-Js[1]);print('J3',J,flush=True)
import sympy as s
old_z=z
old_y=y
x,z=s.symbols('x z',positive=True)
J3c=(9*x**6-27*x**5+9*x**4+27*x**3+3*x*x-21*x-22)/(72*x*x*(x-2)*(x-1)**2*(x+1))
J3t=(1121931*z**10+236196*z**9-204849*z**8+224532*z**7+953946*z**6+183996*z**5+26298*z**4-11844*z**3-2933*z*z-48*z+7)/(4*(z-1)*(z+1)**3*(3*z-1)*(3*z+1)*(9*z-1)**2*(9*z+1)**2)
assert s.cancel(JC.subs({old_y:x})-J3c)==0
assert s.cancel(J.subs({old_z:z})-J3t)==0
from sympy.integrals.rationaltools import ratint
F=ratint(J3c,x);G=ratint(J3t,z)
print('F3',F,'G3',G,flush=True)
assert s.cancel(s.diff(F,x)-J3c)==0 and s.cancel(s.diff(G,z)-J3t)==0
def real_eval(F,v,pt):return s.re(F.subs(v,pt).evalf(50))
for a in [3,5,8]:
 z0=s.Rational(1,4*a*a);x0=4*z0/(1+z0)**2
 p=(real_eval(F,x,1-x0)-real_eval(F,x,x0)+real_eval(G,z,z0)-real_eval(G,z,0))/4
 print(a,p.evalf(35))

print('PASS: both exact full lower orbit sums and elementary primitives')