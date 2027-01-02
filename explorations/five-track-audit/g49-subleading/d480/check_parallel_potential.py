import sympy as s
# Parallel fermion ratio from two neutral complex-fermion contractions
t=s.symbols('t',negative=True)
R=(t-1)/t;H=(s.sqrt(R)+1/s.sqrt(R))/2;K=-s.sqrt(t*(t-1))
# use algebraic H form valid for t<0 (positive root)
H=(1-2*t)/(2*s.sqrt(t*(t-1)))
assert s.simplify(s.diff(K,t)-H)==0
assert s.simplify(H*t-K+t/(2*s.sqrt(t*(t-1))))==0
# actual normal four-point reference and fused vertical endpoint
x,p,q,A,B=s.symbols('x p q A B')
Z=lambda z:z*(z-x)*(z-1)
Zp=lambda z:3*z*z-2*(x+1)*z+x
D=1/(q-p)-1/(q-1);Dp=-1/(q-p)**2+1/(q-1)**2
F=s.factor(-(Zp(q)*D+2*Z(q)*Dp+Zp(1)/(1-q))/4)
J=s.factor((1-1/x)/4-F/x)
L=s.factor(s.limit(s.cancel(J.subs({p:A,q:x*B})),x,0))
Rt=s.cancel(J.subs({x:1-x,p:1-x/A,q:1-1/B},simultaneous=True))
R0=s.factor(s.limit(Rt,x,0))
vals=[s.Rational(1,2),s.Integer(2),s.Integer(-1)]
assert s.factor(sum(L.subs({A:a,B:b}) for a in vals for b in vals)/9)==s.Rational(1,8)
assert R0==0
# at cyclic right endpoint Jn=O(x); each orbit denominator nonzero
for a in vals:
 for b in vals:
  assert s.limit(Rt.subs({A:a,B:b})/x,x,0).is_finite
# parallel endpoint transfer: Jp=H Jn−sqrt[t/(t−1)]/8,
# t=(x−1)/x; left H→1 and sqrt→1, right H∼(1−x)^−1/2.
print("normal physical lower4 −1/8; parallel endpoints zero from exact asymptotics")
import sympy as s
y,p,q=s.symbols('y p q')
V=-(-p**3*q+p**3*y+2*p*p*q*q-2*p*p*q*y-p*q**3-2*p*q*q*y+2*p*q*y*y+2*p*q*y-p*y*y+q**3*y-q*y*y)/(4*p*q*(p-q)**2*(y-1))
W=y*(-2*p*q+p*y+p+q*y+q-2*y)/(4*p*q*(p-q)**2*(y-1)**2)
Vs=[];Ws=[]
for k in range(4):
 z=1-y if k%2 else y;ps=[s.Integer(-1),s.Integer(2)]
 for j in range(k):ps=[s.cancel(1-z/w) for w in ps];z=1-z
 Vs.append(s.cancel(V.subs({p:ps[0],q:ps[1]},simultaneous=True)));Ws.append(s.cancel(W.subs({p:ps[0],q:ps[1]},simultaneous=True)))
v=s.factor(sum(Vs)/4);w=s.factor(sum(Ws)/4);J=s.factor((v+s.Rational(1,8))/(1-y)-w)
print('Vmean',v,'Wmean',w,'J2',J)
J1=(2*y**6+2*y**5-13*y**4-6*y**3+14*y**2+13*y+10)/(72*y*y*(y-2)*(y-1)**2*(y+1))
assert s.factor(J-J1.subs(y,1-y))==0
print('central reversal exact')

# second ghost lower C,W,Wbar,Y ordinary log test
L=s.factor(s.limit(s.cancel(V.subs({p:A,q:y*B})),y,0))
Rt=s.cancel(V.subs({y:1-x,p:1-x/A,q:1-1/B},simultaneous=True));R=s.factor(s.limit(Rt,x,0))
assert s.factor(sum(L.subs({A:a,B:b}) for a in vals for b in vals)/9)==-s.Rational(1,8)
assert s.factor(sum(R.subs({A:a,B:b}) for a in vals for b in vals)/9)==-s.Rational(1,8)
print('second C/W/Wbar/Y lower ghost endpoints both −1/8')
import sympy as s
y,p,q,z=s.symbols('y p q z')
V=-(-p**3*q+p**3*y+2*p*p*q*q-2*p*p*q*y-p*q**3-2*p*q*q*y+2*p*q*y*y+2*p*q*y-p*y*y+q**3*y-q*y*y)/(4*p*q*(p-q)**2*(y-1))
W=y*(-2*p*q+p*y+p+q*y+q-2*y)/(4*p*q*(p-q)**2*(y-1)**2)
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
 # a'_L = a_R = (1-z)/(α(1+z)); a'_R=a_L=4z/(α(1-z²))
 ar=(1-z)/(1+z) if side=='L' else z/(1-z*z)
 Y=X if side=='L' else 1-X
 J=s.factor(-(v+s.Rational(1,8))*s.diff(ar,z)/ar-w*s.diff(Y,z))
 Js.append(J)
 print(side,'V',v,'W',w,'J',J,flush=True)
 print('W',s.limit(w,z,0),flush=True)
J=s.factor(Js[0]-Js[1]);print('J2tail',J,flush=True)
J1tail=-(708588*z**10-413343*z**9+88938*z**8-199746*z**7+545418*z**6-141408*z**5+35310*z**4+11010*z**3-4030*z**2+63*z-16)/(4*(z-1)**3*(z+1)*(3*z-1)*(3*z+1)*(9*z-1)**2*(9*z+1)**2)
assert s.factor(J-J1tail)==0
print('tail rational identity exact; P2=P1')
