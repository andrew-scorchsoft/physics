import sympy as s
y,p,q,z,x=s.symbols('y p q z x')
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
 E4=s.factor((-J/4-s.diff(ar,z)/(32*ar)).subs(z,x/36)/36)
 print('candidate E4',side,E4,flush=True)
 if side=='L':
  actual=(19*x**10-144*x**9-7088*x**8+9216*x**7+24231424*x**6-221257728*x**5+1548066816*x**4+16625958912*x**3-156370010112*x*x+75676778496*x+557256278016)/(1152*(x-36)**3*(x-12)*(x-4)**2*(x+4)**2*(x+12)*(x+36))
  assert s.factor(E4-actual)==0
  print('E4 left exactly −P2 density−radius/32',flush=True)
 if side=='R':
  actual=(-5*x**9+36*x**8-1920*x**7+40320*x**6-1405440*x**5-8036352*x**4+187564032*x**3+225607680*x**2+1863254016*x-1719926784)/(1152*x**9-1695744*x**7+268369920*x**5-7304380416*x**3+55037657088*x)
  assert s.factor(E4-actual)==0
  print('E4 right exactly −P2 density−radius/32',flush=True)
 print(side,'V',v,'W',w,'J',J,flush=True)
 print('W',s.limit(w,z,0),flush=True)
J=s.factor(Js[0]-Js[1]);print('J2tail',J,flush=True)
J1tail=-(708588*z**10-413343*z**9+88938*z**8-199746*z**7+545418*z**6-141408*z**5+35310*z**4+11010*z**3-4030*z**2+63*z-16)/(4*(z-1)**3*(z+1)*(3*z-1)*(3*z+1)*(9*z-1)**2*(9*z+1)**2)
assert s.factor(J-J1tail)==0
print('tail rational identity exact; P2=P1')

J2c=(2*x**6-14*x**5+27*x**4-2*x**3-32*x*x+7*x+22)/(72*x*x*(x-2)*(x-1)**2*(x+1))
E4c=(-2*x**6+5*x**5-9*x**4+11*x**3+14*x*x-7*x-22)/(288*x*x*(x-2)*(x-1)**2*(x+1))
assert s.factor(E4c+J2c/4+s.diff(1-x,x)/(32*(1-x)))==0
a=s.symbols('a',positive=True)
ratio=16*a*a*x/(4*a*a-x)**2
assert s.factor((x+36)/(32*x*(x-36))+s.diff(ratio.subs(a,3),x)/(32*ratio.subs(a,3)))==0
x0=16*a*a/(4*a*a+1)**2
assert s.cancel(ratio.subs(x,1)-x0/(1-x0))==0
# P2 complete equals P1 by D480 exact rational central reflection and tail identity.
# E1 integrated = +log(a_L(qc)/a_R(qc))/32; E4 surplus = -same.
Rad=(36+x)/(36-x)
assert s.factor(9/(2*x*x-2592)+s.diff(Rad,x)/(16*Rad))==0
print('Aligned exact J=-P and orthogonally polarized exact radius cancellation: PASS')
