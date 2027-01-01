"""Exact checks of the selected free common-DD component, plus constant-source
quadratic and auxiliary matching identities. Not the complete string amplitude."""
import sympy as s
import mpmath as mp
pi=s.pi
e,v,d=s.symbols('e v d', positive=True)
# Cross DD integral: direct and conjugate image on the common punctured half-plane.
a,r=s.symbols('a r',positive=True)
# integral over removed image disk
assert s.simplify(s.diff(pi*e**2/(a*a-e*e)**2,e)
                  -2*pi*e*(a*a+e*e)/(a*a-e*e)**3)==0
# real strip reflected contribution
strip=pi/4*((v-d)**-2-(v+d)**-2)
alpha,beta=s.symbols('alpha beta',positive=True)
sub=-pi*e**2/(4*v*v-e*e)**2-strip
assert s.factor(sub.subs({e:alpha*v,d:beta*v})+
    pi/v**2*(alpha**2/(4-alpha**2)**2+beta/(1-beta**2)**2))==0
# radial band chops the same plane differently
tminus,tplus=(1-e)**2,(1+e)**2
rad=pi*(tminus/(1-tminus)**2+tplus/(tplus-1)**2)
assert s.series(rad,e,0,3).removeO()==pi/(2*e**2)-pi/8+pi*e**2/32
assert s.simplify(pi*(s.exp(-2*e)/(1-s.exp(-2*e))**2+s.exp(2*e)/(s.exp(2*e)-1)**2)-pi/(2*s.sinh(e)**2))==0
assert s.limit(pi/(2*s.sinh(e)**2)-pi/(2*e**2),e,0)==-pi/6
# self Wick product removed by same collision hole, DD first product
selfloss=pi/(8*v*v)*(v/s.sqrt(v*v-e*e)-1)
assert s.simplify(s.diff(selfloss,e)-pi*e/(8*v*(v*v-e*e)**s.Rational(3,2)))==0
eta=s.symbols('eta',positive=True)
assert s.limit(2*s.cot(eta)-2/eta,eta,0)==0
# outer self term cut can give a finite artefact independent of angular collar
L=s.symbols('L',positive=True)
semicircle=2*s.sqrt(L*L-d*d)/d+2*s.asin(d/L)-pi
assert s.limit(semicircle-2*L/d,d,0)==-pi
# Numerical circular-hole image loss and strip check independently (one-dimensional radial integrals).
mp.mp.dps=35
vv,ee,dd=mp.mpf('.7'),mp.mpf('.13'),mp.mpf('.09')
image_num=mp.quad(lambda rr:rr*mp.quad(lambda ph:(4*vv*vv+rr*rr+4*vv*rr*mp.cos(ph))**-2,[0,2*mp.pi]),[0,ee])
image_exact=mp.pi*ee**2/(4*vv**2-ee**2)**2
assert abs(image_num-image_exact)<mp.mpf('1e-29')
strip_num=mp.quad(lambda y:mp.pi/(2*(vv-y)**3),[-dd,dd])
strip_exact=mp.pi/4*((vv-dd)**-2-(vv+dd)**-2)
assert abs(strip_num-strip_exact)<mp.mpf('1e-30')
# Exact constant-background mass Hessian (fixed M, fixed Einstein displacement).
y,h0,R,x=s.symbols('y h0 R x',positive=True)
h=h0/s.sqrt(y)
F=s.exp(-h*R)
D=lambda f:y*s.diff(f,y)
Delta=lambda f:y*y*(s.diff(f,x,2)+s.diff(f,y,2))
assert s.simplify(Delta(h*R)-3*h*R/4)==0
assert s.simplify(Delta(F)/F-(h*R)**2/4+3*h*R/4)==0
Q=s.exp(2*pi*s.I*x-2*pi*y)
assert s.simplify(Delta(Q*F)/(Q*F)-((h*R)**2-3*h*R)/4+2*pi*y*h*R)==0
# Connection: U−i acting V and V+i acting U both yield scalar Δ.
U=lambda f:y*(s.diff(f,x)+s.I*s.diff(f,y))
V=lambda f:y*(s.diff(f,x)-s.I*s.diff(f,y))
assert s.simplify((U(V(F))-s.I*V(F))-Delta(F))==0
assert s.simplify((V(U(F))+s.I*U(F))-Delta(F))==0
# Test two independent source transformations of a massless light state and massive block.
u,vv2,ha,hb,c1,c2,c3,c4=s.symbols('u vv2 ha hb c1 c2 c3 c4')
K_H=s.diag(ha,hb)
P=K_H.inv()
r_u=s.Matrix([c1,c2]);r_v=s.Matrix([c3,c4])
T=s.eye(3)
T[1,0]=u*c1+vv2*c3
T[2,0]=u*c2+vv2*c4
K=T.T*s.diag(0,ha,hb)*T
eff=K[0,0]-(K[0,1:]*P*K[1:,0])[0]
assert s.simplify(eff)==0
assert s.simplify(s.diff(K[0,0],u,vv2)-(r_u.T*K_H*P*K_H*r_v+r_v.T*K_H*P*K_H*r_u)[0])==0
# Gaussian auxiliary exact W² and two-source derivative.
C,d0,Cu,Cv,J_u,J_v,J_uv,d_u,d_v=s.symbols('C d0 Cu Cv J_u J_v J_uv d_u d_v')
c=C+Cu*u+Cv*vv2
j0=J_u*u+J_v*vv2+J_uv*u*vv2
dcoeff=d0+d_u*u+d_v*vv2
expr=-(j0+R*dcoeff)**2/c
subs0={u:0,vv2:0,R:0}
actual=s.diff(expr,u,vv2,R).subs(subs0)
expected=-2*(d0/C*J_uv+(d_u/C-d0*Cu/C**2)*J_v+(d_v/C-d0*Cv/C**2)*J_u)
assert s.simplify(actual-expected)==0
print('DD cross/direct radial/circular/shared collar and self cut checks passed')
print('constant fixed-M Hessian, connected source and Gaussian auxiliary ledger passed')
# Orthogonal trace/traceless projected NS state pair and source products.
O=s.Matrix([[2,s.sqrt(6)],[s.sqrt(6),-2]])/s.sqrt(10)
assert s.simplify(O*O.T)==s.eye(2)
A=s.Matrix([s.I/s.sqrt(8),s.I*6/(s.sqrt(8)*s.sqrt(6))])
p=s.symbols('p',nonzero=True)
B=s.Matrix([-1/(4*p*p),0])
AT,AP=O*A;BT,BP=O*B
assert s.simplify(AT*BT/A[0]/B[0])==s.Rational(8,5)
assert s.simplify(AP*BP/A[0]/B[0])==-s.Rational(3,5)
assert s.simplify((O*s.Matrix([2,s.sqrt(6)]))[1])==0
# Independent symbolic OSFT highest-picture ghost curvature.
aa,bb,z,J=s.symbols('aa bb z J'); f=s.symbols('f0:5')
F=sum(f[i]*z**i for i in range(5))
H=F*(J-2/(p-z))
Pp=lambda b,a:-s.Rational(1,4)*(s.diff(H,z).subs(z,b)/(b-a)-2*H.subs(z,b)/(b-a)**2)
curv=s.factor(s.diff(Pp(bb,aa)-Pp(aa,bb),aa,bb))
den=(p-aa)**3*(p-bb)**3
assert s.simplify(curv+F.subs(z,p)*(aa-bb)/den)==0
h1,h2=s.symbols('h1 h2')
H=h1/(p-z)+h2/(p-z)**2
Pt=lambda b,a:s.Rational(1,4)*(s.diff(H,z).subs(z,b)/(b-a)-2*H.subs(z,b)/(b-a)**2)
curv=s.factor(s.diff(Pt(bb,aa)-Pt(aa,bb),aa,bb))
D=-2*(aa-bb)/den
assert s.factor(curv-(h1*D-h2*s.diff(D,p))/4)==0
print('traceless neutral massive projector and independent compact ghost-curvature checks passed')
# Explicit two PCO sections of actual single-scalar disk, same radial order.
theta,t,nd,DD=s.symbols('theta t nd DD',positive=True)
fc=(DD-nd*s.cos(theta))/s.sin(theta)**2
fw=nd*s.cos(theta)
pr=DD*s.cot(theta)-nd/s.sin(theta)+nd*s.sin(theta)
assert s.trigsimp(s.diff(pr,theta)-(fw-fc))==0
c_t=s.factor((DD+nd*(1-t*t)/(1+t*t))/(4*t*t/(1+t*t)**2)*2/(1+t*t))
w_t=-2*nd*(1-t*t)/(1+t*t)**2
assert s.factor(c_t-(DD+nd+(DD-nd)*t*t)/(2*t*t))==0
assert s.simplify(c_t.subs({DD:6,nd:2})-4/t**2-2)==0
assert s.limit(w_t.subs(nd,2),t,0)==-4
# Exact open seam Cayley: its Cayley-coordinate ratio is linear in q.
q,a,al=s.symbols('q a al',positive=True)
Z=(s.I*a*q-2*al)/(s.I*a*q+2*al)
assert s.factor((1+Z)/(s.I*(1-Z))-a*q/(2*al))==0
gs,kappa,b=s.symbols('gs kappa b',positive=True)
assert s.simplify((gs/(8*s.sqrt(8))*a*b/2*(-4)).subs(gs,2*kappa/pi)
                  +kappa*a*b/(2*pi*s.sqrt(8)))==0
print('exact reflection-averaged one-W PCO seam / vertical primitive checks passed')
