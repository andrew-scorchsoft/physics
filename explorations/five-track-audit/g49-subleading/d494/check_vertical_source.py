import sympy as s
x,z,y,a,p,A,b=s.symbols('x z y a p A b')
D=(x-2)*(x-z)*(x-y)**2*(2-z)*(2-y)*(z-y)
C=lambda b:-4*b*b*(b-2)/(a*a*(a-b)*(a-2))
P=(a-x)**2*(a-2)*(a-z)*(a-y)**4
E=1/(y*y*(A-p)**2)-1/(p*p*(A-y)**2)
G=lambda b,E:s.factor(-(s.diff(C(b)*E*P,a)+2*s.diff(C(b)*E*P,A)).subs(A,a)/4)
G1=G(p,E); G2=G1.xreplace({a:p,p:a})
M=-(a-y)**2*(p-y)**2/(y*y*(a-p)**4)*(4*((a-2)*(p-z)+(p-2)*(a-z))*(a-x)*(p-x)+(p-2)*(p-z)*(a-x)**2+(a-2)*(a-z)*(p-x)**2)
N=G1+G2-M
Gv=[G(b,E) for b in [x,z,y]]
# Generic differential identity in full enlarged 3-coordinate space.
assert s.factor(s.diff(N,p)+sum(s.diff(g,b)-g*s.diff(D,b)/D for b,g in zip([x,z,y],Gv)))==0
assert s.factor(N.subs(p,y))==0 and s.factor(Gv[2].subs(p,y))==0
Ed=1/y**2*(1/(A-p)-1/(A-y))-(-1/p+1/y)/(A-y)**2
F=[G(b,Ed) for b in [x,z,y]]
assert all(s.factor(s.diff(f,p)-g)==0 for f,g in zip(F,Gv))
assert s.factor(N+sum(s.diff(f,b)-f*s.diff(D,b)/D for b,f in zip([x,z,y],F)))==0
f0=[s.factor(f.subs({a:4,p:5})/D) for f in F]; T=s.factor(N.subs({a:4,p:5})/D)
reflect=lambda f:f.xreplace({z:y,y:z})
U=[s.factor(f0[0]+reflect(f0[0])),s.factor(f0[1]+reflect(f0[2])),s.factor(f0[2]+reflect(f0[1]))]; H=s.factor(T+reflect(T))
assert s.factor(H+sum(s.diff(f,b) for f,b in zip(U,[x,z,y])))==0
assert s.factor((U[1]-U[2]).subs(y,z))==0
assert s.simplify(f0[0].subs({x:1,z:3+s.I,y:3-s.I}))==s.Rational(1,500)+27*s.I/2000
assert s.simplify(U[0].subs({x:1,z:3+s.I,y:3-s.I}))==s.Rational(1,250)
print('PASS generic infinitesimal/finite descent, attached co-moving zero and reflected endpoint',flush=True)
# Symmetric partial fractions via joint Laurent coefficients.
idx=[(0,1),(0,2),(x,1),(x,2),(2,1)]
def coeff(V,r,ym,zn):
 Q=s.cancel((y-r)**2*V); cy=s.factor(s.diff(Q,y,2+ym).subs(y,r)/s.factorial(2+ym)); Q=s.cancel((z-r)**2*cy);return s.factor(s.diff(Q,z,2+zn).subs(z,r)/s.factorial(2+zn))
def tensor(V):
 c={}
 for r,d in [(0,2),(x,2),(2,1)]:
  Q=s.cancel((z-r)**d*V)
  for m in range(1,d+1):
   q=s.factor(s.diff(Q,z,d-m).subs(z,r)/s.factorial(d-m))
   for t,e in [(0,2),(x,2),(2,1)]:
    v=s.cancel((y-t)**e*q)
    for n in range(1,e+1):c[r,m,t,n]=s.factor(s.diff(v,y,e-n).subs(y,t)/s.factorial(e-n))
 assert all(s.factor(c[r,m,t,n]-c[t,n,r,m])==0 for r,m in idx for t,n in idx)
 assert s.factor(sum(c[r,1,t,1] for r in [0,x,2] for t in [0,x,2]))==0
 return c
def finite(c):
 R=s.factor(-sum(c[r,2,t,1]/(r-t) for r in [0,x] for t in [0,x,2] if r!=t))
 return R,s.factor(-2*c[0,1,x,1]),s.factor(-2*c[0,1,2,1]),s.factor(-2*c[x,1,2,1])
ch,cx=tensor(H),tensor(U[0]); HF,XF=finite(ch),finite(cx)
print('Ux finite',XF,flush=True)
# Full circular contour: real-axis flux vanishes and infinity tail vanishes.
v=s.symbols('v',nonzero=True)
assert s.factor(s.limit(z*U[1].subs(y,v*z),z,s.oo))==0
C0=s.factor(sum(coeff(U[1],r,-1,0) for r in [0,x,2])-coeff(U[0],x,-1,0))
assert all(s.factor(h+s.diff(j,x))==0 for h,j in zip(HF[1:],XF[1:]))
assert s.factor(HF[0]+s.diff(XF[0],x)+XF[1]/x-XF[3]/(2-x)-C0)==0
assert s.factor(C0-(x-5)*(x-4)*(5*x**6-315*x**5+4618*x**4-27632*x**3+75680*x*x-94720*x+44800)/(20*x**3*(x-2)**5))==0
print('PASS exact circular moving-hole collar and endpoint identity',flush=True)
# Actual B.1 local Möbius germs M∘f_i and constant Laurent of full V pullback.
alpha,w=s.symbols('alpha w',nonzero=True)
Mob=lambda t:2*x*t/(2-x+x*t)
fs=[2*w/(2*alpha+w),(2*alpha+w)/(2*alpha-w),(w-2*alpha)/(2*w)]
g=[s.factor(Mob(f)) for f in fs]
rho=[s.factor(s.diff(g0,w).subs(w,0)) for g0 in g]
J=[s.factor(s.diff(g0,w,2).subs(w,0)/(2*r*r)) for g0,r in zip(g,rho)]
assert all(s.factor(g0-r-v*w/(1-j*v*w))==0 for g0,r,v,j in zip(g,[0,x,2],rho,J))
local=[]
for r,v,j in zip([0,x,2],rho,J):
 d=j*v; rp=s.diff(r,x)
 Am={0:1,-1:-j,-2:j*j}; Bm={0:rp,-1:-rp*j+s.diff(v,x)/v,-2:rp*j*j-s.diff(v,x)*d/v**2+s.diff(d,x)/v}
 local.append(s.factor(sum(coeff(U[1],r,-1,m)*Am[m]-coeff(U[0],r,-1,m)*Bm[m] for m in [-2,-1,0])))
Cg=s.factor(sum(local)); print('germ collar',Cg,flush=True)
assert s.factor(Cg+(36*x**5+2*x**4-2469*x**3+12040*x*x-22400*x+16000)/(10*x**3*(x-2)**4))==0
# D492 germ shift S_K; exact log cancellation, remaining finite scales and shape.
assert all(s.factor(ch[r,1,r,1]+s.diff(cx[r,1,r,1],x))==0 for r in [0,x,2])
Sdiff=-sum(ch[r,2,r,1]*j if r!=2 else 0 for r,j in zip([0,x,2],J))-sum(cx[r,1,r,1]*s.diff(v,x)/v for r,v in zip([0,x,2],rho))-s.diff(sum(cx[r,2,r,1]*j if r!=2 else 0 for r,j in zip([0,x,2],J)),x)
assert s.factor(Cg-C0-Sdiff)==0
print('PASS direct B.1 moving-germ Laurent and circular/germ finite shift match',flush=True)
# Second PCO move after the first is attached to the actual reflected Y.
r=s.symbols('r'); Ed2=1/y**2*(1/(A-p)-1/(A-r))-(-1/p+1/r)/(A-y)**2
assert s.factor(s.limit(G(x,Ed2)/D,a,y))==0
assert s.factor(s.limit(G(z,Ed2)/D,a,y))==0
assert s.factor(s.limit(G(y,Ed2)/D,a,y)+(p-r)/(p*r*(x-2)*(x-z)*(z-2)))==0
# Inherited local PCO averages, actual g_i from B.1.
mu0=s.factor(s.limit(1/g[0]-1/(rho[0]*w),w,0));mux=s.factor(1/g[1].subs(w,0));mu2=s.factor(sum(1/Mob(t) for t in [-1,s.Rational(1,2),2])/3)
assert s.factor(mu0-(x+2)/(4*x))==0 and s.factor(mux-1/x)==0 and s.factor(mu2-mu0)==0
K=lambda mu:(s.Rational(1,4)-mu)/((x-2)*(x-z)*(2-z))
res=[s.factor(s.residue(K(mu),z,b)) for b,mu in zip([0,x,2],[mu0,mux,mu2])]
assert res[0]==0 and s.factor(-sum(res)-1/(4*x*(2-x)))==0
print('PASS second attached PCO vertical and conditional actual B.1 R/NS boundary orbit means',flush=True)
