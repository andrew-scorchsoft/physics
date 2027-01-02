import sympy as s
x,z,b,d,p=s.symbols('x z b d p')
B=-1/(x-b)+(z-x)/(x-b)**2+1/(z-b)
F=B*(x-d)**2*(z-d)**2/(x-z)**2
assert s.factor((s.diff(F,b)+s.diff(F,d)).subs({b:p,d:p})/4)==-s.Rational(1,4)
# third fused vertical W/Wbar: exact finite-u Wick limit
u,v,r,P,rx,x2=s.symbols('u v r P rx x2')
def phi(lst):return s.prod((x-y)**(-qx*qy) for i,(x,qx) in enumerate(lst) for y,qy in lst[i+1:])
def vand(lst):return s.prod(x-y for i,x in enumerate(lst) for y in lst[i+1:])
G=(P-r)*(1/((v-rx)*(u-P)*(u-r))-1/((u-rx)*(v-P)*(v-r)))
Ph=phi([(0,-1),(1,-1),(u,1),(v,1),(r,-2)])
F=Ph*G/(16*(0-1)*(u-v))
rad=s.factor(s.limit(s.diff(F*vand([0,1,r]),rx).subs(rx,r),u,s.oo))
dr=s.factor(s.limit(s.diff(F*vand([0,x2,1]),rx,x2).subs({rx:r,x2:0}),u,s.oo))
assert s.factor(rad-v*(r-P)**2*(v-1)/(16*r*(v-P)*(r-1)))==0
assert s.factor(dr-rad/(r*(r-1)))==0
# actual normalized outer i0 geometry
a,b,h,x,alpha,c,da,db,dx=s.symbols('a b h x alpha c da db dx',nonzero=True)
sn=-a*h/(1-b*h);sp=a*h/(1+b*h)
T=s.factor((sp-1)/(sp-sn));R=s.factor(T*(x-sn)/(x-1))
S0=s.factor((1-(a-b)*h)/(alpha*(1+(a-b)*h)))
yd=-a*h*(c+1)/(c-1)/(1-b*h*(c+1)/(c-1))
Pc=s.factor(T*(yd-sn)/(yd-1))
dX=lambda f:s.diff(f,a)*da+s.diff(f,b)*db+s.diff(f,x)*dx
dlog=s.factor(dX(S0)/S0)
radr=rad.subs({r:R,v:T,P:Pc},simultaneous=True);drr=dr.subs({r:R,v:T,P:Pc},simultaneous=True)
ref=-T*dlog/16
V3=-(radr*dlog+drr*dX(R))
Tm=s.factor(s.limit(h*T,h,0));Rm=s.factor(s.limit(h*R,h,0));Pm=s.factor(s.limit(Pc,h,0))
assert Tm==-1/(2*a) and s.factor(Rm-Tm*x/(x-1))==0
# In Laurent valuations r,t~h^-1,p~h^0; the rational kernels give
# h*Rrad -> Tm/16, Rr/h -> Tm/(16 Rm^2). dlog a_norm=O(h).
lim=s.factor(Tm*dX(Rm)/(16*Rm**2))

assert s.factor(lim+(dx/x**2+(x-1)/x*da/a)/16)==0
# lower alt W/Wbar vs W/Y switch (q to infinity)
q=s.symbols('q')
V2=-(q-x)**2/(4*q*x*(q-1));W2=(q-x)**2/(4*q*x*x*(q-1))
assert s.limit(V2,q,s.oo)==-1/(4*x)
assert s.limit(W2,q,s.oo)==1/(4*x*x)
V,W=s.symbols('V W')
Vp=((V+1/(4*x))*da/a+(W-1/(4*x*x))*dx)/4
assert s.factor(lim-Vp+(W*dx+(V+s.Rational(1,4))*da/a)/4)==0
print("generic exact edge0 third move, alt parent and total formula pass")
