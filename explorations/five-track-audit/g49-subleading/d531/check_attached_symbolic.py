import sympy as S
A,a,p,x,z,y,dy,dD,dp,da=S.symbols('A a p x z y dy dD dp da')
def G(a,p,dp):
 C=p*p*dy/(a*a*(a-p))+y*p*(y-p)*dD/(a*(a-y)*(a-p))-y*y*dp/(a*a*(a-y))
 E=1/(y*y*(A-p)**2)-1/(p*p*(A-y)**2)
 P=(a-x)**2*(a-z)*(a-y)**4
 return S.factor(-((S.diff(C*P,a)*E+2*C*P*S.diff(E,A)).subs(A,a))/4)
M=(dy-y*dD)*(a-y)**2*(p-y)**2/(4*y*y*(a-p)**4)*(4*((p-z)+(a-z))*(a-x)*(p-x)+(p-z)*(a-x)**2+(a-z)*(p-x)**2)
H=G(a,p,dp)+G(p,a,da)-M # G swapped differentiates p symbol (intrinsic local position), fine
D=(x-z)*(x-y)**2*(z-y)
for vel in (dy,dD,da):
 h=H.subs(dp,dy).expand().coeff(vel)
 v=S.factor(S.limit(S.cancel(h/D),p,y));print(vel,v,flush=True)
# Actual composed B.1 seam, exact whole attached left tail and projected finite values.
r,alpha,w=S.symbols('r alpha w',positive=True)
TL=4*r/(1+r)**2
T=lambda v:1-(1-r)/((1+r)*v)
f3=lambda w:(w-2*alpha)/(2*w)
g=S.factor(T(f3(w)));rho=(1-r)/(alpha*(1+r));B=1/(2*alpha)
assert S.simplify(g-(1+rho*w/(1-B*w)))==0
z0,x0=S.symbols('z0 x0');assert S.simplify((S.diff(g,w).subs(w,z0)*S.diff(g,w).subs(w,x0))/(g.subs(w,z0)-g.subs(w,x0))-rho/((z0-x0)*(1-B*z0)*(1-B*x0)))==0
rad0=4*r/(alpha*(1-r*r));rad1=4*r*(1-r)/(alpha*(1+r)**3)
a1=1;a2=1-TL
left1=S.factor(rho/a1*(S.diff(rad0,r)/rad0-S.diff(a1,r)/a1))
left2=S.factor(rho/a2*(S.diff(rad1,r)/rad1-S.diff(a2,r)/a2))
assert S.simplify(left1-(1/r-2/(1+r)**2)/alpha)==0
assert S.simplify(left2-(1/r+2/(1-r)**2)/alpha)==0
rr=S.Symbol('r0',positive=True)
assert S.simplify(S.integrate(left1-1/(alpha*r),(r,0,rr))+2*rr/(alpha*(1+rr)))==0
assert S.simplify(S.integrate(left2-1/(alpha*r),(r,0,rr))-2*rr/(alpha*(1-rr)))==0
print('actual attached NS tail exact projected finite terms PASS')
# Independent Taylor-series evaluation of M, entire contour integral, no numerical oscillator fit.
import mpmath as mp
mp.mp.dps=60
def mseries(alpha,R):
    B=t=1/(2*mp.mpf(alpha));R=mp.mpf(R)
    def A(n,e):return ((1-B*e)**(-n-1)-1)/(B*(n+1))
    return mp.pi*1j*(A(0,-t)+A(0,t))/4+mp.fsum(B**n*(1j*R)**n*(A(n,-t)-A(n,t))/(2*n) for n in range(1,160,2))
v=mseries(3,'.4'); ref=mp.mpf('-.00383397645775663581563204448688290463317324487')
assert abs(v-1j*ref)<mp.mpf('1e-45')
print('independent full K moment M=',mp.nstr(v,50))
