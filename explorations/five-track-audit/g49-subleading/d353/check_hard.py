"""D353. Hard comparison: hard rows minus reduced integral, source table, exact
countermodels, and the size of anything supported at fixed separation. About a second."""
import sympy as s, numpy as np
from math import pi
from sympy import Rational as R, gamma
k=s.Symbol('kappa',positive=True)            # kappa=4 pi^(3/2), h=t H/kappa
m=lambda n:gamma(n+2)/gamma(n+R(3,2))
def mom(n,p,d):                              # <r^p H^d>/m_n, H=Z/r, r^{2n+2}e^{-r^2}, Z~Gamma(3)
    return s.simplify(gamma(R(2*n+3+p-d,2))/gamma(R(2*n+3,2))*gamma(3+d)/2/m(n))
rad=[mom(n,1,0) for n in range(3)]; H=[mom(n,0,1)/k for n in range(3)]
assert rad==[1,1,1] and [x*k for x in H]==[3,R(3,2),1]
D2=lambda v:s.factor(s.expand(v[2]-2*v[1]+v[0])); st=lambda v:s.factor(s.expand(3*v[2]-4*v[1]+v[0])/3)
# F_n(N): physical relative half-order coefficient/m_n with 2n bottom photons and N bottom scalars.
# y_n: the reduced integral. They must NOT be identified at N=0 (withdrawn error of the first draft).
f=s.IndexedBase('F'); Y=s.symbols('y0:3'); C0,B0=s.symbols('c b')
def vdef(F,n,cc=0,bb=0):                     # D347 TRANSFER section 4: u_n - sum of 6+n increments
    N0=2-n; return s.expand((F(n,8)-Y[n]-8*bb)-sum(F(n,N0+j+1)-F(n,N0+j)-cc for j in range(6+n)))
three=s.expand(sum(w*vdef(lambda a,b:f[a,b],n,C0,B0) for n,w in ((0,1),(1,-2),(2,1))))
assert s.expand(three-((f[0,2]-Y[0])-2*(f[1,1]-Y[1])+(f[2,0]-Y[2])))==0
print("Delta^2 v =",three,"(hard rows minus reduced integral)")
xx=s.Symbol('x4'); four=[vdef(lambda n,N:Y[n]+(xx if (n==2 and N==0) else 0),n) for n in range(3)]
assert four==[0,0,xx]; print("term in the four-photon row only: v =",four)
rad0=[vdef(lambda n,N:Y[n]+8*B0+(N-8)*C0,n,C0,B0) for n in range(3)]; assert rad0==[0,0,0]
bp,cp=s.symbols("b_h c_h"); hv=[vdef(lambda n,N:Y[n]+(8*bp+(N-8)*cp)*H[n],n) for n in range(3)]
print("h factors: v =",hv); assert s.simplify(D2(hv)-(8*bp-5*cp)/k)==0 and st(hv)==0
# single-leg multipliers: legs of the hard rows (top scalar, bottom scalar, top photon, bottom photon)
rows=[(1,1,0,0),(0,1,2,0),(0,0,2,2)]
def single(TS,BS,TP,BP,W): return [(a*TS+b*BS+c*TP+(d-2*n)*BP)*W[n] for n,(a,b,c,d) in enumerate(rows)]
cB,b,hB,hd,c1,x,z,X=s.symbols("c_B b c_Bh b_h c_h x z X")
# eight-bulk-leg Ward rows: top+7 bottom=8 dilatino; 2 top photons+... give photon difference 4(dilatino-bottom)
r=[v-8*b+(6+n)*cB for n,v in enumerate(single(8*b-7*cB,cB,4*b-4*cB,0,rad))]
hh=single(8*hd-7*hB,hB,4*hd-4*hB,0,H)
print("radial legs with Ward rows: v =",[s.expand(q) for q in r]," h-linear legs: D2v =",D2(hh)," stationary =",st(hh))
assert [s.expand(q) for q in r]==[0,0,0] and s.simplify(D2(hh)-(8*hd-5*hB)/k)==0 and st(hh)==0
via=lambda G:[vdef(lambda a,b:Y[a]+G(a,b),n) for n in range(3)]
models={"closed-closed contact":(lambda n,N:x*R(N*(N-1),2),x),"photon-closed contact":(lambda n,N:2*n*N*z,-4*z),
        "common factor 1+c_h h on closed legs":(lambda n,N:N*c1*H[n],3*c1/k)}
for name,(G,want) in models.items():
    # impose both protected zeros F_0(2)=F_1(1)=0 by choosing y0,y1 (regular radial A,B,C terms)
    y0,y1=-G(0,2),-G(1,1); y2=2*y1-y0; tot=s.simplify(y2+G(2,0))   # physical four-photon row
    assert s.simplify(D2(via(G))-want)==0 and s.simplify(tot-want)==0
    print(f"{name}: passes both protected zeros and the linear Ward identity, D2v = {want}")
# photon rescaling J->(1+s h)J on all photons is already in y_n: second difference -2s/kappa = (3I_q-2I_J)/(3kappa)
sg=s.Symbol('s'); assert s.simplify(D2([2*n*sg*H[n] for n in range(3)])+2*sg/k)==0
# exterior: change the density only at h>delta by a smooth bounded factor; measure the power of t
K=4*pi**1.5; xg,wg=np.polynomial.legendre.leggauss(200)
def tail(n,t,delta=1.):                      # int r^{5+2n}e^{-r^2} int H^2 e^{-Hr} bump(tH/K); exact in Z=Hr
    lr=np.linspace(np.log(1e-9),np.log(7),4000); rr=np.exp(lr); hs=delta*(1+(xg+1)/2*4); w=wg*2*delta
    HH=hs*K/t; bump=np.sin(pi*(hs-delta)/(4*delta))**4
    val=(rr[:,None]**(5+2*n)*np.exp(-rr[:,None]**2-HH*rr[:,None])*rr[:,None]*HH**2*(K/t)*bump*w).sum()*(lr[1]-lr[0])
    return val
for n in range(3):
    t=np.array([1e-3,5e-4]); a=[tail(n,q) for q in t]; p=np.log(a[0]/a[1])/np.log(2)
    print(f"n={n}: anything at fixed h>1 is t^{p:.4f}, expected t^{3+2*n}"); assert abs(p-(3+2*n))<2e-2
# D352 control g h^3/(h^2+g)^2: invisible at fixed h and at h=0, yet an INNER order-t term. It is excluded
# only by regularity of the inner coefficient, never by the exterior count.
u,wu=np.polynomial.laguerre.laggauss(120); lr=np.linspace(-20,2,3000)
unit=1.
def y(n):
    rr=np.exp(lr); Z=u[None,:]; Hh=Z/rr[:,None]/unit
    val=(2*rr[:,None]**(2*n+3)*np.exp(-rr[:,None]**2)*Z**2/2*wu*Hh**3/(1+Hh**2)**2).sum()*(lr[1]-lr[0])
    return val/float(gamma(n+2))
c=y(2)-2*y(1)+y(0); print("D352 nonuniform control curvature, h=tH:",c); assert abs(c-0.0154078331)<1e-6
unit=K; c=y(2)-2*y(1)+y(0); print("same control, h=tH/kappa:",c); assert abs(c-0.005598)<2e-6
# order-t coefficient for the exact two-tube factor of D351 HARD at unequal stubs, against 3A_1 Gamma(n+1)/kappa
def tube(h,T):                               # 2T^2 int_0^{1/T} v e^{-hv/4} dv
    q=h/(4*T); return np.where(q<1e-3,1-2*q/3+q*q/4,2*(1-(1+q)*np.exp(-q))/np.where(q<1e-3,1,q)**2)
def J(n,t,fn):
    rr=np.exp(np.linspace(-20,2,3000)); hh=t*u[None,:]/rr[:,None]/K
    return (rr[:,None]**(2*n+3)*np.exp(-rr[:,None]**2)*u**2*wu*fn(hh)).sum()*22/2999
pair=lambda h:tube(h,2)*tube(h,3); A1=-(2/3)*(1/8+1/12)
for n in range(3):
    ts=np.geomspace(.01,.15,14); vals=[J(n,q,pair) for q in ts]; ex=3*A1*float(gamma(n+1))/K
    fit=np.linalg.lstsq(np.array([[q**j for j in range(6)]+([q**3*np.log(q)] if n==0 else []) for q in ts]),vals,rcond=None)[0][1]
    print(f"two tubes, stubs 2 and 3, n={n}: order-t coefficient {fit:.8f}, exact {ex:.8f}"); assert abs(fit/ex-1)<1e-4
# h log h in the inner density also has fixed-h powers 3,5,7, but gives t log t curvature: slope 1/kappa per unit B
def curv(t): return sum(w*J(n,t,lambda h:h*np.log(np.where(h>0,h,1)))/float(gamma(n+2)) for n,w in ((0,1),(1,-2),(2,1)))/t
sl=(curv(1e-3)-curv(1e-4))/np.log(10); print("h log h control: d(curvature/t)/dlog t =",sl,"expected",1/K); assert abs(sl*K-1)<1e-4
