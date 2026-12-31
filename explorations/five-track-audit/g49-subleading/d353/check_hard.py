"""D353. Hard comparison: reduction to three added-scalar increments, source table, exact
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
# F_n(N): relative half-order coefficient/m_n of the all-bottom multiplier with N closed bottom legs.
# Hard rows sit at N=2-n; the eight-dilatino row at N=0 is y_n+8b, moved to N=8 by 6+n steps.
f=s.IndexedBase('F')
def v21(n):                                  # original definition: u_n - sum of 6+n increments
    N0=2-n; return (f[n,8]-f[n,0])-sum(f[n,N0+j+1]-f[n,N0+j] for j in range(6+n))
assert all(s.expand(v21(n)-(f[n,2-n]-f[n,0]))==0 for n in range(3))
three=s.expand(sum(c*v21(n) for n,c in ((0,1),(1,-2),(2,1))))
assert three==f[0,2]-f[0,0]-2*f[1,1]+2*f[1,0]; print("Delta^2 v =",three)
# single-leg multipliers: legs of the hard rows (top scalar, bottom scalar, top photon, bottom photon)
rows=[(1,1,0,0),(0,1,2,0),(0,0,2,2)]
def single(TS,BS,TP,BP,W): return [(a*TS+b*BS+c*TP+(d-2*n)*BP)*W[n] for n,(a,b,c,d) in enumerate(rows)]
cB,b,hB,hd,c1,x,z,X=s.symbols("c_B b c_Bh b_h c_h x z X")
# eight-bulk-leg Ward rows: top+7 bottom=8 dilatino; 2 top photons+... give photon difference 4(dilatino-bottom)
r=[v-8*b+(6+n)*cB for n,v in enumerate(single(8*b-7*cB,cB,4*b-4*cB,0,rad))]
hh=single(8*hd-7*hB,hB,4*hd-4*hB,0,H)
print("radial legs with Ward rows: v =",[s.expand(q) for q in r]," h-linear legs: D2v =",D2(hh)," stationary =",st(hh))
assert [s.expand(q) for q in r]==[0,0,0] and s.simplify(D2(hh)-(8*hd-5*hB)/k)==0 and st(hh)==0
via=lambda G:[s.expand(G(n,2-n)-G(n,0)) for n in range(3)]
models={"closed-closed contact":(lambda n,N:x*R(N*(N-1),2),x),"photon-closed contact":(lambda n,N:2*n*N*z,-4*z),
        "common factor 1+c_h h on closed legs":(lambda n,N:N*c1*H[n],3*c1/k)}
for name,(G,want) in models.items():
    # impose both protected zeros F_0(2)=F_1(1)=0 by choosing y0,y1 (regular radial A,B,C terms)
    y0,y1=-G(0,2),-G(1,1); y2=2*y1-y0; tot=s.simplify(y2+G(2,0))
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
def y(n):
    rr=np.exp(lr); Z=u[None,:]; Hh=Z/rr[:,None]
    val=(2*rr[:,None]**(2*n+3)*np.exp(-rr[:,None]**2)*Z**2/2*wu*Hh**3/(1+Hh**2)**2).sum()*(lr[1]-lr[0])
    return val/float(gamma(n+2))
c=y(2)-2*y(1)+y(0); print("D352 nonuniform control curvature",c); assert abs(c-0.0154078331)<1e-6
