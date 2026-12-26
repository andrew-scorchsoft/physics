"""Analytic bounds. Lambda = K*(alpha-beta)*Int dt d3x (Drho)^2, K = 8 pi^2 G^2/c^3 (SI, from (8piG)^2(alpha-beta)/8)."""
import numpy as np
from scipy.special import jv, iv, spherical_jn, sici
from scipy.optimize import brentq
from scipy.integrate import quad
G=6.67430e-11;c=299792458.;h=6.62607015e-34;hb=h/2/np.pi;u=1.66053907e-27;me=9.1093837e-31;eps0=8.8541878128e-12
K=8*np.pi**2*G**2/c**3
L=0.983;d=133e-9;lamL=266e-9;mNa=22.98977*u
P=(62e-3,15.2e-3,68e-3);w=(620e-6,575e-6,575e-6)
def Bn(n,n0,phi,xi,classical=False):
    zc=phi*np.pi*xi if classical else phi*np.sin(np.pi*xi); zi=n0/2 if classical else n0/2*np.cos(np.pi*xi)
    # series form safe for either sign: ((zc-zi)/(zc+zi))^{n/2} J_n(sgn sqrt(zc^2-zi^2)) = (zc-zi)^n sum (-1)^k (zc^2-zi^2)^k/(4^k k!(n+k)!) /2^n
    from math import factorial as f
    n_=abs(n); s=zc-zi if n>=0 else -(zc+zi); q=zc**2-zi**2
    t=sum((-1)**k*q**k/(4.**k*f(k)*f(n_+k)) for k in range(40))
    return np.exp(-n0/2)*(s/2)**n_*t
def grat(M,v,P2=None,cl=False):
    m=M*1e3*u; sig=(0.537*M-1.5)*1e-20; pol=4*np.pi*eps0*4.5e-30*(m/mNa)
    pp=(P[0],P[1] if P2 is None else P2,P[2])
    n0=[8*sig*p*lamL/(np.sqrt(2*np.pi)*h*c*wy*v) for p,wy in zip(pp,w)]
    ph=[-np.sqrt(8/np.pi)*pol*p/(hb*c*eps0*wy*v) for p,wy in zip(pp,w)]
    xi=L/(m*v*d*d/h)
    S0=Bn(0,n0[0],0,0)*Bn(0,n0[1],ph[1],0)*Bn(0,n0[2],0,0)
    S1=Bn(-1,n0[0],0,0)*Bn(2,n0[1],ph[1],xi,cl)*Bn(1,n0[2],0,0)
    return S0,S1
def grid(sv=10.,flat=(143.,197.),nm=61,nv=61):
    M=np.linspace(*flat,nm); wM=1+ (M-170)*(2.0/ (np.mean((M-170)**2)))  # tilt so mean=172
    v=np.linspace(160-4*sv,160+4*sv,nv); wv=np.exp(-(v-160)**2/2/sv**2)
    MM,VV=np.meshgrid(M,v,indexing='ij'); return MM,VV,np.outer(wM,wv)
if __name__=='__main__':
    m=172e3*u; v=160.; 
    lam=h/m/v; S=lam*L/d; T=2*L/v
    print(f"lambda={lam:.3e} L/LT={L*lam/d**2:.3f} max separation={S*1e9:.1f} nm, 2L/v={T*1e3:.2f} ms, N={m/mNa:.0f}")
    R=lambda M:(3*M*1e3*u/980/4/np.pi)**(1/3); print("R=%.3f nm"%(R(172)*1e9))
    def J(M,v,case,a=3e-15):  # Int dt d3x (Drho)^2, separation uniform in (0,S), total time 2L/v
        m=M*1e3*u;S=h*L/(m*v*d);T=2*L/v;Rc=R(M)
        if case=='a': return 2*T*m*mNa/(4/3*np.pi*a**3)*(1-0.75*a/S)
        if case=='b': return 2*T*m*m/(4/3*np.pi*Rc**3)*(1-0.75*Rc/S)
        if case=='c0':return 2*T*m*m/(4/3*np.pi*Rc**3)*(1-2*Rc/S)   # simple Cauchy-Schwarz, drops s<2R
        if case=='c': # exact infimum: slices of chord 2q, min=2T m^2/Int d2r 2qS/(S-q)
            q,wq=np.polynomial.legendre.leggauss(24);q=(q+1)/2;wq=wq/2;I=sum(wi*Rc*4*np.pi*(qi*Rc)**2*S/(S-qi*Rc) for qi,wi in zip(q,wq)); return 2*T*m*m/I
    MM,VV,W=grid(); S0,S1=grat(MM,VV); C0,C1=grat(MM,VV,cl=True)
    V0=2*abs((W*S1).sum())/(W*S0).sum()
    print("model visibility quantum %.3f classical %.3f ; x0.78 = %.3f"%(V0,2*abs((W*C1).sum())/(W*C0).sum(),.78*V0))
    # tau_e -> contrast
    tau=2.84e15;sq=hb/10e-9
    def lamMMM(M,v):
        m=M*1e3*u;Rc=R(M);x=d*sq/hb*L*h/(m*v*d*d)
        I=quad(lambda z:np.exp(-z*z/2)*spherical_jn(1,Rc*sq/hb*z)**2*(1-sici(x*z)[0]/(x*z)),1e-9,9)[0]
        return 2*np.sqrt(2/np.pi)*(3*hb*m/(Rc*sq*me))**2*L/v/tau*I
    print("MMM Lambda at centre",lamMMM(172,160.))
    LM=np.vectorize(lamMMM)(MM[::3,::3],VV[::3,::3]);w3=(W*S1)[::3,::3]; r95=(w3*np.exp(-LM)).sum()/w3.sum()
    print("averaged contrast factor from tau_m (5%% quantile): %.3f -> Lambda=%.3f"%(r95,-np.log(r95)))
    Om,H0=0.3065,67.9e3/3.0856775814913673e22
    F=2*quad(lambda a:1/np.sqrt(Om/a**3+1-Om),0,1)[0]; print("cosmology factor F=2H0 Int a dt = %.3f"%F)
    Dmax={}
    for n,O in (('uniform',7.5e-10),('loguniform',2.6e-10),('O4a uniform',1.0e-9)):
        Dmax[n]=12*np.pi**2*O*(H0/(2*np.pi*25))**3; print(f"Dmax {n}: {Dmax[n]:.2e}  with cosmic history: {Dmax[n]/F:.2e}")
    for lab,Cmin in (('0.78 factor',.78),('tau_m 95%',r95)):
        print('---- contrast floor',lab)
        for case in 'a','b','c0','c':
            if case=='c': 
                g=J(MM,VV,case); ww=W*S1
            else: g=J(MM,VV,case); ww=W*S1
            f=lambda lx:(ww*np.exp(-K*np.exp(lx)*g)).sum()/ww.sum()-Cmin
            X=np.exp(brentq(f,np.log(1e-3/K/g.mean()),np.log(10/K/g.mean())))   # max alpha-beta
            X0=-np.log(Cmin)/(K*float(J(172.,160.,case)))
            Dm=2/3/X
            print(f"{case:3s} J={float(J(172.,160.,case)):.3e} max(a-b)={X:.3e} (no averaging {X0:.3e}) Dmin(2/3)={Dm:.2e} Dmin(3/4)={.75/X:.2e} "
                  f"max/min uniform={Dmax['uniform']/Dm:.2e} logU={Dmax['loguniform']/Dm:.2e} | with F: {Dmax['uniform']/F/Dm:.2e}")
    for name,D in Dmax.items():
        print(name,"least Lambda predicted at Dmax: ",{k:f"{K*float(J(172.,160.,k))*2/3/D:.3g}" for k in ('a','b','c')})
    # alternatives
    a=3.86e-15; print("a: radius 3.86 fm multiplies Dmin by",(3/3.86)**3)
    for sv in (4.25,10):
        MM,VV,W=grid(sv);S0,S1=grat(MM,VV);g=J(MM,VV,'b');ww=W*S1
        f=lambda lx:(ww*np.exp(-K*np.exp(lx)*g)).sum()/ww.sum()-.78
        print("sigma_v",sv,"Dmin b",2/3/np.exp(brentq(f,np.log(1e-3/K/g.mean()),np.log(10/K/g.mean()))))
    # wavepacket-smeared reading (V=S^3)
    print("smeared V=S^3:",2/3*K*2*T*m*m/S**3/.248, " V=d^3:",2/3*K*2*T*m*m/d**3/.248)
