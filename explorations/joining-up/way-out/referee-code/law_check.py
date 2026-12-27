"""Referee's checks of section 3 and of the flat law's drag.  No shared code."""
import numpy as np, mpmath as mp
from scipy.integrate import quad
rng=np.random.default_rng(11)
def g(p,kap=1.,tau=1.):                       # p=(w,k) complex with Im in the forward cone (or its edge)
    p2=(p[...,1:]**2).sum(-1)-p[...,0]**2; h=kap/(kap+np.sqrt(p2)); x=1j*p[...,0]*tau
    return h**6*(1+6*(1-h)+21*(1-h)**2)*(1-5*x)/(1-x)**5
print("1. CAUCHY TEST on random lines p0+z b, b future timelike or null: int g/(z+i) dz = 0 and int g/(z-i) dz = 2 pi i g(p0+ib)")
worst=[0,0]
th=np.linspace(-np.pi/2,np.pi/2,400003)[1:-1]; zz=np.tan(th); jac=1/np.cos(th)**2*(th[1]-th[0])
for i in range(60):
    b=rng.normal(size=4); n=np.linalg.norm(b[1:]); b[0]=n*(1 if i%3==0 else 1+rng.exponential()); p0=rng.normal(size=4)*2
    P=p0+zz[:,None]*b+1e-9j*b; v=g(P); I1=(v/(zz+1j)*jac).sum(); I2=(v/(zz-1j)*jac).sum(); ex=2j*np.pi*g(p0+1j*b)
    worst=[max(worst[0],abs(I1)),max(worst[1],abs(I2-ex))]
print("   largest failures: %.1e and %.1e (typical size 1)"%tuple(worst))
b=np.array([.3,1,0,0]); P=np.array([.2,.1,.5,.3])+zz[:,None]*b+0j; P2=(P[:,1:]**2).sum(1)-P[:,0]**2
f=np.exp(-(P[:,1:]**2).sum(1)); print("   control, exp(-k^2) on a timelike line: %.2f"%abs((np.exp(-((np.array([.1,.5,.3])+zz[:,None]*np.array([.5,0,0]))**2).sum(1))/(zz+1j)*jac).sum()))
print("2. g1 at rest: share of the Newton potential missing")
s=lambda u:(lambda h:h**6*(1+6*(1-h)+21*(1-h)**2))(1/(1+u))
for L in (10,15):
    print("   1/kap=%d um:"%L,", ".join("%d um %.4f"%(r,1-2/np.pi*float(mp.quadosc(lambda u:mp.sin(u*r/L)/u*s(u),[0,mp.inf],omega=r/L))) for r in (52,100,200)))
print("3. filter: max|g2| = %.3f; T sum rule (2/pi)int(1-Re g2)/w^2 = %.1e"%(max(abs((1-5j*w)/(1-1j*w)**5) for w in np.linspace(.01,5,5000)),2/np.pi*quad(lambda w:(1-((1-5j*w)/(1-1j*w)**5).real)/w**2,1e-4,np.inf,limit=500)[0]-0))
print("4. CUBIC DRAG of the flat law on the double pulsar.  force = int d3k/(2pi)^3 k 4 pi G|rho_k|^2/k^2 Im g2, Im g2=40(k.v tau)^3")
Gn=6.6743e-11; hb=6.582119569e-16; M=1.34*1.98841e30; R=12e3
def prof(kind):
    r=np.linspace(1e-3,R,200001)
    rho=np.sinc(r/R) if kind=='polytrope n=1' else (1-(r/R)**2)
    if kind=='core + 1 km crust': rho=np.where(r<R-1e3,1.,np.clip((R-r)/1e3,0,1)**2)
    rho=rho*M/np.trapezoid(4*np.pi*r*r*rho,r); return r,rho
Gmax=6.1e-21
for kind in ('polytrope n=1','1-(r/R)^2','core + 1 km crust'):
    r,rho=prof(kind); mean=np.trapezoid(r*r*rho*rho,r)/np.trapezoid(r*r*rho,r); gr=np.trapezoid(r*r*np.gradient(rho,r)**2,r)/np.trapezoid(r*r*rho,r)
    C=lambda E:4*np.pi*Gn/5*40*(hb/E)**3*gr       # a = -C v^3
    # orbit average of linear+nonlinear drag work, V=370 km/s in a random direction, v_orb=310 km/s
    ph=np.linspace(0,2*np.pi,721)[:-1]; res=[]
    for cosi in np.linspace(-1,1,41):
        V=3.7e5*np.array([np.sqrt(1-cosi**2),0,cosi]); v=3.1e5*np.stack([np.cos(ph),np.sin(ph),0*ph],1); u=v+V
        res.append((((u*u).sum(1)*(u*v).sum(1)).mean())/3.1e5**2)
    Geff=np.mean(res)
    E=(C(1.)*Geff/Gmax)**(1/3)
    print("   %-18s <rho>=%.1e; a(1/tau=1e-4 eV, 370 km/s)=%.1e m/s2; at 2.8e4 eV %.1e; double pulsar needs 1/tau > %.1e eV"%(kind,mean,C(1e-4)*3.7e5**3,C(2.76e4)*3.7e5**3,E))
print("   (lab edge quoted in PROOF: about 1e-4 eV, 1.5e-4 by window.py)")
print("   how small T is against the flat law's own clock: T_max/tau = %.0e at 28 keV, %.0e at 1e-4 eV"%(4.4e-29/(hb/2.76e4),4.4e-29/(hb/1e-4)))
print("5. ORBIT: dP/dt=-3 Gamma P, with and without a cosmic velocity, by integration (G M=1, a=1)")
def run(V,Gam=1e-5,T=400*np.pi*2,dt=.02):
    x=np.array([1.,0]);v=np.array([0,1.]); f=lambda x,v:-x/np.dot(x,x)**1.5-Gam*v     # relative motion: V drops out for equal Gammas
    n=int(T/dt)
    for _ in range(n):
        a1=f(x,v);x2=x+dt/2*v;v2=v+dt/2*a1;a2=f(x2,v2);x3=x+dt/2*v2;v3=v+dt/2*a2;a3=f(x3,v3);x4=x+dt*v3;v4=v+dt*a3;a4=f(x4,v4)
        x=x+dt/6*(v+2*v2+2*v3+v4);v=v+dt/6*(a1+2*a2+2*a3+a4)
    a=1/(2/np.linalg.norm(x)-v@v); return np.log(a**1.5)/(Gam*T)
print("   d ln P/d(Gamma t) = %.4f"%run(0))
