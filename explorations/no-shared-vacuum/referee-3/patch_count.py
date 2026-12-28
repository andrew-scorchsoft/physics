"""Referee 3. Mean number of past links of a point in the expanding flat patch of dS_D, three ways,
none using the (Z,h) formula of PROOF.md: (1) integral in conformal coordinates (eta,r), V found by my own
integral of the volume of a tilted diamond; (2) Monte Carlo: sprinkle the patch, count links; (3) large-density limit.
Point x at eta=-1, metric eta^-2(-d eta^2 + dx^2), Z = 1+((d eta)^2-r^2)/(2 eta eta')."""
import numpy as np
from math import pi,sqrt,log
from scipy.integrate import quad
from scipy.interpolate import interp1d
def V_mc_free(D,Z):
    # interval between comoving points eta=-e0 and -1 at the same place: Z=1+(e0-1)^2/(2 e0)
    q=Z-1; e0=1+q+sqrt(q*q+2*q); H=e0-1
    w=2.0 if D==2 else 4*pi/3
    f=lambda e:w*min(e-1,e0-e)**(D-1)*e**-D        # ball of radius min(...) at conformal time -e
    m=(1+e0)/2
    return quad(f,1,m,epsrel=1e-10)[0]+quad(f,m,e0,epsrel=1e-10,limit=300)[0]
def table(D):
    q=np.concatenate([[0],np.logspace(-6,9,600)]); v=np.array([0]+[V_mc_free(D,1+t) for t in q[1:]]); return lambda Z:np.interp(Z-1,q,v)
def integral(D,rho,V,cut=1e99):
    # u=s-r, v=s+r, s=eta_x-eta_z>0; volume (1+s)^-D * area r^(D-2) dr ds, ds dr=du dv/2, Z-1=u v/(2(1+s))
    x=np.linspace(-16,16,1601); lu=np.exp(x); u,v=np.meshgrid(lu,lu,indexing="ij"); s=(u+v)/2; r=(v-u)/2
    om=2.0 if D==2 else 4*pi
    g=np.where((v>=u)&(1+s<cut),np.exp(-rho*V(1+u*v/(2*(1+s))))*om*np.abs(r)**(D-2)*(1+s)**-float(D)*u*v/2,0)
    if D==2: g[np.diag_indices(len(x))]*=.5
    return rho*g.sum()*(x[1]-x[0])**2
def mc(D,rho,webs,emax,rng):
    # sprinkle the part of the past of x with |eta|<emax, count links to x
    c=[]
    xs=np.linspace(1,emax,20001); w=2.0 if D==2 else 4*pi/3; dens=w*(xs-1)**(D-1)*xs**-float(D); cum=np.concatenate([[0],np.cumsum((dens[1:]+dens[:-1])/2*np.diff(xs))])
    for _ in range(webs):
        n=rng.poisson(rho*cum[-1]); e=np.interp(rng.random(n)*cum[-1],cum,xs); d=rng.normal(size=(n,D-1)); d/=np.linalg.norm(d,axis=1)[:,None]; p=d*((e-1)*rng.random(n)**(1/(D-1)))[:,None]
        o=np.argsort(e); e=e[o]; p=p[o]; k=0
        for i in range(n):                       # is anything between point i and x?  only later points (smaller e)
            k+= not np.any((e[i]-e[:i])**2>((p[:i]-p[i])**2).sum(1))
        c.append(k)
    c=np.array(c); return c.mean(),c.std()/sqrt(webs),rho*cum[-1]
if __name__=="__main__":
    rng=np.random.default_rng(77)
    for D,om in ((2,2.),(4,4*pi)):
        V=table(D); print(f"D={D}: V/ln Z at Z=1e8 minus constant slope: {(V(1e8)-V(1e6))/log(100):.4f} (claimed c_D={om/(D-1):.4f})")
        for rho,emax in (((.5,300),(2,100),(9,60)) if D==2 else ((.5,40),(2,25),(9,12))):
            I=integral(D,rho,V); Ic=integral(D,rho,V,emax); m=mc(D,rho,400 if rho<9 else 150,emax,rng)
            print(f"  rho={rho}: integral {I:.3f} | with the past cut at eta=-{emax}: integral {Ic:.3f}, webs {m[0]:.3f} +- {m[1]:.3f}  (mean points in that past {m[2]:.0f})"+(f" | large-density limit pi sqrt(6 rho)={pi*sqrt(6*rho):.2f}" if D==4 else ""),flush=True)
    V=table(4)
    for rho in (100,1e4): print("D=4 rho",rho,"integral/limit",integral(4,rho,V)/(pi*sqrt(6*rho)))
