"""Checks for REPORT.md. One core. Fixed seeds. Run: python checks.py"""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from math import factorial
from scipy.special import kv, i0, i1, j0, gamma
from scipy.integrate import quad
from scipy.optimize import brentq
rng=np.random.default_rng(1)
Om=lambda d: 2*np.pi**(d/2)/gamma(d/2)
F=lambda d,x: 2*(2*np.pi)**((d-1)/2)*x**(-(d-1)/2)*kv((d-1)/2,x)   # int over H^d of exp(-x cosh)
def lap(d,k,M,top=40):
    return quad(lambda t:t**d*k(t)*F(d,M*t),0,top,limit=800,epsabs=0,epsrel=1e-9)[0]

print("== 1. d=1 Poisson, fixed real kernel f=-m^2/(2rho): Monte Carlo v pole formula")
rho=1.0; m=1.5; f=-m*m/(2*rho)
khat=lambda M: f*f*2/(M*np.sqrt(M*M+4*m*m))
Ms=brentq(lambda M:rho*khat(M)-1,1e-6,50); h=1e-5
C=2*Ms/(-rho**2*(khat(Ms+h)-khat(Ms-h))/(2*h))
print("growth rate M* =",Ms)
def chain(u,v,q=None,u2=None,v2=None):
    n=len(u); o=np.argsort(u); u=u[o]; v=v[o]; p=np.zeros(n)
    for i in range(n): p[i]=f+f*p[:i][v[:i]<v[i]].sum()
    return f+f*p.sum()
for tau in (2,4,6,8,10):
    g=[]
    for _ in range(20000):
        n=rng.poisson(rho*tau*tau/2); g.append(chain(rng.random(n)*tau,rng.random(n)*tau))
    g=np.array(g); s=g**2
    print(f"tau={tau}: mean {g.mean():+.3f}+-{g.std()/141:.3f} (f J0 = {f*j0(m*tau):+.3f});  E G^2 = {s.mean():.3f}+-{s.std()/141:.3f}  pole {C*.5*i0(Ms*tau):.3f}  median {np.median(s):.3f}")

print("== 2. d=1, bra and ket media share only a fraction q of points (average over the unshared points done exactly)")
def chainr(u,v,tau,mu):
    r=lambda s2: f*j0(mu*np.sqrt(np.clip(s2,0,None)))
    o=np.argsort(u); u=u[o]; v=v[o]; n=len(u); p=np.zeros(n)
    for i in range(n):
        w=v[:i]<v[i]; p[i]=r(u[i]*v[i])+(r((u[i]-u[:i][w])*(v[i]-v[:i][w]))*p[:i][w]).sum()
    return r(tau*tau)+(r((tau-u)*(tau-v))*p).sum()
for q in (1.,.5,.2,.05):
    r=brentq(lambda M:q*rho*khat(M)-1,1e-9,50); kp=q*(khat(r*(1+1e-6))-khat(r*(1-1e-6)))/(2e-6*r)
    for tau in (6,10,16):
        P=np.array([chainr(*(rng.random((2,rng.poisson(q*rho*tau*tau/2)))*tau),tau,m*np.sqrt(1-q))**2 for _ in range(6000)])
        print(f"q={q}: M*={r:.4f} tau={tau}: E[G_bra G_ket] = {P.mean():.4g}+-{P.std()/6000**.5:.2g}   pole {2*r/(-q*kp)*.5*i0(r*tau):.4g}   (q=0 would be {(f*j0(m*tau))**2:.2g})")

print("== 3. d=3 Poisson, zero-mean random-sign weights, variance g exp(-tau^2)")
g0=.12; k=lambda t:np.exp(-t*t); kh=lambda M:g0*lap(3,k,M)
M3=brentq(lambda M:kh(M)-1,1e-2,20); C3=2*M3/(-(kh(M3+1e-3)-kh(M3-1e-3))/2e-3)
print("M* =",M3)
for tau in (2,3,4,5,6):
    out=[]
    for _ in range(400 if tau>4 else 2000):
        n=rng.poisson(np.pi*tau**4/24); N=int(n*8+200)
        pts=np.empty((0,4))
        while len(pts)<n:
            x=np.c_[rng.random(N)*tau,(rng.random((N,3))-.5)*tau]; r=np.linalg.norm(x[:,1:],axis=1)
            pts=np.r_[pts,x[r<np.minimum(x[:,0],tau-x[:,0])]]
        p=pts[:n]; p=np.r_[p[np.argsort(p[:,0])],[[tau,0,0,0]]]
        dt=p[:,None,0]-p[None,:,0]; s2=dt**2-((p[:,None,1:]-p[None,:,1:])**2).sum(-1)
        K=np.where((dt>0)&(s2>0),g0*np.exp(-np.clip(s2,0,700)),0)
        b=g0*np.exp(-(p[:,0]**2-(p[:,1:]**2).sum(1)))
        s=np.zeros(n+1)
        for i in range(n+1): s[i]=b[i]+K[i,:i]@s[:i]
        out.append(s[-1])
    out=np.array(out); print(f"tau={tau}: {out.mean():.4g}+-{out.std()/len(out)**.5:.2g}   pole {C3*M3*i1(M3*tau)/(4*np.pi*tau):.4g}  median {np.median(out):.3g}")

print("== 4. Weak-noise growth rate: root v closed form (I = int tau exp(-tau^2) = 1/2)")
I=.5; mlog=quad(lambda t:t*np.exp(-t*t)*np.log(t),0,10)[0]/I
for d in (1,2,3):
    for g in ((.3,.15,.08) if d==1 else (1e-2,1e-4,1e-6)):
        r=np.exp(brentq(lambda L:np.log(g*lap(d,k,np.exp(L),8)),-25,3))
        a=2*np.exp(-np.euler_gamma-mlog-1/(2*g*I)) if d==1 else (g*(4*np.pi)**((d-1)/2)*gamma((d-1)/2)*I)**(1/(d-1))
        print(f"d={d} g={g}: root {r:.4e}  formula {a:.4e}")

print("== 5. Expanding de Sitter patch: threshold restored")
def BdS(d,H,lam):
    def inner(t):
        c=1/np.tanh(H*t); A,S=np.cosh(H*t),np.sinh(H*t)
        # z=cosh eta = 1+(c-1)x
        fn=lambda x: ((c-1)*x*(2+(c-1)*x))**((d-2)/2)*(A-S*(1+(c-1)*x))**lam*(c-1)
        # substitutions remove end-point singularities
        g=lambda y: fn(np.sin(y)**2)*2*np.sin(y)*np.cos(y)
        return quad(g,0,np.pi/2,limit=400)[0]
    return Om(d)*quad(lambda t:np.exp(-t*t)*(np.sinh(H*t)/H)**d*inner(t),1e-9,7,limit=400)[0]
for d in (2,3):
    for H in (.1,.03,.01):
        gc=1/BdS(d,H,0); r=np.exp(brentq(lambda L:np.log(gc*lap(d,k,np.exp(L),8)),-12,2))
        print(f"d={d} H={H}: critical g={gc:.4e}; flat-space M*(gc)/H={r/H:.4f}, predicted {factorial(d-1)**(1/(d-1)):.4f}")

print("== 6. Quantum side: number made in finite time T, with top momentum Kmax")
mm=1.; w=lambda s:np.where(abs(s-1)<.5,np.cos(np.pi*(s-1))**2,0)   # noise spectrum, area 1/2
xs=np.linspace(.5,1.5,4001)
def nk(kk,T):
    om=np.sqrt(kk*kk+1); k0=np.sqrt(kk*kk+xs)
    return T*T/(2*om)*np.trapezoid(np.exp(-T*T*(k0-om)**2)*w(xs)/(2*k0),xs)
for d in (1,2,3):
    for T in (10,):
        r=[]
        for Km in (1e2,1e3,1e4,1e5):
            q=np.linspace(np.log(1e-4),np.log(Km),3000); kk=np.exp(q)
            r.append(Om(d)/(2*np.pi)**d*np.trapezoid(np.array([nk(z,T) for z in kk])*kk**d,q))
        print(f"d={d} T={T}: number density for Kmax=1e2..1e5:",["%.4g"%z for z in r])
