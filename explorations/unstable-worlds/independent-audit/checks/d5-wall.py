"""Full nonlinear smeared wall, independent of the perturbative formula.
flat: solve for n1/n2 at which an exactly flat static wall (n1->n1-1) exists; report eps_probe there -> should be -C/N.
ds  : at n1/n2=nu* (eps_probe=0) solve the O(5) CdL bubble incl. regular centre; report 1/(2 k+k- a_w^2) -> C/N."""
import sys, numpy as np, sympy as sp, time
from scipy.integrate import solve_bvp
from scipy.linalg import sqrtm
from scipy.optimize import fsolve
from model import *
l=lambda e: sp.lambdify((*X,n1,n2),e,'numpy',cse=True)
fV,fs=l(V),l(sig); fVn=l(sp.diff(V,n1)); dV=l([sp.diff(V,q) for q in X]); ds=l([sp.diff(sig,q) for q in X]); fH=l(sp.hessian(V,X)); fK=l(K)
P0={'p1':([1.2365435703267030958,0.39830341506271582581,2.2934185098425004702,-5.21926557958821482],0.79588846949427075625,1),
    'p2':([1.1384057797667629326,0.55783578520821229324,2.4056099851370395925,-2.0894667956299610667],-0.89185144408102159674,-1)}
# scaling: at flux N: a_i ~N^(2/3), z~N; k~N^(-4/3)... we work with n2=sgn, unit step=1/N and tension sig/N (exact classical scaling)
def vac(n1v,n2v,x0):
    x=np.array(x0,float)
    for _ in range(50):
        d=np.linalg.solve(np.array(fH(*x,n1v,n2v),float),np.array(dV(*x,n1v,n2v),float)); x=x-d
        if np.max(abs(d))<1e-14: break
    return x
def k_of(x,a,b): return np.sqrt(-fV(*x,a,b)/6)
def rho(x,a,b): return fVn(*x,a,b)/(4*fs(*x,a,b)*k_of(x,a,b))
def acc(x,p,a,b,Ap):
    # x'' from (K x')' + 4A' K x' - 1/2 dK x'x' = dV ; K const block + Kzz(u)=exp(-S)/8
    g=dV(*x,a,b); S=x[0]+x[1]+x[2]; Kz=np.exp(-S)/8; Sp=p[0]+p[1]+p[2]
    zp=p[3]
    f=[g[i]-0.5*Kz*zp**2 for i in range(3)]   # -(1/2) dKzz zp^2 = +1/2 Kz zp^2 moved: Kx''=dV+1/2 dK pp-..., dK=-Kz
    tr=f[0]+f[1]+f[2]
    xx=[2*fi-(4/9)*tr-4*Ap*pi for fi,pi in zip(f,p[:3])]
    zz=g[3]/Kz+Sp*zp-4*Ap*zp
    return np.array(xx+[zz])
def M(x,a,b):
    k=k_of(x,a,b); m=np.linalg.solve(np.array(fK(*x,a,b),float),np.array(fH(*x,a,b),float))/k**2
    return k,np.real(sqrtm(4*np.eye(4)+m))
def jump(xw,a,b,N): return np.linalg.solve(np.array(fK(*xw,a,b),float),np.array(ds(*xw,a,b),float))/N, fs(*xw,a,b)/N
def flat(pt,N,Ro=12.,Ri=45.):
    x0,nu0,sg=P0[pt]; x0=np.array(x0); b=float(sg); e=1./N; k0=k_of(x0,nu0*sg,b)
    def Ap(x,p,a): return np.sqrt((0.5*(p[0]**2+p[1]**2+p[2]**2)*0.5*1.0*2/2+ (p[0]+p[1]+p[2])**2/6+0.5*np.exp(-(x[0]+x[1]+x[2]))/8*p[3]**2-fV(*x,a,b))/6)
    def rhs(t,y,par):
        a=nu0*sg+e*par[0]; xo=x0[:,None]+e*y[:4]; po=e*k0*y[4:8]; xi=x0[:,None]+e*y[8:12]; pi=e*k0*y[12:16]
        ao=acc(xo,po,a,b,Ap(xo,po,a)); ai=acc(xi,pi,a-e,b,Ap(xi,pi,a-e))
        return np.vstack([Ro*y[4:8],Ro*ao/(e*k0**2),-Ri*y[12:16],-Ri*ai/(e*k0**2)])
    def bc(y0,y1,par):
        a=nu0*sg+e*par[0]; xp=vac(a,b,x0); xm=vac(a-e,b,x0)
        kp,Mp=M(xp,a,b); km,Mm=M(xm,a-e,b)
        r=list(e*k0*y1[4:8]/(e*k0)+kp/k0*(2*np.eye(4)+Mp)@((x0+e*y1[:4]-xp)/e))
        r+=list(y1[12:16]-km/k0*(-2*np.eye(4)+Mm)@((x0+e*y1[8:12]-xm)/e))
        xw=x0+e*y0[:4]; r+=list(y0[:4]-y0[8:12]); J,S=jump(xw,a,b,N)
        po,pi=e*k0*y0[4:8],e*k0*y0[12:16]
        r+=list((po-pi-J)/(e*k0)); r.append((Ap(xw,po,a)-Ap(xw,pi,a-e)+S/3)/(e**2*k0))
        return np.array(r)
    t=np.concatenate([np.linspace(0,.1,60),np.linspace(.1,1,60)[1:]])
    a=nu0*sg; dx=(vac(a-e,b,x0)-x0)/e
    y=np.zeros((16,t.size)); y[:4]=0.5*dx[:,None]*np.exp(-5*Ro*t); y[8:12]=dx[:,None]*(1-.5*np.exp(-.5*Ri*t))
    s=solve_bvp(rhs,bc,t,y,p=[0.],tol=1e-8,max_nodes=20000)
    a=nu0*sg+e*s.p[0]; xp=vac(a,b,x0); xm=vac(a-e,b,x0)
    return s.success,s.p[0],1-1/rho(xp,a,b), (fs(*xp,a,b)/N)/(3*(k_of(xm,a-e,b)-k_of(xp,a,b)))
def ds_bubble(pt,N,Ro=12.,dn=0.,epsguess=None):
    # dn: n1 = nu*|n2| + dn in unscaled integers
    x0,nu0,sg=P0[pt]; x0=np.array(x0); b=float(sg); e=1./N; k0=k_of(x0,nu0*sg,b); a=nu0*sg+e*dn
    xp=vac(a,b,x0); xm=vac(a-e,b,x0); km=k_of(xm,a-e,b); kp=k_of(xp,a,b)
    kpp,Mp=M(xp,a,b); r0=1e-2
    kin=lambda x,p: 0.25*(p[0]**2+p[1]**2+p[2]**2)+(p[0]+p[1]+p[2])**2/6+0.5*np.exp(-(x[0]+x[1]+x[2]))/8*p[3]**2
    Ap=lambda x,p,A,a: np.sqrt(np.exp(-2*A)+(kin(x,p)-fV(*x,a,b))/6)   # A=ln a, a in 5D units
    def rhs(t,y,par):
        rw=par[0]  # in units 1/k0
        Li=rw-r0
        xi=x0[:,None]+e*y[:4]; pi=e*k0*y[4:8]; Ai=y[8]; xo=x0[:,None]+e*y[9:13]; po=e*k0*y[13:17]; Ao=y[17]
        api=Ap(xi,pi,Ai,a-e); apo=Ap(xo,po,Ao,a)
        # inner runs t=0 (wall) -> t=1 (centre)
        return np.vstack([-Li*y[4:8],-Li*acc(xi,pi,a-e,b,api)/(e*k0**2),(-Li*api/k0)[None,:],Ro*y[13:17],Ro*acc(xo,po,a,b,apo)/(e*k0**2),(Ro*apo/k0)[None,:]])
    Kinv=lambda x: np.linalg.inv(np.array(fK(*x,a-e,b),float))
    def bc(y0,y1,par):
        xc=x0+e*y1[:4]; r=[y1[8]-np.log(np.sinh(km*r0/k0)/km)]
        r+=list(y1[4:8]-Kinv(xc)@np.array(dV(*xc,a-e,b))*(r0/k0)/5/(e*k0))
        xw=x0+e*y0[:4]; pi=e*k0*y0[4:8]; po=e*k0*y0[13:17]; J,S=jump(xw,a,b,N)
        r+=list(y0[:4]-y0[9:13])+[y0[8]-y0[17]]+list((po-pi-J)/(e*k0))
        r.append((Ap(xw,po,y0[17],a)-Ap(xw,pi,y0[8],a-e)+S/3)/(e**2*k0))
        r+=list(y1[13:17]+kpp/k0*(2*np.eye(4)+Mp)@((x0+e*y1[9:13]-xp)/e))
        return np.array(r)
    Cg=.17; aw=1/(k0*np.sqrt(2*(epsguess or Cg*e))); rw=np.arcsinh(k0*aw)
    t=np.concatenate([np.linspace(0,.3,80),np.linspace(.3,1,60)[1:]]); dx=(xm-x0)/e
    y=np.zeros((18,t.size)); rr=rw-(rw-r0)*t
    y[:4]=dx[:,None]*(1-.5*np.exp(-.5*(rw-rr))); y[8]=np.log(np.sinh(rr)/k0); y[9:13]=.5*dx[:,None]*np.exp(-5*Ro*t); y[17]=np.log(np.sinh(rw+Ro*t)/k0)
    s=solve_bvp(rhs,bc,t,y,p=[rw],tol=1e-8,max_nodes=20000)
    A=s.y[8,0]; return s.success, np.exp(-2*A)/(2*kp*km)
if __name__=='__main__':
    for pt in ('p1','p2'):
        fl=[];dsl=[]; Ns=[200,400,800]
        for N in Ns:
            t0=time.time(); r=flat(pt,N); q=ds_bubble(pt,N); fl.append(-N*r[2]); dsl.append(N*q[1])
            print(pt,N,'flat ok',r[0],'dn1=%.8f'%r[1],'-N*eps_probe(flat)=%.8f'%fl[-1],'N*(1-sig(+)/sig_crit5D)=%.6f'%(N*(1-r[3])),'| dS ok',q[0],'N*eps_true=%.8f'%dsl[-1],'%.1fs'%(time.time()-t0),flush=True)
        ext=lambda L:(lambda R:[2*R[i+1]-R[i] for i in range(len(L)-1)])(L)
        r1=ext(fl); r2=[(4*r1[i+1]-r1[i])/3 for i in range(len(r1)-1)]; print('  Richardson flat',r1,r2)
        r1=ext(dsl); print('  Richardson dS (1/N)',r1)
