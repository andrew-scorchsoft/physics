import os
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.integrate import solve_ivp, quad
# b_h=1, qhat_h=1. x=ln b. state phi,p=b phi_b, lnq, F=q f
def sol(U,U1,U2,n,ph,L=14.,rtol=1e-12,dense=False,xs=None):
    d=n+1; u,u1,u2=U(ph),U1(ph),U2(ph)
    if u>=0: raise ValueError
    p=n*u1/u; px=n/(2*u)*(u2*p-u1*p*p/n); h=1e-5
    # F_x=dF+U/(nq); F_xx=d F_x+ U1 p/n - U p^2/(2n)/n
    Fx=u/n; Fxx=d*Fx+u1*p/n-u*p*p/(2*n*n)
    y0=[ph-h*p+h*h/2*px,p-h*px,-h*p*p/(2*n),-h*Fx+h*h/2*Fxx]
    def rhs(x,y):
        f,p,l,F=y; q=np.exp(l); a=U(f)
        return [p,(U1(f)-p*a/n)/(q*F),p*p/(2*n),d*F+a/(n*q)]
    s=solve_ivp(rhs,(-h,-L),y0,method='DOP853',rtol=rtol,atol=1e-14,dense_output=dense,t_eval=xs)
    if s.status!=0: raise ValueError
    return s
def obs(U,n,ph,s):
    y=s.y[:,-1]; Ch=-U(ph)/n; f0=y[3]/np.exp(y[2]); c=np.exp(y[2])
    return dict(T=Ch/np.sqrt(f0), delta=Ch/f0, chk=f0*c*c, uh=(s.y[1,0])**2/(2*n))
def coef(n,s,x,phi,p):
    d=n+1; b=np.exp(x)
    return ((d-s)*phi-p)/((d-2*s)*b**s), (p-s*phi)/((d-2*s)*b**(d-s))
def cs2(U,U1,U2,n,s,ph,L=14.,h=1e-4):
    # fixed source: lnT - ln(alpha)/s etc with b_h=1: entropy ln s=0-n ln(alpha)/s
    r=[]
    for e in (-2*h,-h,h,2*h):
        S=sol(U,U1,U2,n,ph+e,L); o=obs(U,n,ph+e,S)
        a,_=coef(n,s,S.t[-1],S.y[0,-1],S.y[1,-1])
        r.append((np.log(o['T']),np.log(abs(a))/s, a))
    r=np.array(r); D=lambda v:(v[0]-8*v[1]+8*v[2]-v[3])/(12*h)
    return (D(r[:,0])-D(r[:,1]))/(-n*D(r[:,1])), r
def stable(U,U1,U2,n,s,ph,L=14.,h=1e-5):
    xs=np.linspace(-1e-4,-L,1500)
    A=sol(U,U1,U2,n,ph+h,L,xs=xs); B=sol(U,U1,U2,n,ph-h,L,xs=xs)
    chi=(A.y[0]-B.y[0])/(2*h); a=(coef(n,s,xs[-1],A.y[0,-1],A.y[1,-1])[0]-coef(n,s,xs[-1],B.y[0,-1],B.y[1,-1])[0])/(2*h)
    nodes=int(np.sum(chi[1:]*chi[:-1]<0)); return nodes,a, (nodes==0 and a>0)
def ritz(U,U1,U2,n,s,ph,L=14.,N=6):
    # min over zeta=1+sum a_j k_j , k_j=b^(d-2s) b^(j) , of 1+E/(nC); also zeta=1 and zeta=sqrt f values by quadrature
    d=n+1; S=sol(U,U1,U2,n,ph,L,dense=True); C=-U(ph)/n
    X,W=np.polynomial.legendre.leggauss(60); 
    ed=np.concatenate([np.linspace(-L,-2,25),np.linspace(-2,-0.1,12)[1:],-0.1*2.**-np.arange(1,14),[-1e-5]])
    x=np.concatenate([(a+b)/2+(b-a)/2*X for a,b in zip(ed[:-1],ed[1:])]); w=np.concatenate([(b-a)/2*W for a,b in zip(ed[:-1],ed[1:])])
    f,p,l,F=S.sol(x); q=np.exp(l); r=F*np.exp(-d*x); u=p*p/(2*n)
    px=(U1(f)-p*U(f)/n)/(q*F); ux=p*px/n
    # E = int [ -nC u_x zeta^2 + r p^2 zeta_x^2 ] dx  (hatted: C,r scale alike)
    g=d-2*s
    k=[np.exp((g+j)*x) for j in range(N)]; kx=[(g+j)*np.exp((g+j)*x) for j in range(N)]
    G=lambda a,ax,b,bx:np.sum(w*(-n*C*ux*a*b+r*p*p*ax*bx))
    o=np.ones_like(x);z=0*x
    M=np.array([[G(k[i],kx[i],k[j],kx[j]) for j in range(N)] for i in range(N)])
    v=np.array([G(o,z,k[i],kx[i]) for i in range(N)]); uh=S.y[1,0]**2/(2*n)
    E1=-n*C*uh
    dg=1/np.sqrt(np.abs(np.diag(M))); Mm=M*dg[:,None]*dg; ev=np.linalg.eigvalsh(Mm)
    a=-np.linalg.solve(Mm,v*dg); Em=E1+a@(v*dg)
    c2=np.exp(-2*S.y[2,-1])*1.0; ff=F/q; ff=ff/(S.y[3,-1]/np.exp(S.y[2,-1])); sf=np.sqrt(ff)
    fx=np.gradient(ff,x) if False else -C*np.exp(d*x)/q/(S.y[3,-1]/np.exp(S.y[2,-1]))
    Es=G(sf,fx/(2*sf),sf,fx/(2*sf))
    return dict(ritz=(1+Em/(n*C))/n, z1=(1+E1/(n*C))/n, zs=(1+Es/(n*C))/n, evmin=ev[0])
