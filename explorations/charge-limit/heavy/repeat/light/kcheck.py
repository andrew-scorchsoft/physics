import sys; sys.path.insert(0,'../x')
from sv import *
# feed exact extremal planar RN-AdS (zh=1) and a second, non-planar exact metric into the code's K routine
def fields(P,fun):
    s=P.s[:,None]; w=P.w[None]; rho=np.exp(s); z=rho*w; r=rho*np.sqrt(1-w**2); q1,gzz,grr,g5=fun(z,r) # g= 1/z^2(-q1 dt2+gzz dz2+grr dr2+g5 r2 dphi2)
    c,si=w,np.sqrt(1-w**2); M0=c*c*gzz+si*si*grr; M1=c*si*(grr-gzz); M2=si*si*gzz+c*c*grr
    u=np.zeros((P.ns,P.nw,7)); u[...,0]=np.log(q1); u[...,3]=np.log(M2); v2=-np.where(si>0,M1/np.where(si>0,si,1)/M2,(w*(grr-gzz)*np.ones_like(M2)*0)); u[...,1]=np.log(M0-si**2*v2**2*M2); u[...,4]=np.log(g5); u[...,2]=v2*np.exp(-.5*u[...,4]); return u,z,r
f=lambda z:1-4*z**3+3*z**4
def KRN(z): r=1/z; F=r*r-4/r+3/r**2; F1=2*r+4/r**2-6/r**3; F2=2-8/r**3+18/r**4; return F2**2+4*F1**2/r**2+4*F**2/r**4
def sph(z,r,M=.3):
    # global-type check: Schwarzschild-AdS cannot be written simply here, so use conformal warp: g=1/z^2(-e^{2h}dt2+dz2+dr2+r2dphi2), h=eps*exp(-(z^2+r^2))
    h=.3*np.exp(-(z**2+r**2)); return np.exp(2*h),1+0*z,1+0*z,1+0*z
import sympy as sp
Z,R=sp.symbols('z r',positive=True); T,p=sp.symbols('t p'); X=[T,Z,R,p]
def Ksym(g):
    gi=g.inv(); G=[[[sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
    Rm=lambda a,b,c,d: sp.diff(G[a][b][d],X[c])-sp.diff(G[a][b][c],X[d])+sum(G[a][c][e]*G[e][b][d]-G[a][d][e]*G[e][b][c] for e in range(4))
    n={}; tot=0
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for d in range(c+1,4): n[a,b,c,d]=sp.simplify(Rm(a,b,c,d))
    # metrics here are diagonal
    for (a,b,c,d),v in n.items(): tot+=2*g[a,a]*gi[b,b]*gi[c,c]*gi[d,d]*v**2
    return sp.lambdify((Z,R),sp.simplify(tot),'numpy')
F=1-4*Z**3+3*Z**4
g1=sp.diag(-F/Z**2,1/(F*Z**2),1/Z**2,R**2/Z**2); hh=sp.Rational(3,10)*sp.exp(-(Z**2+R**2)); g2=sp.diag(-sp.exp(2*hh)/Z**2,1/Z**2,1/Z**2,R**2/Z**2)
K1,K2=Ksym(g1),Ksym(g2)
print('sympy vs hand formula, RN, z=.7:',K1(.7,.3),KRN(.7))
for nw,ns in ((24,60),(32,90)):
    P=P2(nw=nw,ns=ns,s0=-3.,s1=-.25,sc=-1.,L=.9,kap=5.,Dl=2.); u,z,r=fields(P,lambda z,r:(f(z),1/f(z),1+0*z,1+0*z)); d=P.diag(u,4.); zz=np.exp(P.s)[:,None]*d['W'][None]; I=slice(4,-4); rr=np.exp(P.s)[:,None]*np.sqrt(1-d['W'][None]**2); e=np.abs(d['K']/K1(zz,np.maximum(rr,1e-9))-1)[I]; print('extremal RN-AdS',nw,ns,'max K %.3f, max rel error %.1e (interior nodes), on axis %.1e'%(d['K'][I].max(),e[:,:-1].max(),e[:,-1].max()))
    P=P2(nw=nw,ns=ns,s0=-3.,s1=1.5,sc=-.3,L=.9,kap=5.,Dl=2.); u,z,r=fields(P,sph); d=P.diag(u,4.); zz=np.exp(P.s)[:,None]*d['W'][None]; rr=np.exp(P.s)[:,None]*np.sqrt(1-d['W'][None]**2); ex=K2(zz,np.maximum(rr,1e-6)); e=np.abs(d['K']/ex-1)[I]; print('warped test metric',nw,ns,'K range %.3f-%.3f, max rel error %.1e, axis %.1e'%(ex[I].min(),ex[I].max(),e[:,:-1].max(),e[:,-1].max()))
