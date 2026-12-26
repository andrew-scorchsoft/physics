"""Finite-k static threshold test, n=2.  Y=(al,ch,at,pi,p,p').  Background from u(l),w(l), l=log b, horizon l=0.
det(k)=det[UV source-free | horizon-regular]; every zero at real k is a static threshold mode.
Between zeros the number of unstable modes at that k is constant (self-adjoint scalar-sector evolution, 1909.04049)."""
import os;os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import expm
from scipy.interpolate import CubicSpline
class BG:
    """fun(l)-> (u,u1,u2,w,w1,w2) arrays"""
    def __init__(s,fun,l0,N=40001):
        s.fun=fun;s.l0=l0
        # grid clustered at the horizon
        x=np.linspace(0,1,N);l=l0*(1-x)
        u,_,_,w,_,_=fun(l);cs=lambda y:CubicSpline(l,y).antiderivative()
        Iu=cs(u);Iw=cs(w);s.logq0=u[0]/ max((np.log(u[1]/u[0])/(l[1]-l[0])),1e-9)
        s.logq=lambda z:Iu(z)+s.logq0
        s.lc=lambda z:Iw(l[-1])-Iw(z)
        lR=lambda z:3*z-(Iu(z)-Iu(0.))-(Iw(z)-Iw(0.))
        R=CubicSpline(l,np.exp(lR(l)));Rf=R.antiderivative();tot=Rf(0.)-Rf(l0)+np.exp(lR(l0))/3
        s.delta=1/tot
        g=CubicSpline(l[:-1],((Rf(0.)-Rf(l[:-1]))/(-l[:-1])))
        s.f=lambda z:np.where(z>-1e-4,-z*(1+z*0.5*(-(3-u[-1]-w[-1]))*-1),g(z)*(-z))/tot
        s.f=lambda z:np.where(z>-1e-3,-z*(1+z*0.5*(3-u[-1]-w[-1])),g(z)*(-z))/tot
        s.R=lambda z:np.exp(lR(z))/tot
        s.H=np.exp(s.lc(l0)+w[0]/1.);s.vB2=s.delta/4
    def coef(s,l):
        u,u1,u2,w,w1,w2=s.fun(l);J=s.R(l)/s.f(l);c=np.exp(s.lc(l));J1=J*(3-u-w+J)
        r=np.sqrt(u);P1=2*r;P2=u1/r;P3=u2/r-u1**2/(2*r**3)
        lz=(w-w1/w-u+1)/P1;lz1=(w1-w2/w+(w1/w)**2-u1)/P1-lz*P2/P1
        V=P2+P1*(u-3-J);V1=P3+P2*(u-3-J)+P1*(u1-J1)
        Uh=V+lz*w*J/2;Uh1=V1+(lz1*w*J+lz*w1*J+lz*w*J1)/2
        M=(Uh1+Uh*(2*u-J))/P1-(lz1/P1+lz**2)*w*J/2
        k1=np.exp(2*l-2*s.logq(l))/s.f(l)
        return u,w,J,c,P1,lz,V,M,k1
    def mats(s,l):
        u,w,J,c,P1,lz,V,M,k1=s.coef(l);n=len(l);z=np.zeros(n);o=z+1
        row=lambda *a:np.stack([x*o for x in a],-1)
        dat=row(0,2*c*w,0,c*w,c*w*lz,0)
        S=row(J+2,0,-J/(2*c),0,-P1/2,0)
        rhs=row(4*J-4*u+12,0,0,0,J*lz*w+V,-P1)-(J/c)[:,None]*dat
        ch0=(rhs-4*S)/(2*J+4)[:,None];chk=row(-2,-2,0,0,0,0)/(2*J+4)[:,None]
        al0=S-ch0;alk=-chk
        pi0=row(0,0,0,0,0,0);pik=row(0,0,1/(c*w),0,0,0)
        p20=-(row(0,0,0,0,0,1)*(u-3-J)[:,None]+2*P1[:,None]*S+row(2*V,0,0,0,-M,0)-(lz*J/c)[:,None]*dat);p2k=row(0,0,0,0,1,0)
        A0=np.stack([al0,ch0,dat,pi0,row(0,0,0,0,0,1),p20],1);A1=np.stack([alk,chk,0*dat,pik,0*dat,p2k],1)*k1[:,None,None]
        if getattr(s,'raw',False):return A0,A1
        # rescale p=P1*eta, p'=P1*zeta (P1=dphi/dl): removes the 1/dphi UV growth of the couplings
        P2=s.fun(l)[1]/np.sqrt(u);sc=np.ones((n,6));sc[:,4]=sc[:,5]=P1
        A0=A0*sc[:,None,:]/sc[:,:,None];A1=A1*sc[:,None,:]/sc[:,:,None];A0[:,4,4]-=P2/P1;A0[:,5,5]-=P2/P1
        return A0,A1
    def setup(s,N1=2500,N2=700,tauh=14,lm=None):
        # l grid: uniform where J small, tau-uniform near horizon
        L=np.r_[np.linspace(s.l0,-.05,60001)[:-1],-np.exp(np.linspace(np.log(.05),np.log(1e-9),20001))];tau=-np.log(s.f(L))
        t=np.linspace(0,1,N1);l1=s.l0+(-s.l0)*t
        meas=np.cumsum(np.r_[0,np.diff(L)*N1/(-s.l0)+np.diff(np.minimum(tau,tauh))*N2/tauh])
        ie=np.argmax(tau>=tauh);NN=N1+N2
        g=np.interp(np.linspace(0,meas[ie],NN),meas[:ie+1],L[:ie+1]);s.g=g
        h=np.diff(g);a=np.sqrt(15)/10;m=(g[1:]+g[:-1])/2;s.h=h;s.Cn=s.mats(m)
        s.A=s.mats(m-a*h);s.B=s.mats(m+a*h);s.im=np.argmin(abs(g-(lm if lm is not None else -.15)))
        s.D=max(2.,0) 
    def start(s,k):
        l0=s.g[0];c=np.exp(s.lc(l0));_,_,_,w,_,_=s.fun(np.array([l0]));w=w[0];u,u1=[x[0] for x in s.fun(np.array([l0]))[:2]]
        D=u1/u/2; X=np.zeros((6,3));X[0,0]=X[1,0]=1;X[2,0]=c*w;X[4,0]=-1;X[5,0]=-(1+u+D);X[3,1]=1;X[2,1]=c*w;X[4,2]=1;X[5,2]=D
        le=s.g[-1:];u,w,J,c,P1,lz,V,M,k1=[x[0] for x in s.coef(le)];K=k*k*k1
        H=np.zeros((6,3))
        for j,(ch,pi,p) in enumerate(((1,0,0),(0,1,0),(0,0,1))):
            da=c*w*(pi+2*ch+lz*p);c1=-(K/J)*ch+(lz*w*p-P1*p-da/c)/2;a1=(da/(2*c)-P1*p/2-c1)/2
            p1=-(K/J)*p-(M/J)*p-lz*da/c
            H[:,j]=[-a1/J,ch,-da/J,pi,p/P1,p1/P1]
        return X,H
    def omega(s,k):
        # 6th-order Magnus, 3 Gauss nodes
        h=s.h[:,None,None];A,M,B=[z[0]+k*k*z[1] for z in(s.A,s.Cn,s.B)];cm=lambda x,y:x@y-y@x
        a1=h*M;a2=np.sqrt(15)/3*h*(B-A);a3=10/3*h*(B-2*M+A);C1=cm(a1,a2);C2=-cm(a1,2*a3+C1)/60
        return a1+a3/12+cm(-20*a1-a3+C1,a2+C2)/240
    def det(s,k):
        Om=s.omega(k)
        X,H=s.start(k);E=expm(Om[:s.im]);EB=expm(-Om[s.im:])
        def orth(X):
            Q,R=np.linalg.qr(X);sg=np.sign(np.diag(R));return Q*sg
        for i in range(s.im):
            X=E[i]@X
            if i%5==0:X=orth(X)
        X=orth(X)
        for i in range(len(EB)-1,-1,-1):
            H=EB[i]@H
            if i%5==0:H=orth(H)
        return np.linalg.det(np.c_[X,orth(H)])
    def scan(s,ks):return np.array([s.det(k) for k in ks])
def GR(xi):
    """Gubser-Rocha: r0=1,Q=xi,  analytic u,w derivatives through r"""
    import sympy as sp
    r=sp.symbols('r',positive=True);Q=sp.nsimplify(xi)
    lb=-(sp.log(r)/4+sp.Rational(3,4)*sp.log(r+Q));lr=sp.diff(lb,r);D=lambda z:sp.diff(z,r)/lr
    vp=sp.log(1+Q/r)/2;u=sp.simplify(3*D(vp)**2/4);w=sp.simplify(-D(sp.log(r/(Q+r))))
    fs=[sp.lambdify(r,sp.simplify(z),'numpy') for z in(u,D(u),D(D(u)),w,D(w),D(D(w)))]
    lb0=-(.75*np.log(1+xi))
    rr=np.exp(np.linspace(np.log(1e14),0,200001));L=-(np.log(rr)/4+.75*np.log(rr+xi))-lb0
    sp1=CubicSpline(L,np.log(rr))
    def fun(l):
        R=np.exp(sp1(l))
        for _ in range(2):R=R-(-(np.log(R)/4+.75*np.log(R+xi))-lb0-l)/(-(1/(4*R)+.75/(R+xi)))
        return [z(R)*np.ones_like(l) for z in fs]
    return fun
if __name__=='__main__':
    for xi in(.3,1.,3.):
        b=BG(GR(xi),-9.);b.setup();print('GR',xi,'H',b.H,'vB2',b.vB2,3/(4+xi))
        ks=np.exp(np.linspace(np.log(.01),np.log(60),14));print(np.array2string(b.scan(ks),precision=4))
        b.setup(N1=1200,N2=350,tauh=11);print(np.array2string(b.scan(ks),precision=4))
