# BVP: static T=0 horizonless charged solitons in global AdS4 at fixed mu (Newton, Chebyshev). unknowns G=F/(1+r^2), X=ln h, phi, P (psi=(1-x)P)
import numpy as np,sys,os
BE=float(os.environ.get("BE","0"))
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N);c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T;dX=X-X.T;D=np.outer(c,1/c)/(dX+np.eye(N+1));D-=np.diag(D.sum(1));return D,x
class S:
    def __init__(s,N=60,c=1.,al=0.):
        s.al=al;s.be=0. if BE is None else BE*al
        D,z=cheb(N);s.x=(1+z)/2;s.D=2*D;s.D2=s.D@s.D;s.n=N+1;x=s.x  # x[0]=1 infinity, x[-1]=0 centre
        s.c=c
        with np.errstate(divide='ignore'): s.r=c*x/(1-x)
        s.xr=(1-x)**2/c; s.xrr=-2*(1-x)**3/c**2
    def loc(s,u,ux,uxx,Del,q):
        # interior eqs multiplied by suitable powers. i index interior
        G,X,f,P,D=u;Gx,Xx,fx,Px,Dx=ux;Gxx,Xxx,fxx,Pxx,Dxx=uxx
        x=s.x[1:-1];r=s.r[1:-1];w=1+r*r;a=s.xr[1:-1];b=s.xrr[1:-1];m2=Del*(Del-3)*np.exp(2*s.be*D)
        F=G*w;Fr=Gx*a*w+2*r*G;Xr=Xx*a;fr=fx*a;frr=fxx*a*a+fx*b
        p=(1-x)*P;px=(1-x)*Px-P;pxx=(1-x)*Pxx-2*Px;pr=px*a;prr=pxx*a*a+px*b
        h2=np.exp(2*X);A2=f*f/(h2*F);al=s.al;Dr=Dx*a;Drr=Dxx*a*a+Dx*b;ed=np.exp(-2*al*D)
        e1=Xr-2*r*(pr**2+q*q*A2*p*p/F)-r*Dr**2
        e2=1-F-r*Fr-r*r*(-3+ed*fr*fr/h2+F*Dr**2+2*F*pr**2+2*q*q*A2*p*p+2*m2*p*p)
        e3=frr+(2/r-Xr-2*al*Dr)*fr-2*q*q*p*p*f/F/ed
        e4=F*prr+(Fr+F*Xr+2*F/r)*pr+(q*q*A2-m2)*p
        e5=F*Drr+(Fr+F*Xr+2*F/r)*Dr-al*ed*fr*fr/h2-2*s.be*m2*p*p
        return np.array([e1*r*r/(1+r),e2/w,e3*w*(1+r)*r/w*1.0,e4*r/(1+r)*(1+r),e5*r])
    def res(s,U,Del,q,mu,jac=True):
        n=s.n;u=U.reshape(5,n);ux=u@s.D.T;uxx=u@s.D2.T;I=slice(1,-1)
        R=np.zeros((5,n));R[:,I]=s.loc(u[:,I],ux[:,I],uxx[:,I],Del,q)
        # BC infinity idx0 ; centre idx -1. G: first order ->G(0)=1, and at inf G=1 (consistency auto): impose G=1 at centre and at inf
        c=s.c
        R[0,0]=u[1,0];R[0,-1]=ux[1,-1];R[1,0]=u[0,0]-1;R[1,-1]=u[0,-1]-1;R[2,0]=u[2,0]-mu;R[2,-1]=ux[2,-1];R[3,0]=u[3,0]
        R[3,-1]=ux[3,-1]-u[3,-1];R[4,0]=u[4,0];R[4,-1]=ux[4,-1]
        if not jac:return R.ravel()
        J=np.zeros((5*n,5*n));eps=1e-30
        row=lambda e:np.arange(1,n-1)+e*n
        for v in range(5):
            for k,M in ((0,np.eye(n)),(1,s.D),(2,s.D2)):
                a=[u[:,I].astype(complex),ux[:,I].astype(complex),uxx[:,I].astype(complex)];a[k][v]+=1j*eps
                d=s.loc(*a,Del,q).imag/eps
                for e in range(5):J[row(e),v*n:(v+1)*n]+=d[e][:,None]*M[1:-1]
        J[0,n]=1;J[n-1,n:2*n]=s.D[-1];J[n,0]=1;J[2*n-1,n-1]=1;J[2*n,2*n]=1;J[3*n-1,2*n:3*n]=s.D[-1];J[3*n,3*n]=1;J[4*n-1,3*n:4*n]=s.D[-1];J[4*n,4*n]=1;J[5*n-1,4*n:]=s.D[-1];J[4*n-1,4*n-1]-=1
        # bordered derivs
        dq=np.zeros((5,n));dq[:,I]=s.loc(u[:,I],ux[:,I],uxx[:,I],Del,q+1e-30j).imag/1e-30
        dm=np.zeros((5,n));dm[2,0]=-1
        return R.ravel(),J,dq.ravel(),dm.ravel()
    def newton(s,U,Del,q,mu,it=25,tol=1e-9,verb=0):
        for i in range(it):
            R,J,_,_=s.res(U,Del,q,mu);d=np.linalg.solve(J,-R);m=abs(d).max();U=U+d*min(1,.5/m if m>.5 else 1)
            if verb:print(i,abs(R).max(),m)
            if not np.isfinite(m) or m>1e6:return U,False
            if m<tol:return U,U.reshape(5,-1)[0].min()>0
        return U,False
    def info(s,U):
        u=U.reshape(5,-1);return dict(D0=u[4,-1],psi0=u[3,-1],N0=np.exp(u[1,-1]),phi0=u[2,-1],Gmin=u[0].min(),q=None,ratio=(u[2]/np.sqrt(np.exp(2*u[1])*u[0]*(1+np.where(np.isfinite(s.r),s.r,0)**2)))[1:].max(),pmin=u[3][1:].min())
    def cont(s,U0,lam0,U1,lam1,Del,fix,par,ds,steps,stop=lambda *a:False,dsmax=.3,wt=None):
        """pseudo arclength in par ('q' or 'mu') with other fixed; returns list"""
        out=[];n4=len(U0);w=1/np.sqrt(n4)
        for k in range(steps):
            t=(U1-U0)*w;tl=lam1-lam0;nr=np.sqrt(t@t+tl*tl);t/=nr;tl/=nr
            ok=False
            while ds>1e-5:
                U=U1+ds*t/w;l=lam1+ds*tl
                for i in range(12):
                    q,mu=(l,fix) if par=='q' else (fix,l)
                    R,J,dq,dm=s.res(U,Del,q,mu)
                    A=np.zeros((n4+1,n4+1));A[:n4,:n4]=J;A[:n4,-1]=dq if par=='q' else dm;A[-1,:n4]=t*w;A[-1,-1]=tl
                    rhs=-np.r_[R,(t*w)@(U-U1)+tl*(l-lam1)-ds]
                    try:d=np.linalg.solve(A,rhs)
                    except np.linalg.LinAlgError:break
                    m=abs(d).max()
                    if not np.isfinite(m) or m>50:break
                    U=U+d[:-1];l+=d[-1]
                    if m<1e-9:ok=U.reshape(5,-1)[0].min()>0;break
                if ok:break
                ds/=2
            if not ok:break
            out.append((l,U));U0,lam0,U1,lam1=U1,lam1,U,l
            if i<4:ds=min(ds*1.4,dsmax)
            if stop(l,U):break
        return out
def start(s,Del,q,eps=.1,mu=None):
    """small soliton: psi=eps (1+r^2)^(-Del/2), solve"""
    r=s.r;x=s.x
    with np.errstate(invalid='ignore'): p=eps*(1+r*r)**(-Del/2);P=np.where(x<1,p/np.where(x<1,1-x,1),0)
    mu0=Del/q; n=s.n
    U=np.r_[np.ones(n),np.zeros(n),mu0*np.ones(n),P,np.zeros(n)]
    # impose amplitude: solve bordered for mu with psi0=eps
    mu=mu0
    for i in range(30):
        R,J,dq,dm=s.res(U,Del,q,mu);N4=5*n;A=np.zeros((N4+1,N4+1));A[:N4,:N4]=J;A[:N4,-1]=dm;A[-1,4*n-1]=1
        d=np.linalg.solve(A,-np.r_[R,U[4*n-1]-eps]);U=U+d[:-1];mu+=d[-1]
        if abs(d).max()<1e-10:return U,mu
    raise RuntimeError('start')
