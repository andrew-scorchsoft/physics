# spherical charged stars in global AdS4. metric -f e^{lh} dt^2 + dr^2/f + r^2 dO. Background by Chebyshev least squares, radial modes as eigenproblem in G^2 (e^{Gt}), charge fixed.
import os; os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy.linalg as sl, sys
from numpy.polynomial import chebyshev as C
class Sph:
    def __init__(s,N,De,q,L=1.):
        s.N,s.De,s.q,s.L=N,De,q,L; k=np.arange(N); t=np.cos(np.pi*(k+.5)/N); s.x=(1+t)/2
        V=C.chebvander(t,N-1); Vi=np.linalg.inv(V); D=np.zeros((N,N))
        for j in range(N): c=np.zeros(N); c[j]=1; D[:,j]=C.chebval(t,C.chebder(c)) if j else 0
        s.Dx=2*D@Vi; s.e0=(C.chebvander(np.array([-1.]),N-1)@Vi)[0]; s.e1=(C.chebvander(np.array([1.]),N-1)@Vi)[0]
        s.r=L*s.x/(1-s.x); s.D=((1-s.x)**2/L)[:,None]*s.Dx; s.D2=s.D@s.D; s.P=(1+s.r**2)**(-De/2); s.dl=-De*s.r/(1+s.r**2)
    def bg(s,p0,guess,itmax=40,mode='phi0'):
        """unknown F,A,m,lh,mu ; phi=P F, f=1+r^2-r^2 m"""
        N,r,D,D2,De,q=s.N,s.r,s.D,s.D2,s.De,s.q; m2=De*(De-3); u=guess.copy(); I=np.eye(N); O=np.zeros((N,N)); z=np.zeros(N)
        for it in range(itmax):
            def res(u):
                F,A,m,l,mu=u[:N],u[N:2*N],u[2*N:3*N],u[3*N:4*N],u[4*N]
                P=s.P*F; Pp=s.P*(D@F+s.dl*F); Ppp=s.P*(D2@F+2*s.dl*(D@F)+(s.dl**2-De*(1-r**2)/(1+r**2)**2)*F)
                f=1+r*r-r*r*m; h=np.exp(l); X=q*q*A*A*P*P/(f*h); Ap=D@A; fp=2*r-2*r*m-r*r*(D@m)
                w=1/(1+r*r)
                e1=(f*(Ppp+Pp*(2/r+fp/f+(D@l)/2))-(m2-q*q*A*A/(f*h))*P)/s.P
                e2=(f*(D2@A+Ap*(2/r-(D@l)/2))-2*q*q*A*P*P)
                e3=(r*(D@m)+3*m-(Ap**2/h+2*f*Pp**2+2*m2*P*P+2*X)); e4=(D@l-4*r*(Pp**2+X/f))*(1+r)
                return np.concatenate([e1,e2,e3,e4,[s.e1@A-mu,s.e1@l,s.e0@F-p0]])
            R=res(u); J=np.empty((len(R),4*N+1)); uc=u.astype(complex)
            for j in range(4*N+1): uc[j]+=1e-30j; J[:,j]=res(uc).imag/1e-30; uc[j]-=1e-30j
            sc=1/np.abs(J).max(1); du=np.linalg.lstsq(J*sc[:,None],-R*sc,rcond=1e-15)[0]; st=np.abs(du).max(); u=u+min(1,.5/st)*du
            if st<1e-9: break
        return u,st
    def un(s,u): N=s.N; return u[:N],u[N:2*N],u[2*N:3*N],u[3*N:4*N],u[4*N]
    def QM(s,u):
        F,A,m,l,mu=s.un(u); Ax=s.Dx@A; Q=(s.e1@Ax)*s.L*1.   # A=mu-Q/r ; r=L/(1-x) -> A' x = Q/L
        # r^3 m -> 2M : m ~ (1-x)^3 2M/L^3
        g=m*s.r**3; j=np.argsort(s.x)[-3:]; return Q,g[s.x.argmax()]/2
    def modes(s,u,full=False):
        N,r,D,De,q=s.N,s.r,s.D,s.De,s.q; m2=De*(De-3); F,A,m,l,mu=s.un(u); P=s.P*F; Pp=s.P*(D@F+s.dl*F); f=1+r*r-r*r*m; rh=np.exp(l/2); Ap=D@A
        dg=lambda v:np.diag(v); wc=r**3*(1+r*r)**(-De-1.); Z=np.zeros((N,N))
        # operators from (p,s): phi_r=P0 p, c=wc s
        dw=3/r-2*(De+1)*r/(1+r*r); fr=[dg(s.P),Z]; frp=[dg(s.P)@(D+dg(s.dl)),Z]; c=[Z,dg(wc)]; cp=[Z,dg(wc)@(D+dg(dw))]
        ddw=-3/r**2-2*(De+1)*(1-r*r)/(1+r*r)**2; cpp=[Z,dg(wc)@(D@D+2*dg(dw)@D+dg(dw**2+ddw))]
        ddl=-De*(1-r*r)/(1+r*r)**2; frpp=[dg(s.P)@(D@D+2*dg(s.dl)@D+dg(s.dl**2+ddl)),Z]
        lp=4*r*(Pp**2+q*q*A*A*P*P/(f*f*rh**2)); fp=2*r-2*r*m-r*r*(D@m); Ppp=((m2-q*q*A*A/(f*rh**2))*P/f)-Pp*(2/r+fp/f+lp/2)
        T=lambda *a:[sum(dg(k)@o[i] for k,o in a) for i in range(2)]
        dlp=T((8*r*Pp,frp),(-8*r*q*q*A*A*P/(f*f*rh**2),fr),(-8*q*A/(r*f*rh),cp))
        g1=-4*r*Pp; g1p=-4*Pp-4*r*Ppp; g2=4*q*A/(r*f*rh); g2p=g2*(Ap/A-1/r-fp/f-lp/2)
        df=T((g1,fr),(g2,c)); dfp=T((g1p,fr),(g1,frp),(g2p,c),(g2,cp)); up=T((1+0*r,dfp),(.5+0*r,dlp))
        # c eq: (k c')' + (j fr)' -2q^2 rh c/r^2 - qA dlp/2 -(qA df)' = G^2 c/(r^2 f rh P^2)
        k=f*rh/(r*r*P*P); kp=k*(fp/f+lp/2-2/r-2*Pp/P); j=2*q*A/P; jp=j*(Ap/A-Pp/P)
        E2=T((k,cpp),(kp,cp),(j,frp),(jp,fr),(-2*q*q*rh/r**2,c),(-q*A/2,dlp),(-q*Ap,df),(-q*A,dfp)); w2=r*r*f*rh*P*P
        E1=T((f*rh,frpp),(f*rh*(2/r+fp/f+lp/2),frp),(-rh*m2-3*q*q*A*A/(f*rh),fr),(-2*q*A/(r*r*P),cp),(f*rh*Pp,up),(rh*m2*P,df)); w1=f*rh
        M=np.block([[dg(w1/s.P)@E1[0],dg(w1/s.P)@E1[1]],[dg(w2/wc)@E2[0],dg(w2/wc)@E2[1]]])
        ev=np.linalg.eigvals(M); ev=ev[np.isfinite(ev)]; return ev[np.argsort(-ev.real)]
def seed(s,p0):
    De=s.De;q=s.q; F=np.full(s.N,p0*1.); mu=De/q; return np.concatenate([F,np.full(s.N,mu),0*F,0*F,[mu]])
if __name__=='__main__':
    De=float(sys.argv[1]); q=De*float(sys.argv[2]); ps=np.array(eval(sys.argv[3])); s=Sph(int(sys.argv[4]),De,q,float(sys.argv[5]) if len(sys.argv)>5 else 1.); u=seed(s,ps[0]); pr=None
    for p0 in ps:
        g=u if pr is None else u+(u-pr[1])*(p0-pr[2])/(pr[2]-pr[0]); un,st=s.bg(p0,g if pr is None else g); 
        if st>1e-6: print(p0,'bad',st); break
        if pr is None: pr=(None,None,None)
        Q,M=s.QM(un); ev=s.modes(un); print('phi0 %.4f mu %.6f Q %.7f M %.7f  G^2 top: %s'%(p0,un[-1],Q,M,np.array2string(ev[:4],precision=5)),flush=True)
        pr=None; u=un
