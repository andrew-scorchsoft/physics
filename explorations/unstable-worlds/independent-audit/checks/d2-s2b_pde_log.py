# same PDE, stretched radial grid tan(chi)=sinh(r), r=u*Rw(T): needed for the small-nu case m2=-4.45, large wall
import numpy as np
from s2_pde import lam_exact
def run(m2,rw,ee,N):
    u=(np.arange(N)+.5)/N; du=1/N; S=np.sinh(rw); C=np.cosh(rw)
    def g(T):
        tn=np.tan(T)/np.tanh(rw); ch=np.sqrt(1+tn*tn); X=S*ch; R=np.arcsinh(X)
        dtn=1/np.cos(T)**2/np.tanh(rw); return R, S*tn/ch*dtn/np.sqrt(1+X*X), tn
    def rhs(T,p,q):
        R,Rd,_=g(T); r=u*R; c=np.cosh(r); s=np.sinh(r); cw=np.cosh(R)
        P=np.concatenate(([p[0]],p,[-2*p[-1]+p[-2]/3])); pw=-(3*p[-1]-p[-2]/3)/du
        qw=-Rd*pw/R; Q=np.concatenate(([q[0]],q,[(8*qw-6*q[-1]+q[-2])/3]))
        pu=(P[2:]-P[:-2])/(2*du); puu=(P[2:]-2*P[1:-1]+P[:-2])/du**2; qu=(Q[2:]-Q[:-2])/(2*du)
        # phi_TT = c^2 phi_rr + c s phi_r + 3 c^2/s * c phi_r... (1/tan^3) d_chi(tan^3 d_chi), d_chi=c d_r, tan=s
        return q+u*Rd/R*pu, u*Rd/R*qu+c*c*puu/R**2+(c*s+3*c**3/s)*pu/R-m2*c*c*p, pw
    r=u*rw; s=(r-.45*rw)/(.35*rw); p=np.where(abs(s)<1,np.exp(-1/np.maximum(1-s*s,1e-12)),0.); q=0*p
    T=0; Te=np.arctan(np.tanh(rw)*np.sinh(ee)); o=[]
    while T<Te-1e-14:
        R,Rd,_=g(T); dt=min(.8*du*R/np.cosh(R),Te-T,.01*(np.pi/2-T))
        a=rhs(T,p,q); b=rhs(T+dt/2,p+dt/2*a[0],q+dt/2*a[1]); c=rhs(T+dt/2,p+dt/2*b[0],q+dt/2*b[1]); d=rhs(T+dt,p+dt*c[0],q+dt*c[1])
        X=np.arctan(np.sinh(R)); V=Rd/np.cosh(R)
        o.append((np.arcsinh(g(T)[2]),abs(a[2]/R)*np.sqrt(1-V*V)))
        p=p+dt/6*(a[0]+2*b[0]+2*c[0]+d[0]); q=q+dt/6*(a[1]+2*b[1]+2*c[1]+d[1]); T+=dt
    return np.array(o)
if __name__=='__main__':
    for m2,rw,ee,Ns in [(-7.2,4.0,2.2,(200,400)),(-4.45,7.0,2.4,(150,300))]:
        for N in Ns:
            o=run(m2,rw,ee,N); k=o[:,0]>ee-.6
            print(f'm2={m2} rho_w={rw} N={N}: PDE slope {np.polyfit(o[k,0],np.log(o[k,1]),1)[0]:.4f}  separated {lam_exact(m2,rw):.4f}',flush=True)
