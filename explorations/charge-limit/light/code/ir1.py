# scale-invariant solutions for the pure 1/r edge field mu=a/r (the far-end state of the n=1 family). ODE shooting, separate from the 2D code.
# ds2=-N(x)^2 e^{2s}dt^2+P(x)^2 ds^2+dx^2+B(x)^2 dphi^2, A=e^s w(x) dt, Phi(x)
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np; from scipy.integrate import solve_ivp; from scipy.optimize import root
X=9.
def shoot(P0,w0,F0,q,m2,full=False):
    def f(x,y):
        N,P,Pp,B,Bp,w,wp,F,Fp=y; p=Pp/P; b=Bp/B; Ex=wp/N; Es=w/N/P; n=p+2*w*wp/N**2; E2=Ex*Ex+Es*Es; u=w/N
        Ppp=-P*(p*(n+b)+1/P**2-3+Ex**2-Es**2+2*m2*F*F); Bpp=-B*(b*(n+p)-3+E2+2*m2*F*F)
        return [n*N,Pp,Ppp,Bp,Bpp,wp,2*q*q*w*F*F-(p+b-n)*wp,Fp,(m2-q*q*u*u)*F-(n+p+b)*Fp]
    e=1e-4; Es2=(w0/P0)**2; P2=(3+Es2-2*m2*F0**2-1/P0**2)/4; N2=P2+q*q*w0**2*F0**2; w2=q*q*w0*F0**2/2; F2=(m2-q*q*w0**2)*F0/4
    B3=-(4*0+2*(N2+P2)-3+Es2+2*m2*F0**2)/6
    y=[1+N2*e*e,P0*(1+P2*e*e),2*P0*P2*e,e+B3*e**3,1+3*B3*e*e,w0+w2*e*e,2*w2*e,F0+F2*e*e,2*F2*e]
    s=solve_ivp(f,(e,X),y,method='DOP853',rtol=1e-11,atol=1e-13,dense_output=full)
    if s.status!=0 or s.t[-1]<X: return None
    N,P,Pp,B,Bp,w,wp,F,Fp=s.y[:,-1]; o=dict(src=(Fp+2*F)*P if abs(m2+2)<1e-9 else np.nan,per=B/P,a=w/N*P,cond=F*P*P,N=N/P)
    # Einstein xx constraint as a check
    if full: o['s']=s
    return o
def solve(F0,q,P0,w0,m2=-2.):
    def g(v):
        o=shoot(v[0],v[1],F0,q,m2)
        return [10,10] if o is None or not np.isfinite(o['per']) else [o['src']/max(F0,1e-3),np.log(o['per'])]
    r=root(g,[P0,w0],tol=1e-10); ok=np.abs(r.fun).max()<1e-6; return ok,r.x,shoot(*r.x,F0,q,m2)
if __name__=='__main__':
    from scipy.optimize import brentq
    for P0 in (.9,.7287,.6): 
        g=lambda w:np.log(shoot(P0,w,0.,2.,-2.)['per']); ws=np.linspace(.02,1.2,30); v=[]
        for w in ws:
            try: v.append(g(w))
            except Exception: v.append(np.nan)
        j=[i for i in range(29) if np.isfinite(v[i]*v[i+1]) and v[i]*v[i+1]<0]; 
        for i in j: w=brentq(g,ws[i],ws[i+1]); print('bare rho0',P0,'w0',w,'a',shoot(P0,w,0.,2.,-2.)['a'],'closed form p',np.sqrt(P0**2*(1-P0)*(1+3*P0)))
