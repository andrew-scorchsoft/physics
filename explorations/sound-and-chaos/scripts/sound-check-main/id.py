# Independent check of the sound identity: neutral sourced flows, n=3 (quark-gluon-like), Gubser-Nellore potentials, own shooting.
# U=-n(n+1)cosh(g phi)+c2 phi^2 ; horizon b=1, q_h=1 then rescale. source j=lim phi b^{-s}; T b_h, s=b_h^-n.
import numpy as np,sys
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal
n=3;d=4
def mk(g,m2): # U''(0)=m2 (AdS radius 1) => -n d g^2+2c=m2
    c=(m2+n*d*g*g)/2
    return (lambda p:-n*d*np.cosh(g*p)+c*p*p, lambda p:-n*d*g*np.sinh(g*p)+2*c*p)
def flow(ph,U,Up,dense=False):
    X=U(ph);Ch=-X/n;p1=n*Up(ph)/X      # r_b=X/(n q b^{n+2}); r_b phi_b=U'/(q b^{n+2})
    e=1e-7
    # t=log b ; y=[phi, P=v phi_t (b r phi_b*b^d... ) , lnq, v]
    def F(t,y):
        p,P,lq,v=y; pt=P/v; u=pt*pt/(2*n); return [pt,d*P+Up(p)-P*u*0 -0*P, u, (d+u)*v+U(p)/n]
    # eq: (b r phi_b)_b=U'/(q b^{n+2}); r=v/(q b^d): (v phi_t/(q b^d))_t = U'/(q b^d) => P_t = P(d+u)+U'
    def F(t,y):
        p,P,lq,v=y; pt=P/v; u=pt*pt/(2*n); return [pt,(d+u)*P+Up(p),u,(d+u)*v+U(p)/n]
    s=solve_ivp(F,[-e,-14],[ph-p1*e,Ch*e*p1,-p1*p1/(2*n)*e,Ch*e],method='Radau',rtol=1e-10,atol=1e-13,dense_output=dense)
    return s,Ch
def data(ph,U,Up,sd):
    s,Ch=flow(ph,U,Up); lam=np.exp(-s.y[2,-1]); C=Ch/lam; j=s.y[0,-1]*np.exp(-sd*s.t[-1])
    # leading source with subleading fit
    return j,C,C/lam,s
def row(ph,g,m2):
    U,Up=mk(g,m2); sd=d/2-np.sqrt(d*d/4+m2)
    h=1e-3
    def src(p):
        s,Ch=flow(p,U,Up,True); t=np.array([-7.,-7.5,-8.]); y=s.sol(t)[0]*np.exp(-sd*t); return np.polyfit(np.exp(2*sd*t),y,1)[1],s,Ch
    L=[]
    for p in (ph-h,ph+h):
        j,s,Ch=src(p); lam=np.exp(-s.y[2,-1]); C=Ch/lam
        # physical: j_phys=j b_h^{-s}=1 -> b_h=j^{1/s}; T~C b_h^{-1}; entropy b_h^{-n}
        bh=j**(1/sd); L.append((np.log(C/bh),-n*np.log(bh)))
    cs2=(L[1][0]-L[0][0])/(L[1][1]-L[0][1])
    j,s,Ch=src(ph); lam=np.exp(-s.y[2,-1]); v2=(Ch/lam/lam)/(2*n)
    # min_{zeta(0)=1} E/(n C0): E/(nC0)= int[-u' z^2 + 2u z_tau^2 dtau] ; tau_t=C b^d/(q f)=Ch*b^d*q/v (C const, q(1)=1 norm)
    N=6000; t=np.concatenate([np.linspace(-12,-1e-1,N//2,endpoint=False),-np.geomspace(1e-1,2e-6,N//2)]); m=(t[1:]+t[:-1])/2;H=np.diff(t)
    p,P,lq,v=s.sol(m); pt=P/v;u=pt**2/(2*n); ptt=((d+u)*P+Up(p))/v-pt*((d+u)*v+U(p)/n)/v; ut=pt*ptt/n
    tt=Ch*np.exp(d*m+lq)/v; k=2*u/tt
    D=np.zeros(N);D[:-1]+=k/H-ut*H/2*1;D[1:]+=k/H-ut*H/2;o=-k/H
    # zeta(0)=1: Dirichlet at first node; Schur complement
    from scipy.linalg import solveh_banded
    A=D[1:];O=o[1:];rhs=np.zeros(N-1);rhs[0]=-o[0]
    neg=int((eigh_tridiagonal(A/ (1),O,eigvals_only=True,select='i',select_range=(0,1))<0).sum())
    from scipy.linalg import solve_banded
    ab=np.zeros((3,N-1));ab[0,1:]=O;ab[1]=A;ab[2,:-1]=O
    z=solve_banded((1,1),ab,rhs); E=D[0]+o[0]*z[0]
    csE=(1+E)/n; S=1-cs2; B=(n+1)/(2*n)*np.exp(2-2*(n+1)/(n*(2-S))) if S<2 else 0
    # refine: best possible ratio
    print('g=%.3f m2=%.2f phih=%.2f cs2=%.6f fromE=%.6f v2=%.5f floor=%.5f (1+(n-1)..)/2=%.5f neg=%d %s'%(g,m2,ph,cs2,csE,v2,B,(1+cs2)/2,neg,'ok' if v2>=B-1e-7 or neg else 'BELOW'),flush=True)
if __name__=='__main__':
    g,m2=float(sys.argv[1]),float(sys.argv[2])
    for ph in map(float,sys.argv[3:]):
        try: row(ph,g,m2)
        except Exception as ex: print(ph,'fail',repr(ex)[:100])
