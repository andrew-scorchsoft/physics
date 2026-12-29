"""D263 R-FLOOR. (1) Random settled media obey the Cauchy-Schwarz floor.
(2) An explicit local, bounded medium with every static sign right, whose extra power falls as 1/speed.
Units c=1, exchange written as X/k^2 with Einstein's X (energy = -C X/k^2, C=4 pi G, C=1 here).
Fields: 9 components A_ij (j is the vector index, i labels which momentum), one scalar phi.
Kinetic: (as/2)pi_(ij)^2+(aa/2)pi_[ij]^2+(b/2)pi_ii^2. Potential: quadratic in B_mi=eps_mjl d_j A_il:
(V2/2) sym-traceless^2 + (Va/2) antisym^2 + (Vt/6) trace^2. Gauss law d_j pi_ij=P_i. All coefficients positive => bounded."""
import os; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from r_floor_power import orbit
rng=np.random.default_rng(1)
I3=np.eye(3); eps=np.zeros((3,3,3))
for a,b_,c in [(0,1,2),(1,2,0),(2,0,1)]: eps[a,b_,c]=1; eps[a,c,b_]=-1
idx=lambda i,j:3*i+j
def projs():
    S=np.zeros((9,9));T=np.zeros((9,9));Tr=np.zeros((9,9))
    for i in range(3):
        for j in range(3):
            T[idx(i,j),idx(j,i)]=1
            for k in range(3): 
                if i==j: Tr[idx(i,i),idx(k,k)]=1/3
    return (np.eye(9)+T)/2,(np.eye(9)-T)/2,Tr
PS,PA,PT=projs()
def medium(as_,aa,b,V2,Va,Vt):            # k along z, |k|=1
    Kin=as_*PS+aa*PA+3*b*PT
    D=np.zeros((9,9))                     # B_{i m} = eps_{m z l} A_{i l}
    for i in range(3):
        for m in range(3):
            for l in range(3): D[idx(i,m),idx(i,l)]=eps[m,2,l]
    V=D.T@(V2*(PS-PT)+Va*PA+Vt*PT)@D
    return Kin,V
def stress(rho,tau,s2,p1,w):              # conserved stress, k along z, k=1, frequency w
    T=np.zeros((3,3)); T[2,2]=w*w*rho; T[0,0]=tau+s2; T[1,1]=tau-s2; T[0,2]=T[2,0]=w*p1; return T
def F(par,u,w,J):                         # exchange X at frequency w, k=1
    Kin,V=medium(*par); T=stress(*J,w); t=T.reshape(9)
    gauge=t@np.linalg.solve(V-w*w*np.linalg.inv(Kin),t)/2
    return gauge+.5*(J[0]+np.trace(T))**2/(1-w*w/u**2)
def params(u):
    """tensor speed 1; frame dragging fixed to Einstein; antisymmetric stiffness grows as u^2; b fixed by alpha_2=0"""
    aa=2+3*u*u; big=u*u; as_=2*aa/(aa-2)   # as*aa/(as+aa)=2
    V2=1/as_; w=1e-3
    def par(b): return (as_,aa,b,V2,big,big)
    f=lambda lb:(F(par(np.exp(lb)),u,w,(1,0,0,0))-.5)/w**2+.5
    return par(np.exp(brentq(f,-10,18)))
def power(par,u,e):
    """ratio of total power to Einstein's, angle averaged by Gauss points, time domain"""
    Kin,V=medium(*par); Ki=np.linalg.inv(Kin); lam,a=eigh(V,Ki)
    w,dvv,dnn,dB=orbit(e,400); dT=dvv-dnn
    xs,ws=np.polynomial.legendre.leggauss(6); ph=np.arange(8)*np.pi/4; tot=E=0
    for x,wx in zip(xs,ws):
        for p in ph:
            st=np.sqrt(1-x*x); n=np.array([st*np.cos(p),st*np.sin(p),x])
            e1=np.array([-np.sin(p),np.cos(p),0]); R=np.array([e1,np.cross(n,e1),n])
            t=np.einsum('ai,bj,ijt->abt',R,R,dT); g=wx/16
            v=t.reshape(9,-1)
            for q in range(9):
                if lam[q]>1e-2: tot+=g*np.sum(w*(a[:,q]@v)**2)/(2*lam[q]**1.5)
            tot+=g*np.sum(w*(.5*(t[2,2]/u**2+np.einsum('iit->t',t))**2))/u
            E+=g*np.sum(w*(.5*(t[0,0]-t[1,1])**2+2*t[0,1]**2))
    return tot/E
if __name__=="__main__":
    # (1) random media, trace-type modes: sum g_r^2=1/2, sum g_r g_t=1
    worst=9
    for _ in range(20000):
        n=rng.integers(1,6); gr=rng.normal(size=n); gr*=np.sqrt(.5)/np.linalg.norm(gr)
        gt=rng.normal(size=n)*rng.uniform(0,2); gt+=gr*(1-gr@gt)/(gr@gr); u=np.exp(rng.normal(size=n))
        if rng.random()<.5: gt=gr*u; gt/=gr@gt
        worst=min(worst,np.sum(gt**2/u)*np.sum(gr**2*u))
    print("min of (sum gt^2/u)(sum gr^2 u) over random media:",worst,"(floor 1)")
    # (2)
    w=1e-3
    print("u | rho-rho static, w^2 coeff | rho-tau | frame drag | tau-tau | P/PE at e=0, .0878, .617 | extra*u at .617")
    for u in [1,3,10,30,100,300]:
        par=params(u)
        rr=F(par,u,w,(1,0,0,0)); tt=F(par,u,w,(0,1,0,0)); rt=(F(par,u,w,(1,1,0,0))-rr-tt)
        print(u,"%.4f %.4f %.4f %.4f %.4f"%(rr,(rr-.5)/w**2,rt,F(par,u,w,(0,0,0,1)),tt),
              *["%.6f"%power(par,u,e) for e in (1e-6,.0878,.617)], "%.4f"%((power(par,u,.617)-1)*u), "b=%.3g"%par[2])
    par=(4,4,1e-9,.25,.25,.25); print("equal stiffness three photons + scalar, circular:",power(par,1,1e-6),"(A-SIGNS quotes 3.5)")
