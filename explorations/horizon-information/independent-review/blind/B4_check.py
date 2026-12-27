"""Blind check B4 (r_h=1). f=J', g=r_h d_v phi_H.  f = g + n*g, n = kernel from horizon to past null infinity.
Method 1 (time domain): Chebyshev in x=1/r gives n(v); Toeplitz matrices give true optimal pulses.
Method 2 (frequency domain): radial ODE gives greybody factor Gamma(w), independent of method 1."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS","2")
import numpy as np, scipy.linalg as sl
from scipy.integrate import solve_ivp, trapezoid
pi=np.pi; X1=4.493409457909064
def cheb(N):
    t=np.cos(pi*np.arange(N+1)/N); c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
    X=np.tile(t,(N+1,1)).T; D=np.outer(c,1/c)/(X-X.T+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,t
def kernel(vmax,dv,N=70):
    D,t=cheb(N); D=2*D; x=(1+t)/2                      # x[0]=1 horizon, x[-1]=0 infinity
    Q=np.zeros((N+1,N+1)); Q[1:,1:]=np.linalg.inv(D[1:,1:])   # chi_x=-x psi/2, chi(1)=0
    B=Q@np.diag(-x/2); L=B+np.diag((1-x)*x**2/2)@D
    E=sl.expm(L*dv); p=np.ones(N+1); out=[]
    for _ in range(int(round(vmax/dv))+1): out.append(B[-1]@p); p=E@p
    return np.array(out)
def gamma(w):
    # psi=exp(-iw r*)u ; F u''+(F'-2iw)u'-u/r^3=0, u regular at r=1
    R=1+1e-6; c1=1/(1-2j*w)
    f=lambda r,y:[y[1],(y[0]/r**3-(1/r**2-2j*w)*y[1])/(1-1/r)]
    rm=max(200,60/w); s=solve_ivp(f,(R,rm),[1+c1*1e-6,c1+0j],method="DOP853",rtol=1e-10,atol=1e-12)
    u,up=s.y[:,-1]; F=1-1/rm; psi=u; dpsi=F*up-1j*w*u     # d/dr*
    V=F/rm**3; k=np.sqrt(w*w-V); kp=0                    # WKB flux split
    A=(psi-dpsi/(1j*k))/2; return 1/(abs(A)**2*k/w)
if __name__=="__main__":
    n=kernel(1000,0.01); 
    print("n(0),n(1),n(5),n(20)",n[0],n[100],n[500],n[2000]," min dn",np.diff(n).min()," max",n.max())
    for v in(50,200,1000): print("  v(1/2-n) at",v,v*(.5-n[int(v/.01)]))
    # step response g+n*g=1 and C(s)
    dv=.01; K=6000; g=np.zeros(K); 
    for i in range(K): g[i]=(1-dv*(n[1:i+1]@g[:i][::-1]))/(1+dv*n[0]/2)
    C=np.r_[0,np.cumsum(g*g)*dv]
    S=[.01,.1,.25,.5,1,2,3,5,10,50]; c=np.cos(X1)
    print("s, C(s), and (d/r_h)*[extra M/I] for a-, b-optimal pulse")
    for s in S: q=C[int(round(s/dv))]; print(f"  {s:6} {q:.5f} {2*q:.4f} {2*(1-c)/(1+c)*q:.4f}")
    ws=np.r_[np.linspace(0,.02,5)[1:],np.linspace(.03,3,150)]; G=np.array([gamma(w) for w in ws])
    print("Gamma/4w^2 at",ws[0],G[0]/4/ws[0]**2," Gamma(.2),(1)",gamma(.2),gamma(1.))
    I=trapezoid(np.r_[4,G/ws**2],np.r_[0,ws])+1/ws[-1]
    print("C(inf) from frequency domain",I/pi)
    print("limits: a",pi**2," b",4*X1**2," c",4*pi**2," d",16*pi**2)
    print("d | (M/I)(d/r_h)^2: a, b | c s=1,5,40 | d s=1,5,40 | sine c, d by freq. domain | a bound")
    for d in(25,50,100,200,400):
        h=max(.05,d/2000); m=int(round(d/h)); st=int(round(h/.01)); L=m+int(round(40/h)); k=n[::st][:L+1]*h
        col=k[:L].copy(); col[0]=1+k[0]/2
        T=sl.solve_triangular(sl.toeplitz(col,np.zeros(L)),np.eye(L),lower=True)[:,:m]
        def low(rows,mean0):
            A=T[:rows]; H=A.T@A
            if mean0: e=np.ones(m)/np.sqrt(m); H=H-np.outer(e,e@H)-np.outer(H@e,e)+np.outer(e,e)*(e@H@e)+np.outer(e,e)*9
            return sl.eigh(H,eigvals_only=True,subset_by_index=[0,0])[0]*d*d
        r=[low(m,0),low(m,1)]+[low(m+int(round(s/h)),z) for z in(0,1) for s in(1,5,40)]
        out=[]
        for q in(1,2):                                    # sine pulses, all s
            z=np.linspace(1e-6,3,60001); a=q*pi/d; ft=a*a*(2-2*(-1)**q*np.cos(z*d))/(z*z-a*a+1e-14)**2
            out.append(trapezoid(ft*z*z*np.interp(z,np.r_[0,ws],np.r_[4,G/ws**2]),z)/pi/(d/2)*d*d)
        print(d,"|",*(f"{y:.2f}" for y in r),"|",*(f"{y:.2f}" for y in out),"|",f"{(1/d+1/pi)**-2:.3f}")
