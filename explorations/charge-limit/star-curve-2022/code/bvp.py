# independent check: collocation (scipy solve_bvp) on the paper's own radial equations, first-order form.
# unknowns u=(M1=m/x, delta=ln sigma, psi, phi=N psi', w=omega-eV, E=V'/sigma).  Continuation in Q_N from the linear solution.
import numpy as np, sys
from scipy.integrate import solve_bvp
al=.1; Lam=-1/6
def solve(e,Qs,X=60.,tol=1e-8,verbose=True,guess=None,fix='Q'):
    S=np.diag([-1.,0,0,-2.,0,-2.])
    def f(x,u):
        M1,d,s,phi,w,E=u; N=1-2*M1; sg=np.exp(d); ex=np.exp(-s*s); a2=w*w*s*s/(N*sg*sg)
        with np.errstate(all='ignore'):
            kin=phi*phi/N
            dd=2*al*x*(a2+kin)/N
            return np.array([x*Lam/2+al*x*(1-ex+a2+E*E/2+kin), dd, phi/N, -dd*phi+(ex-w*w/(N*sg*sg))*s, -e*E*sg, -2*e*w*s*s/(N*sg)])
    x=guess[0] if guess else np.concatenate([np.linspace(0,10,200),np.linspace(10,X,200)[1:]])
    if guess: u=guess[1]
    else:
        a=.1; s=a*(1+x*x/18)**-3.; u=np.zeros((6,x.size)); u[0]=-x*x/36; u[2]=s; u[3]=(1+x*x/18)*np.gradient(s,x); u[4]=2**.5
        # Q_N for this amplitude
    out=[]
    for q in Qs:
        def bc(a,b):
            N=1-2*b[0]
            return np.array([a[0],a[3],a[5],b[1],b[3]*X/N+6*b[2],(b[5]*X*X+e*q) if fix=='Q' else a[2]-q])
        r=solve_bvp(f,bc,x,u,S=S,tol=tol,max_nodes=100000)
        if not r.success: print('fail at Q',q,r.message); break
        x,u=r.x,r.y; N=1-2*u[0]; i=np.argmin(N); xx=np.linspace(x[max(i-2,0)],x[min(i+2,x.size-1)],4001); Nf=1-2*r.sol(xx)[0]; j=np.argmin(Nf)
        Qe=u[5,-1]*X*X; Om=u[4,-1]-e*Qe/X; M=u[0,-1]*X-Lam*X**3/6+al*Qe**2/(2*X)
        out.append((-Qe/e,u[2,0],Om,M,Nf[j],xx[j],np.exp(u[1,0]),x.size,r.rms_residuals.max()))
        if verbose: print('QN %.6f psi0 %.8f Om %.8f M %.8f Nmin %.6e rmin %.6f sig0 %.6e nodes %d res %.1e'%out[-1],flush=True)
    return out,(x,u)
if __name__=='__main__':
    e=float(sys.argv[1]); 
    if e==.45: Q=[.07,.2,.5,1,1.4126540882344774,2,3,4,5,6,7,8,10,12,14,15.8,18,22,28,35,45,60,80,100,115,130,140,148,152,155.7837770664826,158,160,161,162]
    elif e==.4: Q=[.07,.2,.5,1,2,3,4,5,5.5,5.8]
    else: Q=[.07,.2,.5,1,2,3,4,5,6.8,8.3,10,12,14,16,19,23.26,30,46]
    t=float(sys.argv[2]); o,g=solve(e,Q if e!=.4 else [.1,.5,1,2,3,4],tol=t)
    if e==.4: solve(e,[1.3,1.6,1.9,2.2,2.5,2.8,2.9,3.0,3.1,3.1597],tol=t,guess=g,fix='psi')
