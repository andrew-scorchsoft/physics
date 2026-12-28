# family parametrised by throat radius r: unknown f0,b0; F=(R(T)-r,R'(T)). Reports slow-mode sign, nodes.
from fam import *
def solve(p,D,r,u,kT=16):
    k=np.sqrt(6+1/r**2); T=kT/k
    def F(u,T):
        s=solve_ivp(p.rhs,(1e-3,T),p.start(u[0],u[1]/p.q),method='DOP853',rtol=1e-13,atol=1e-16)
        y=s.y[:,-1]
        if s.t[-1]<T*.999: return None
        return np.array([y[3]-r, y[4]/k])
    for t in (T,):
        for it in range(25):
            f=F(u,t)
            if f is None: return None
            J=np.zeros((2,2))
            for i in range(2):
                h=min(1e-8,1e-3*np.exp(-kT)); v=u.copy(); v[i]+=h; w=u.copy(); w[i]-=h
                a,b=F(v,t),F(w,t)
                if a is None or b is None: return None
                J[:,i]=(a-b)/(2*h)
            du=-np.linalg.solve(J,f)
            u=u+du
            if np.abs(du).max()<1e-13: break
        if np.abs(f).max()>1e-4: return None
    s=solve_ivp(p.rhs,(1e-3,T),p.start(u[0],u[1]/p.q),method='DOP853',rtol=1e-13,atol=1e-16,dense_output=True)
    L=np.linspace(.01,T*.999,2000); y=s.sol(L); n2=nu2(D,p.q,r); nu=np.sqrt(max(n2,0))
    nodes=int(np.sum(np.diff(np.sign(y[5]))!=0)); 
    g=lambda c:(lambda z:(z[6]/k+(.5)*z[5])/z[5])(s.sol(c/k))   # dln psi/ds, psi=f e^{s/2}, s=k l
    return u,n2,nodes,[g(c) for c in (6,8,10,12,14)]
if __name__=='__main__':
    D,x,r,f0,qb,dr,N=[float(a) for a in sys.argv[1:8]]; p=P(D,D*x); u=np.array([f0,qb]); up=None; 
    for i in range(int(N)):
        o=None
        for kT in (8,10,12,14,16):
            o=solve(p,D,r,u if o is None else o[0],kT)
            if o is None: print('fail',r,kT); break
        if o is None: break
        print('r=%.4f f0=%.8f qb0=%.8f nu2=%+.5f nodes=%d dlnpsi/ds at s=6..14: '%(r,*o[0],o[1],o[2]),' '.join('%+.4f'%g for g in o[3]),' 1/s@14=%.4f'%(1/14),flush=True)
        n=o[0]; u=n if up is None else 2*n-up; up=n; r+=dr
