# Newton on (f0,qb0,r): R(T)=r, R'(T)=0, slow mode=0 at kT; continuation in D,x
from fam import *
VERB=0
def F(D,q,u,kT):
    p=P(D,q); r=u[2]; n2=nu2(D,q,r)
    if n2<0 or r<=0: return None
    k=np.sqrt(6+1/r**2); T=kT/k
    s=solve_ivp(p.rhs,(1e-3,T),p.start(u[0],u[1]/q),method='DOP853',rtol=1e-13,atol=1e-15); y=s.y[:,-1]
    if s.t[-1]<T*.999: return None
    return np.array([y[3]-r,y[4]/k,(y[6]/k+(.5+np.sqrt(n2))*y[5])])
def newton(D,q,u,kT,tol=1e-12):
    for it in range(30):
        f=F(D,q,u,kT)
        if f is None: return None
        J=np.zeros((3,3))
        for i in range(3):
            h=min(1e-8,1e-3*np.exp(-kT)); a=u.copy();a[i]+=h;b=u.copy();b[i]-=h; A,B=F(D,q,a,kT),F(D,q,b,kT)
            if A is None or B is None: return None
            J[:,i]=(A-B)/2/h
        d=-np.linalg.solve(J,f); u=u+d
        if np.abs(d).max()<tol: return u
        if np.abs(d).max()>1: return None
    return u if np.abs(d).max()<1e-8 else None
def go(D0,q0,u,D1,q1,n):
    us=[u]; 
    for i in range(1,n+1):
        t=i/n; g=us[-1] if len(us)<2 else 2*us[-1]-us[-2]
        for kT in ((4,6,8,10,12,14) if len(us)<3 else (6,8,10,12,14)):
            g=newton(D0+(D1-D0)*t,q0+(q1-q0)*t,g,kT)
            if g is None: return None,i
        us.append(g); print('   ..',i,g,flush=True) if VERB else None
    return us[-1],n
def report(D,q,u):
    if u is None: print('no convergence',D,q); return None
    o=[]
    for kT in (11,14,16):
        v=newton(D,q,u,kT); o.append(v)
        u=v if v is not None else u
    print('D=%.4f x=%.6f q=%.5f '%(D,q/D,q),' | '.join('none' if v is None else 'f0=%.6f qb0=%.6f r=%.6f'%tuple(v) for v in o),' nu2=%.5f'%nu2(D,q,u[2]),flush=True); return u
if __name__=='__main__':
    u=np.array([.2836933,6.702724,.706741]); u=report(8.,8.16,u); base=u
    for x in (1.01,1.005,1.0): 
        v,_=go(8.,8.16,base,8.,8*x,20); report(8.,8*x,v)
    v,_=go(8.,8.16,base,8.,8.4,40); report(8.,8.4,v) if v is not None else print('1.05 fail',_)
    v,_=go(8.,8.16,base,10.,10.2,60); report(10.,10.2,v)
    D=1.5+np.sqrt(102.25)
    w,_=go(10.,10.2,v,D,D*1.02,50); w=report(D,D*1.02,w); q=D*1.02
    for Q in (.60,.59,.58,.57,.56):
        w,_=go(D,q,w,D,20*Q,40); q=20*Q
        if w is None: print('fail',Q,_);break
        w=report(D,q,w); r=w[2]; print('   paper q=%.3f r*=%.4f M*=%.4f'%(Q,r,10*(r+2*r**3)))
