"""brute scan of cores: for psi0,b0 grid shoot in rho until w=0 (closes) , psi=0 (node) or r large. Bisect every closes/doesn't boundary -> endless throat radius there."""
from shoot import *
from interior import nh
import warnings;warnings.filterwarnings('ignore')
e=float(sys.argv[1]);RM=float(sys.argv[2])
def go(p0,b0,tol=1e-8):
    r0=1e-3/max(1,b0)
    ev=[lambda t,y:y[0]-RM,lambda t,y:y[1],lambda t,y:y[2],lambda t,y:y[2]-30]
    for q in ev:q.terminal=True
    s=solve_ivp(lambda t,y:rhs(y[:,None],e)[:,0],(r0,150),ser(p0,b0,e,r0),method='DOP853',rtol=tol,atol=1e-12,events=ev)
    k=[i for i in range(4) if len(s.t_events[i])]
    j=np.argmin(s.y[1]);return (k[0] if k else 9),s.y[:,j],s.y[:,-1]
for p0 in np.r_[.1:1.:.15,1:3:.25,3:8.1:.75]:
    G=np.geomspace(.03,300,45);c=[go(p0,b)[0]==1 for b in G];out=[]
    for i in range(44):
        if c[i]!=c[i+1]:
            lo,hi=G[i],G[i+1]
            for _ in range(40):
                m=np.sqrt(lo*hi)
                if (go(p0,m,1e-10)[0]==1)==c[i]: lo=m
                else: hi=m
            k,yj,ye=go(p0,lo if not c[i] else hi,1e-10);x=yj[0]
            out.append('b0=%.6g x=%.4f w=%.1e psi=%.2e nu2=%.3f exit=%d'%(lo,x,yj[1],yj[2],nh(x,e)[2],k))
    print('psi0=%.3f'%p0,'closes for',sum(c),'of 45 |',' ; '.join(out),flush=True)
