# star family at fixed x: for each r give l0 (extrapolated zero of psi) and ln[ sqrt(h)(throat at l0)/sqrt(h)(centre) ]
from byr import *
def star(p,D,r,u):
    o=None
    for kT in (7,8,9,10,11,12,13,14,15,16,17):
        n=solve(p,D,r,u if o is None else o[0],kT)
        if n is None: return None if kT<15 else o
        o=n
    return o
def zero(p,D,r,u,s1=13.):
    k=np.sqrt(6+1/r**2); n2=nu2(D,p.q,r)
    def rhs(l,y): return p.rhs(l,y[:7])+[y[0]]
    T=16/k; s=solve_ivp(rhs,(1e-3,T),p.start(u[0],u[1]/p.q)+[0.],method='DOP853',rtol=1e-12,atol=1e-15,dense_output=True)
    out=[]
    for sm in (11.,12.5,14.):
        y=s.sol(sm/k); G=(y[6]/k+.5*y[5])/y[5]; n=np.sqrt(abs(n2))
        if n2>0: d=np.arctanh(n/G)/n if G>n else np.nan
        else: d=np.arctan(n/G)/n
        out.append(y[7]-d)       # ln sqrt(h) at l0 minus ln sqrt(h) at centre, ln sqrt h = k l + const in throat
    a,b,c=out; q=(c-b)/(b-a); return out+[c+(c-b)*q/(1-q)]
if __name__=='__main__':
    D,x,r,f0,qb,dr,rmax=[float(a) for a in sys.argv[1:8]]; p=P(D,D*x); u=np.array([f0,qb]); hist=[]; want=[float(a) for a in sys.argv[8:]]
    h=dr
    while r<=rmax+1e-9:
        g=u if len(hist)<2 else hist[-1][1]+(hist[-1][1]-hist[-2][1])*(r-hist[-1][0])/(hist[-1][0]-hist[-2][0])
        o=star(p,D,r,g)
        if o is None:
            if not hist: print('no start'); break
            h/=2; r=hist[-1][0]+h
            if h<1e-5: print('stop',r); break
            continue
        hist.append((r,o[0])); 
        nxt=[w for w in want if w>r+1e-9]
        if any(abs(w-r)<1e-9 for w in want): print('x=%.3f r=%.4f nu2=%+.5f nodes=%d lnratio(s=11,12,13)='%(x,r,o[1],o[2]),np.round(zero(p,D,r,o[0]),4),flush=True)
        h=min(h*1.4,dr); r=min([r+h]+nxt[:1]); 
        if not nxt: break
