"""Most compact stable star whose matter obeys p <= x*eps everywhere (x=1/3: trace anomaly never negative) and dp/deps <= s.
Candidate matter: p = s(eps-1) until p = x*eps, then p = x*eps. Critical (last stable) star by the radial mode in love.cpp,
checked by the turning point of the mass and by a second integrator (SciPy, independent.star2).
search(): differential evolution over general layered matter, to try to beat the candidate."""
import sys,os,numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../../ligo/tidal/scripts'))
from love import star
from independent import star2
def matter(s,x=1/3):
    if s<=x: return [0.],[1.],[1/s]
    p1=1/(1/x-1/s); return [0.,p1],[1.,p1/x],[1/s,1/x]
def last(s,x=1/3,tol=1e-11):
    L=matter(s,x); a,b=1e-3,50*s
    for _ in range(60):
        m=(a*b)**.5; r=star(*L,m,tol)
        if r and r['ok']: a=m
        else: b=m
    return a,star(*L,a,tol),L
def turning(s,x=1/3):
    from scipy.optimize import minimize_scalar
    L=matter(s,x); pc,_,_=last(s,x)
    o=minimize_scalar(lambda t:-star2(*map(np.array,L),np.exp(t))['M'],bounds=(np.log(pc*.7),np.log(pc*1.4)),method='bounded',options=dict(xatol=1e-6))
    r=star2(*map(np.array,L),np.exp(o.x)); return np.exp(o.x),r
def layers(v,s,x,n):
    """v: log central pressure, then n log pressure steps, n softness extras, n jumps (log). Surface density 1."""
    pc=np.exp(v[0]); w=np.exp(v[1:n+1]); P=np.concatenate([[0],np.cumsum(w)/w.sum()*pc]); e=1.; p_,e_,k_=[],[],[]
    for i in range(n):
        dj=max(0.,v[2*n+1+i]) if i else 0.
        e+=dj; k=1/s+max(0.,v[n+1+i]); d=P[i+1]-P[i]; e2=e+k*d
        if e2<P[i+1]/x: k=(P[i+1]/x-e)/d; e2=P[i+1]/x
        p_.append(P[i]);e_.append(e);k_.append(k); e=e2
    return p_,e_,k_
def search(s,x=1/3,n=7,seed=0,maxiter=400,pop=12):
    from scipy.optimize import differential_evolution
    def F(v):
        r=star(*layers(v,s,x,n),np.exp(v[0])*(1-1e-12),1e-7); return -r['C'] if r and r['ok'] else 0.
    B=[(-3,3)]+[(-3,3)]*n+[(-3,6)]*n+[(-2,3)]*n
    o=differential_evolution(F,B,seed=seed,maxiter=maxiter,popsize=pop,tol=1e-10,polish=False); return -o.fun,o.x
if __name__=='__main__':
    print('s   C_star(all)   C_trace   pc/ec  pc/p1   M  | turning-point C (second code)')
    for s in (1.,.9,.8,.7,.6,.5,.45,.42,.4):
        c0=last(s,10.)[1]['C']; pc,r,L=last(s); t=turning(s); ec=max(1+pc/s,3*pc); p1=1/(3-1/s)
        print('%.2f  %.6f  %.6f  %.4f  %.4f  %.5f | %.6f  Lambda %.3f'%(s,c0,r['C'],pc/ec,pc/p1,r['M'],t[1]['C'],r['L']),flush=True)
    for sd in range(3): c,v=search(1.,seed=sd); print('search s=1 seed',sd,round(c,6),flush=True)
