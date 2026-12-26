"""Try to beat the one-segment star: minimise Lambda over stable layered stars with dp/deps<=s.
usage: search_min.py s seed. Differential evolution, central pressure 1, 2 to 6 layers, any jumps.
A trial that is unstable is pulled back to stability by shrinking the central pressure."""
import sys,numpy as np
from love import *
def build(x,s,n):
    # x in [0,1]^(3n): widths, slopes, jumps
    w=x[:n]**3+1e-9; p=np.concatenate([[0],np.cumsum(w)[:-1]]);S=w.sum(); p=p/S; w=w/S
    u=x[n:2*n]; k=(1/s)*np.where(u<.5,1.,1/np.maximum(1-(u-.5)*1.98,1e-2))
    v=x[2*n:]; j=np.where(v<.3,0,((v-.3)/.7)**3*20)*1.0
    e=np.zeros(n); E=0.
    for i in range(n):
        E+=(j[i] if i else 10**(-3+4*v[0])/s*.4); e[i]=E; E+=k[i]*w[i]
    return p,e,k
def best_q(p,e,k,tol=1e-7):
    r=star(p,e,k,1.,tol)
    if r and r['ok']: return r,1.
    a,b=0.,1.
    for _ in range(14):
        m=.5*(a+b); r=star(p,e,k,m,tol)
        if r and r['ok']: a=m
        else: b=m
    return (star(p,e,k,a,tol) if a>0 else None),a
if __name__=='__main__':
    s=float(eval(sys.argv[1])); seed=int(sys.argv[2]); R=np.random.default_rng(seed); L0=linear(s,qmax(s))['L']
    for n in (2,3,4,6):
        d=3*n; N=12*d; P=R.random((N,d))
        def F(x):
            r,_=best_q(*build(x,s,n)); return np.log(r['L']) if r and r['L']>0 else 99.
        f=np.array([F(x) for x in P]); ng=250; rmin=f.min(); neval=N
        for g in range(ng):
            for i in range(N):
                a,b,c=P[R.integers(0,N,3)]; best=P[f.argmin()]
                t=(P[i]+.6*(best-P[i])*(R.random()<.5)+.6*(b-c)) if R.random()<.7 else a+.7*(b-c)
                t=np.where(R.random(d)<.8,t,P[i]); t=np.where((t<0)|(t>1),R.random(d),t); y=F(t); neval+=1
                if y<f[i]: P[i],f[i]=t,y
        x=P[f.argmin()]; p,e,k=build(x,s,n); r,q=best_q(p,e,k,1e-10)
        print(f"s={s:.4f} seed={seed} n={n} evals={neval} best={r['L']:.6f} linear={L0:.6f} ratio={r['L']/L0:.6f} C={r['C']:.5f} q={q:.4f} p={np.round(p,4)} e={np.round(e,4)} ks={np.round(k*s,3)}",flush=True)
