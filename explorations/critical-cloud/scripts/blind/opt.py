import numpy as np,sys
from scipy.optimize import minimize,differential_evolution
from multiprocessing import Pool
# vectorless RK4 in u with layers. params: for N nodes in u: k_i>=0 (soft), J_i>=0 (jump) ; mode fast/slow
def run(k,J,mode,U,n=60,full=False):
    # u from U[0] to U[-1]; layer i on [U[i],U[i+1]] with K=x*(1+k_i); jump J_i at U[i+1]
    e=np.exp(U[0]); x=e*e/3; y=e*e; L=9.0; best=x; tr=[]
    def f(x,y,L,kk):
        K=x*(1+kk); return y-x,y*(2-K),-K*L*L/y+6*L-4*y-y*L/x
    # initial L with layer-0 k: K q=3 -> L=9/(1+k)
    L=9/(1+k[0])
    for i in range(len(k)):
        h=(U[i+1]-U[i])/n; kk=k[i]
        for _ in range(n):
            a=f(x,y,L,kk); b=f(x+h/2*a[0],y+h/2*a[1],L+h/2*a[2],kk); c=f(x+h/2*b[0],y+h/2*b[1],L+h/2*b[2],kk); d=f(x+h*c[0],y+h*c[1],L+h*c[2],kk)
            nx=x+h/6*(a[0]+2*b[0]+2*c[0]+d[0]);ny=y+h/6*(a[1]+2*b[1]+2*c[1]+d[1]);nL=L+h/6*(a[2]+2*b[2]+2*c[2]+d[2])
            if not nL>0:
                t=L/(L-nL) if np.isfinite(nL) else 0
                # refine: one step of size t*h iterated newton
                hh=t*h
                for _ in range(6):
                    a=f(x,y,L,kk); b=f(x+hh/2*a[0],y+hh/2*a[1],L+hh/2*a[2],kk); c=f(x+hh/2*b[0],y+hh/2*b[1],L+hh/2*b[2],kk); d=f(x+hh*c[0],y+hh*c[1],L+hh*c[2],kk)
                    X=x+hh/6*(a[0]+2*b[0]+2*c[0]+d[0]);LL=L+hh/6*(a[2]+2*b[2]+2*c[2]+d[2])
                    Y=y+hh/6*(a[1]+2*b[1]+2*c[1]+d[1]); s=f(X,Y,LL,kk)[2]
                    if s==0 or not np.isfinite(s): break
                    hh=min(max(hh-LL/s,0),h)
                if full: tr.append((U[i]+hh,X,Y,LL)); return max(best,X),tr
                return max(best,X)
            x,y,L=nx,ny,nL; best=max(best,x)
            if full: tr.append((U[i]+(_+1)*h,x,y,L))
        if J[i]>0:
            yn=y*np.exp(-J[i])
            if mode=='fast':
                z=1/y-1/L; iv=1/yn-z; L=1/iv
            y=yn
    return (best,tr) if full else best
if __name__=='__main__':
    mode=sys.argv[1]; N=int(sys.argv[2])
    def job(seed):
        rng=np.random.default_rng(seed)
        U0=np.log(0.05); 
        def dec(p):
            k=p[:N]**2;J=p[N:2*N]**2;d=np.exp(p[2*N:3*N]);U=np.concatenate([[U0],U0+np.cumsum(d)]);return k,J,U
        def obj(p):
            k,J,U=dec(np.clip(p,-3,3));return -run(k,J,mode,U,20)
        amp=rng.choice([0.05,0.3,0.7,1.])
        p=np.concatenate([amp*rng.normal(size=N)*rng.integers(0,2,N),amp*rng.normal(size=N)*rng.integers(0,2,N),np.log(rng.uniform(4.5,9)/N)+0.3*rng.normal(size=N)])
        for _ in range(3):
            r=minimize(obj,p,method='Powell',options=dict(maxiter=60,xtol=1e-7,ftol=1e-10)); p=r.x
        k,J,U=dec(np.clip(p,-3,3)); b,tr=run(k,J,mode,U,200,True); xs=np.array([t[1] for t in tr])
        nonmono=bool((np.diff(xs)<-1e-9)[:max(1,xs.argmax()-1)].any())
        return b,k,J,U,nonmono,-obj(rng.normal(size=3*N)*0+p*1)
    with Pool() as P: R=P.map(job,range(int(sys.argv[3])))
    R.sort(key=lambda t:-t[0]); np.set_printoptions(precision=5,suppress=True,linewidth=160)
    print(mode,[round(r[0],7) for r in R])
    for r in R[:3]: print(r[0],'nonmono',r[4],'\n k',r[1],'\n J',r[2],'\n U',r[3])
