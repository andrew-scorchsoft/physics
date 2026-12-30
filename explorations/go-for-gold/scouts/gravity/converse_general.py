"""Is Mhat>0 also necessary, for general asymptotics?  float version, many points; report Mhat-indefinite cases with S positive definite everywhere sampled."""
import numpy as np,sys,time
rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2]); T=float(sys.argv[3]); t0=time.time(); c=dict(pd=0,indef=0,far=0,surv=0); keep=[]
def quad(h,q,P,ra):
    f=lambda x:q*(x-P[2])/ra
    def S(x):
        A,B,C,D=[a+b*x for a,b in h]; F=f(x); return (B-F@P[1])*(C-F@P[0])-(A+F.sum(1))*(D+F@(P[0]*P[1]))
    s2=S(0.);p=S(1.);m=S(-1.); return (p+m)/2-s2,(p-m)/4,s2
while time.time()-t0<T:
    q=rng.integers(-3,4,n).astype(float)
    if (q==0).any(): continue
    X=rng.normal(size=(n,3))*10**rng.uniform(-1.5,1); P0=rng.normal(size=n);P1=P0*rng.normal()+rng.normal(size=n)*10**rng.uniform(-1,.3)
    h=rng.normal(size=(4,2)); one=np.full((1,n),np.inf)
    a,b,d=[float(z[0]) for z in quad(h,q,[P0,P1,np.zeros(n)],one)]
    if not(a>0 and a*d-b*b>0): continue
    r=np.linalg.norm(X[:,None]-X[None],axis=2);np.fill_diagonal(r,1); al=np.outer(q,q)/r*(P0[None]-P0[:,None])*(P1[None]-P1[:,None])
    hh=lambda k:h[0,k]*P0*P1+h[1,k]*P0+h[2,k]*P1+h[3,k]
    M=al-np.diag(al.sum(1)+q*hh(1)); P2=np.linalg.solve(M,q*hh(0)); P=[P0,P1,P2]
    if np.linalg.eigvalsh(M).min()>0: c['pd']+=1; continue
    c['indef']+=1
    if np.diag(M).min()<=0: continue
    c['far']+=1
    N=4000;d3=rng.normal(size=(N,3));d3/=np.linalg.norm(d3,axis=1)[:,None]
    pts=X[rng.integers(n,size=N)]+d3*(np.abs(X).max()*10**rng.uniform(-3,3,N))[:,None]
    ra=np.linalg.norm(pts[:,None]-X[None],axis=2); a,b,d=quad(h,q,P,ra)
    if (a>0).all() and (a*d-b*b>-1e-9*np.abs(a*d)).all(): c['surv']+=1; keep.append((q,h,X,P,np.linalg.eigvalsh(M)))
print(n,c); [print(k) for k in keep[:2]]
