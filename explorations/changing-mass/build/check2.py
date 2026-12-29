"""Second program, sharing no code with sim.cpp. numpy only, different solver, different random numbers.
A. shuffle average: brute force over all permutations, against the fast formula
B. exact rule X: average against the true wave, small intervals, many webs
C. long intervals: chain sum (triangular solve), rebuild R, exact rule X at a step
usage: python3 check2.py A|B|C [tau reps]"""
import sys, itertools, math
import numpy as np
from scipy.linalg import solve_triangular
from scipy.spatial import cKDTree
from scipy.special import roots_genlaguerre, eval_laguerre
rng=np.random.default_rng(987)
def bgfun(name,tau):
    if name=="step": return lambda t,x: np.where(x<0.3,0.25,1.0)
    if name=="step2": return lambda t,x: np.where(x<0.7,0.5,2.0)
    if name=="switch": return lambda t,x: np.where(t<0.5*tau,0.25,1.0)
    if name=="wave": return lambda t,x: 1+0.5*np.cos(0.5*x+.7)*np.cos(.3*t+.3)
def true_wave(f,tau,N=1500):
    # wave in (t,x) built as a sum over retarded cones on a light-cone mesh, by rows with cumulative sums, then Richardson
    out=[]
    for M in (N,2*N):
        h=tau/math.sqrt(2)/M; s=(np.arange(M)+.5)*h; F=np.ones(M+1)
        for i in range(M):
            t=(s[i]+s)/math.sqrt(2); x=(s-s[i])/math.sqrt(2); m=f(t,x)*h*h/2
            G=F.copy()
            for _ in range(3):   # midpoint rule, solved by repeated substitution
                avg=(F[:-1]+F[1:]+G[:-1]+G[1:])/4; G=F.copy(); G[1:]-=np.cumsum(m*avg)
            F=G
        out.append(F[-1]/2)
    return (4*out[1]-out[0])/3
def shuffle_avg(W,rho):
    """W[i,j]: reference label at u-rank i, v-rank j. Mean over all pairings of rows with columns of the chain sum."""
    n=len(W)
    if n==0: return .5
    if n<=25:
        T=np.zeros((n+1,n+1)); T[0]=1      # T[k,j]: sum over k-chains below column j
        for i in range(n):
            new=T.copy(); new[1:,1:]+=np.cumsum(W[i]*T[:-1,:-1],axis=1); T=new
        return .5*sum((-1/(2*rho))**k*math.factorial(n-k)/math.factorial(n)*T[k,n] for k in range(n+1))
    x,w=roots_genlaguerre(11,n) if n<150 else gauss_big(n)
    w=w/w.sum(); F=np.ones((len(x),n+1)); a=(1/(2*rho*x))[:,None]
    for i in range(n): F[:,1:]-=np.cumsum(a*W[i]*F[:,:-1],axis=1)
    return .5*(w@F[:,-1])
def gauss_big(n,q=11):
    d=2*np.arange(q)+n+1.; e=np.sqrt(np.arange(1,q)*(np.arange(1,q)+n)); L,V=np.linalg.eigh(np.diag(d)+np.diag(e,1)+np.diag(e,-1)); return L,V[0]**2
def web(f,tau):
    L=tau/math.sqrt(2); n=rng.poisson(L*L); u=np.sort(rng.random(n))*L; v=rng.random(n)*L
    return L,u,v,f((u+v)/math.sqrt(2),(v-u)/math.sqrt(2))
def chain(u,v,m,rho=1.):
    n=len(u); A=np.tril((v[:,None]>v[None,:]).astype(float),-1)*(m/(2*rho))[None,:]+np.eye(n)
    X=solve_triangular(A,np.full(n,.5),lower=True,unit_diagonal=True) if n else np.zeros(0)
    return .5-(m/(2*rho))@X
def rebuild(u,v,m,rho=1.):
    n=len(u); rv=np.argsort(np.argsort(v)); t=cKDTree(np.c_[np.arange(n),rv]); g=np.indices((n,n)).reshape(2,-1).T
    return shuffle_avg(m[t.query(g)[1]].reshape(n,n),rho)
def exactX(L,u,v,m):
    a=rng.random(len(u))<.5; b=~a; ua,va,ma=u[a],v[a],m[a]; ub,vb,mb=u[b],v[b],m[b]; rb=.5
    if len(ua)==0: return chain(ub,vb,mb,rb)
    su,sv=np.sort(ua),np.sort(va); t=cKDTree(np.c_[np.searchsorted(su,ua)+.5,np.searchsorted(sv,va)+.5])
    k=len(ua)+1; ref=ma[t.query(np.indices((k,k)).reshape(2,-1).T)[1]].reshape(k,k)
    cu,cv=np.searchsorted(su,ub),np.searchsorted(sv,vb); d=mb-ref[cu,cv]
    def Q(p,q):
        s=(ub>p[0])&(ub<q[0])&(vb>p[1])&(vb<q[1]); return shuffle_avg(ref[np.ix_(np.sort(cu[s]),np.sort(cv[s]))],rb)
    P=[(ub[i],vb[i]) for i in np.nonzero(np.abs(d)>1e-9)[0]]+[(L,L)]; dd=list(d[np.abs(d)>1e-9]); X=[]   # ub is sorted
    for j,q in enumerate(P):
        X.append(Q((0,0),q)-sum(dd[i]/rb*X[i]*Q(P[i],q) for i in range(j) if P[i][1]<q[1]))
    return X[-1]
if __name__=="__main__":
    if sys.argv[1]=="A":
        for n in (3,5,7):
            W=rng.random((n,n))*2; tot=0
            for p in itertools.permutations(range(n)):
                p=np.array(p); tot+=chain(np.arange(n)*1.,p*1.,W[np.arange(n),p],.7)
            print("n",n,"all permutations",tot/math.factorial(n),"formula",shuffle_avg(W,.7))
        for n in (25,26,200): print("uniform n",n,shuffle_avg(np.ones((n,n)),1.),"Laguerre",.5*eval_laguerre(n,.5))
    if sys.argv[1]=="B":
        for name,tau,R in (("step2",4.,40000),("switch",5.,30000),("wave",4.,30000)):
            f=bgfun(name,tau); G=true_wave(f,tau); r=np.array([exactX(*web(f,tau)) for _ in range(R)])
            print(name,"tau",tau,"true",round(G,5),"mean X",round(r.mean(),5),"+-",round(r.std()/R**.5,5),flush=True)
    if sys.argv[1]=="C":
        tau=float(sys.argv[2]); R=int(sys.argv[3])
        for name in ("step","switch"):
            f=bgfun(name,tau); G=true_wave(f,tau); K=[]
            for _ in range(R):
                L,u,v,m=web(f,tau); K.append((chain(u,v,m),rebuild(u,v,m),exactX(L,u,v,m)))
            K=np.array(K); e=K-G
            print(name,"tau",tau,"n",R,"G",round(G,5),"rms error C,R,X",np.sqrt((e**2).mean(0)).round(4),"median error",np.median(abs(e),0).round(4),flush=True)
