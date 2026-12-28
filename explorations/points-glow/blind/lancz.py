"""Method 2: matrix-free. W e_x by skew-Lanczos on sparse D (4D massless links). No diagonalisation of W, reaches large N.
usage lancz.py dim m2 N seeds nx m out"""
from glow import *; from glow import _l; import sys,json,time
_l.Kmul.argtypes=[I_,Q_,ctypes.c_int,ctypes.c_double,ctypes.c_double,D_,D_,ctypes.c_int]
_l.Kmul2.argtypes=[I_,ctypes.c_int,ctypes.c_double,ctypes.c_double,D_,D_,ctypes.c_int]
class Sk:
    """D = K_R - K_R^T as an operator. 4D: sparse links (time order). 2D: Fenwick tree; X must be sorted by u=t+x (done by caller)."""
    def __init__(s,X,dim=4,m2=0.,nt=2):
        s.n=len(X); s.dim=dim; s.m2=m2; s.nt=nt; s.a=A4 if dim==4 else .5
        if dim==4: s.ind,s.ptr=links(X); s.deg=s.ptr[-1]/s.n
        else:
            v=X[:,0]-X[:,1]; assert (np.diff(X[:,0]+X[:,1])>=0).all(); s.r=(np.argsort(np.argsort(v))+1).astype(np.int32); s.deg=0
    def K(s,x,tr=0):
        y=np.empty(s.n); x=np.ascontiguousarray(x,dtype=np.float64)
        if s.dim==4: _l.Kmul(s.ind,s.ptr,s.n,s.a,s.m2,x,y,tr)
        else: _l.Kmul2(s.r,s.n,s.a,s.m2,x,y,tr)
        return y
    def D(s,x):
        if s.dim==4 and s.m2==0:
            y=np.empty(s.n); _l.antimul(s.ind,s.ptr,s.n,np.ascontiguousarray(x),y,s.nt); return -s.a*y
        return s.K(x)-s.K(x,1)
def Wcol(op,b,m):
    """returns complex W b (b real) and beta"""
    n=len(b); Q=np.zeros((m,n)); be=np.zeros(m); nb=np.linalg.norm(b); Q[0]=b/nb
    for j in range(m):
        z=op(Q[j]); 
        if j: z+=be[j-1]*Q[j-1]
        z-=Q[:j+1].T@(Q[:j+1]@z)
        be[j]=np.linalg.norm(z)
        if j+1<m:
            if be[j]<1e-13: m=j+1;break
            Q[j+1]=z/be[j]
    S=np.diag(be[:m-1],-1)-np.diag(be[:m-1],1)   # D Q = Q S
    w,V=np.linalg.eigh(1j*S); c=(V*np.clip(w,0,None))@V.conj().T[:,0]
    return (Q[:m].T@c.real+1j*(Q[:m].T@c.imag))*nb
if __name__=="__main__":
    dim=int(sys.argv[1]); m2=float(sys.argv[2]); N=int(sys.argv[3]); s0,s1=map(int,sys.argv[4].split(":")); nx=int(sys.argv[5]); m=int(sys.argv[6]); out=sys.argv[7]
    for s in range(s0,s1):
        r=np.random.default_rng([dim,N,s]); t0=time.time(); X,T=diamond(dim,N,r)
        if dim==2: X=X[np.argsort(X[:,0]+X[:,1])]
        op=Sk(X,dim,m2); t1=time.time()
        G=windows(X,T,dim); rec=dict(dim=dim,m2=m2,N=N,n=len(X),seed=s,T=T,m=m,deg=op.deg,win={})
        for samp,ws in (("gauss.1",("gauss.1","gauss.07")),("sharp_full",("sharp_full",))):
            p=G[samp]**2; P=p/p.sum(); xs=r.choice(len(X),nx,p=P); acc={a:[] for a in ws}
            for x in xs:
                e=np.zeros(len(X)); e[x]=1; W=Wcol(op.D,e,m)
                Wk=[W.real,(W**2).real,(W**3).real,(W**4).real]; wx=W[x].real
                for a in ws:
                    g=G[a]; iw=g[x]**2/P[x]/(g**2).sum()
                    acc[a].append([iw]+[iw/g[x]*(g@z) for z in Wk]+[iw*wx**k for k in (1,2,3,4)])
            for a in ws:
                A=np.array(acc[a]); rec["win"][a]=dict(mean=(A.mean(0)).tolist(),se=(A.std(0,ddof=1)/nx**.5).tolist())
        rec["sec"]=[t1-t0,time.time()-t0]
        open(out,"a").write(json.dumps(rec)+"\n"); print(dim,m2,N,s,"%.1f"%T,rec["sec"],{a:["%.4g"%z for z in rec["win"][a]["mean"]] for a in rec["win"]},flush=True)
