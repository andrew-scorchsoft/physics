"""Common tools. Units: density rho=1 unless given. W=(|iD|+iD)/2, iD=i*(K_R-K_R^T)."""
import os
os.environ.setdefault("OMP_NUM_THREADS","2"); os.environ.setdefault("OPENBLAS_NUM_THREADS","2")
import numpy as np, ctypes, scipy.linalg as sl
H=os.path.dirname(os.path.abspath(__file__))
_l=ctypes.CDLL(H+"/links.so"); D_=np.ctypeslib.ndpointer(np.float64,flags="C"); I_=np.ctypeslib.ndpointer(np.int32,flags="C"); Q_=np.ctypeslib.ndpointer(np.int64,flags="C")
_l.links4.restype=ctypes.POINTER(ctypes.c_int); _l.links4.argtypes=[D_,ctypes.c_int,ctypes.c_double,ctypes.c_double,Q_]
_l.antimul.argtypes=[I_,Q_,ctypes.c_int,D_,D_,ctypes.c_int]
A4=1/(2*np.pi*np.sqrt(6))
def diamond(dim,N,rng,poisson=True):
    """Sprinkle rho=1 in Alexandrov interval of mean number N, centred at 0. Returns X (t,x..) sorted, height T."""
    T=np.sqrt(2*N) if dim==2 else (24*N/np.pi)**.25
    n=rng.poisson(N) if poisson else N
    if dim==2:
        u,v=(rng.random((2,n))-.5)*T; X=np.c_[(u+v)/2,(u-v)/2]
        # u=t+x,v=t-x each in [-T/2,T/2]: volume du dv/2 = T^2/2
    else:
        out=[];m=0
        while m<n:
            P=(rng.random((4*n,4))-.5)*T; P=P[np.abs(P[:,0])+np.sqrt((P[:,1:]**2).sum(1))<T/2]; out.append(P);m+=len(P)
        X=np.concatenate(out)[:n]
    return X[np.argsort(X[:,0])],T
def box4(N,rng,asp=1.):
    """t in [0,T], x in [0,T/asp]^3"""
    T=(N*asp**3)**.25; n=rng.poisson(N); X=rng.random((n,4))*np.array([T,T/asp,T/asp,T/asp]); X=X[np.argsort(X[:,0])]
    return X-np.array([T,T/asp,T/asp,T/asp])/2,T
def links(X,vcut=60.):
    n=len(X); ptr=np.zeros(n+1,np.int64); p=_l.links4(np.ascontiguousarray(X),n,1.,vcut,ptr)
    ind=np.ctypeslib.as_array(p,(max(ptr[-1],1),)).copy(); _l.freeint(p); return ind[:ptr[-1]],ptr
def upper(X,dim,vcut=60.):
    """0/1 matrix U[x,y]=1 if x<y causal (2D) or linked (4D)"""
    n=len(X)
    if dim==2:
        u=X[:,0]+X[:,1];v=X[:,0]-X[:,1]; return ((u[:,None]<u[None])&(v[:,None]<v[None])).astype(np.float64)
    ind,ptr=links(X,vcut); U=np.zeros((n,n)); U[np.repeat(np.arange(n),np.diff(ptr)),ind]=1; return U
def KA(U,dim,m2):
    """advanced-index matrix KA[x,y]=K_R(y,x), x before y (upper triangular)"""
    a=.5 if dim==2 else A4
    G=a*U
    if m2: G=sl.solve_triangular(np.eye(len(U))+m2*G,G,overwrite_b=True,check_finite=False)
    return G
def SJ(G,vectors=False):
    """G upper = K_R^T. D[x,y]=K_R(x,y)-K_R(y,x) = G^T-G. Returns R=Re W, D (Im W = D/2), eigenvalues lam>=0 (paired)."""
    D=G.T-G; w,Q=np.linalg.eigh(D.T@D); lam=np.sqrt(np.clip(w,0,None))
    R=(Q*(lam/2))@Q.T
    return R,D,lam
def rew(R,D,k):
    I=D/2
    if k==1: return R
    if k==2: return R*R-I*I
    if k==3: return R*(R*R-3*I*I)
    if k==4: a=R*R;b=I*I; return a*a-6*a*b+b*b
def windows(X,T,dim):
    r=np.abs(X[:,1]) if dim==2 else np.sqrt((X[:,1:]**2).sum(1)); t=X[:,0]; u=(t+r)/T;v=(t-r)/T
    W={"sharp_full":np.ones(len(X)),"sharp_half":1.*((abs(u)<.25)&(abs(v)<.25)),
       "cos2":(np.cos(np.pi*u)*np.cos(np.pi*v))**2,"cos4":(np.cos(np.pi*u)*np.cos(np.pi*v))**4,
       "gauss.1":np.exp(-(t*t+r*r)/(2*(.1*T)**2)),"gauss.07":np.exp(-(t*t+r*r)/(2*(.07*T)**2))}
    return W
