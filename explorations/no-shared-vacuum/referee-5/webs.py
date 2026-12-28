"""Referee 5. Webs, link matrices, Lanczos for f.|A|f. Shares no code with the folder."""
import numpy as np, ctypes, os, scipy.sparse as sp
lib=ctypes.CDLL(os.environ.get("WEBSO","./web.so"))
lib.links.restype=ctypes.c_long
KAP=1/(2*np.pi*np.sqrt(6))
def slab(T,L,rng):
    n=rng.poisson(T*L**3); p=rng.random((n,4))*[T,L,L,L]; return p[np.argsort(p[:,0])]
def diamond(T,rng):                       # duration T, centre 0; volume pi T^4/24
    n=rng.poisson(np.pi*T**4/24); out=[];m=0
    while m<n:
        q=(rng.random((200000,4))-.5)*T; q=q[np.abs(q[:,0])+np.linalg.norm(q[:,1:],axis=1)<T/2]; out.append(q);m+=len(q)
    p=np.concatenate(out)[:n]; return p[np.argsort(p[:,0])]
def Delta(p,L=0.):                        # real antisymmetric, +-1 on links (kappa left out)
    N=len(p); mx=max(4000000,int(N*600)); I=np.empty(mx,np.int32);J=np.empty(mx,np.int32); q=np.ascontiguousarray(p)
    c=lambda a,t:a.ctypes.data_as(ctypes.POINTER(t))
    n=lib.links(N,c(q,ctypes.c_double),ctypes.c_double(L),c(I,ctypes.c_int),c(J,ctypes.c_int),ctypes.c_long(mx)); assert n<=mx
    M=sp.csr_matrix((np.ones(n),(I[:n],J[:n])),shape=(N,N)); return (M-M.T).tocsr()
def absform(D,f,k=60):
    """f.|iD|f by Lanczos on the symmetric matrix D^T D (sqrt of its spectral measure at f)."""
    n0=np.linalg.norm(f); q=f/n0; Q=[q]; a=[];b=[]
    for j in range(k):
        w=-(D@(D@q)); a.append(q@w); 
        for _ in range(2):
            for v in Q: w-=v*(v@w)
        nb=np.linalg.norm(w)
        if nb<1e-9 or j==k-1: break
        b.append(nb); q=w/nb; Q.append(q)
    e,V=np.linalg.eigh(np.diag(a)+np.diag(b,1)+np.diag(b,-1)); return n0**2*(V[0]**2*np.sqrt(np.clip(e,0,None))).sum()
