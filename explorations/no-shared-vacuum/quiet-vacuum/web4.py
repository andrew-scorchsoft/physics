"""Shared tools. D=4 link rule in a flat diamond, density 1. links.c and sprinkle are copied in use from ../growth (checked there against a full solve)."""
import sys,os,ctypes,numpy as np,scipy.sparse as sp
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','growth'))
from webs import sprinkle,volD,pi
from scipy.spatial import cKDTree
KA=1/(2*pi*6**.5); v4=pi/24
def link_rule(p,lib):                                # antisymmetric sparse Delta
    L=ctypes.CDLL(lib); L.links.restype=ctypes.c_long; N=len(p); cap=int(N*(80+1.2*N**.5)); I=np.empty(cap,np.int32); J=np.empty(cap,np.int32); q=p.astype(np.float32).copy('C')
    P=ctypes.c_void_p; m=L.links(N,4,q.ctypes.data_as(P),ctypes.c_float((25/v4)**.5),I.ctypes.data_as(P),J.ctypes.data_as(P),ctypes.c_long(cap)); assert m>0,m
    R=sp.csr_matrix((np.full(m,KA),(I[:m],J[:m])),shape=(N,N)); return R-R.T
def mean_rule(p,vmax=14.,B=1000):                    # exp(-V) on the same points
    r=[];c=[];d=[]
    for a in range(0,len(p),B):
        x=p[a:a+B]; dt=p[None,:,0]-x[:,None,0]; s=dt*dt-(((x[:,1:]**2).sum(1)[:,None]+(p[:,1:]**2).sum(1)[None])-2*x[:,1:]@p[:,1:].T)
        i,j=np.nonzero((dt>0)&(s>0)&(s*s*v4<vmax)); r.append(i+a);c.append(j);d.append(KA*np.exp(-v4*s[i,j]**2))
    R=sp.csr_matrix((np.concatenate(d),(np.concatenate(r),np.concatenate(c))),shape=(len(p),)*2); return R-R.T
def blobs(p,T,sig,step,rng,cut=4.2):                 # columns: Gaussians of integral 1 on a cubic grid of spacing step*sig, wherever they touch the web
    a=step*sig; n=int((T/2+3*sig)/a)+1; g=np.arange(-n,n+1)*a; z=np.stack(np.meshgrid(*[g]*4,indexing='ij'),-1).reshape(-1,4)+rng.uniform(-a/2,a/2,4)
    z=z[np.linalg.norm(z[:,1:],axis=1)+abs(z[:,0])<T/2+3*sig*2**.5]; tr=cKDTree(p); nb=tr.query_ball_point(z,cut*sig); ln=np.array([len(q) for q in nb]); z=z[ln>0]; nb=[q for q in nb if len(q)]
    i=np.concatenate(nb).astype(int); j=np.repeat(np.arange(len(z)),[len(q) for q in nb]); w=np.exp(-((p[i]-z[j])**2).sum(1)/(2*sig*sig))/(2*pi*sig*sig)**2
    F=sp.csr_matrix((w,(i,j)),shape=(len(p),len(z))); return F,a**4
def quad_abs(D,F,gam=None,k=80):
    """sum over columns f: f.W.f for W = Gam^-1/2 |Gam^1/2 iD Gam^1/2| Gam^-1/2 /2. Lanczos in the inner product <a,b> = a.Gam.b. gam=None is SJ.
    gam=(F,c): Gam = 1 + c F F^T."""
    G=(lambda u:u) if gam is None else (lambda u:u+gam[1]*(gam[0]@(gam[0].T@u)))
    def inv(f):
        if gam is None: return f.copy()
        x=np.zeros_like(f); r=f.copy(); q=r.copy(); rr=r@r; r0=rr
        for _ in range(2000):
            Gq=G(q); a=rr/(q@Gq); x+=a*q; r-=a*Gq; n=r@r
            if n<1e-20*r0: break
            q=r+n/rr*q; rr=n
        return x
    out=[]
    for f in F.T:
        u=inv(f); Gu=G(u); n0=np.sqrt(u@Gu); Q=np.zeros((k,len(f))); GQ=np.zeros((k,len(f))); Q[0]=u/n0; GQ[0]=Gu/n0; al=[];be=[]
        for j in range(k):
            y=D@GQ[j]; w=-(D@G(y)); Gw=None                       # X^2 with X = iD Gam
            al.append(float(w@GQ[j]))
            for _ in (0,1): w-=Q[:j+1].T@(GQ[:j+1]@w)
            if j+1==k: break
            Gw=G(w); b=np.sqrt(max(w@Gw,0)); be.append(b); Q[j+1]=w/b; GQ[j+1]=Gw/b
        l,V=np.linalg.eigh(np.diag(al)+np.diag(be,1)+np.diag(be,-1)); out.append(n0**2*(V[0]**2@np.sqrt(np.maximum(l,0)))/2)
    return np.array(out)
