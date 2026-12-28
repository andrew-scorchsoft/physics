"""Link rule on much bigger webs: sparse links (links.c) + Lanczos quadrature for f^T |i Delta| f / 2. No eigen-solve of the full matrix.
Usage: big.py D N reps seed path/to/links.so      Prints m = tr|i Delta|/2N, w in the middle, smooth variance, off-shell noise."""
import sys,ctypes,numpy as np,scipy.sparse as sp
from webs import sprinkle,volD,A4,pi
D,N,reps,seed=map(int,sys.argv[1:5]); L=ctypes.CDLL(sys.argv[5]); L.links.restype=ctypes.c_long
rng=np.random.default_rng(seed); a=A4 if D==4 else 1.
def links(p):
    cap=int(N*(60+{2:60,3:8*N**(1/3),4:1.2*N**.5}[D])); I=np.empty(cap,np.int32); J=np.empty(cap,np.int32); q=p.astype(np.float32).copy('C')
    m=L.links(len(p),D,q.ctypes.data_as(ctypes.c_void_p),ctypes.c_float((25/volD(D))**(2/D)),I.ctypes.data_as(ctypes.c_void_p),J.ctypes.data_as(ctypes.c_void_p),ctypes.c_long(cap)); assert m>0,m
    R=sp.csr_matrix((np.full(m,a,np.float32),(I[:m],J[:m])),shape=(len(p),)*2); return R-R.T
def half_abs(Del,F,k=60):                            # sum over columns f of f^T |i Del| f /2
    out=[]
    for f in F.T:
        n0=np.linalg.norm(f); Q=np.zeros((k,len(f))); Q[0]=f/n0; al=[];be=[]
        for j in range(k):
            v=Del@Q[j].astype(np.float32); u=-(Del@v).astype(float); al.append(float(v@v))
            u-=Q[:j+1].T@(Q[:j+1]@u); u-=Q[:j+1].T@(Q[:j+1]@u); b=np.linalg.norm(u)
            if j+1<k: be.append(b); Q[j+1]=u/b
        l,V=np.linalg.eigh(np.diag(al)+np.diag(be,1)+np.diag(be,-1)); out.append(n0**2*(V[0]**2@np.sqrt(np.maximum(l,0)))/2)
    return np.array(out)
K=2.5; res=[]
for r in range(reps):
    p,T=sprinkle(D,N,rng); Del=links(p); deg=Del.getnnz()/N
    row=[deg,half_abs(Del,rng.choice([-1.,1.],(N,8))).mean()/N]
    near=np.argsort((p**2).sum(1))[:max(64,N//500)]      # w near the middle, by random signs on those points only
    # diagonal elements directly for 24 middle points
    F=np.zeros((N,24)); F[rng.choice(near,24,False),range(24)]=1; row.append(half_abs(Del,F).mean())
    for sg in (1.,1.5,2.5):
        acc=[]
        for c in rng.uniform(-.7,.7,(8,D)):
            q=p-c; f=np.exp(-(q**2).sum(1)/(2*sg*sg))/(2*pi*sg*sg)**(D/2)
            g=np.c_[f,f*np.cos(K*q[:,1]),f*np.sin(K*q[:,1])]; h=half_abs(Del,g)
            acc.append([h[0],(h[1]+h[2])/(g[:,1:]**2).sum(),(f*f).sum()])
        row+=list(np.mean(acc,0))
    res.append(row)
a_=np.mean(res,0); e=np.std(res,0)/max(1,reps-1)**.5; v=lambda s:1/(16*pi**2*s*s)
print(f"D={D} link N={N} T={T:.2f} webs={reps} links/point={a_[0]:.1f} m={a_[1]:.4f} w(middle)={a_[2]:.4f}+-{e[2]:.4f}")
for i,s in enumerate((1.,1.5,2.5)):
    x=a_[3+3*i:6+3*i]; ex=e[3+3*i:6+3*i]
    print(f"   width {s}: var={x[0]:.6f}+-{ex[0]:.6f}"+(f" var/vacuum={x[0]/v(s):.3f}+-{ex[0]/v(s):.3f}" if D==4 else "")+f"  off-shell noise per point={x[1]:.4f}+-{ex[1]:.4f}",flush=True)
