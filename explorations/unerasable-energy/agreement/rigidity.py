"""Anomaly in {H[N],H[M]} for H = (k/sqrt q)(pi.pi - mu pi^2) - sqrt q f(R), full 6-component 3-metric depending on x.
Formula tested: {H[N],H[M]} = 2k int w_i[ -f' D_j pi^ij + pi^ij d_j f' + (1-2mu)(f' d^i pi - pi d^i f') ], w=N dM - M dN.
Gradient by complex step, spectral derivatives; formula side uses only tensor calculus. Then finite flows from flat space."""
import numpy as np
n=48; x=2*np.pi*np.arange(n)/n; h=2*np.pi/n
k=np.fft.fftfreq(n,1/n); k[n//2]=0
D=np.real(np.fft.ifft(1j*k[:,None]*np.fft.fft(np.eye(n),axis=0),axis=0))
idx=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
def unpack(z,mom=False):
    S=np.zeros((n,3,3),z.dtype)
    for a,(i,j) in enumerate(idx):
        v=z[a]*(0.5 if mom and i!=j else 1); S[:,i,j]=v; S[:,j,i]=v
    return S
def geom(q):
    Q=np.linalg.inv(q); dq=np.zeros((n,3,3,3),q.dtype); dq[:,0]=np.einsum('ab,bij->aij',D,q)   # dq[k,i,j]
    G=0.5*np.einsum('xal,xijl->xaij',Q,dq.transpose(0,1,2,3)+dq.transpose(0,2,1,3)-dq.transpose(0,2,3,1))
    dG=np.zeros((n,3,3,3,3),q.dtype); dG[:,0]=np.einsum('ab,bijk->aijk',D,G)                    # dG[l,a,i,j]
    Ric=np.einsum('xaaij->xij',dG)-np.einsum('xjaia->xij',dG)+np.einsum('xaab,xbij->xij',G,G)-np.einsum('xajb,xbia->xij',G,G)
    return Q,G,np.einsum('xij,xij->x',Q,Ric)
def H(z,N,mu,f,kap=1.):
    q=unpack(z[:6]); p=unpack(z[6:],True); Q,G,R=geom(q); s=np.sqrt(np.linalg.det(q))
    pl=np.einsum('xia,xjb,xab->xij',q,q,p); tr=np.einsum('xij,xij->x',q,p)
    return h*np.sum(N*(kap*(np.einsum('xij,xij->x',pl,p)-mu*tr**2)/s-s*f(R)))
def grad(z,N,mu,f):
    g=np.zeros((12,n)); e=1e-30
    for a in range(12):
        for b in range(n):
            y=z.astype(complex); y[a,b]+=1j*e; g[a,b]=H(y,N,mu,f).imag/e
    return g
def PB(z,N,M,mu,f):
    A=grad(z,N,mu,f);B=grad(z,M,mu,f); return (np.sum(A[:6]*B[6:])-np.sum(A[6:]*B[:6]))/h
def formula(z,N,M,mu,fp):
    q=unpack(z[:6]); p=unpack(z[6:],True); Q,G,R=geom(q); Dm=lambda a:np.tensordot(D,a,1)
    P=fp(R); tr=np.einsum('xij,xij->x',q,p); s=np.sqrt(np.linalg.det(q))
    # pi^ij weight one: D_j pi^ij = d_j pi^ij + G^i_jk pi^jk
    div=Dm(p[:,:,0])+np.einsum('xijk,xjk->xi',G,p)
    w=N*Dm(M)-M*Dm(N)        # w_x
    grad_tr=Dm(tr/s)*s       # covariant derivative of the density
    t=-P*div[:,0]+p[:,0,0]*Dm(P)+(1-2*mu)*Q[:,0,0]*(P*grad_tr-tr*Dm(P))
    return 2*h*np.sum(w*t)
rng=np.random.default_rng(0)
def smooth(a): return sum(a/m**2*(rng.normal()*np.cos(m*x)+rng.normal()*np.sin(m*x)) for m in (1,2))
z=np.array([ (1. if a<3 else 0)+smooth(.06) for a in range(6)]+[rng.normal()*.3+smooth(.3) for a in range(6)])
N=1+.5*np.sin(x)+.2*np.cos(2*x); M=1+.4*np.cos(x)+.3*np.sin(2*x)
print("mu     a2    bracket            formula            rel.diff")
for mu,c,a2 in [(.5,1,0),(.4,1,0),(.7,1,0),(.5,1,.3),(.3,1,.3),(.3,0,0)]:
    f=lambda R:c*R-.2+a2*R**2; fp=lambda R:c+2*a2*R+0*R
    a,b=PB(z,N,M,mu,f),formula(z,N,M,mu,fp); print("%.2f c=%d a2=%.1f %18.11e %18.11e %.1e"%(mu,c,a2,a,b,abs(a-b)/(abs(b)+1e-3)))
print("Finite flows from flat empty space: relabelling-invariant curvature mismatch R(N then M)-R(M then N)")
def rhs(z,N,mu,f):
    g=grad(z,N,mu,f)/h; return np.concatenate([g[6:],-g[:6]])
def flow(z,N,s,mu,f,m=2):
    for _ in range(m):
        d=s/m;a=rhs(z,N,mu,f);b=rhs(z+d/2*a,N,mu,f);c=rhs(z+d/2*b,N,mu,f);e=rhs(z+d*c,N,mu,f); z=z+d/6*(a+2*b+2*c+e)
    return z
flat=np.array([np.ones(n)*(a<3) for a in range(12)]); f=lambda R:R
w1=D@(N*(D@M)-M*(D@N))
for lam in (1.,1.1,1.3):
    mu=lam/(3*lam-1); pred=-4*(1-2*mu)*(D@D@w1)
    for s in (.02,.01):
        A=flow(flow(flat,N,s,mu,f),M,s,mu,f);B=flow(flow(flat,M,s,mu,f),N,s,mu,f)
        dR=(geom(unpack(A[:6]))[2]-geom(unpack(B[:6]))[2])/s**2
        print("lambda=%.1f s=%.3f max mismatch/s^2 %.5f  predicted %.5f  max|diff up to sign| %.1e"%(lam,s,abs(dR).max(),abs(pred).max(),min(abs(dR-pred).max(),abs(dR+pred).max())))
