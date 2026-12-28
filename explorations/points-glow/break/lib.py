"""Shared tools. Density 1. phi_x = later index when t is larger; R[x,y] != 0 only when x is after y.
W = (|D| + iD)/2 with D = R - R^T (Sorkin-Johnston), got from a REAL eigen-solve of D D^T (not the judge's route)."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import numpy as np, scipy.linalg as sl
A=1/(2*np.pi*np.sqrt(6))
def Tof(N): return (24*N/np.pi)**.25
def sprinkle(N,rng):
    T=Tof(N);out=[];n=0
    while n<N:
        q=rng.uniform(-T/2,T/2,(200000,4));k=abs(q[:,0])+np.linalg.norm(q[:,1:],axis=1)<T/2
        out.append(q[k]);n+=k.sum()
    p=np.concatenate(out)[:N];return p[np.argsort(p[:,0])],T
def lattice(N,rng,M=np.eye(4),jit=0.):
    T=Tof(N);R=int(T*1.6*np.abs(np.linalg.inv(M)).sum(1).max()/2)+2
    g=np.stack(np.meshgrid(*[np.arange(-R,R+1)]*4,indexing='ij'),-1).reshape(-1,4).astype(np.float32)
    # keep memory modest: apply map then cut
    q=(g+rng.uniform(0,1,4))@M.T
    if jit: q=q+jit*rng.normal(size=q.shape)
    k=abs(q[:,0])+np.linalg.norm(q[:,1:],axis=1)<T/2
    p=q[k].astype(float);return p[np.argsort(p[:,0],kind='stable')],T
def order(p,eps=1e-5):
    """C[x,y]=1 if y before x (null pairs count as related, for lattices); also n = number strictly between; tau^2"""
    dt=p[:,None,0]-p[None,:,0];r2=sum((p[:,None,i]-p[None,:,i])**2 for i in(1,2,3))
    s2=dt*dt-r2;C=((dt>1e-6)&(s2>-eps)).astype(np.float32);n=C@C
    return C,n,s2
def R_link(C,n,m2=0.):
    L=(C*(n<.5)).astype(float)
    if m2==0: return A*L
    return sl.solve_triangular(np.eye(len(L))+A*m2*L,A*L,lower=True)   # hop-stop series, rho=1
def R_mean(C,s2,eps=1.):
    """the exact mean of the link rule at density eps, evaluated on the same points"""
    return A*np.sqrt(eps)*C*np.exp(-eps*np.pi*np.maximum(s2,0)**2/24)
def R_layer(C,n,eps=1.):
    """minus the inverse of the 4D layered wave operator (Benincasa-Dowker; eps<1 smeared, Aslanbeigi-Saravani-Sorkin)"""
    if eps==1.: f=np.where(n<.5,1,np.where(n<1.5,-9,np.where(n<2.5,16,np.where(n<3.5,-8,0.))))
    else: f=(1-eps)**n*(1-9*eps*n/(1-eps)+8*eps**2*n*(n-1)/(1-eps)**2-4/3*eps**3*n*(n-1)*(n-2)/(1-eps)**3)
    M=np.eye(len(C))-eps*C*f
    return sl.solve_triangular(M,np.eye(len(C)),lower=True)*np.sqrt(6)/(4*np.sqrt(eps))
def modes(D):
    s,V=sl.eigh(D@D.T,overwrite_a=True,check_finite=False,driver='evd');return np.sqrt(np.maximum(s,0)),V
def absD(D):
    l,V=modes(D);return (V*l)@V.T,l,V
def window(p,T,frac=1.):
    r=np.linalg.norm(p[:,1:],axis=1);u=(p[:,0]+r)/(T*frac/2);w=(p[:,0]-r)/(T*frac/2)
    return np.where((abs(u)<1)&(abs(w)<1),(np.cos(np.pi*u/2)*np.cos(np.pi*w/2))**2,0),(abs(u)<.5)&(abs(w)<.5)
def quad(h,Aab,D,n):
    """sum h h W^n = real part, W=(Aab+iD)/2"""
    if n==2: X=(Aab**2-D**2)/4
    elif n==3: X=(Aab**3-3*Aab*D**2)/8
    elif n==4: X=(Aab**4-6*Aab**2*D**2+D**4)/16
    return h@X@h
