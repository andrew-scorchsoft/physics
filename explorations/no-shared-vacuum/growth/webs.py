"""New code; nothing imported from points-glow or blind. Webs, rules and the Sorkin-Johnston state. Density 1."""
import numpy as np,scipy.linalg as sl
from math import gamma,pi
A4=1/(2*pi*6**.5)                                   # published strength of a link in D=4
def volD(D): return 2*pi**((D-1)/2)/gamma((D+1)/2)/(D*2**D)   # diamond of height T: volD*T^D
def sprinkle(D,N,rng):
    T=(N/volD(D))**(1/D); out=[]; n=0
    while n<N:
        t=rng.uniform(-.5,.5,4*N); x=rng.uniform(-.5,.5,(4*N,D-1))
        k=np.linalg.norm(x,axis=1)<.5-abs(t); out.append(np.c_[t[k],x[k]]); n+=k.sum()
    p=np.concatenate(out)[:N]*T; return p[np.argsort(p[:,0])],T
def lattice(D,N,rng):                                # unit cubic lattice, random shift, cut to the diamond
    T=(N/volD(D))**(1/D); L=int(T/2)+2; g=np.arange(-L,L+1)
    p=np.stack(np.meshgrid(*[g]*D,indexing='ij'),-1).reshape(-1,D)+rng.uniform(0,1,D)
    p=p[np.linalg.norm(p[:,1:],axis=1)<T/2-abs(p[:,0])]; return p[np.argsort(p[:,0])],T
def order(p,eps=1e-7):
    G=p[:,1:]@p[:,1:].T; q=np.diag(G); t=p[:,0]; dt=t[None]-t[:,None]
    s=dt*dt-(q[:,None]+q[None]-2*G); return ((dt>eps)&(s>-eps)).astype(np.float32),s
def rule(name,C,s,D):                                # retarded matrix R[x,y], x earlier than y
    if name=='rel': return .5*C                      # massless, D=2
    if name.startswith('mass'):                      # massive, D=2: R=(C/2)(1+m^2 C/2)^-1
        m=float(name[4:]); return sl.solve_triangular((np.eye(len(C),dtype=np.float32)+m*m/2*C).T,(.5*C).T,lower=True).T
    if name.startswith('jmass'):                     # massive, D=2: the average of the rule above, J0(m tau)/2
        from scipy.special import j0; return (.5*C*j0(float(name[5:])*np.sqrt(np.maximum(s,0)))).astype(np.float32)
    n=np.rint(C@C); L=C*(n==0)
    if name=='link': return L*(A4 if D==4 else 1)
    if name=='mean': return A4*C*np.exp(-volD(4)*np.maximum(s,0)**2).astype(np.float32)
    raise ValueError(name)
def sj(Del):
    """Real part of W is |i Del|/2. Returns modes lam,V with Re W = V lam V^T."""
    l,V=sl.eigh((Del.T@Del).astype(np.float32),overwrite_a=True,check_finite=False,driver='evd')
    return np.sqrt(np.maximum(l,0))/2,V
