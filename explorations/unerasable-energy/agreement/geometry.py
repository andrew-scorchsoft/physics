"""Advances of a polygon of events in flat 1+1 spacetime along its own discrete normal.
Tests: the commutator of two neighbouring advances is a slide along the slice, coefficient 1/length^2 (inverse metric)
Also: exact lattice update for constant curvature (Liouville / Y-system) in rational arithmetic."""
import numpy as np, random
from fractions import Fraction as F
eta=np.diag([-1.,1.])
def nrm(u):                      # future unit normal to spacelike u=(t,x), u.x>0
    return np.array([u[1],u[0]])/np.sqrt(u[1]**2-u[0]**2)
def adv(P,N):                    # simultaneous infinitesimal field at P for lapse N
    V=np.zeros_like(P)
    for i in range(1,len(P)-1): V[i]=N[i]*nrm(P[i+1]-P[i-1])
    return V
def rk(P,N,s,n=20):
    h=s/n
    for _ in range(n):
        a=adv(P,N);b=adv(P+h/2*a,N);c=adv(P+h/2*b,N);d=adv(P+h*c,N);P=P+h/6*(a+2*b+2*c+d)
    return P
print("lattice  relative error of commutator against slide q^xx (N M'-M N') d_x X, and its normal part")
prev=None
for L in (20,40,80,160,320):
    x=np.linspace(0,1,L+1); a=x[1]
    P=np.stack([0.15*np.sin(2*np.pi*x),x+0.05*np.sin(4*np.pi*x)],1)
    N=np.exp(-60*(x-.45)**2); M=np.exp(-60*(x-.55)**2)
    c=lambda s:(rk(rk(P,N,s,2),M,s,2)-rk(rk(P,M,s,2),N,s,2))/s**2     # finite flows, N first minus M first
    s=8e-4; C=(8*c(s/4)-6*c(s/2)+c(s))/3                              # remove the O(s), O(s^2) terms
    Xp=np.gradient(P,a,axis=0,edge_order=2); q=Xp[:,1]**2-Xp[:,0]**2
    w=(N*np.gradient(M,a)-M*np.gradient(N,a))/q
    pred=-w[:,None]*Xp                               # sign convention of flow order
    n=np.stack([Xp[:,1],Xp[:,0]],1)/np.sqrt(q)[:,None]
    normal=np.abs(-C[:,0]*n[:,0]+C[:,1]*n[:,1]).max()/np.abs(C).max()
    e=min(np.abs(C-pred).max(),np.abs(C+pred).max())/np.abs(pred).max()
    print(L,"%.3e  %.3e"%(e,normal), "" if prev is None else "order %.2f"%np.log2(prev/e)); prev=e
random.seed(1)
u=sorted(random.sample(range(1,10**4),30)); v=sorted(random.sample(range(10**5,2*10**5),30))
Y=lambda i,j:F((u[i+1]-v[j])*(u[i]-v[j+1]),(u[i+1]-u[i])*(v[j+1]-v[j]))
assert all(Y(i,j)*Y(i+1,j+1)==(1+Y(i+1,j))*(1+Y(i,j+1)) for i in range(28) for j in range(28))
print("constant curvature: exact update holds in rational arithmetic at 784 arbitrary irregular cells")
