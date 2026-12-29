"""Reading B: if every average of one species at a time agrees, are joint kicks possible?
Part 1: two two-level sources. A joint-kick law with exactly the same one-species averages exists.
Part 2: sources with three or more levels (one kick): the isometry conditions leave no joint part.
Part 3: with no joint part, positivity plus the one-species noise fixes the cross noise."""
import numpy as np
rng=np.random.default_rng(1)
I2=np.eye(2); Z=np.diag([1.,-1.])
def Lstar(Vs,H,A):
    out=1j*(H@A-A@H)
    for V in Vs:
        VV=V.conj().T@V
        out=out+V.conj().T@A@V-.5*(VV@A+A@VV)
    return out
def rh(n):
    a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); return a+a.conj().T
print("Part 1: qubits, V'=Z1+Z2 against V=cos(t)(Z1+Z2)+i sin(t) Z1 Z2")
Z1=np.kron(Z,I2); Z2=np.kron(I2,Z)
for t in (0.3,0.8,1.2):
    V=np.cos(t)*(Z1+Z2)+1j*np.sin(t)*Z1@Z2
    # the two laws' one-species averages differ by commutators with a*Z1 and a*Z2 (found by hand), so repair H
    best=None
    # solve for H=h1 Z1+h2 Z2+h12 Z1Z2 by least squares
    basis=[Z1,Z2,Z1@Z2]; rows=[];rhs=[]
    for _ in range(6):
        for A in (np.kron(rh(2),I2),np.kron(I2,rh(2))):
            d=Lstar([Z1+Z2],0*Z1,A)-Lstar([V],0*Z1,A)
            rhs.append(d.ravel()); rows.append(np.array([(1j*(B@A-A@B)).ravel() for B in basis]).T)
    M=np.vstack(rows); r=np.concatenate(rhs)
    M=np.vstack([M.real,M.imag]); r=np.concatenate([r.real,r.imag])
    h=np.linalg.lstsq(M,r,rcond=None)[0]; H=sum(c*B for c,B in zip(h,basis))
    e1=max(np.abs(Lstar([V],H,A)-Lstar([Z1+Z2],0*Z1,A)).max() for A in [np.kron(rh(2),I2) for _ in range(5)]+[np.kron(I2,rh(2)) for _ in range(5)])
    A=np.kron(rh(2),rh(2)); e2=np.abs(Lstar([V],H,A)-Lstar([Z1+Z2],0*Z1,A)).max()
    print(f"  t={t}: largest one-species mismatch {e1:.1e}, two-species mismatch {e2:.2f}, H={np.round(h,3)}")
print("Part 2: several kicks V_a = w_a T1 + x_a T2 + y_a T1T2. Same one-species noise needs")
print("  sum_a |w_a + y_a t|^2 = 1 at every eigenvalue t of T2. Largest |y|^2 allowed:")
from numpy.linalg import matrix_rank
for name,ts in (("2 levels",[-1,1]),("3 levels",[-1,0,1]),("5 levels",[-2,-1,0,1,2])):
    # unknowns (|w|^2, 2Re w.y*, |y|^2) obey  a + b t + c t^2 = 1
    M=np.array([[1,t,t*t] for t in ts],float)
    u,s,vt=np.linalg.svd(M); null=vt[matrix_rank(M):]
    print(f"  {name}: solutions beyond (1,0,0) form a space of dimension {len(null)}"+ (" -> joint kicks possible" if len(null) else " -> y=0"))
print("Part 3: cross noise. V=(sum over labels) w T1 + x T2, w,x isometries, T1=a, T2=b (cold modes)")
def cross(m,h):
    """coefficients of the one-species laws: on species 1 (h - i m/2), on 2 (h* - i m*/2) up to convention"""
    return h-0.5j*m, np.conj(h)-0.5j*np.conj(m)
# check: from both numbers m is recovered, so there's only one m
m=rng.normal()+1j*rng.normal(); h=rng.normal()+1j*rng.normal(); c1,c2=cross(m,h)
print("  m recovered from the two one-species laws:", np.isclose(1j*(c1-np.conj(c2)), m) )
# direct test with truncated oscillators
n=6; a0=np.diag(np.sqrt(np.arange(1,n)),1); a=np.kron(a0,np.eye(n)); b=np.kron(np.eye(n),a0); dag=lambda X:X.conj().T
def law(m,h,A):
    out=0
    for (X,Y,c) in ((a,a,1),(b,b,1),(a,b,m),(b,a,np.conj(m))):
        out=out+c*(dag(X)@A@Y-.5*(dag(X)@Y@A+A@dag(X)@Y))
    H=h*dag(a)@b; H=H+dag(H); return out+1j*(H@A-A@H)
A1=[np.kron(rh(n),np.eye(n)) for _ in range(3)]; A2=[np.kron(np.eye(n),rh(n)) for _ in range(3)]
def mism(m,h): return max(np.abs(law(m,h,A)-law(1,0,A)).max() for A in A1+A2)
print("  mismatch at (m,h)=(1,0): %.1e; (0.9,0): %.2f; (0.9,0.05i): %.2f; (0.9,-0.05i): %.2f"%(mism(1,0),mism(.9,0),mism(.9,.05j),mism(.9,-.05j)))
