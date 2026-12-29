"""Test 3. Interacting, non-integrable chain of 10 spins (Ising with tilted field), exact matrices, cut family with 1- or 2-site blocks.
Checks: equal clocks give exp(-iHt); clocks can be moved in either order; reach of an advance against tilt."""
import numpy as np
from scipy.linalg import eigh
N=10; X=np.array([[0,1],[1,0.]]);Z=np.diag([1.,-1]);I=np.eye(2)
def op(d):
    M=np.eye(1)
    for i in range(N): M=np.kron(M,d.get(i,I))
    return M
terms=[op({i:Z,i+1:Z}) for i in range(N-1)]; fld=[0.9*op({i:X})+0.5*op({i:Z}) for i in range(N)]
def Hr(c): return sum(terms[c:],np.zeros((2**N,2**N)))+sum(fld[c:],np.zeros((2**N,2**N)))
L=2; M=N//L; Hs=[Hr(j*L) for j in range(M)]; eig=[eigh(h) for h in Hs]
def E(j,t,A): w,v=eig[j]; return v@(np.exp(-1j*w*t)[:,None]*(v.T@A))
def U(T):
    A=E(0,T[0],np.eye(2**N))
    for j in range(1,M): A=E(j,T[j]-T[j-1],A)
    return A
def adv(T,j):                 # j=0..M-1
    K=Hs[j]-(Hs[j+1] if j+1<M else 0); Y=K.astype(complex)
    for i in range(j+1,M): s=T[i]-T[i-1]; Y=E(i,s,E(i,s,Y).conj().T).conj().T
    return Y
rng=np.random.default_rng(0)
T=np.full(M,3.1); w,v=eig[0]; print("equal clocks:",np.abs(U(T)-(v*np.exp(-3.1j*w))@v.T).max())
T=rng.uniform(0,.5,M); e=1e-4
for j in (0,2):
    P=T.copy();P[j]+=e;Q=T.copy();Q[j]-=e; h=1j*(U(P)-U(Q))/(2*e)@U(T).conj().T; print("advance formula against derivative, block",j,":",np.abs(h-adv(T,j)).max())
def curv(e):
    d=lambda i,j:(adv(T+e*np.eye(M)[i],j)-adv(T-e*np.eye(M)[i],j))/(2*e)
    a,b=adv(T,1),adv(T,2); com=a@b-b@a; return np.abs(d(1,2)-d(2,1)+1j*com).max(),np.abs(com).max()
print("curvature %.1e, against a commutator of size %.1f"%curv(1e-3))
xs=[op({i:X}) for i in range(N)]; zs=[op({i:Z}) for i in range(N)]
print("reach of the first block's advance: max commutator with a single-site X or Z, sites 2..9 (block = sites 0,1)")
for d in (0,0.05,0.1,0.2,0.4,0.8):
    h=adv(np.arange(M)*d*L,0)
    print(f"   tilt {d}: "+" ".join(f"{max(np.linalg.norm(h@o[i]-o[i]@h,'fro')/2**(N/2) for o in (xs,zs)):.0e}" for i in range(2,N)))
