"""The recipe typed from section 9 only: the worked example, then a trap - a charge with T(G,G) not >= 0 that the recipe as printed passes."""
import numpy as np
from ref_common import *
g = np.array([[0,0,0,-1],[0,0,1,0],[0,1,0,0],[-1,0,0,0]])/2
def matrix(G, h, X):
    n = len(G); M = np.zeros((n,2,n,2)); H = [np.array(h, float) for _ in G]
    for a in range(n):
        for b in set(range(n)) - {a}:
            r = np.linalg.norm(np.subtract(X[a], X[b])); H[a] += G[b]/r
            M[a,:,b,:] = -2*G[a].T @ g @ G[b]/r
        M[a,:,a,:] = 2*G[a].T @ g @ H[a]
    return M.reshape(2*n, 2*n)
# x0x1x2 coefficient V, x0x1: -K2, x0x2: -K1, x0: -L0, x1x2: -K0, x1: -L1, x2: -L2, 1: -2M
h=np.array([[0,-1],[-1,0],[-1,0],[0,1.]]); G1=np.array([[-2,-2],[-2,-1],[-2,-1],[-1,0.]]); G2=np.array([[-1,-1],[-1,0],[-1,0],[0,2.]])
X=np.array([[0,0,0],[0,0,1.]]); M=matrix([G1,G2],h,X)
print(M,np.linalg.eigvalsh(M).round(4)); print("sy12",sy(G1,G2),"sy1h",sy(G1,h),"I4",[np.linalg.det(T(q,q)).round(12) for q in (h,G1,G2)])
rng=np.random.default_rng(1); p=probe(X,rng,400000); ok,S,I,w2=causal([G1,G2],h,X,p); r=[np.linalg.norm(p-x,axis=1) for x in X]
print("causal",ok,"least ratio",(np.sqrt(I-w2)/(1+1/r[0]**2+1/r[1]**2)).min())
# curl omega by finite differences against J
q=np.array([.3,.7,-.2]); e=1e-5*np.eye(3); dw=np.array([(omega([G1,G2],X,(q+v)[None])-omega([G1,G2],X,(q-v)[None]))[0]/2e-5 for v in e])
dH=[(fieldH([G1,G2],h,X,q+v)-fieldH([G1,G2],h,X,q-v))/2e-5 for v in e]; H=fieldH([G1,G2],h,X,q)
print("curl",np.array([dw[1,2]-dw[2,1],dw[2,0]-dw[0,2],dw[0,1]-dw[1,0]]),"J",np.array([H[:,0]@F@d[:,1]-H[:,1]@F@d[:,0] for d in dH]))
# trap
h=np.array([[0,-1],[-1,0],[-1,0],[0,1.]]); print("S_h",T(h,h).tolist())
n1=np.array([0,1,-1,0.]); n2=np.array([1,0,0,1.])          # negative norm, orthogonal to h
Gb=h+2*np.stack([n1,n2],1); Mb=matrix([Gb],h,[np.zeros(3)]); print("trap: Denef",sy(Gb,h),"eigenvalues",np.linalg.eigvalsh(Mb),"T(G,G)",T(Gb,Gb).tolist())
print("   S at r=1",Smat(fieldH([Gb],h,[np.zeros(3)],np.array([1.,0,0]))).tolist())
