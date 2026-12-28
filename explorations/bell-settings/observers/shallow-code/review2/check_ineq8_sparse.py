"""Large-j version of the operator-norm test of (8), with sparse tridiagonal matrices."""
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import svds
def n8(j, xi):
    L = int(4*j)+60; nu = np.arange(L)
    a = sp.diags(np.sqrt(nu[1:]), 1, shape=(L,L)); ad = a.T
    q1 = np.sqrt(j)*(a+ad)/np.sqrt(2); q2 = np.sqrt(j)*(a-ad)/(1j*np.sqrt(2))
    d = int(round(2*j))+1
    k = np.arange(1,d); mm = j-k
    Jp = sp.diags(np.r_[np.sqrt((j-mm)*(j+mm+1)), np.zeros(L-d)], 1, shape=(L,L))
    Ju = sp.diags(np.r_[j-np.arange(d), np.zeros(L-d)])
    J1 = (Jp+Jp.T)/2; J2 = (Jp-Jp.T)/(2j)
    P = sp.diags(np.r_[np.ones(d), np.zeros(L-d)])
    Ju = Ju.astype(complex).tocsr(); J1 = J1.astype(complex).tocsr(); J2 = J2.tocsr(); q1 = q1.astype(complex).tocsr(); q2 = q2.tocsr()
    D = xi[0]*(Ju - j*sp.identity(L, dtype=complex, format="csr")) + xi[1]*(J1-q1) + xi[2]*(J2-q2)
    W = 1.0/((nu+1)+(nu+1)**1.5/np.sqrt(j))
    M = (D @ sp.diags(W)).tocsc()[:, :L-1]
    return svds(M, k=1, return_singular_vectors=False)[0]
rng = np.random.default_rng(3)
dirs = [np.array([1,0,0.]), np.array([0,1,0.]), np.array([1,1,0.])/np.sqrt(2), np.array([1,1,1.])/np.sqrt(3)]
for j in [400, 1600, 6400]:   # 25600 gives 0.939 (about 30 s more)
    print(j, max(n8(j, xi) for xi in dirs))
