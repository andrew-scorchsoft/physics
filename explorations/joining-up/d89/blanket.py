"""Independent finite-matrix check of the small thermal background example."""
import numpy as np
from functools import reduce

def check(m, d, n, r):
    t = n/(1+n)
    geom = t**np.arange(d)
    p = reduce(np.kron,[geom/geom.sum()]*m)
    a = np.diag(np.sqrt(np.arange(1,d)),1)
    ops = [reduce(np.kron,[a if i==j else np.eye(d) for j in range(m)])
           for i in range(m)]
    b = (ops[0]*ops[0]).sum(axis=1)@p
    eta = r*r/b
    # Purify p, create one excitation, add separate flags for loss.
    v = np.array([np.eye(d**m)]+[A.T*np.sqrt(eta/b) for A in ops])*np.sqrt(p)
    J = np.einsum('iae,jbe->iajb',v,v)
    P = np.diag(p)
    D = np.einsum('ij,ab->iajb',np.diag([0]+[1]*m),P)
    J += (1-eta)*D
    np.testing.assert_allclose(np.einsum('iaja->ij',J),np.eye(m+1),atol=1e-12)
    np.testing.assert_allclose([[np.trace(A@J[j+1,:,0,:]) for j in range(m)]
                                for A in ops],r*np.eye(m))
    pt = J.transpose(2,1,0,3)
    def eig(A):
        return np.linalg.eigvalsh(A.reshape((m+1)*d**m,-1))
    penalty = max(0,eta/(t*b)-(1-eta))
    assert eig(pt+penalty*D).min()>-1e-11
    print(m,d,n,'Bell-all N, channel ceiling',-np.minimum(0,eig(pt)).sum()/(m+1),penalty)

if __name__=='__main__':
    for m,d in [(1,18),(2,8),(3,4),(4,3),(5,2)]:
        for n in (.01,.05,.5):
            check(m,d,n,.3)
