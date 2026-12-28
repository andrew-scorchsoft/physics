"""Search for pointwise contact cancellations at fixed nonzero transfer.
Two independent species. Sample 25 bilinears between (q,p,grad q) slots.
Each row uses the creation part of free Cauchy data, up to a common factor.
"""
import numpy as np
rng = np.random.default_rng(117)
n = rng.standard_normal((250, 3))
n /= np.linalg.norm(n, axis=1)[:, None]
u = np.array([0.,0.,1.])


def slot(k, mass):
    w = np.sqrt(mass**2 + np.sum(k*k, axis=1))
    return np.column_stack((np.ones(len(k)), w, k))


def raw(r, m1, m2):
    k = r*n+u/2
    l = -r*n+u/2
    return (slot(k,m1)[:,:,None]*slot(l,m2)[:,None,:]).reshape(len(k),25)


def fit(m1, m2):
    t = np.arange(1., 10.)/512
    data = np.array([v**2*raw(1/v,m1,m2) for v in t])
    mat = np.vander(512*t, 8, increasing=True)
    coeff = np.linalg.lstsq(mat, data.reshape(len(t),-1), rcond=None)[0]
    orders = [coeff[j].reshape(len(n),-1)*512**j for j in range(3)]
    ranks = [np.linalg.matrix_rank(np.vstack(orders[:j]),tol=1e-5) for j in (1,2,3)]
    exact = np.vstack([raw(r,m1,m2) for r in (1,2,3,5,8)])
    finite = np.linalg.matrix_rank(exact,tol=1e-9)
    print(m1, m2, ranks, finite, np.linalg.svd(np.vstack(orders),compute_uv=False)[-8:])


if __name__ == '__main__':
    fit(1.,1.)
    fit(1.,2.)
