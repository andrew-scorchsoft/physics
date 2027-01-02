"""Numerical check of the finite-rank last fraction and the traceless correction."""
from math import factorial
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_hermitenorm, eval_hermitenorm

sigma = 0.63
nodes, weights = roots_hermitenorm(60)
nodes *= sigma
weights /= np.sqrt(2*np.pi)


def herm(j, v):
    # Recurrence also at complex arguments.
    h, nxt = 1+0*v, v
    for i in range(j):
        h, nxt = nxt, v*nxt-(i+1)*sigma**2*h
    return h


def kernel(n, u, v, lam):
    return sum(lam**j*herm(j, u)*herm(j, v)/factorial(j)/sigma**(2*j)
               for j in range(n+1))


def projected(n, A, B, lam):
    a, b, c = (nodes+1j*d for d in (A,B,A+B))
    x = nodes[:,None]
    g = (x-a)*(x-b)/(x-c)
    def term(alpha, beta):
        projected_g = weights @ (g*kernel(n, x, alpha, 1))
        return projected_g*kernel(n, nodes, beta, lam)
    return (weights @ (term(a,b)-term(b,a))/(1j*(A-B))).real


def direct(n, A, B, su):
    # Direct Slater density for n=2 or n=3.
    shape = (len(nodes),)*n
    X = np.broadcast_arrays(*np.ix_(*([nodes]*n)))
    vdm, mass = np.ones(shape), np.ones(shape)
    for j, x in enumerate(X):
        mass *= weights.reshape([1]*j+[-1]+[1]*(n-j-1))
        for y in X[:j]:
            vdm *= (x-y)**2
    mass *= vdm
    mass /= mass.sum()
    U = [x-sum(X)/n for x in X] if su else X
    det = np.prod(U, axis=0)
    det += sigma**2*(1+int(su)/n)*(1 if n == 2 else sum(U))
    measure = mass*det/(factorial(n)*sigma**(2*n))
    result = 0
    for z, w in zip(nodes, weights):
        val = np.ones(shape, dtype=complex)
        for x in X:
            val *= (x-z-1j*A)*(x-z-1j*B)/(x-z-1j*(A+B))
        result += w*(val.real*measure).sum()
    return result


def laplace(n, A, B):
    def I(d):
        def integrand(s):
            u = s*(d+sigma**2*s)
            return (np.exp(-(A+B)*s-sigma**2*s*s)
                    *sum(u**j/factorial(j) for j in range(n+1)))
        return quad(integrand,0,np.inf, epsabs=1e-13)[0]
    return 1-A*B*(I(A)-I(B))/(A-B)


if __name__ == "__main__":
    for n in (2,3):
        for A,B in ((1,2),(2,3)):
            for su in (False, True):
                raw = direct(n, A, B, su)
                via_kernel = projected(n, A, B, -int(su)/n)
                assert abs(raw-via_kernel) < 3e-11, (raw, via_kernel)
                if not su:
                    assert abs(raw-laplace(n,A,B)) < 3e-11
                print(n,A,B,"traceless" if su else "full", raw, via_kernel)
