"""Small independent checks of PAST.md. Use OPENBLAS_NUM_THREADS=1."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import cholesky, solve_triangular

def positive(h):
    w, u = np.linalg.eigh(h)
    return (u * np.maximum(w, 0)) @ u.conj().T


def graph_check():
    """Compare a direct normalisation with the doubled space projection."""
    worst = 0.
    for n in (3, 8, 19):
        eye = np.eye(n)
        g = np.tril((np.random.default_rng(132+n).uniform(size=(n,n)) < .3).astype(float), -1)
        for b in (0.1, 2., 16.):
            f = np.vstack((eye, b*g.T))
            j = 1j*np.block([[0*eye, -eye], [eye, 0*eye]])
            u = np.linalg.qr(f)[0]
            p = u @ u.T
            doubled = f.T @ positive(p @ j @ p) @ f / b
            l = cholesky(eye+b*b*g@g.T, lower=True)
            d = solve_triangular(l, g-g.T, lower=True)
            d = solve_triangular(l, d.T, lower=True).T
            direct = l @ positive(1j*d) @ l.T
            worst = max(worst, np.linalg.norm(direct-doubled),
                        np.linalg.norm(doubled-doubled.T-1j*(g-g.T)))
    print("Graph and commutator, worst absolute error", worst)
    assert worst < 1e-9


def ode(b, lower, upper):
    """Solve for b M in log x."""
    def rhs(t, flat):
        x = np.exp(t)
        h = np.array([np.cos(x),np.sin(x)])
        v = flat.reshape(2,2) @ [-h[1],h[0]]
        return (b/x*(np.outer(h,h)-np.outer(v,v))).ravel()
    out = solve_ivp(rhs, np.log([lower,upper]), np.zeros(4), rtol=1e-10,
                    atol=1e-12, method='LSODA')
    assert out.success
    return out.y[:,-1].reshape(2,2)


def direct(b, lower, upper, n):
    """Quadrature at k=1, with no Riccati approximation."""
    dx = (upper-lower)/n
    x = lower + (np.arange(n)+.5)*dx
    u = np.sqrt(dx)*np.column_stack([np.cos(x),np.sin(x)])/x[:,None]
    g = np.triu(dx*np.sin(x[None,:]-x[:,None])/np.outer(x,x))
    v = np.linalg.solve(np.eye(n)+b*b*g@g.T,u)
    return b*u.T@v


if __name__ == '__main__':
    graph_check()
    m = ode(4., .5, 10.)
    errors = [np.linalg.norm(direct(4.,.5,10.,n)-m) for n in (200,400,800)]
    print("Direct quadrature v Riccati, Frobenius errors", errors)
    assert errors[-1] < 1e-4 and errors[-1] < errors[0]/10
    print("b, squeeze for T=b, squeeze for T=b^(1/4), at k=1")
    for b in (16.,64.,256.,1024.):
        ratio = []
        for upper in (b,b**.25):
            lo, hi = np.linalg.eigvalsh(ode(b,1/upper,upper))
            ratio.append(np.sqrt(hi/lo))
        print("%g %.8f %.8f" % (b,*ratio))
