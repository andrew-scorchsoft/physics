"""D118. Numerical attacks on a local Gaussian benchmark. NumPy only."""
import numpy as np

rng = np.random.default_rng(1884)


def position(alpha, count=800):
    """One-dimensional Gaussian conditional kernel, in posterior s.d. units."""
    x = np.linspace(-9., 9., count)
    p = np.exp(-x*x/2)
    p /= p.sum()
    matrix = np.sqrt(p[:, None]*p) * np.exp(
        -((1-alpha)/(8*alpha))*(x[:, None]-x)**2)
    return np.linalg.eigvalsh(matrix)[-1]


def spectrum(alpha, dim, width, step, seeds, iterations):
    """Momentum grid. Factorised Gaussian weights, unrestricted seed arrays."""
    def points(sigma):
        L = int(np.ceil(width*sigma/step))
        z = np.arange(-L, L+1)
        coords = np.stack(np.meshgrid(*([z]*dim)), axis=-1).reshape(-1,dim)
        weights = np.exp(-0.5*(step/sigma)**2*np.sum(coords**2, axis=1))
        return coords, np.sqrt(weights/weights.sum()), L

    p, a, L = points(np.sqrt(alpha))
    k, b, M = points(np.sqrt(1-alpha))
    n = 2*(L+M)+1
    index = (p[:, None] + k[None, :] + L+M) @ n**np.arange(dim)
    def normal(v):
        return v/np.maximum(np.linalg.norm(v, axis=1, keepdims=True), 1.e-100)
    u = np.ones((seeds, len(p)))
    if seeds > 1:
        # Deliberately split rare and common outcomes as well as random splits.
        u = np.exp(rng.normal(0, 1.5, u.shape))
        u[0] *= np.exp(0.25*step**2*np.sum(p*p, axis=1)/alpha)
        u = normal(u.T).T
    v = normal(rng.exponential(size=(seeds, n**dim)))
    def best_h():
        return np.einsum('sp,spk,k->sk', a*u, v[:, index], b)
    for _ in range(iterations):
        h = normal(best_h())
        v = normal(np.stack([np.bincount(index.ravel(),
                    np.outer(a*uj, b*hj).ravel(), minlength=n**dim)
                      for uj, hj in zip(u,h)]))
        if seeds > 1:
            t = np.einsum('spk,sk->sp', v[:,index], b*h)
            coeff = np.sum(u*t, axis=1)
            u = normal((coeff[:,None]*t).T).T
    return np.sum(best_h()**2)


def ratio(a, m):
    """Fraction of squared displacement increment in the retained even degrees."""
    # For ell=2,4,...,2r there are 2r^2+3r real modes in total.
    r = int((np.sqrt(9+8*m)-3)/4)
    ell = 2*np.arange(1, r+1, dtype=float)
    d = np.sqrt(2/(a*np.log(a)))
    x = np.sin(d/2)**2
    h = -x*np.log(x)-(1-x)*np.log1p(-x)
    # Evaluation of 1-P_ell(1-2x) by the shifted Legendre series.
    term = ell*(ell+1)*x
    diff = term.copy()
    for j in range(2,10):
        term *= -((ell-j+1)*(ell+j)*x)/j**2
        diff += term
    assert np.max(abs(term)) < 1.e-14*np.max(abs(diff))
    eigen = 2/((ell-1)*ell*(ell+1)*(ell+2))
    return np.dot((2*ell+1)*eigen, diff)/h


def periodic(alpha, width, step):
    """One seed on the dual position circle. No aliasing of the momentum sum."""
    limits = [int(np.ceil(width*np.sqrt(v)/step)) for v in [alpha,1-alpha]]
    n = 2*sum(limits)+1
    freq = np.rint(np.fft.fftfreq(n)*n)
    def normal(var, lim):
        w = np.exp(-0.5*(freq*step)**2/var)*(abs(freq)<=lim)
        return w/w.sum()
    psi = np.fft.fft(np.sqrt(normal(alpha,limits[0])),norm='ortho')
    overlap = np.fft.fft(normal(1-alpha,limits[1]))
    index = np.arange(n)
    rho = np.outer(psi,psi.conj())*overlap[index[:,None]-index]
    return np.linalg.eigvalsh(rho)[-1]**2


if __name__ == '__main__':
    for alpha in [0.1,0.25,0.5,0.9]:
        guess = (2*np.sqrt(alpha)/(1+np.sqrt(alpha)))**2
        check = position(alpha)**2
        print('alpha',alpha,'candidate',round(guess,8),'position',round(check,8))
        assert abs(check-guess) < 1.e-10
        for dim, width, step, count in ((1,7,.15,160),(1,8,.09,300),
                                        (2,4,.65,30),(2,4,.50,50),(2,5,.375,60),(2,5,.30,60)):
            scores = [spectrum(alpha,dim,width,step,s,count)**(2/dim)
                      for s in [1,4]]
            print(dim, step, *np.round(scores,8))
            dual = periodic(alpha,width,step)
            if dim == 1 or (dim == 2 and alpha == .9):
                assert abs(scores[0]-dual)<1.e-7
    for a in [1.e6,1.e10,1.e14,1.e18,1.e22]:
        print('a',a,*np.round([ratio(a,int(np.sqrt(a)*np.log(a)**power))
                               for power in [-1,0,1]],6))
