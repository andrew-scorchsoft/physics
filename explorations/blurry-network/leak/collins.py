"""One-loop scalar self-energy, fermion loop, Yukawa coupling g=1, each fermion
propagator multiplied by f(|k|/Lambda) in one frame.  Reproduces eq. (A.2) of
Collins et al., gr-qc/0403053:  xi = g^2/(6 pi^2) [1 + 2 int x f'(x)^2 dx].

Method A: do k0 by residues (exact), then integrate over |k| and angle and take
          finite differences in p0 and p1.
Method B: real-time Schwinger parameters, Gaussian f only (see frames.py).
"""
import numpy as np
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss

FS = {  # f, f'
 'exp(-x^2)':    (lambda x: np.exp(-x**2), lambda x: -2*x*np.exp(-x**2)),
 'exp(-x^4)':    (lambda x: np.exp(-x**4), lambda x: -4*x**3*np.exp(-x**4)),
 '1/(1+x^2)^2':  (lambda x: (1+x**2)**-2., lambda x: -4*x*(1+x**2)**-3.),
 'exp(-x)':      (lambda x: np.exp(-x), lambda x: -np.exp(-x)),
}
def formula(name):
    fp = FS[name][1]
    return (1+2*quad(lambda x: x*fp(x)**2, 0, np.inf)[0])/(6*np.pi**2)

cx, cw = leggauss(24)
def grid(M, n=60):
    # composite Gauss-Legendre in log k
    x, w = leggauss(n); edges = np.linspace(np.log(min(M,1)*1e-3), np.log(400.), 40)
    t = np.concatenate([(b-a)/2*x+(a+b)/2 for a, b in zip(edges[:-1], edges[1:])])
    ww = np.concatenate([(b-a)/2*w for a, b in zip(edges[:-1], edges[1:])])
    return np.exp(t), ww
def Pi(p0, p1, M, f, G):
    k, w = G
    K, C = np.meshgrid(k, cx, indexing='ij')
    k1 = np.sqrt(K**2+p1**2/4+K*p1*C); k2 = np.sqrt(K**2+p1**2/4-K*p1*C)
    E1, E2 = np.hypot(k1, M), np.hypot(k2, M); S = E1+E2
    kk = K**2-p1**2/4
    v = f(k1)*f(k2)*S/(S**2-p0**2)*(1+(kk-M**2)/(E1*E2))
    return -2/(4*np.pi**2)*np.einsum('i,j,ij', w*k**3, cw, v)
def xi_fd(name, M, h=None):
    f = FS[name][0]; G = grid(M); h = h or M*0.1
    # 4th-order second differences (Pi is even in p0 and p1)
    P = lambda a, b: Pi(a, b, M, f, G)
    d2 = lambda F: (2*(16*F(h)-F(2*h))-30*F(0))/(12*h*h)
    return d2(lambda q: P(q, 0.))+d2(lambda q: P(0., q))
if __name__ == '__main__':
    print('units g^2/(6 pi^2); M/Lambda = 0.02, 0.01 -> 0')
    for n in FS:
        u = 6*np.pi**2
        print(f'{n:13s} formula {formula(n)*u:.5f}   direct ', *[f'{xi_fd(n, M)*u:.5f}' for M in (.05, .02, .01)])
