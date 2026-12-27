"""Blind referee check of the spin-1/2 squeezed-graviton exponent in arXiv:2309.07236 (v2).

Units: tau = 1, common factor kappa^2 f_ref^2 A^2 v^4 m^2 tau^4 set to 1.
Printed instantaneous rate (their Sec. V):
  G22(t) = 1/(8 pi^2) int_{1}^{inf} df/f^4 { C[sin w(t-1) - sin wt] + S[sin(w(t+1)-phi) - sin(wt-phi)] }
with C = cosh 2r, S = sinh 2r, w = 2 pi f.  Printed exponent: Gamma = int_0^1 G22 dt.
"""
import mpmath as mp, numpy as np
mp.mp.dps = 25
pi = mp.pi

def tail(kind, k, n, a=1):
    """int_a^inf cos|sin(kx)/x^n dx, exact through the incomplete gamma function."""
    z = mp.expint(n, -1j*k*a) * mp.mpf(a)**(1-n)
    return mp.re(z) if kind == 'c' else mp.im(z)

# Method A: do both time integrals first; Gamma = -1/(4pi^3) int sin^2(pi x)/x^5 [C - S cos(2pi x-phi)]
def coeffs_exact(a=1):
    k = 2*pi; n = 5
    J0 = (mp.mpf(a)**(1-n)/(n-1) - tail('c', k, n, a))/2
    Jc = (tail('c', k, n, a) - mp.mpf(a)**(1-n)/(n-1)/2 - tail('c', 2*k, n, a)/2)/2
    Js = (tail('s', k, n, a) - tail('s', 2*k, n, a)/2)/2
    p = 1/(4*pi**3)
    return -p*J0, p*Jc, p*Js      # coefficients of C, S cos(phi), S sin(phi)

# Method B: keep their order: frequency integral of the printed G22(t) numerically, then time.
def coeffs_direct(nt=16, F=60):
    xt, wt = np.polynomial.legendre.leggauss(nt); t = (xt+1)/2; wt = wt/2
    xf, wf = np.polynomial.legendre.leggauss(12)
    edges = np.linspace(1, F, 60*4+1)
    f = (edges[:-1, None]+np.diff(edges)[:, None]*(xf+1)/2).ravel()
    W = (np.diff(edges)[:, None]*wf/2).ravel()/f**4/(8*np.pi**2)
    w = 2*np.pi*f
    # the integrand oscillates fast in t for large f, so use composite panels in t
    out = np.zeros(3); P = 40
    for q in range(P):
        for ti, wi in zip((t+q)/P, wt/P):
            out[0] += wi*np.sum(W*(np.sin(w*(ti-1))-np.sin(w*ti)))
            out[1] += wi*np.sum(W*(np.sin(w*(ti+1))-np.sin(w*ti)))
            out[2] += wi*np.sum(W*(-np.cos(w*(ti+1))+np.cos(w*ti)))
    return out

def coeffs_printed(a=1):
    p = 1/(48*pi*mp.mpf(a)**2); c1 = mp.ci(2*pi*a); c2 = mp.ci(4*pi*a)
    return (-p*(3-4*pi**2*a**2*(-1+c1)), p*(3-4*pi**2*a**2*(-7-c1+8*c2)), p*pi*a*(18-14*pi**2*a))

def G(c, r, phi): return c[0]*mp.cosh(2*r)+mp.sinh(2*r)*(c[1]*mp.cos(phi)+c[2]*mp.sin(phi))
def g22(t, r, phi):
    C, S = mp.cosh(2*r), mp.sinh(2*r); k = 2*pi
    s = lambda T: mp.sign(T)*tail('s', k*abs(T), 4) if T else mp.mpf(0)
    c = lambda T: tail('c', k*abs(T), 4) if T else mp.mpf(1)/3
    return (C*(s(t-1)-s(t)) + S*(mp.cos(phi)*(s(t+1)-s(t))-mp.sin(phi)*(c(t+1)-c(t))))/(8*pi**2)

if __name__ == '__main__':
    A = coeffs_exact(); B = coeffs_direct(); P = coeffs_printed()
    for n, c in (('exact A', A), ('direct B', B), ('printed', P)):
        print(f'{n:9s}', [mp.nstr(mp.mpf(x)*pi, 8) for x in c], '(x 1/pi; coefficients of cosh, sinh cos, sinh sin)')
    print('1/2 of exact A, i.e. e^{2r} coefficient', [mp.nstr(x*pi/2, 5) for x in A], 'paper App: -0.0022, -8.5e-4, +8.4e-4')
    simple = [-(1+4*pi**2*mp.ci(2*pi))/(48*pi), (1-4*pi**2*(mp.ci(2*pi)-8*mp.ci(4*pi)))/(48*pi)]
    print('closed form at Omega tau=1 agrees with A:', [mp.nstr(simple[i]-A[i], 3) for i in (0, 1)])
    for r in (0.5, 1, 1.2, 2, 5):
        v = [G(A, r, 2*pi*j/720) for j in range(720)]; q = [G(P, r, 2*pi*j/720) for j in range(720)]
        print(f'r={r}: exact Gamma range [{mp.nstr(min(v),4)}, {mp.nstr(max(v),4)}]; printed [{mp.nstr(min(q),4)}, {mp.nstr(max(q),4)}];'
              f' exact minus vacuum max {mp.nstr(max(v)-A[0],4)}')
    print('ratio printed/exact at r=1.2, pi/2:', mp.nstr(G(P, 1.2, pi/2)/G(A, 1.2, pi/2), 6), ' at r->inf', mp.nstr(G(P, 12, pi/2)/G(A, 12, pi/2), 6))
    # calibration to their figure (r=1, pi/2 -> -0.0062 ; r=1.5 -> -0.0172 ; r=2 -> -0.0467)
    print('printed ratios r=1.5/1, 2/1:', [mp.nstr(G(P, x, pi/2)/G(P, 1, pi/2), 4) for x in (1.5, 2)], ' figure: 2.77, 7.5')
    for r0 in (1.2,):
        target = G(P, r0, pi/2)
        print('r for the same loss, their calibration:', mp.nstr(mp.findroot(lambda r: mp.log(G(A, r, pi/2)/target), 5.5), 6))
    # absolute size from the stated constants, hbar=c=1, A = 1e-10 M_P
    hbar, c = 1.054571817e-34, 299792458.
    X = (6.6e-22*(1e-4)**2/hbar*100)**2*1e-20
    for lab, kk in (('kappa^2=2/M_P^2 (16 pi G, reduced M_P)', 2), ('kappa^2=16 pi G with their G=8/M_P^2', 128*mp.pi), ('16 pi G, G=1/M_P^2', 16*mp.pi)):
        amp = kk*X
        print(f'{lab}: printed Gamma(r=1.2)={mp.nstr(amp*G(P,1.2,pi/2),4)}, printed Gamma(r=1)={mp.nstr(amp*G(P,1,pi/2),4)}, exact 1% at r={mp.nstr(mp.findroot(lambda r: mp.log(-amp*G(A,r,pi/2)/0.01),7),5)}')
    print('kappa^2 M_P^2 needed to match figure:', mp.nstr(0.0062/(-G(P,1,pi/2))/X, 6))
    # instantaneous rate can change sign legitimately
    v = [(t, g22(mp.mpf(t)/20, 2, pi/2)) for t in range(21)]
    print('G22(t), r=2, phi=pi/2:', [mp.nstr(x[1], 3) for x in v])
    print('time integral of it (method C):', mp.nstr(mp.quad(lambda t: g22(t, 2, pi/2), [0, .25, .5, .75, 1]), 8), 'exact', mp.nstr(G(A, 2, pi/2), 8))
    # small Omega*tau: is the printed form an expansion for a small cut-off?
    for a in (0.3, 0.1, 0.03, 0.01):
        e, q = coeffs_exact(a), coeffs_printed(a)
        print('Omega tau', a, 'printed/exact:', [mp.nstr(y/x, 4) for x, y in zip(e, q)])
    # massive-body formula: 1/x^3 sin^4(pi x/2)
    f0 = lambda F: 4/pi**2*mp.quad(lambda x: mp.sin(pi*x/2)**4/x**3*F(x), mp.linspace(0, 80, 321))
    print('massive body:', mp.nstr(f0(lambda x: 1), 5), 'cosh;', mp.nstr(-f0(lambda x: mp.cos(2*pi*x)), 5), 'sinh cos')
