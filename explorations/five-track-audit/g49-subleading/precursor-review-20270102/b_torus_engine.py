"""Independent finite-modulus evaluation of the Ramond-wall one-form for both dilaton
representatives.  The engine evaluates the *whole* ordered correlator
      < (xi(j)-xi(r)) -> placed as  B (xi(j)-xi(r)) X(y) V >
on the doubled annulus with Verlinde-Verlinde superghost correlators, a genus-one bc
correlator (the b line/contour integrals are done numerically, not by the manuscript's F
formula), the Szego kernel, and explicit PCO averages on circles of finite radius in the
disc coordinate.  It does not import any repository script or kernel.
Exit nonzero on failure."""
import numpy as np, itertools, sys

class Torus:
    """periods 2pi, 2pi i t ; nome rho=exp(-pi t)"""
    def __init__(s, t, N=5):
        s.t, s.rho = t, np.exp(-np.pi*t)
        n = np.arange(-N, N+1)
        s.n, s.nh = n, n+0.5
        s.th1p = np.sum((-1.0)**n*(n+.5)*2*s.rho**((n+.5)**2)*1.0)*1.0/1.0
        # theta1(v)= sum (-1)^n rho^{(n+1/2)^2} sin((2n+1)v) over all n (=> 2*sum_{n>=0}); derivative at 0:
        s.th1p = np.sum((-1.0)**n*(2*n+1)*s.rho**((n+.5)**2))
        s.eta = s.rho**(1/12)*np.prod(1-s.rho**(2*np.arange(1, 60)))
    def th(s, nu, w):
        v = np.asarray(w, complex)[..., None]/2
        r, n, nh = s.rho, s.n, s.nh
        if nu == 1: return np.sum((-1.0)**n*r**(nh**2)*np.sin(2*nh*v), -1)
        if nu == 2: return np.sum(r**(nh**2)*np.cos(2*nh*v), -1)
        if nu == 3: return np.sum(r**(n**2)*np.cos(2*n*v), -1)
        if nu == 4: return np.sum((-1.0)**n*r**(n**2)*np.cos(2*n*v), -1)
    def E(s, w): return 2*s.th(1, w)/s.th1p
    def P(s, nu): return s.th(nu, 0.)**4/s.eta**12

ODD = {'b', 'c', 'xi', 'eta', 'psi'}
RANK = {'b': 0, 'c': 1, 'xi': 2, 'eta': 3, 'phi': 4, 'psi': 5}
odd = lambda o: o[0] in ODD or (o[0] == 'phi' and o[2] % 2 == 1)

def corr(T, nu, ops):
    """ordered correlator, normalised so that the spin-structure trace P_nu is stripped."""
    idx = sorted(range(len(ops)), key=lambda i: (RANK[ops[i][0]], i))
    sg = 1
    for a, b in itertools.combinations(range(len(idx)), 2):
        if idx[a] > idx[b] and odd(ops[idx[a]]) and odd(ops[idx[b]]): sg = -sg
    g = {k: [ops[i] for i in idx if ops[i][0] == k] for k in RANK}
    E, pos = T.E, lambda l: [x[1] for x in l]
    def vdm(l):
        p = 1.
        for a, b in itertools.combinations(l, 2): p = p*E(a-b)
        return p
    B, C, X, Y = (pos(g[k]) for k in ('b', 'c', 'xi', 'eta'))
    assert len(B) == len(C) and len(X) == len(Y)+1 and sum(x[2] for x in g['phi']) == 0
    r = sg*2*T.th(1, sum(B)-sum(C))/T.th1p*vdm(B)*vdm(C)
    r = r*vdm(X)*vdm(Y)
    for a in B:
        for b in C: r = r/E(a-b)
    for a in X:
        for b in Y: r = r/E(a-b)
    M = sum(X)-sum(Y)+sum(x[2]*x[1] for x in g['phi'])
    for y in Y: r = r*T.th(nu, M-y)
    for x in X: r = r/T.th(nu, M-x)
    for a, b in itertools.combinations(g['phi'], 2): r = r*E(a[1]-b[1])**(-a[2]*b[2])
    if g['psi']:
        d = g['psi'][0][1]-g['psi'][1][1]
        r = r*T.th(nu, d)/(T.th(nu, 0.)*E(d))
    return r*T.th(nu, 0.)

def deriv(f, z, h=0.03, n=8):     # Cauchy derivative
    e = h*np.exp(2j*np.pi*np.arange(n)/n)
    return sum(f(z+q)/q for q in e)/n

def oneform(t, u, r, nu, rep, modeD=(True, True), rad=(0.11, 0.17), spect=0.4+0.9j, nc=12, nl=32, hline=None):
    """returns (coefficient of B_t, coefficient of B_u), P_nu stripped, raw ordering."""
    T = Torus(t); a, b = u, -u
    Za, Zb = np.exp(1j*a), np.exp(1j*b)
    def circ(z0, zi, R, disc):      # points at constant |D|, equal weights d arg D/2pi
        D = R*np.exp(2j*np.pi*(np.arange(nc)+.5)/nc)
        if disc:
            # D=(Z-Z0)/(Z-Zi) * (Z0-Zi)/(i Z0)
            k = (z0-zi)/(1j*z0); q = D/k
            Z = (z0-q*zi)/(1-q); return -1j*np.log(Z/z0)
        return D
    ya = a+circ(Za, Zb, rad[0], modeD[1]); jb = b+circ(Zb, Za, rad[1], modeD[0])
    Y, Jp = [x.ravel() for x in np.meshgrid(ya, jb)]
    def VX(pref, y):   # X(y) V with the b-eta part of X, V the doubled vertex
        def comp(tail, diffxi=None):
            def f(k, yy, l):
                v = tail(l)
                return corr(T, nu, pref+[('b', yy), ('phi', yy, 2), ('eta', k)]+v)
            def g(l):
                return deriv(lambda k: f(k, y, l), y)+deriv(lambda yy: f(yy, yy, l), y)
            return g
        mat = comp(lambda l: [('c', a), ('c', b), ('phi', a, -1), ('psi', a), ('phi', b, -1), ('psi', b)])(None)
        if rep == 28: return -8*mat
        # V-tilde components ordered as in (A.27): c c~ e^{-2phi}dxi eta~ + c c~ e^{-2phi~}dxi~ eta
        g1 = comp(lambda l: [('c', a), ('c', b), ('phi', a, -2), ('xi', l), ('eta', b)])
        g2 = comp(lambda l: [('c', a), ('c', b), ('phi', b, -2), ('xi', l), ('eta', a)])
        G1, G2 = deriv(g1, a), deriv(g2, b)
        if rep == 'parts': return np.array([-mat, G1, G2])
        return -10*mat+G1+G2
    out = []
    S0 = [('xi', spect)]
    def withb(z):
        return VX(S0+[('b', z), ('xi', Jp)], Y)-VX(S0+[('b', z), ('xi', r)], Y)
    # B_t = int_{-pi}^{pi} dw b(w), left to right, at height hl
    hl = 0.55*np.pi*t if hline is None else hline
    zs = -np.pi+2*np.pi*(np.arange(nl)+.5)/nl+1j*hl
    Bt = np.sum(withb(zs[:, None]), -2)*2*np.pi/nl
    # B_u = oint_a - oint_b  dz b/(2 pi i), circles enclosing the PCO circles
    Bu = 0
    R = 0.33; n2 = 16
    for c0, s in ((a, 1), (b, -1)):
        q = (R*np.exp(2j*np.pi*(np.arange(n2)+.5)/n2))[:, None]
        Bu = Bu+s*np.sum(withb(c0+q)*q, -2)/n2
    return np.mean(Bt, -1), np.mean(Bu, -1)

def formula(t, u, r, nu):   # manuscript section-5 one-form, P_nu stripped
    T = Torus(t)
    F = lambda w: deriv(lambda z: np.log(T.E(z)/T.E(w)), w, 0.01); G = lambda w: deriv(lambda z: np.log(T.th(nu, z)/T.th(nu, w)), w, 0.01)
    wp, wm, d = r+u, r-u, .5/np.tan(u)
    R2 = (T.th(nu, wm)*T.E(wp)/T.th(nu, wp)/T.E(wm))**2
    M = F(2*u)+F(wm)-G(wp)
    return (M, M*10/8+(G(wp)-F(wp)+d+R2*(G(wm)+2*G(wp)-3*F(wm)+d))/8, R2/4)

if __name__ == '__main__':
    ok = True
    print('long neck (t=7), P_2=16')
    for u in (0.9, 1.3):
        t = 7.; r = 0.37+1j*np.pi*t
        Tt, Tu = oneform(t, u, r, 2, 28, hline=0.5*np.pi*t)
        St, Su = oneform(t, u, r, 2, 27, hline=0.5*np.pi*t)
        # one-form = kappa (B_t dt + B_u du) = kappa (B_t/pi dT + B_u du), with B = B_u + t' B_t.
        # kappa is fixed ONCE, by the transverse dT coefficient 8 cot u (see b_disc_ratio.py).
        kappa = 8*np.pi/np.tan(u)/Tt; N = kappa/np.pi
        A27, C27 = kappa*St/np.pi, kappa*Su
        print(' u=%.2f  transverse B_u %.1e ; second: dT coefficient/cot u = %.10f, du coefficient = %.10f' %
              (u, abs(Tu*N), (A27*np.tan(u)).real, C27.real))
        ok &= abs(A27*np.tan(u)-12) < 1e-6 and abs(C27-4) < 1e-6 and abs(Tu*N) < 1e-7
    print('finite modulus against the closed formula of section 5 (all even spins):')
    N0 = None
    for t, u, r, nu in ((1.3, .9, .31+1j*np.pi*1.3, 2), (1.0, 1.2, .5+.9j*np.pi, 2), (1.2, .8, 1.9+.5j, 3), (1.1, 1.0, 2.1+.6j, 4)):
        sp = 0.4-0.9j
        Tt, Tu = oneform(t, u, r, nu, 28, spect=sp, hline=-.5*np.pi*t*0.6); St, Su = oneform(t, u, r, nu, 27, spect=sp, hline=-.5*np.pi*t*0.6)
        M, A, C = formula(t, u, r, nu)   # M <-> dT coefficient/(P_nu)
        if N0 is None: N0 = M/Tt
        e = (abs(N0*Tt-M), abs(N0*Tu), abs(N0*St-A), abs(N0*np.pi*Su-C))
        print('  t=%.1f u=%.1f nu=%d  N=%s errors' % (t, u, nu, np.round(M/Tt, 9)), ['%.1e' % x for x in e])
        ok &= max(e) < 1e-6
    print('PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
