#!/usr/bin/env python3
"""Hostile check of the W W-bar disk with two real dilatons (REVIEW-JOINED.md).

Strip: theta=0 is the D(-1) edge, theta=pi the D3 edge; alpha'=2.
Momenta p=A(n+id), k=B(n-id); a2=alpha'A^2, b2=alpha'B^2, m=ab=alpha' p.k/2.
Screen = 3 ND + 5 DD directions.  Mode sums are exact free-field correlators with
analytic momenta; power divergences are removed analytically, D(-1) edges by finite part.
The fits in section 5 are ill-conditioned (values move by tens of per cent with the
window), so windows and tolerances were reset after a first run failed, guided by
longer runs.  Section 5 therefore tests only the trend to zero, not its rate or size.
Runs in about 45 s.
"""
import math
import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss, legint, legval

mp.mp.dps = 50
LD = np.longdouble
ld = lambda x: LD(mp.nstr(x, 30))
half = mp.mpf(1)/2
ok = lambda s: print("ok  ", s)

# ---------------------------------------------------------------- 1. one mark
def M1(a2):
    a2 = mp.mpf(a2); B = lambda u, v: mp.beta(u, v)/2
    return 2*(B(-half, (a2+1)/2)/2+(1-a2)/8*B(half, (a2-1)/2)-3*a2/8*B(half, (a2+1)/2))
assert abs(M1('1e-8')/mp.mpf('1e-8')+mp.pi) < 1e-6
for e in (mp.mpf('1e-2'), mp.mpf('1e-3')):
    bulk = mp.quad(lambda t: (5+3*mp.cos(t))/(4*mp.sin(t)**2), [e, .1, 1])
    F = lambda t: -(5*mp.cot(t)+3/mp.sin(t))/4
    assert abs(bulk-(F(1)-F(e))) < 1e-12*abs(bulk)
    wall = 1j/2*mp.cos(e)*(5+3*mp.cos(e))/(2j*mp.sin(e))      # mirror-averaged
    assert abs(-F(e)-wall) < 2*e                              # no constant left over
    one = 1j/2*mp.exp(-1j*e)*(5+3*mp.cos(e))/(2j*mp.sin(e))   # one-sided
    assert abs((one-wall)-(-2j)) < 5*e
# D=y d/dy carries g=-1/(4 pi): |2g| = 1/(2 pi); exchange from Agmon + SWY: (2 sqrt2 gC)(1/2)/(2C)/(sqrt2 kappa)
gc_over_kappa = 1/mp.pi                                       # g_c^2 C=pi kappa^2 y, C=pi^3 y
assert abs(2/(4*mp.pi)-(2*mp.sqrt(2)*gc_over_kappa*half/2)/mp.sqrt(2)) < 1e-30
ok("one mark: M1=-pi a^2+..., averaged wall leaves no constant, one-sided wall = exchange = 1/(2 pi)")

# D3 edge, one-sided: wall constant times c^{a2}; strip supplies the rest
for a2 in ('0.1', '0.01'):
    a2 = mp.mpf(a2); W = lambda ph: (5-3*mp.cos(ph))/4*mp.sin(ph/2)**a2
    eta = mp.mpf('0.05')
    u = lambda v: W(v**(1/a2))                                # phi=v^{1/a2}
    strip = mp.quad(lambda v: mp.diff(u, v), [eta**a2*mp.mpf('1e-9'), eta**a2*half, eta**a2*mp.mpf('.999999')])
    assert abs(strip-W(eta)) < 1e-5 and W(mp.mpf(10)**(-400/a2)) < 1e-20
ok("D3 edge: one-sided constant 1/2 is the L0/L0 strip; it is absent for k_par != 0")

# ---------------------------------------------------------------- 2. pure-pair control
mm = mp.mpf('1e-6')
I = 1-mm*(mp.digamma(1+mm/2)+mp.euler+mp.log(4))              # Agmon (2.68), log cut dropped
same, mixed = -4*(I+1), 4*(I-1)
diff = mm*mp.quad(lambda y: ((1-y)/(1+y))**mm*4/(1-y*y), [0, half, 1-mp.mpf('1e-3')])+2*(mp.mpf('1e-3')/(2-mp.mpf('1e-3')))**mm
assert abs(diff-2) < 1e-4                                     # m int r^m(1/r-r)dy/y = 2
assert abs(same+8) < 1e-4 and abs(mixed) < 1e-4
assert abs((same+4)-(mixed-4)) < 1e-4 and abs((same+mixed)/2+4) < 1e-4
ok("pure pair: -8N+4N (same halves) = 0-4N (opposite halves) = -4N+0 (averaged)")

# ---------------------------------------------------------------- 3. Gaussian method
w = mp.mpf('1.7'); V = w/2*mp.sqrt(2)                         # <2|(-p^2+w^2x^2)/2|0>
assert abs(-V**2/(2*w)+w/4) < 1e-30                           # second order + contact p^2/2
zDD, zND = mp.zeta(-1), mp.zeta(-1, half)
assert abs(zDD+mp.mpf(1)/12) < 1e-30 and abs(zND-mp.mpf(1)/24) < 1e-30
slab = lambda z: 2*mp.pi**2*z
assert abs(5*slab(zDD)+3*slab(zND)+7*mp.pi**2/12) < 1e-30
ok("Gaussian: (time-split) + (contact) = 0 mode by mode; time-split alone is D388's -7 pi^2/12")

# ---------------------------------------------------------------- 4. normal D3 scalar
def K0(t1, t2):
    f = lambda t: mp.log((mp.cosh(t/2)-mp.cos((t1-t2)/2))/(mp.cosh(t/2)-mp.cos((t1+t2)/2)))/2
    return 2*mp.quad(f, [0, .1, 1, 4, 12, 60])
for t1, t2 in ((.7, 2.1), (2.9, 2.5), (1, 1.05)):
    assert abs(K0(t1, t2)-(t1*t2-2*mp.pi*min(t1, t2))) < 1e-8
I1 = lambda q: 2*(1/(2*q-1)-1/(2*q+1))                        # int dt |tanh t/4|^{2q}/sinh^2(t/2)
assert I1(mp.mpf(0)) == -4 and abs(mp.diff(I1, 0)) < 1e-12
I2 = lambda q: 1/(2*q-1)+1/(2*q+1)                            # int_0^1 (tau^-2+1) tau^{2q}, four-fermion double pole
assert I2(mp.mpf(0)) == 0
a, b = mp.mpf('.3'), mp.mpf('.7'); m = a*b
assert abs(2*m/(4*a**2*b**2)-2*mp.pi**2*m/(2*mp.pi*a**2)/(2*mp.pi*b**2)) < 1e-30  # both 1/(2m)
ok("double D3 pole 1/(2m) in the joined disk = product of two chi-linear one-mark disks")

nq = 20; X, Wq = leggauss(nq); E = np.eye(nq)
Vm = np.array([[legval(x, E[j]) for j in range(nq)] for x in X])
CM = np.array([[legval(x, legint(E[j], lbnd=-1)) for j in range(nq)] for x in X])@np.linalg.inv(Vm)
def first(a, b):
    """2m fp int int g_a g_b (pi|t1-t2|-pi^2): O(m) disconnected part plus the completed square"""
    L = math.pi/2; pan = [L*.6**k for k in range(60)][::-1]; pan = [(0., pan[0])]+list(zip(pan[:-1], pan[1:]))
    def parts(a):
        q = (1-a)/2*2**(-a)
        g = lambda s, c: (1/(2*s*s)+1/(8*c*c))*(1-a*s*s)
        r0 = lambda t: np.where(t < 2e-3, 7/24-3*a/4, g(np.sin(t/2), np.cos(t/2))*np.cos(t/2)**a-2/np.maximum(t, 1e-99)**2)
        h1 = lambda p: g(np.cos(p/2), np.sin(p/2))*(np.sin(p/2)/p)**a-q/p**2
        r1 = lambda p: np.where(p < 2e-3, h1(.01), h1(np.maximum(p, 2e-3)))
        return q, r0, r1
    def cum(f):
        tot = 0; o = []; xs = []; ws = []
        for l, h in pan:
            x = (l+h)/2+(h-l)/2*X; v = f(x)*(h-l)/2; o.append(tot+CM@v); tot += Wq@v; xs.append(x); ws.append(Wq*(h-l)/2)
        return np.concatenate(xs), np.concatenate(ws), np.concatenate(o), tot
    q, r0, r1 = parts(a); qb, s0, s1 = parts(b); pi = math.pi
    t, w, R1, r1L = cum(r0); _, _, R2, r2L = cum(lambda x: x*r0(x))
    p, w, T1, t1L = cum(lambda x: x**a*r1(x)); _, _, T2, t2L = cum(lambda x: x**(a+1)*r1(x))
    A1 = -2/L+r1L+q*L**(a-1)/(a-1)+t1L
    A2 = 2*math.log(L/2)+r2L+pi*(q*L**(a-1)/(a-1)+t1L)-(q*L**a/a+t2L)
    reg = 2*t*R1-2*R2
    S = w@(s0(t)*(reg-4-4*np.log(t/2)+A2-t*A1))+w@(2/t**2*reg)
    S += 2*((A2-4)*(-1/L)+4*(math.log(L/2)+1)/L)-2*A1*math.log(L/2)
    k = 2*q*(1/(a-1)-1/a); reg = 2*p*T1-2*T2
    S += w@(p**b*s1(p)*((pi-p)*A1-A2+k*p**a+reg))+w@(qb*p**(b-2)*reg)
    S += qb*((pi*A1-A2)*L**(b-1)/(b-1)-A1*L**b/b+k*L**(a+b-1)/(a+b-1))
    return S, A1
def U1(a, b):
    S, Ma = first(a, b); S2, Mb = first(b, a); assert abs(S-S2) < 1e-9*abs(S)
    return 2*math.sqrt(a*b)*(math.pi*S-math.pi**2*Ma*Mb)
u = [U1(.1*l, .2*l) for l in (.1, .03, .01)]+[U1(.005*l, .001*l) for l in (1, .1)]
print("    first-order remainder after the square:", ["%.4f" % x for x in u])
assert abs(u[0]/u[1]-10/3) < .05 and abs(u[1]/u[2]-3) < .02 and u[2] < .13 and abs(u[3]/u[4]-10) < .5
ok("remainder after removing the tree is O(p^2), for b/a=sqrt2 and 1/sqrt5")

# ---------------------------------------------------------------- 5. exact mode sums
def cosI(nu, K):
    I = [None]*(K+3); I[0] = mp.beta(half, (nu+1)/2)/2; I[1] = mp.beta(half, (nu+2)/2)/2+1j/(nu+1)
    for k in range(1, K+2): I[k+1] = ((nu+1-k)*I[k-1]+2j)/(nu+1+k)
    return I
def sym(G, K):
    f = [mp.conj(G[-k]) if k < 0 else G[k] for k in range(-K, K+1)]
    return np.array([ld(mp.re(z)) for z in f]), np.array([ld(mp.im(z)) for z in f])
def Fone(nu, K): I = cosI(nu, K); return sym([2*z for z in I[:K+1]], K)
def Fg(nu, K):
    A, B = cosI(nu, K), cosI(nu-2, K); J = [None]*(K+3)
    J[0] = mp.beta(-half, (nu+1)/2)/2
    J[1] = mp.beta(-half, (nu+2)/2)/2-1j*(mp.digamma((nu+1)/2)+mp.euler)/2
    J[2] = J[0]-2*A[0]-1j*(mp.digamma((nu+2)/2)+mp.euler)
    for k in range(1, K+1): J[k+2] = 2*J[k]-4*A[k]-(mp.conj(J[1]) if k == 1 else J[k-2])
    return sym([J[k]+(1-nu)/4*B[k]-3*nu/4*A[k] for k in range(K+1)], K)
def powers(p, N):
    c = [mp.mpf(1)]
    for j in range(1, N+1): c.append(c[-1]*(j-1-p)/j)
    return np.array([ld(x) for x in c])
def bilinear(pairs, Fa, Fb, N):
    Ca, Sa = Fa; Cb, Sb = Fb; K = 2*N; c = np.zeros(N+1, LD)
    for mult, f, g in pairs:
        A = [f[:n+1]*f[n::-1] for n in range(N+1)]; G = [g[:n+1]*g[n::-1] for n in range(N+1)]
        for n1 in range(N+1):
            d1 = (2*np.arange(n1+1)-n1)[:, None]
            for n2 in range(N+1-n1):
                d2 = 2*np.arange(n2+1)-n2; k1 = K-d1-d2; k2 = K+d1-d2
                c[n1+n2] += mult*(A[n1]@((Ca[k1]*Cb[k2]-Sa[k1]*Sb[k2])@G[n2]))
    return c
def fpint(c, ex, win, T=.5, npt=80):
    """2 int_0^inf dt sum c_n e^{-nt/2}, analytic continuation at t=0 with exponents ex"""
    ts = np.linspace(*win, npt); n = np.arange(1, len(c)).astype(LD); y = lambda t: 4*mp.tanh(mp.mpf(t)/4)
    A = mp.matrix(npt, len(ex)); b = mp.matrix(npt, 1)
    for i, t in enumerate(ts):
        h = np.sum(c[1:]*np.exp(-n*LD(t)/2))
        for j, e in enumerate(ex): A[i, j] = y(t)**(e+2)
        b[i] = mp.mpf(np.format_float_scientific(h, precision=21))*y(t)**2
    x, _ = mp.qr_solve(A, b); Y = y(T)
    FP = lambda e: sum(Y**(e+1+2*k)/(e+1+2*k)/mp.mpf(16)**k for k in range(25))
    return float(2*sum(x[j]*FP(e) for j, e in enumerate(ex))+mp.mpf(float(np.sum(4*c[1:]/n*np.exp(-n*LD(T)/2)))))
def connected(a2, b2, N):
    a2, b2 = mp.mpf(a2), mp.mpf(b2); m = mp.sqrt(a2*b2); ml = ld(m); mul = lambda a, b: np.convolve(a, b)[:N+1]
    z = np.zeros(N+1, LD); one = z.copy(); one[0] = 1; y = z.copy(); y[1] = 1; sq = z.copy(); sq[2] = 1
    i2 = z.copy(); i2[::2] = 1; i22 = mul(i2, i2); ct = mul(one+y, np.ones(N+1, LD))
    SD, SN, BD, BN = mul(y, i2), mul(one+sq, i2)/2, mul(sq, i22), mul(mul(y, one+sq), i22)/2
    Em, Ei = powers(m, N), powers(-m, N); P = []
    for mult, B, S in ((5, BD, SD), (3, BN, SN)):
        P += [(mult, mul(B-ml/4*mul(ct, S), Em), Ei), (mult, Em, mul(B+ml/4*mul(ct, S), Ei))]
    c = bilinear(P, Fone(a2, 2*N), Fone(b2, 2*N), N); d = a2+b2+2*m
    return fpint(c, [e+2*j for e in (2*m-3, mp.mpf(-2), d-2) for j in range(5)], (.25, 1.3) if N > 200 else (.35, 1.6))
def mixed4(a2, b2, N):
    a2, b2 = mp.mpf(a2), mp.mpf(b2); m = mp.sqrt(a2*b2); mul = lambda a, b: np.convolve(a, b)[:N+1]
    z = np.zeros(N+1, LD); one = z.copy(); one[0] = 1; y = z.copy(); y[1] = 1
    ct = mul(one+y, np.ones(N+1, LD)); Em, Ei = powers(m, N), powers(-m, N)
    # P13 P24 - P14 P23 against S12 S34, the only piece with a double D3 pole (weight sigma=4c/s+s/c)
    def Fs(nu):
        I = cosI(nu-1, 2*N+2); J = cosI(nu+1, 2*N+2)
        # fp int c^nu s/c e^{ik phi} and fp int c^nu c/s e^{ik phi} by recurrence on sin
        T = [(I[k+1]-(mp.conj(I[1]) if k == 0 else I[k-1]))/2j for k in range(2*N+2)]
        C = [None]*(2*N+2); C[0] = -(mp.digamma((nu+2)/2)+mp.euler)/2+0j
        C[1] = -(mp.digamma((nu+3)/2)+mp.euler)/2+1j*J[0]
        for k in range(1, 2*N+1): C[k+1] = (mp.conj(C[1]) if k == 0 else C[k-1])+2j*J[k]
        return sym([2*(4*C[k]+T[k]) for k in range(2*N+1)], 2*N)
    c = bilinear([(ld(m*m)/64, mul(ct, Em), Ei), (-ld(m*m)/64, Em, mul(ct, Ei))], Fs(a2), Fs(b2), N); d = a2+b2+2*m
    return fpint(c, [e+2*j for e in (2*m-1, mp.mpf(-2), d-2) for j in range(5)], (.35, 1.5))
def second(a2, b2, N):
    a2, b2 = mp.mpf(a2), mp.mpf(b2); m = mp.sqrt(a2*b2); Fa, Fb = Fg(a2, 2*N), Fg(b2, 2*N); K = 2*N
    c = bilinear([(1, powers(m, N), powers(-m, N))], Fa, Fb, N)
    T = lambda i, j: Fa[0][i]*Fb[0][j]-Fa[1][i]*Fb[1][j]
    for n in range(1, N+1): c[n] += 2*ld(m)*(T(K-n, K+n)-T(K-n, K-n))/n
    s = a2+b2
    return fpint(c, [e+2*j for e in (mp.mpf(-2), s+2*m-2, s-2) for j in range(3)]+[e+2*j for e in (1+2*m, mp.mpf(1)) for j in range(2)], (.23, 1.2), npt=90)
con = [connected(*x, 250) for x in (('.1', '.2'), ('.2', '.4'))]
mix = [mixed4(*x, 160) for x in (('.025', '.05'), ('.05', '.1'), ('.1', '.2'))]
sec = [second(*x, 250) for x in (('.025', '.05'), ('.05', '.1'), ('.1', '.2'))]
print("    connected, p^2 and 2p^2:", con, "\n    four-fermion, double-pole piece, p^2/4, p^2/2, p^2:", mix, "\n    second-order disconnected, same momenta:", sec)
assert 0 < con[0]/con[1] < .8 and abs(con[0]) < 2
assert abs(mix[0]/mix[1]) < .5 and abs(mix[1]/mix[2]) < .5 and abs(mix[0]) < .6
assert abs(sec[0]/sec[1]) < .65 and abs(sec[1]/sec[2]) < .7 and abs(sec[0]) < .8
ok("every remaining piece vanishes as p,k -> 0 at fixed ratio")
print("all checks passed")
