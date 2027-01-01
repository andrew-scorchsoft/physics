"""D390 LEDGER. (1) Power census of every surface that can enter E at Q1 sqrt(y). (2) The W^2 F^2 disc (w, w-dagger, two D3
photons) with one soft closed wave, integrated over the wave's position at each fixed photon separation U, exact in alpha'.
Units alpha'=2, zeta=sqrt z=exp(s), D3 at Im s=0, D(-1) at Im s=pi/2, w-dagger at s=-inf, w at s=+inf.
Chiral propagators were derived here and then compared with check_soft_photon_disk.py on the one-photon disc."""
import itertools
from fractions import Fraction as Fr
import numpy as np
from scipy.special import gamma, rgamma, roots_legendre
np.seterr(all='ignore')

# ------------------------------------------------------------------ 1. census
def P(chi, j, legs):                                 # legs: w, chi, mu, lam, xi
    d = legs[0]+legs[1]+Fr(3, 2)*(legs[2]+legs[3])+2*legs[4]
    return chi-Fr(j, 2)-d/4
def census():
    unm, marked = [], []
    for chi in (1, 0, -1):
        for j in range(3):
            for legs in itertools.product(range(7), range(7), range(5), range(3), range(4)):
                w, c, m, l, x = legs
                if (w+m) % 2 or (m+l) % 2 or (j and w+m == 0 and chi == 1): continue   # Chan-Paton, fermion parity, no D3 edge
                if l and w+m == 0: continue                                # lone D(-1): broken supertranslations
                p = P(chi, j, legs)
                if p == Fr(-1, 2): unm.append((chi, j, legs))
                if p > 0: marked.append((p, chi, j, legs))
    return unm, marked
unm, marked = census()
assert P(1, 0, (4, 0, 0, 0, 0)) == P(1, 0, (2, 2, 0, 0, 0)) == P(1, 0, (1, 0, 1, 1, 0)) == P(1, 0, (0, 1, 2, 0, 0)) == 0
assert P(1, 1, (2, 0, 0, 0, 0)) == 0 == P(1, 0, (2, 0, 0, 0, 1)) == P(1, 0, (0, 0, 0, 0, 2))
assert P(1, 0, (2, 0, 0, 0, 0)) == Fr(1, 2)          # two marks here: target order
assert P(1, 1, (2, 0, 0, 0, 0)) < Fr(1, 2)           # two marks on W^2 F: one half-power short
assert all(c == 1 for p, c, j, l in marked) and all(j == 0 for p, c, j, l in marked)   # above y^0: photon-free discs only

# ------------------------------------------------------------------ 2. free fields with two twist fields
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]).astype(complex)]
O = np.zeros((2, 2)); I2 = np.eye(2)
gam = [np.block([[O, -1j*x], [1j*x, O]]) for x in sig] + [np.block([[O, I2], [I2, O]]).astype(complex)]
DM = np.array([1.]*4+[-1.]*6)
G2 = np.zeros((4, 4, 2, 2), complex)
for m, n in itertools.permutations(range(4), 2): G2[m, n] = .5*(gam[m]@gam[n])[2:, 2:]
g5 = .25*(gam[0]@gam[1]@gam[2]@gam[3])[2:, 2:]; assert abs(g5-g5[0, 0]*I2).max() < 1e-14
EPS = np.zeros((4,)*4)
for p in itertools.permutations(range(4)): EPS[p] = np.linalg.det(np.eye(4)[list(p)])

class Disc:
    """Chiral operators at ze[i] (arrays); charges p[i] (10-vectors) of e^{ip.X}. ops: (boson vector, [fermion vectors])"""
    def __init__(S, ze, p):
        S.ze = [np.atleast_1d(np.asarray(x, complex)) for x in ze]; S.N = max(len(x) for x in S.ze)
        S.ze = [np.broadcast_to(x, (S.N,)) for x in S.ze]; S.p = p
    def prop(S, i, j):                               # psi-psi: ND, DD
        u, v = S.ze[i], S.ze[j]; d = u*u-v*v; return (u*u+v*v)/(2*u*v*d), 1/d
    def xx(S, i, j):                                 # i dX  i dX: ND, DD
        u, v = S.ze[i], S.ze[j]; d = (u*u-v*v)**2; return (u*u+v*v)/(2*u*v*d), 1/d
    def mean(S, i, b):                               # contraction of b.(i dX)(i) with all exponentials
        t = -(b[:4]@S.p[i][:4])/(2*S.ze[i]**2)
        for j in range(len(S.ze)):
            if j == i: continue
            u, v = S.ze[i], S.ze[j]; d = u*u-v*v
            t = t + (b[:4]@S.p[j][:4])*v/(u*d) + (b[4:]@S.p[j][4:])/d
        return t
    def ferm(S, ops):                                # T-ordered psi string as a 2x2 matrix on the w spinors
        n = len(ops); c = {}
        for i in range(n):
            for j in range(i+1, n):
                if ops[i][0] == ops[j][0]: continue
                a, b = S.prop(ops[i][0], ops[j][0]); u, v = ops[i][1], ops[j][1]
                x, y = u[:4]@v[:4], u[4:]@v[4:]
                if x or y: c[i, j] = x*a+y*b
        def pf(ix):
            if not ix: return 1.
            t = 0.
            for r in range(1, len(ix)):
                if (ix[0], ix[r]) in c: t = t+(-1)**(r-1)*c[ix[0], ix[r]]*pf(ix[1:r]+ix[r+1:])
            return t
        full = tuple(range(n)); out = np.zeros((S.N, 2, 2), complex); out += (pf(full)*np.ones(S.N))[:, None, None]*I2
        for k in (2, 4):
            for sub in itertools.combinations(full, k):
                if any(not np.any(ops[i][1][:4]) for i in sub): continue
                rest = tuple(x for x in full if x not in sub); w = pf(rest)
                if np.isscalar(w) and w == 0: continue
                sg = (-1)**(sum(sub)-k*(k-1)//2); V = [ops[i][1][:4] for i in sub]
                M = np.einsum('m,n,mnab->ab', *V, G2) if k == 2 else np.einsum('m,n,r,s,mnrs->', *V, EPS)*g5
                den = 1.
                for i in sub: den = den*S.ze[ops[i][0]]
                out += (sg*w/den*np.ones(S.N))[:, None, None]*M
        return out
    def corr(S, verts):                              # verts: list of (point, v, p): v.(i dX) + (p.psi)(v.psi)
        tot = np.zeros((S.N, 2, 2), complex); n = len(verts)
        for ch in itertools.product((0, 1), repeat=n):
            bos = [verts[i] for i in range(n) if not ch[i]]; f = []
            for i in range(n):
                if ch[i]: f += [(verts[i][0], verts[i][2]), (verts[i][0], verts[i][1])]
            F = S.ferm(f) if f else np.ones(S.N)[:, None, None]*I2
            tot += (S.bose(bos)*np.ones(S.N))[:, None, None]*F
        return tot
    def bose(S, b):
        if not b: return 1.
        i, v, _ = b[0]; t = S.mean(i, v)*S.bose(b[1:])
        for r in range(1, len(b)):
            j, w, _ = b[r]; x, y = S.xx(i, j); t = t+((v[:4]@w[:4])*x+(v[4:]@w[4:])*y)*S.bose(b[1:r]+b[r+1:])
        return t

def unmarked(U, k, ep):                              # two photons at s = -U/2, U/2; one photon if len(k)==1
    r = [np.exp(-U/2), np.exp(U/2)][:len(k)] if len(k) == 2 else [1.]
    D = Disc(r, [2*x for x in k]); jac = np.prod([2*x*x for x in r])   # dx = 2 zeta^2 ds
    ex = abs(np.tanh(U/2))**(4*(k[0]@k[1])) if len(k) == 2 else 1.
    return ex*jac*D.corr([(i, ep[i], 2*k[i]) for i in range(len(k))])[0]

def wave(s, U, q, k, ep, e):                         # marked density in d(Re s)d(Im s), sin^{2a} left out
    sh = s.shape; s = s.ravel(); ze = np.exp(s); uu = [-U/2, U/2] if len(k) == 2 else [0.]
    r = [np.exp(x) for x in uu]; Dq = DM*q
    D = Disc([ze, np.conj(ze)]+r, [q, Dq]+[2*x for x in k]); ph = [(i+2, ep[i], 2*k[i]) for i in range(len(k))]
    M = 0
    for L, R in e: M = M+D.corr([(0, L, q), (1, DM*R, Dq)]+ph)
    ex = np.ones(len(s), complex)
    for x, kk in zip(uu, k): ex = ex*abs(np.tanh((s-x)/2))**(4*(kk@q))
    if len(k) == 2: ex = ex*abs(np.tanh(U/2))**(4*(k[0]@k[1]))
    jac = np.prod([2*x*x for x in r])
    return (ex*4*abs(ze)**4*jac)[:, None, None].__mul__(M).reshape(sh+(2, 2))

# ------------------------------------------------------------------ 3. continued integral over the wave position
def gl(n, lo, hi):
    x, w = roots_legendre(n); return .5*(hi-lo)*x+.5*(lo+hi), .5*(hi-lo)*w
def Isin(v, n): return np.pi*np.cos(np.pi*n/2)*gamma(v+1)/2**v*rgamma((v+n)/2+1)*rgamma((v-n)/2+1) if n % 2 == 0 else 0.
def bump(r, R0, R):
    t = np.clip((r-R0)/(R-R0), 1e-9, 1-1e-9); f = lambda x: np.exp(-1/x); return f(1-t)/(f(t)+f(1-t))*(r < R)+0.
def cheb(n): return (1+np.cos((np.arange(n)+.5)*np.pi/n))/2
def integral(U, q, k, ep, e, L=9., du=None, n1=None, n2=8, nA=26, nr=22):
    """(1/pi) int d^2z. Continued in momentum at the D3 edge and at each photon; 1/delta, log(1/delta) dropped at the D(-1)
    edge; the constant of each long w strip (retained w) dropped, strips measured from the midpoint of the photons."""
    a = q[:4]@q[:4]; uu = [-U/2, U/2] if len(k) == 2 else [0.]; R = .95*min(np.pi/4, abs(U)/2 if len(k) == 2 else 9)
    R0 = R*.25; X = np.pi/4; f = R/(.95*X); du = du or .06; n1 = n1 or (20 if f > .6 else 44)
    I = np.zeros((2, 2), complex)
    hh = lambda s: wave(s, U, q, k, ep, e)
    for x, kk in zip(uu, k):                         # polar patch round each photon
        g = a+2*(kk@q); al = (np.arange(nA)+.5)*np.pi/nA; c = cheb(8)*R0; y, w = gl(nr, R0, R); rr = np.r_[c, y]
        G = hh(x+rr[:, None]*np.exp(1j*al))*(rr[:, None]**(2-4*(kk@q))*np.sin(al)**2)[..., None, None]
        G = G*((np.sin(rr[:, None]*np.sin(al))/(rr[:, None]*np.sin(al)))**(2*a))[..., None, None]
        A = sum(2/nA*np.einsum('rtab,t->rab', G, np.cos(n*al))*(.5 if n == 0 else 1)*Isin(2*a-2, n) for n in range(nA-2))
        co = np.einsum('jp,pab->jab', np.linalg.inv(np.vander(c/R0, 8, increasing=True)), A[:8])
        I += sum(co[j]*R0**(2*g)/(2*g+j) for j in range(8))
        I += np.einsum('r,rab->ab', w*y**(2*g-1)*bump(y, R0, R), A[8:])
    fl = f < .95; n = int(round((np.arcsinh(L/f) if fl else L)/du)); xi = np.arange(-n, n+1)*du
    u = f*np.sinh(xi) if fl else xi; wu = f*np.cosh(xi) if fl else np.ones_like(xi)     # cluster grid at close photons
    def chi(s): return 1-sum(bump(abs(s-x), R0, R) for x in uu)
    def edge(ph, wt, fac):                           # sum_p wt_p fac_p h(u, ph_p), cut-off included
        s = u[:, None]+1j*ph; ch = chi(s); near = ch == 0
        F = hh(np.where(near, 50., s))*(np.where(near, 0, ch)*fac)[..., None, None]; F[near] = 0
        return np.einsum('p,upab->uab', wt, F)
    d1, d2 = .15*f, .4
    lo = d1*np.sqrt(cheb(7)); y, w = gl(n1, d1, X)   # D3 edge: even powers of phi
    W = np.array([d1**(2*a-1)/(2*a-1+2*j) for j in range(7)])@np.linalg.inv(np.vander((lo/d1)**2, 7, increasing=True))
    row = edge(lo, W, np.sin(lo)**(2*a)*lo**(2-2*a))+edge(y, w, np.sin(y)**(2*a))
    c = cheb(10); x = d2*c; y, w = gl(n2, d2, X)     # D(-1) edge: drop 1/delta, log(1/delta)
    m = np.array([-1/d2, np.log(d2)/d2]+[1/d2/(j-1) for j in range(2, 10)])@np.linalg.inv(np.vander(c, 10, increasing=True))
    row = row+edge(np.pi/2-x, m, np.cos(x)**(2*a)*x*x)+edge(np.pi/2-y, w, np.cos(y)**(2*a))
    lft, rgt = row[:n+1].copy(), row[n:].copy(); lft -= row[0]; rgt -= row[-1]
    lft *= wu[:n+1, None, None]; rgt *= wu[n:, None, None]; tr = lambda r: du*(r.sum(0)-.5*r[0]-.5*r[-1])
    return (I+tr(lft)+tr(rgt))/np.pi

# ------------------------------------------------------------------ 4. kinematics and tests
def main():
    from scipy.special import digamma, polygamma
    rng = np.random.default_rng(5); cn = lambda n: rng.normal(size=n)+1j*rng.normal(size=n)
    def photon():
        k = np.zeros(10, complex); k[:3] = cn(3)/2.5; k[3] = np.sqrt(-(k[:3]@k[:3])+0j)
        ep = np.zeros(10, complex); ep[:4] = cn(4)/2; w = np.r_[rng.normal(size=4), np.zeros(6)]
        return k, ep-w*(ep@k)/(w@k)
    (k1, e1), (k2, e2) = photon(), photon(); es = [e1, e2]; S0 = 4.3
    fac = np.sqrt(S0/4/(k1@k2)); ks = [k1*fac, k2*fac]; s = 4*(ks[0]@ks[1])      # v^s, s = 2 alpha' k1.k2
    q = np.zeros(10, complex); q[:4] = cn(4)/3; q[8] = cn(1)[0]/3; q[9] = np.sqrt(-(q@q)+0j)
    ell = np.zeros(10, complex); ell[8], ell[9] = 1, 1j; ell /= ell@q            # null, normal to the D3
    assert max(abs(q@q), abs(ell@ell), abs(ell@q-1), *[abs(x@y) for x in (ks[0], e1) for y in (ks[0],)]) < 1e-12
    E = np.eye(10)+0j; e99 = [(E[4], E[4])]                                      # a (99)-type wave: direction normal to q
    def dil(t):                                                                  # D = y d/dy = -(eta - q ell - ell q)/4
        Q, l = t*q, ell/t
        return [(-.25*E[i], E[i]) for i in (0, 1, 2, 3, 8, 9)]+[(-E[4], E[4]), (.25*Q, l), (.25*l, Q)]
    print('1 census: %d unmarked terms at relative y^(-1/2); marked surfaces above y^0: %d, all photon-free discs; two marks on'
          ' W^2F: y^0, target y^(1/2)' % (len(unm), len(marked)))
    # photon decoupling: eps -> k is a total U-derivative of v^s * <V2>, on the two-photon disc
    h = 1e-4; f = lambda U: np.array(unmarked(U, ks, [ks[0], e2]))
    g = lambda U: abs(np.tanh(U/2))**s*2*np.exp(U)*Disc([np.exp(-U/2), np.exp(U/2)], [2*x for x in ks]).corr([(1, e2, 2*ks[1])])[0]
    rr = []
    for U in (.7, 1.3, 2.9):
        d = (g(U+h)-g(U-h))/(2*h); rr.append(f(U)[0, 1]/d[0, 1]); assert abs(f(U)-rr[0]*d).max() < 1e-6*abs(f(U)).max()
    print('2 photon eps->k on the two-photon disc: total U-derivative')
    # one photon, against the rule and the closed limits
    J = integral(0, .004*q, ks[:1], es[:1], e99); H = unmarked(0, ks[:1], es[:1]); assert abs(J/H-.25).max() < .02
    J = [2*integral(U, .001*q, ks, es, e99)-integral(U, .002*q, ks, es, e99) for U in (.4, 1.2, 3.)]
    err = [abs(j/unmarked(U, ks, es)-.5).max() for j, U in zip(J, (.4, 1.2, 3.))]
    print('3 W^2F^2, one soft (99) wave / unmarked at fixed photon separation U = .4, 1.2, 3: 1/2, errors', np.round(err, 5)); assert max(err) < 2e-3
    # unmarked integral: closed form, then the dilaton
    tr = lambda M: np.trace(M)/2
    Hinf = tr(unmarked(40., ks, es)); v, w = gl(9, 0, 1); Us = 10*v**2; W = 20*v*w
    IH = sum(x*(tr(unmarked(U, ks, es))-Hinf) for x, U in zip(W, Us)); cH = -Hinf*(digamma((1+s)/2)-digamma(.5))
    IJ = sum(x*tr(2*integral(U, .002*q, ks, es, dil(.002))-integral(U, .004*q, ks, es, dil(.004))) for x, U in zip(W, Us))
    cJ = -Hinf*s/4*polygamma(1, ((1+s)/2).real)
    print('4 singlet W^2F^2 over U>0: unmarked', np.round(IH, 4), 'closed form', np.round(cH, 4))
    print('  one soft dilaton', np.round(IJ, 4), ' (1/2) s d/ds of the closed form at fixed F', np.round(cJ, 4))
    assert abs(IH/cH-1) < 1e-2 and abs(IJ/cJ-1) < 1e-2
    print('  closed form ~ -(pi^2/4) s at small s, so this disc starts at D^6F^4, marked or not')
if __name__ == '__main__':
    main(); print('all checks passed')
