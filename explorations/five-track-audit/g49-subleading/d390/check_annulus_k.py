"""Checks for ANNULUS-K.md: the actual two-BCC D(-1)/D3 annulus with the ghost-dilaton mark. One process, needs numpy.

Chiral double: z ~ z+1 ~ z+tau, tau=iT, boundaries Re z=0 (w at 0, w-dagger at v=iy) and Re z=1/2.
other='D': second boundary is the D(-1), D3 on the arc 0<Im z<y.  other='N': the same with D(-1) and D3 exchanged.
X = c dxi + e^phi G - (1/4) d(eta) e^{2phi} b - (1/4) d(eta e^{2phi} b), G G ~ (5/2)/z^3; the sign of G is irrelevant here.
Spin structures nu=2,3,4, relative signs -,+,-.  Forms carry no overall normalisation; only relations are tested."""
import time
import numpy as np
T00 = time.time(); PI = np.pi; DEL = {2: -1, 3: 1, 4: -1}
gl = np.polynomial.legendre.leggauss

class Theta:
    def __init__(s, tau, N=7):
        n = np.arange(-N, N+1); s.n, s.h = n, n+.5; s.sg = (-1.)**n
        s.wn, s.wh = np.exp(1j*PI*tau*s.n**2), np.exp(1j*PI*tau*s.h**2)
        s.t1p = s(1, 0., 1); s.eta = (s.t1p/(2*PI))**(1/3); s.c = [None, 0]+[s(k, 0.) for k in (2, 3, 4)]
    def __call__(s, k, z, d=0):
        z = np.asarray(z, complex)[..., None]
        n, w = (s.n, s.wn*(s.sg if k == 4 else 1)) if k > 2 else (s.h, s.wh*(s.sg*(-1j) if k == 1 else 1))
        return (w*(2j*PI*n)**d*np.exp(2j*PI*n*z)).sum(-1)
    def E(s, z): return s(1, z)/s.t1p
    def l(s, z): return s(1, z, 1)/s(1, z)

DR, DN = .006, 6
def der(f, x):                                           # complex derivative
    r, n = DR, DN
    t = np.exp(2j*PI*np.arange(n)/n); return sum(f(x+r*a)/a for a in t)/n/r

class Annulus:
    """Z2-twisted ND bosons (w0-independent zero period), DD bosons, fermions with spin fields."""
    def __init__(s, T, y, other, n=60):
        s.tau, s.v, s.other = 1j*T, 1j*y, other; s.T = Theta(s.tau, 7 if T > .5 else 14); x, w = gl(n); x, w = (x+1)/2, w/2
        h = (s.v+s.tau)/2
        s.path, s.wt = (h+x, w+0j) if other == 'D' else (.5+s.tau*x, w*s.tau)
        s.P = (s.om(s.path)*s.wt).sum(); w0 = .27+.31*s.v
        s.A = -(s.G0(s.path, w0)*s.wt).sum()/(s.P*s.om(w0))
        s.Z = s.P**-.5/s.T.eta*s.T.E(s.v)**(-1/8)        # one ND boson with two twist fields
    def om(s, z): E = s.T.E; return E(z-s.v/2)/(E(z-s.v)*np.sqrt(E(z)/E(z-s.v)))
    def g(s, z, w):
        T, v = s.T, s.v; S = T(3, z-w)/T.c[3]/T.E(z-w)**2/T(3, v/2); return S*T(3, z-w-v/2), S*T(3, z-w+v/2)
    def q2(s, z, w): E = s.T.E; return E(z)*E(w-s.v)/E(z-s.v)/E(w)
    def oo(s, z, w): E = s.T.E; return E(z-s.v/2)*E(w-s.v/2)/E(z-s.v)/E(w)
    def G0(s, z, w):
        E = s.T.E; a, b = s.g(z, w); q = np.sqrt(E(z)/E(z-s.v))/np.sqrt(E(w)/E(w-s.v)); return (a*q+b/q)/2
    def G(s, z, w): return s.G0(z, w)+s.A*s.om(z)*s.om(w)
    def Gq(s, z, w, q): a, b = s.g(z, w); return (a*q+b/q)/2+s.A*s.oo(z, w)/q
    def dd(s, z): T = s.T; return T.l(z)**2-T(1, z, 2)/T(1, z)
    def matter(s, k, z, w):                              # <psi.j(z) psi.j(w) V V>/<VV>
        T, v, E = s.T, s.v, s.T.E(z-w); q = s.q2(z, w); a, b = s.g(z, w); o = s.A*s.oo(z, w)
        fp, fm = T(k, z-w-v/2)/T(k, v/2)/E, T(k, z-w+v/2)/T(k, v/2)/E
        return 6*T(k, z-w)/T.c[k]/E*s.dd(z-w)+(fp*(a*q+b)+fm*(a+b/q))+2*o*(fp+fm/q)
    def Zm(s, k):
        T = s.T; return DEL[k]*T.c[k]**3*T(k, s.v/2)**2*T.E(s.v)**-.5*s.Z**4*T.eta**-11

NS = 24; XS = (np.arange(NS)+.5)/NS
class Forms:
    """xi zero mode at x0; modulus antighost averaged over the slice Im z=s0; b_v strips c from w-dagger."""
    def __init__(s, a, k, s0, x0=None):
        s.a, s.k, s.s0, s.T, s.v, s.N = a, k, s0, a.T, a.v, a.Zm(k)
        s.x0 = ((-.25 if k < 4 else .25)+.05j) if x0 is None else x0
    def bc(s, u, cs, sl):                                # <b(u) [b] c c ..> and its u-derivative
        T = s.T
        if sl: u = np.asarray(u, complex)[..., None]; cs = [np.asarray(c, complex)[..., None] for c in cs]; bs = [u, XS+1j*s.s0]
        else: bs = [u]
        S = sum(bs)-sum(cs); P = T.E(bs[0]-bs[1]) if sl else 1.
        for i in range(len(cs)):
            for j in range(i): P = P*T.E(cs[j]-cs[i])
        for b in bs:
            for c in cs: P = P/T.E(b-c)
        L = (T.l(u-bs[1]) if sl else 0)-sum(T.l(u-c) for c in cs)
        V = T(1, S)*P; D = T(1, S, 1)*P+V*L
        return (V.mean(-1), D.mean(-1)) if sl else (V, D)
    def X2(s, x1, r, cs, sl=True):                       # xi(x1) with the b-branch of X(r)
        T, k, v, x0 = s.T, s.k, s.v, s.x0; E, l = T.E, T.l; A = x0+x1-v
        R = T(k, A)/T(k, x1+r-v)/T(k, x0+r-v)*E(x0-x1)/E(x0-r)/E(x1-r)*E(r)**2*E(r-v)**2/E(-v)
        L = -2*T(k, A, 1)/T(k, A)+2*(l(x0-r)+l(x1-r)+l(r)+l(r-v)); b, d = s.bc(r, cs, sl)
        return -.25*R*(L*b+d)*s.N
    def Fv(s, x1, r2): return s.X2(x1, r2, [0.], False)
    def Ft(s, x1, r2): return -s.X2(x1, r2, [0., s.v])/(2j*PI)
    def W(s, r1, r2):                                    # unmarked two-form, all PCO branches
        T, k, v = s.T, s.k, s.v; E = T.E
        gg = -T.t1p/T(k, r1+r2-v)/E(r1-r2)*E(r1)*E(r1-v)*E(r2)*E(r2-v)/E(-v)*.25*s.a.matter(k, r1, r2)*s.N
        return (gg-der(lambda x: s.X2(x, r2, [0., r1]), r1)-der(lambda x: s.X2(x, r1, [0., r2]), r2))/(2j*PI)
    def l0(s, x1, r2, p): return der(lambda m: s.X2(x1, r2, [0., m]), p)/(2j*PI)     # with dc(p)
    def sg(s, x1, x2, q):                                # with -(1/4) e^{2phi} eta d(eta) at q
        T, k, v, x0 = s.T, s.k, s.v, s.x0; E = T.E; S = x0+x1+x2-v
        R = T(k, S-q)**2/T(k, S-x0)/T(k, S-x1)/T(k, S-x2)*E(x0-x1)*E(x0-x2)*E(x1-x2)*E(q)**2*E(q-v)**2/E(-v)
        for x in (x0, x1, x2): R = R/E(x-q)**2
        return .25*T.t1p*R*s.N/(2j*PI)
ring8 = np.exp(2j*PI*(np.arange(8)+.5)/8)
def attached(a, k):
    R = min(.03, a.v.imag/5, (a.tau-a.v).imag/5)
    return Forms(a, k, (a.tau+a.v).imag/2).W(*np.meshgrid(R*ring8, a.v+.7*R*ring8)).mean()
def say(*x): print(*x, ' [%.0fs]' % (time.time()-T00))

# ---------------------------------------------------------------- 1. twisted bosons
for o in 'DN':
    a = Annulus(.9, .37, o); e = 1e-4
    for w0 in (.1+.1j, .33+.2j): assert abs((a.G(a.path, w0)*a.wt).sum()) < 1e-9
    ts = np.exp(2j*PI*np.arange(16)/16)*.02
    TT = lambda z: .5*np.mean([a.Gq(z+t, z-t, np.sqrt(a.q2(z+t, z-t)))-1/(2*t)**2 for t in ts])
    rr = .1*np.exp(2j*PI*(np.arange(64)+.5)/64); lz = lambda T, y: np.log(Annulus(T, y, o).Z)
    assert abs(np.mean([TT(a.v+r)*r*r for r in rr])-1/16) < 1e-9
    assert abs(np.mean([TT(a.v+r)*r for r in rr])-(lz(.9, .37+e)-lz(.9, .37-e))/(2j*e)) < 1e-6
    assert abs(np.mean([TT((a.v+a.tau)/2+x) for x in np.arange(64)/64])/(2j*PI)-(lz(.9+e, .37)-lz(.9-e, .37))/(2j*e)) < 1e-6
say('1  twist weight 1/16 and both moduli derivatives of the ND determinant: ok')

# ---------------------------------------------------------------- 2. unmarked form: descent with free PCOs, per spin structure
r1, r2 = .21+.25j, .35+.12j; e = 1e-3
for o in 'DN':
    for k in (2, 3, 4):
        F = lambda T=.9, y=.37: Forms(Annulus(T, y, o), k, .7)
        lhs = der(lambda r: F().W(r, r2), r1)
        dt = lambda h: der(lambda x: F(T=.9+h).Fv(x, r2)-F(T=.9-h).Fv(x, r2), r1)/(2j*h)
        dv = lambda h: der(lambda x: F(y=.37+h).Ft(x, r2)-F(y=.37-h).Ft(x, r2), r1)/(2j*h)
        rhs = sum(c*(dt(h)-dv(h)) for c, h in ((4/3, e), (-1/3, 2*e)))
        assert abs(lhs-rhs) < 2e-4*abs(lhs), (o, k, lhs, rhs)
    a = Annulus(.9, .37, o); A = [attached(a, k) for k in (2, 3, 4)]
    assert abs(sum(A)) < 1e-4*max(map(abs, A))
say('2  d_r <XX b b w w+> = d_tau F_v - d_v F_tau for nu=2,3,4, both boundary assignments; attached sum 0')

# ---------------------------------------------------------------- 3. mark against PCO on the annulus
# dxi(r1)dX(r2)-dX(r1)dxi(r2) on dc(p)  =  dxi dxi on Q dc(p); only the superghost part survives (no mark antighost)
for (r1, r2, p) in [(.21+.25j, .35+.12j, .3+.5j), (.1+.05j, .35+.42j, .2+.3j)]:
    for o in 'DN':
        for k in (2, 3, 4):
            f = Forms(Annulus(.9, .37, o), k, .8)
            L = lambda x, z: der(lambda u: f.l0(u, z, p), x)
            lhs = der(lambda z: L(r1, z), r2)-der(lambda z: L(r2, z), r1)
            rhs = der(lambda q: der(lambda u: der(lambda z: f.sg(u, z, q), r2), r1), p)
            assert abs(lhs-rhs) < 3e-3*abs(rhs), (o, k, lhs, rhs)
say('3  mark/PCO contact on the annulus = superghost part of D-prime, every nu')

# ---------------------------------------------------------------- 4. both PCOs ride on the mark inside a disc; walls; spurious pole
def wall(f, a1, a2, d1, d2, p0, r0, nt=32):              # vertical form (xi differences), base point fixed
    t = 2*PI*np.arange(nt)/nt; p = p0+r0*np.exp(1j*t); dp = 1j*(p-p0); P = -np.conj(p); dP = -np.conj(dp); r1, r2 = p+d1, p+d2
    Phi = lambda q: f.l0(r1, r2, q)-f.l0(a1, r2, q)+f.l0(r2, a1, q)-f.l0(a2, a1, q)
    dsg = lambda q: der(lambda z: f.sg(r1, z, q)-f.sg(a1, z, q), r2)
    return (der(Phi, p)*dp-der(Phi, P)*dP+(der(dsg, p)-der(dsg, P))*dp).sum()*2*PI/nt
def bulk(f, d1, d2, p0, r0, R0, nr=10, nt=32):           # horizontal four-form between the circles
    g, w = gl(nr); rr = (R0+r0)/2+(R0-r0)/2*g; t = 2*PI*np.arange(nt)/nt; R, TH = np.meshgrid(rr, t, indexing='ij')
    p = p0+R*np.exp(1j*TH); P = -np.conj(p); I = 0
    for u, o in ((p+d1, p+d2), (p+d2, p+d1)):
        B = -der(lambda q: der(lambda z: f.l0(z, o, q), u), P); I = I+2j*B
    return (((R0-r0)/2*w*rr)[:, None]*I).sum()*2*PI/nt
worst = 0; DR = .01; NS = 14; XS = (np.arange(NS)+.5)/NS    # offsets ~0.1, so a wider circle is safe and more accurate
d1, d2 = -.1j, .06+.06j
for o, ks in (('D', (2, 3, 4)), ('N', (2,))):
    T, y = .9, .37; a = Annulus(T, y, o); c = (.05, .05+1j*y, d1, d2); p0 = (.5+1j*(y+T)-d1-d2)/2
    for k in ks:
        f = Forms(a, k, .2); I, Vo, Vi = bulk(f, d1, d2, p0, .05, .12), wall(f, *c, p0, .12), wall(f, *c, p0, .05)
        res = abs(I+Vi-Vo)/abs(Vo); worst = max(worst, res); assert res < 5e-4, (o, k, I, Vo, Vi, res)
        V0 = [wall(f, *c, p0, r) for r in (.02, .01)]; V0 = V0[1]+(V0[1]-V0[0])/3          # the smooth part scales as r^2
        if k == 2:                                       # the spurious point sits at p0 for nu=2 only
            assert abs(f.T(2, 2*p0+d1+d2-a.v)) < 1e-9 and abs(V0) > 1e4
            print('    %s nu=2 spurious residue %s; over 4 pi: %.0f; attached form %s' % (o, np.round(V0, 0), abs(V0)/4/PI, np.round(attached(a, k), 3)))
            V2 = wall(f, .07-.02j, .09+.33j, d1, d2, p0, .01); assert abs(V2-wall(f, *c, p0, .01)) < 1e-6*abs(V2)
            DN = 10; bal = [[wall(f, .05, .05+1j*y, -d*1j, d*1j, .25+.5j*(T+y), r) for r in (.02, .01)] for d in (.1, .08)]; DN = 6
            bal = [b[1]+(b[1]-b[0])/3 for b in bal]; assert all(abs(b.imag) < .1 and abs(b.real) > 10 for b in bal)
            print('      balanced offsets +-0.1i, +-0.08i: residues', np.round(np.real(bal), 2), '; over 4 pi:', np.round(np.real(bal)/4/PI, 2))
        else: assert abs(V0) < 2e-3*abs(Vo)
    say('4 ', o, 'bulk + inner wall = outer wall; k(fibre)/wall <= %.0e' % worst)
DR = .006; NS = 24; XS = (np.arange(NS)+.5)/NS

# ---------------------------------------------------------------- 5. base moduli: a second section that meets a spurious pole
def base(o, k, a1=.05+.02j, b2=.05+.1j, Tc=.9, yc=.37, hT=.15, hy=.1, R0=.4, n=8, nt=32):
    rB = lambda T, y: .5-b2+1j*yc+.5*(T-Tc)
    def form(T, y, sec):
        f = Forms(Annulus(T, y, o, 40), k, .62)
        return -f.W(a1, b2) if sec == 'A' else -(f.W(rB(T, y), b2)+.5/1j*der(lambda x: f.Fv(x, b2), rB(T, y)))
    def U(T, y):
        f = Forms(Annulus(T, y, o, 40), k, .62); r = rB(T, y); return 1j*(f.Ft(r, b2)-f.Ft(a1, b2)), 1j*(f.Fv(r, b2)-f.Fv(a1, b2))
    g, w = gl(n); A = B = D = out = inn = 0
    pt = lambda t: np.array([hT*np.cos(t), hy*np.sin(t)])/max(abs(np.cos(t)), abs(np.sin(t)))
    for q in range(4):
        for gi, wi in zip(g, w):
            t = PI/4*gi+q*PI/2; c, s = np.cos(t), np.sin(t); ed = 1/max(abs(c), abs(s))
            for gj, wj in zip(g, w):
                R = (ed+R0)/2+(ed-R0)/2*gj; m = wi*PI/4*wj*(ed-R0)/2*R*hT*hy; x = (Tc+hT*R*c, yc+hy*R*s)
                B += m*form(*x, 'B'); A += m*form(*x, 'A')
            P = pt(t); d = (pt(t+1e-5)-pt(t-1e-5))/2e-5; u = U(Tc+P[0], yc+P[1]); out += wi*PI/4*(u[0]*d[0]+u[1]*d[1])
    for gj, wj in zip(g, w):
        for t in 2*PI*np.arange(12)/12:
            R = R0/2*(1+gj); D += wj*R0/2*R*2*PI/12*hT*hy*form(Tc+hT*R*np.cos(t), yc+hy*R*np.sin(t), 'A')
    for t in 2*PI*(np.arange(nt)+.5)/nt:
        u = U(Tc+hT*R0*np.cos(t), yc+hy*R0*np.sin(t)); inn += 2*PI/nt*(-u[0]*hT*R0*np.sin(t)+u[1]*hy*R0*np.cos(t))
    return A+D, B+D-out, inn
SA = SB = naive = 0
for k in (2, 3, 4):
    A, Bn, inn = base('D', k); SA += A; SB += Bn+inn; naive += Bn
    print('    nu=%d  section A %s | section B without spurious wall %s | with it %s' % (k, np.round(A, 4), np.round(Bn, 4), np.round(Bn+inn, 4)))
    assert abs(Bn+inn-A) < 1e-3*abs(A)
assert abs(naive-SA) > abs(SA)
say('5  spin sum: A %s, B %s, naive B %s;  section difference %.0e of |A|' % (np.round(SA, 4), np.round(SB, 4), np.round(naive, 4), abs(SB-SA)/abs(SA)))

# ---------------------------------------------------------------- 6. matter (trace) representative: flux of :dX dbarX: and its contact with PCOs
def flux(T, y, o, R0=.05, ND=True):
    a = Annulus(T, y, o, 80); gx, gw = gl(24)
    def f(p):
        P = -np.conj(p)
        if not ND: return a.dd(p-P).real
        return a.Gq(p, P, np.exp(1j*np.angle(a.T.E(p)/a.T.E(p-a.v)))).real
    sg = lambda s: -1. if ND and 0 < s < y else 1.
    def box(x0, x1, s0, s1, left, right, n=4):
        out = 0; S = sg((s0+s1)/2)
        for i in range(n):
            h = (s1-s0)/n; ys = s0+h*(i+.5)+h/2*gx
            for A, B in ((x0, (x0+x1)/2), ((x0+x1)/2, x1)):
                X, Y = np.meshgrid((A+B)/2+(B-A)/2*gx, ys, indexing='ij')
                out += ((B-A)/2*gw[:, None]*h/2*gw*(f(X+1j*Y)-left*S/(4*X**2)-right/(4*(.5-X)**2))).sum()
        return out-(left*S/(4*x1)+right/(4*(.5-x0)))*(s1-s0)
    tot = sum(box(0, .25, s0, s1, 1, 0)+box(.25, .5, s0, s1, 0, 1) for s0, s1 in ((R0, y-R0), (y+R0, T-R0)))
    for c in (0., y):
        tot += box(.25, .5, c-R0, c+R0, 0, 1)
        for lo in (-1, 0):
            S = sg(c+(2*lo+1)*1e-3); th = (lo+.5)*PI/2+PI/4*gx
            for t, wt in zip(th, PI/4*gw):
                ed = min(.25/np.cos(t), R0/abs(np.sin(t))); G = lambda r: f(r*np.exp(1j*t)+1j*c)-S/(4*(r*np.cos(t))**2)
                r = (R0+ed)/2+(ed-R0)/2*gx; tot += wt*((ed-R0)/2*gw*r*G(r)).sum()
                for U in range(9): r = np.exp(np.log(R0)-U-.5+.5*gx); tot += wt*(.5*gw*r**2*G(r)).sum()
            tot += S*(-R0+PI/8)                          # finite part of the subtraction outside the half-disc
    return tot
for o, T, y in (('D', .9, .37), ('D', 1.2, .8), ('N', .9, .37)):
    fl = flux(T, y, o)/PI; assert abs(abs(fl)-.5) < 2e-3
    print('    ND flux %s T=%.1f y=%.2f: %.4f pi' % (o, T, y, fl))
assert abs(flux(.9, .37, 'D', ND=False)/PI-.5) < 2e-3
def bump(x): x = np.clip(2*x-1, 1e-9, 1-1e-9); return 1/(1+np.exp(np.clip(1/(1-x)-1/x, -600, 600)))
def contact(T, y, o, r1, r2, rho=.12):                   # connected part with the two supercurrents, circular excision
    a = Annulus(T, y, o, 80); f = lambda p: a.G(p, r1)*a.G(-np.conj(p), r2)+a.G(p, r2)*a.G(-np.conj(p), r1)
    gx, gw = gl(60); tot = 0
    for c, half in ((r1, 0), (r2, 0), (0, 1), (a.v, 1)):
        t, wt = (PI/2*gx, PI/2*gw) if half else (2*PI*np.arange(64)/64, np.full(64, 2*PI/64))
        R, H = np.meshgrid(rho*(gx+1)/2, t, indexing='ij'); tot += ((rho/2*gw)[:, None]*R*wt*bump(R/rho)*f(c+R*np.exp(1j*H))).sum()
    gx, gw = gl(140); ys = T*(np.arange(320)+.5)/320; X, Y = np.meshgrid((gx+1)/4, ys, indexing='ij'); p = X+1j*Y
    m = 1.-sum(bump(abs(p-c)/rho) for c in (r1, r2, 0, a.v, a.tau))
    return tot+((gw/4)[:, None]*np.where(m > 1e-14, f(p), 0)*m).sum()*T/320, a.G(r1, r2)
for o in 'DN':
    C_, g12 = contact(.9, .37, o, .2+.2j, .3+.6j); assert abs(C_) < 1e-5*abs(g12)
say('6  trace mark: each direction gives -pi alpha\'/4 (so -1 in all) and no connected part with the PCOs')

# ---------------------------------------------------------------- 7. ends of moduli space
def rseam(T, y, o, s, s0):
    f = Forms(Annulus(T, y, o, 80), 2, s0); return f.W(*np.meshgrid(.03*ring8, (np.arange(16)+.5)/16+1j*s)).mean().imag
mix = [rseam(T, T-.3, 'D', (T-.3)/2, T-.15) for T in (2., 2.5)]
neu = [rseam(T, .3, 'D', (T+.3)/2, T-.2) for T in (2., 2.5)]
d3 = [rseam(T, .3, 'N', (T+.3)/2, T-.2) for T in (2., 2.5)]
assert abs(mix[1]/mix[0]-np.exp(-PI/2)) < 2e-3 and abs(neu[1]/neu[0]-np.exp(-PI)) < 2e-3 and abs(d3[1]/d3[0]-.8**3) < .02
print('    R seam with X0 on it: mixed', np.round(mix, 4), ' D(-1)-D(-1)', np.round(neu, 6), ' D3-D3', np.round(d3, 4))
for o in 'DN':
    Ts = (.35, .25, .18); A = np.array([[attached(Annulus(T, T/2, o, 120), k).imag for k in (2, 3, 4)] for T in Ts])
    assert all(abs(A.sum(1)) < 1e-4*abs(A).max(1))
    pw = np.log(A[2, 2]/A[1, 2])/np.log(Ts[1]/Ts[2])     # power of closed length s=1/T; measure dtau dv = ds du/s^3
    print('    closed end', o, 'RR part', np.round(A[:, 2], 4), ' power s^%.2f, with measure s^%.2f' % (pw, pw-3))
    assert abs(pw) < .01 if o == 'N' else pw < -1.5
say('7  R seams lose their massless part; closed end falls at least as s^-3')

# ---------------------------------------------------------------- 8. an explicit pole-free PCO assignment (arguments of theta_nu)
low = 9.
for T in (.5, 1., 2., 4.):
    th = Theta(1j*T, 14); zr = np.linspace(0, 1, 21)
    for u in np.linspace(.15, .85, 8):
        y = u*T; seg = {2: [], 4: []}
        seg[2] += [-1j*y/2*l for l in zr]+[x-1j*y/2 for x in zr]                 # w+ -> mixed R seam, then X0 average
        seg[2] += [1j*(T-y)/2*l for l in zr]+[x+1j*(T-y)/2 for x in zr]          # w+ -> neutral R seam
        seg[2] += [x+1j*(y/2+l*(T-y)/2) for x in zr for l in zr]                 # both seams
        seg[2] += [x-1j*y*m for x in zr for m in np.linspace(.2, .8, 7)]         # mark on the mixed strip, one X moved to the seam
        seg[2] += [x+1j*(T-y)*m for x in zr for m in np.linspace(.2, .8, 7)]     # the same on the neutral strip
        seg[4] += [.25*l for l in zr]+[.25+1j*T*x for x in zr]                   # closed RR seam
        if T < 1: seg[2] = [0.]                          # open seams are only needed on long strips
        for k, s in seg.items(): low = min(low, abs(th(k, np.array(s))/th.c[k]).min())
assert low > .05, low
n_w = lambda chi, n: n/2-chi
assert n_w(0, 2) == 1 and n_w(1, 3)+n_w(0, 1) == 1       # direct weight; same across the neutral (xi^1) seam
k_, c_ = np.linalg.solve([[1, 2], [1, 1]], [0, 0]); assert k_ == c_ == 0
say('8  min |theta_nu(arg)/theta_nu(0)| on the listed segments: %.3f;  Euler weight 1, also across the xi^1 seam' % low)
print('all checks passed')
