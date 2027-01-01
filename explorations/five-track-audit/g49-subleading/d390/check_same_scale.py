"""D390 SAME-SCALE. Half-plane z, D3 on z>0, D(-1) on z<0, w-type legs at 0 and infinity, alpha'=2.
T=(1/pi) int dxdy N, normalised so that e_99=1 is the mark T of ONE-DIRECTION; the y-derivative is
e=-(1/4)(eta-ql-lq), i.e. omega=(1/2) d ln y = 1/2.  x=q_par.l_par.  One process, under a minute."""
import os, math, cmath
import numpy as np
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__)); PI = np.pi; om = .5
gx, gw = np.polynomial.legendre.leggauss(200)
def gl(a, b): return .5*(b-a)*gx+.5*(a+b), .5*(b-a)*gw
def j(u, x): return om*((4+2*x)+(4-2*x)*np.cos(u))/(8*PI*np.sin(u)**2)     # u from the D(-1) edge
def aw_closed(l, x, lp=None): return -om/(8*PI)*(8*l+4*x*(lp or l)-(4+2*x)*PI)
def aw(l, x):                                          # exact u0: sin u0=1/l, flat beyond it
    u0 = math.asin(1/l); return -om/(8*PI)*(4+2*x)*(2/math.tan(u0)-(PI-2*u0))
def leff(l): return l+1/(4*l)                          # thesis range 1/(2l)<beta<2l means sin u0=1/leff

# 1. two-leg disc from scratch ----------------------------------------------------------------------------------
# strip 0<u<pi, action (1/4 pi a')G dX.dX, 4 dX dbarX with the bulk singularity removed
def mode_sum(u, nd, eps):                              # X modes sin(m u), m=1,2,..(DD) or 1/2,3/2,..(D at 0, N at pi)
    m = np.arange(1, 60000)-(.5 if nd else 0); c = np.exp(-m*eps)
    # <X X> = sum (2 a'/m) sin sin e^{-m|tau|}; <d_u X d_u X>+<d_tau X d_tau X'> -> 2a' sum m (cos^2 - sin^2) c
    return 2*np.sum(m*(np.cos(m*u)**2-np.sin(m*u)**2)*c)
for u in (.6, 1.4, 2.5):
    for nd in (0, 1):
        v = [mode_sum(u, nd, e) for e in (.004, .002)]; v = (4*v[1]-v[0])/3
        want = -(np.cos(u) if nd else 1)/(2*np.sin(u)**2)      # units a'
        assert abs(v-want) < 1e-5*abs(want)+1e-6
# so delta L0 density for delta G=-omega e', e'=eta-ql-lq with traces 4+2x (DD), 4-2x (ND):
#   (1/4 pi)(-omega)[-(4+2x)-(4-2x) c]/(2 sin^2), c=cos(u) with u from the D(-1)
for x in (0, .5, 2.):
    u = 1.1; c = np.cos(u)
    assert abs(-om/(4*PI)*(-(4+2*x)-(4-2*x)*c)/(2*np.sin(u)**2)-j(u, x)) < 1e-14
    d = 1e-3; f, w = gl(d, PI-d); P = lambda u: -om/(8*PI)*((4+2*x)/np.tan(u)+(4-2*x)/np.sin(u))
    assert abs(P(PI-d)-P(d)-om/(8*PI)*((4+2*x)*2/d)) < 1e-2 and abs(P(1.)-P(.7)-quad(j, .7, 1., (x,))[0]) < 1e-12   # finite part 0
# a_w: delta K = int j_h e^{-2hS} -> -omega h - 2h int j S, so a_w = - int j (S-S0), S-S0=ln(l sin u)
for x in (0, .5, 2.):
    for l in (20., 300.):
        u0 = math.asin(1/l); v = -quad(lambda u: j(u, x)*math.log(l*math.sin(u)), u0, PI-u0, limit=400, points=[.2, 1, 2, 3])[0]
        assert abs(v-aw(l, x)) < 1e-7*abs(v) and abs(aw(l, x)-aw_closed(l, x)) < 2/l
print('1 two-leg disc from a mode sum: j(u) fixed, finite part 0, a_w=-int j S=W/4 (x=0,1/2,2)')

# 2. the actual sewn wall ---------------------------------------------------------------------------------------
def sewn(be, al, l, ch=0.):
    """thesis (2.86) disc (C at i, legs -+be) sewn at q=1 to a hard disc with punctures 0,1,infinity and local coordinate
    al Z/(1+ch Z) at 0.  Returns the position of C once the outer leg is back at 0."""
    f = (3-4*l*l)/(8*l*l)*((be-1/be)/(be+1/be))/((4*l*l-1)/(4*l*l+1)); a = al*l
    w1 = lambda z: a*(z+be)/((1-be*z)-l*f*(z+be))
    hinv = lambda v: v/(al-ch*v)
    Zc, Zo = hinv(-1/w1(1j)), hinv(-1/w1(be+0j)); return (Zc-Zo)/(1-Zo)
def wall_tab(al, l, ch=0., n=4000):
    L = np.log(2*l); b = np.exp(np.linspace(-L, L, n)); z = np.array([sewn(x, al, l, ch) for x in b])
    th = np.angle(z); S = -np.log(abs(z)); o = np.argsort(th); return th[o], S[o]           # theta from the D3
for l in (5., 20.):
    th, S = wall_tab(1e5, l, .7); u = PI-th
    assert abs(S-(2*np.log(1e5)+np.log(l*np.sin(u)))).max() < 1e-8 and abs(math.sin(th[0])*l-1) < 1/l**2
print('2 exact sewing to a third disc: S(u)=2 ln(alpha)+ln(l sin u) on each leg, independent of the hard coordinate')

# 3. photon disc: the engine of check_soft_photon_disk.py, cut on the curved wall ---------------------------------
src = open(os.path.join(HERE, 'check_soft_photon_disk.py')).read().split('# 1. descent')[0]
ns = {}; exec(compile(src, 'engine', 'exec'), ns); hh, q0, k0, ep0, Dil, unit = [ns[n] for n in ('hh', 'q', 'k', 'ep', 'Dil', 'unit')]
def ref_vector(x, seed=5):                             # null l with q.l=1 and q_par.l_par=x, complex
    r = np.random.default_rng(seed); q4, q6 = q0[:4], q0[4:]
    a, b = r.normal(size=4)+0j, r.normal(size=6)+0j; c = r.normal(size=6)+0j
    a *= x/(a@q4) if x else 0; b *= (1-x)/(b@q6); c -= q6*(c@q6)/(q6@q6)
    A, B, C = c@c, 2*b@c, b@b+a@a; return np.r_[a, b+c*(-B+cmath.sqrt(B*B-4*A*C))/(2*A)]
def photon_shift(t, x, l, al, n=24, sg=1):
    """(kept region with the sewn wall) - (kept region with the flat wall at S0), one w end, in units of the unmarked disc"""
    q = t*q0; e = Dil(q, ref_vector(x)/t); a = (q[:4]@q[:4]).real
    L = np.log(2*l); xs, ws = np.polynomial.legendre.leggauss(60); be = np.exp(L*xs)
    h = 1e-5; zz = np.array([sewn(b, al, l, .4) for b in be]); th = np.angle(zz); S = -np.log(abs(zz))
    dth = np.array([(np.angle(sewn(b*np.exp(h), al, l, .4))-np.angle(sewn(b*np.exp(-h), al, l, .4)))/(2*h) for b in be])*L*ws
    S0 = 2*np.log(al)+np.log(l/leff(l)); tot = np.zeros(3, complex); s_, w_ = np.polynomial.legendre.leggauss(n)
    s = S0+(S-S0)[:, None]*.5*(1+s_)                   # |z|=e^{-s} (sg=-1, w-dagger end) or e^{+s} (w end)
    f = hh(np.exp(sg*s/2), (th/2)[:, None]*np.ones_like(s), q, k0, ep0, e)*(np.sin(th/2)**(2*a))[:, None, None]
    tot += np.einsum('ijk,i,j,i->k', f, abs(dth), .5*w_, S-S0)/4/PI
    return tot/unit
for x, l, al in ((0, 6., 100.), (.5, 6., 100.), (2., 25., 1000.)):
    v = [[photon_shift(t, x, l, al, 8, sg) for t in (2e-3, 1e-3)] for sg in (-1, 1)]; r = [(2*b[1]-b[0])/aw(leff(l), x) for b in v]
    assert all(abs(k-1).max() < 6e-4 for k in r), r
    print('   x=%.1f l=%g alpha=%g: shift/a_w at the w-dagger end %.5f, at the w end %.5f' % (x, l, al, r[0][0].real, r[1][0].real))
# 4. fermion discs: both changers on the wave, or one at p ------------------------------------------------------
Dm = np.array([1.]*4+[-1.]*6); par = np.array([1.]*4+[0.]*6)
# planes (12)(34)|(56)(78)(9 10); weights at 0 and -1 (rest at infinity); phi charges at 0 and -1
CASES = {'mubar w lambda': dict(s0=(-.5, -.5, 0, 0, 0), s1=(.5, .5, .5, -.5, .5), q0=-1., q1=-.5),
         'mubar mu chi': dict(s0=(0, 0, -.5, .5, .5), s1=(0, 0, 1., 0, 0), q0=-.5, q1=-1.)}
class Disc:
    def __init__(S, c, z, y, p, q, e):                 # z: raised half, y: other half, p: picture changer
        S.c, S.z, S.q, S.E = c, {'a': complex(z), 'b': complex(y), 'p': complex(p)}, q, e*Dm
        S.r = {k: cmath.sqrt(v) for k, v in S.z.items()}; S.K = {'a': q, 'b': Dm*q}
    def G(S, i, j):                                    # <psi^M(i) psi^N(j)>, same point = normal ordered
        m = np.zeros((10, 10), complex)
        for n in range(5):
            a0, a1 = S.c['s0'][n], S.c['s1'][n]; u, v = S.z[i], S.z[j]
            if i == j: f = a0/u+a1/(u+1); g = -f
            else:
                R = cmath.exp(a0*(cmath.log(u)-cmath.log(v))+a1*(cmath.log(u+1)-cmath.log(v+1))); f, g = R/(u-v), 1/R/(u-v)
            m[2*n, 2*n] = m[2*n+1, 2*n+1] = (f+g)/2; m[2*n, 2*n+1] = (g-f)/2j; m[2*n+1, 2*n] = (f-g)/2j
        return m
    def w(S, ops):
        n = len(ops); c = {(i, j): ops[i][0]@S.G(ops[i][1], ops[j][1])@ops[j][0] for i in range(n) for j in range(i+1, n)}
        def pf(ix): return 1 if not ix else sum((-1)**r*c[ix[0], k]*pf(ix[1:1+r]+ix[2+r:]) for r, k in enumerate(ix[1:]))
        return pf(list(range(n)))
    def g(S, i, j): u, v = S.r[i], S.r[j]; return v/(u*(u*u-v*v))*par+(1-par)/(u*u-v*v)
    def dd(S, i, j): u, v = S.r[i], S.r[j]; return ((u*u+v*v)/(2*u*v)*par+(1-par))/(u*u-v*v)**2
    def mu(S, i): return sum((S.K[k]*S.g(i, k) for k in S.K if k != i), 0)-(S.K[i]*par/(2*S.r[i]**2) if i in S.K else 0)
    def KN(S): a, b = S.r['a'], S.r['b']; return (-(a-b)**2/(4*a*b))**(S.q[:4]@S.q[:4])
    def phi(S, x): return S.c['q0']*cmath.log(x)+S.c['q1']*cmath.log(x+1)
    def parts(S):
        """boson part, fermion part of the all-raised form; changer-at-p form; wall F: N_all-N_p=d_z F (F without KN)"""
        I = np.eye(10); q, Dq, E = S.q, Dm*S.q, S.E; ma, mb, mp = S.mu('a'), S.mu('b'), S.mu('p'); AE, EB = ma@E, E@mb
        NB = np.sum(np.diag(E)*S.dd('a', 'b'))+AE@mb; KPA = S.dd('p', 'a')
        NF = S.w([(Dq, 'b'), (AE, 'b')])+S.w([(q, 'a'), (EB, 'a')]) if np.any(q) else 0
        Np = F = 0
        for n in range(10):
            En = E[:, n]; b = (I[n], 'b'); f = [(q, 'a'), (En, 'a')]; P = (mp, 'p')
            if np.any(q): NF += S.w(f+[(Dq, 'b'), b]); Np += (ma@En)*S.w([P, b])+S.w([P]+f+[b])
            Np += S.w([(KPA*En, 'p'), b]); F += S.w([(En, 'a'), b])
        z, y, p = S.z['a'], S.z['b'], S.z['p']
        Np *= (p-y)*cmath.exp(S.phi(y)-S.phi(p)); F *= -(z-y)*(1/(z-y)-1/(z-p))*cmath.exp(S.phi(y)-S.phi(z))
        return NB, NF, Np, F
rng = np.random.default_rng(11); cn = lambda n: rng.normal(size=n)+1j*rng.normal(size=n)
ell0 = ref_vector(0); gen = rng.normal(size=(10, 10)); gen = gen+gen.T; w0 = rng.normal(size=10)+0j
Pm = np.eye(10)-np.outer(w0/(w0@q0), q0); gen = Pm@gen@Pm.T
for nm, c in CASES.items():
    for z, p in ((.7+.9j, 2.3+.4j), (-1.6+.4j, .8+.1j), (1.4+.3j, -.6+.9j)):
        h = 1e-4; zb = z.conjugate(); f = lambda a: Disc(c, a, zb, p, q0, gen)
        o = f(z); B, Fm, Np, F = o.parts(); d = (f(z+h).KN()*f(z+h).parts()[3]-f(z-h).KN()*f(z-h).parts()[3])/(2*h)
        assert abs((B+Fm-Np)*o.KN()-d) < 1e-6*abs(B+Fm)

print('4 descent N_all - N_p = d_z F on both fermion discs, generic momentum and polarisation: below 1e-6')
t = 1e-5; qs = t*q0
def achi(l): u0 = math.asin(1/l); return -om/PI*(2/math.tan(u0)-(PI-2*u0))
def end(nm, where, x, l, S0, p, n=70, m=8):
    """shift flat->curved wall at one leg: horizontal H, vertical V (mean of the two hands), moved strip part P of the
    changer-at-p form; also the flat-wall vertical number and the size of the changer-at-p residue"""
    c = CASES[nm]; e = Dil(qs, ref_vector(x)/t); L = np.log(2*l); xs, ws = np.polynomial.legendre.leggauss(n); sx, sw = np.polynomial.legendre.leggauss(m)
    H = Vc = Vf = P = 0; res = 0; one = 0
    sg = {'0': 1, 'inf': -1, '-1': 1}[where]; cen = -1 if where == '-1' else 0
    def at(s, th):
        z = cen+cmath.exp(-sg*s+1j*th); zb = z.conjugate(); r = []
        for a, b in ((z, zb), (zb, z)):
            d = Disc(c, a, b, p, qs, e); k = (math.sin(th/2)**(2*(qs[:4]@qs[:4]).real)); r.append([v*k for v in d.parts()])
        return z-cen, r
    def wall(s, th, ds):                               # -(i/2) int F dzbar, and its mirror
        z, r = at(s, th); zb = z.conjugate()
        A = -.5j*r[0][3]*zb*(-sg*ds-1j); B = .5j*r[1][3]*z*(-sg*ds+1j); return -sg*np.array([A, B])
    for xx, w in zip(xs, ws):                          # theta=2 arctan(e^{L x})
        be = math.exp(L*xx); th = 2*math.atan(be); dth = 2*be/(1+be*be)*L*w; D = math.log((l+1/(4*l))*math.sin(th)); dS = 1/math.tan(th)
        a, b = wall(S0+D, th, dS), wall(S0, th, 0.); Vc += a*dth/PI; Vf += b*dth/PI
        for v, ww in zip(sx, sw):
            s = S0+D*.5*(1+v); z, r = at(s, th); J = abs(z)**2*.5*ww*D*dth/PI
            H += (r[0][0]+r[0][1])*J; P += .5*(r[0][2]+r[1][2])*J
        z, r = at(S0, th); res = max(res, abs(z)**2*max(abs(r[0][2]), abs(r[1][2]))*math.sin(th)**2)
    return H, Vc, Vf, P, res

L8 = leff(8.); wa = {}
for nm in CASES:
    for where in ('0', 'inf', '-1'):
        for x in (0, .5):
            H, Vc, Vf, P, res = end(nm, where, x, 8., 12., 2.3+.4j if where != 'inf' else 1.7+.4j, 50, 4)
            ns_leg = (nm, where) in (('mubar w lambda', '0'), ('mubar mu chi', '-1'))
            a = achi(L8) if where == '-1' else aw(L8, x)
            assert abs(H-a) < 1e-4*abs(a)
            if not ns_leg:                             # Ramond leg: residue 0, H+V=0, flat wall 0 in the two-handed mean
                assert res < 1e-4 and abs(H+.5*sum(Vc-Vf)) < 2e-4*abs(a) and abs(sum(Vf)) < 1e-3*abs(a)
                assert abs(H+.5*sum(Vc-Vf)-P) < 1e-8
            else: assert res > .1                      # NS leg: both changers stay on the wave, no jump
            if x == 0: print('   %-15s leg at %3s (%s): horizontal/a %.5f  wall/a %s  changer-at-p residue %.0e  net %s' % (nm, where, 'NS' if ns_leg else 'R ',
                  (H/a).real, '   --   ' if ns_leg else '%.5f' % (.5*sum(Vc-Vf)/a).real, res, 'a' if ns_leg else '0'))

# 5. flat section, real wave ------------------------------------------------------------------------------------
rs = open(os.path.join(HERE, 'check_soft_photon_disk.py')).read(); i = rs.index('def rule('); exec(rs[i:rs.index('U = abs(unit)', i)], ns)
for x in (0, 2.):
    l_ = ref_vector(x); d = [(ns['amp'](t*q0, k0, ep0, Dil(t*q0, l_/t))-ns['rule'](t*q0, k0, ep0, Dil(t*q0, l_/t)))/unit for t in (.02, .01, .005)]
    a, b = 2*d[1]-d[0], 2*d[2]-d[1]; lim = (4*b-a)/3; assert abs(lim).max() < 1e-3
    print('5 photon disc, flat section, x=%.1f: string-rule %.4f %.4f %.4f at t=.02,.01,.005 -> %.0e' % (x, *[abs(v).max() for v in d], abs(lim).max()))
for nm, c in CASES.items():
    for lab, ef in (('D x=0', lambda t: Dil(t*q0, ref_vector(0)/t)), ('D x=2', lambda t: Dil(t*q0, ref_vector(2.)/t)), ('general', lambda t: gen)):
        big = odd = 0
        for s_ in (-2., -.4, .3, 1.7):
            for th in (.02, .5, 1.5, 2.6, 3.12):
                z = cmath.exp(s_+1j*th)
                if abs(z+1) < .2: continue
                v = []
                for t in (.02, .01):
                    o = Disc(c, z, z.conjugate(), 2., t*q0, ef(t)).parts(); o0 = Disc(c, z, z.conjugate(), 2., 0*q0, ef(t)).parts()
                    v.append((o[0]+o[1]-o0[0])*abs(z)**2*math.sin(th)**2/t**2)
                big = max(big, abs(v[1])); assert abs(v[1]) < 2*abs(v[0])+1e-3
            th = np.linspace(.03, .24, 10); t = .01    # coefficient of 1/theta at the D3 edge, where 1/(2a) could undo q^2
            y = [sum(Disc(c, cmath.exp(s_+1j*T), cmath.exp(s_-1j*T), 2., t*q0, ef(t)).parts()[:2])*math.exp(2*s_)*T*T for T in th]
            odd = max(odd, abs(np.linalg.solve(np.vander(th, 10, increasing=True), np.array(y))[1])/t**2)
        assert odd < 1e-4*big
        print('   %-15s %-8s (N-N_strip)/q^2 <= %.1f, its 1/theta part at the D3 edge %.0e: no deficit as q->0' % (nm, lab, big, odd))
for nm, c in CASES.items():                            # walls along the two edges at q=0: constant part
    for X0 in (-2.5, -.4, .7, 2.2):
        de = np.linspace(.02, .09, 8)*abs(X0); Y = []
        for d in de:
            z = X0+1j*d; r = [Disc(c, *ab, 3.+.5j, 0*q0, gen).parts()[3] for ab in ((z, z.conjugate()), (z.conjugate(), z))]
            Y.append([r[0]*d, (r[0]-r[1])/2*d])
        co = np.linalg.solve(np.vander(de, 8, increasing=True), np.array(Y)); assert abs(co[1, 1]) < 1e-5*abs(co[1, 0]) and abs(co[1, 0]) > 1e-3
print('   edge walls at O(q^0): one-handed constant non-zero, two-handed mean zero, D(-1) and D3 edges, both discs')

# 6. a trap: changer on the external chi instead of on the wave, {C,chi,chi,w,w-dagger}, chi along a DD direction i ------
# extra C density near chi: E_ii 2 cos(2 alpha)/rho^2, zero flat integral, but not on the curved wall
naive = quad(lambda a: 2*.25*math.cos(2*a)*math.log(math.sin(a)), 0, PI)[0]/PI
# E_ii/(z-x1)^2 = -d_z[E_ii/(z-x1)], so the wall is (i/2) int E_ii/y dybar + mirror, a running from pi to 0 (region outside the arc), y=e^{-S+ia}
def wall6(a):                                          # S=ln sin(a)+const
    dy = lambda sg: (-1/math.tan(a)+1j*sg)*cmath.exp(1j*sg*a); return -.5j*.25*(dy(-1)*cmath.exp(-1j*a)-dy(1)*cmath.exp(1j*a))
vert = quad(lambda a: wall6(a).real, 1e-9, PI-1e-9, limit=200)[0]/PI
print('6 changer on chi: naive extra shift %.4f e\'_ii (no l in it), its vertical segment %.4f, sum %.0e' % (naive, vert, abs(naive+vert)))
assert abs(naive+.25) < 1e-6 and abs(naive+vert) < 1e-6
print('all checks passed')
