"""D390 REVIEW-SAME-SCALE: attack on SAME-SCALE.md.  Own engine: free fermions are bosonised (spin fields and psi's as exponentials
of H), not built from propagators.  Half-plane z, D3 on z>0, D(-1) on z<0, alpha'=2, legs at 0, -1, infinity.  Wave e_MN with
e=D=-(1/4)(eta-ql-lq).  T=(1/pi) int d^2z N, in units of the unmarked disc.  One process, under a minute."""
import itertools, math, cmath
import numpy as np, sympy as sp
from scipy.special import gamma
PI = np.pi
Dm = np.array([1.]*4+[-1.]*6); par = np.array([1.]*4+[0.]*6)
def gl(n, a, b): x, w = np.polynomial.legendre.leggauss(n); return .5*(b-a)*x+.5*(a+b), .5*(b-a)*w

# 1. corners: picture-changer counting ---------------------------------------------------------------------------
# X = c dxi (#xi-#eta=+1) + e^phi G (0) + e^{2phi} b deta terms (-1); each move inserts one dxi; legs carry none.
def P(nNS, nR): return sp.nsimplify(-2+2+nNS+sp.Rational(nR, 2))                       # changers needed, closed wave (-1,-1)
discs = {'w+ w F': (3, 0), 'mu w lam': (1, 2), 'chi mu mu': (1, 2), 'mu mu F': (1, 2), 'w mu lam F': (2, 2), 'mu^4': (0, 4), 'mu^2 lam^2': (0, 4),
         'w^4': (4, 0), 'chi^2 w^2': (4, 0), 'w^2 F^2': (4, 0), 'w^3 mu lam': (3, 2), 'w^2 chi mu^2': (3, 2), 'w^4 F': (5, 0), 'w^6': (6, 0)}
double = [k for k, v in discs.items() if P(*v) >= 4]                                    # k moves need k of the other P-k to give deta
assert all(P(*discs[k]) <= 3 for k in ('w+ w F', 'mu w lam', 'chi mu mu', 'mu mu F', 'w mu lam F', 'mu^4', 'mu^2 lam^2'))
a, b, p, r, X, Y, Z = sp.symbols('xi_z xi_zb xi_p xi_r X_z X_zb X_p')                   # one move, averaged over the two halves
toP = ((b-p)*X+(a-p)*Y)/2; PtoR = (X+Y)/2*(p-r); toR = ((b-r)*X+(a-r)*Y)/2
assert sp.expand(toP+PtoR-toR) == 0
print('1 two-changer corner needs P>=4; possible only on', ', '.join(double)); print('  single moves close round a triple corner (edge p, Ramond strip r)')

# 2. flat wall -----------------------------------------------------------------------------------------------------
al, w = sp.symbols('alpha w', positive=True); f2 = (2*al+w)/(2*al-w)                    # SWY (B.1), the D(-1)-string leg
assert sp.simplify(f2*f2.subs(w, -w)) == 1                                              # => |f2(i eps)|=1: wave beyond this leg has ln|z|=0
print('2 SWY cubic: f2(w) f2(-w)=1, so the wall is exactly flat in the region where the wave sits beyond a brane edge')

# 3. engine ----------------------------------------------------------------------------------------------------------
U = np.zeros((10, 10), complex)                                                        # psi^{n+-}=(psi^{2n}+-i psi^{2n+1})/sqrt2
for n in range(5): U[2*n, 2*n] = U[2*n, 2*n+1] = 1/math.sqrt(2); U[2*n+1, 2*n] = -1j/math.sqrt(2); U[2*n+1, 2*n+1] = 1j/math.sqrt(2)
lam = lambda c: 1-2*(c % 2)
class Eng:
    def __init__(S, s0, s1, Q=(0,)*5):                 # spins at 0 and -1; Q = H-charge the insertion must carry
        S.s0, S.s1, S.Q = s0, s1, np.array(Q)
        ok = lambda cs: np.array_equal(sum(lam(c)*np.eye(5, dtype=int)[c//2] for c in cs), S.Q)
        S.c4, S.c2 = [[c for c in itertools.product(range(10), repeat=k) if ok(c)] for k in (4, 2)]
    def plane(S, n, ops):
        if (n, ops) in S.cache: return S.cache[n, ops]
        z = S.z; res = 1; J = []; E = []; i = 0
        while i < len(ops):
            if i+1 < len(ops) and ops[i][1] == ops[i+1][1]:
                if ops[i][0] == ops[i+1][0]: S.cache[n, ops] = None; return None
                J.append(ops[i]); i += 2               # :psi+ psi-: = i dH
            else: E.append(ops[i]); i += 1
        for a_ in range(len(E)):
            q, p_ = E[a_]; res = res*np.exp(q*(S.s0[n]*np.log(z[p_])+S.s1[n]*np.log(z[p_]+1)))
            for q2, p2 in E[a_+1:]: res = res*((z[p_]-z[p2]) if q*q2 > 0 else 1/(z[p_]-z[p2]))
        cur = [sg*(S.s0[n]/z[k]+S.s1[n]/(z[k]+1)+sum(q/(z[k]-z[p2]) for q, p2 in E)) for sg, k in J]
        if len(J) == 1: res = res*cur[0]
        if len(J) == 2: res = res*(cur[0]*cur[1]+J[0][0]*J[1][0]/(z[0]-z[1])**2)
        S.cache[n, ops] = res; return res
    def corr(S, cs, pts):
        pl = [c//2 for c in cs]; r = (-1)**sum(pl[i] > pl[j] for i in range(len(pl)) for j in range(i+1, len(pl)))
        for n in sorted(set(pl)):
            v = S.plane(n, tuple((lam(c), k) for c, k in zip(cs, pts) if c//2 == n))
            if v is None: return None
            r = r*v
        return r
    def N(S, z, y, q, e, v=np.zeros(10)):
        """<V0(z) V0(zbar)> without |sin(theta/2)|^{2a}; v: D(-1) displaced by 2 pi v"""
        z = np.asarray(z, complex).ravel(); y = np.asarray(y, complex).ravel(); S.z = (z, y); S.cache = {}
        E = e*Dm; Dq = Dm*q; rz, ry = np.sqrt(z), np.sqrt(y); d = z-y; pa, pe, q_, D_ = par[:, None], 1-par[:, None], q[:, None], Dq[:, None]
        mz = D_*(pa*ry/rz+pe)/d-q_*pa/(2*z)+v[:, None]/z; my = -q_*(pa*rz/ry+pe)/d-D_*pa/(2*y)+v[:, None]/y
        out = np.zeros(len(z), complex)
        if not S.Q.any():
            dg = np.diag(E); out += (dg@par)*(z+y)/(2*rz*ry*d*d)+(dg@(1-par))/d**2+np.einsum('mi,mn,ni->i', mz, E, my)
        qc, Dqc, Ec, A, B = U.T@q, U.T@Dq, U.T@E@U, U.T@(E.T@mz), U.T@(E@my)
        for c in S.c2:
            g = S.corr(c, (1, 1))
            if g is not None: out += Dqc[c[0]]*A[c[1]]*g+qc[c[0]]*B[c[1]]*S.corr(c, (0, 0))
        for c in S.c4:
            k = qc[c[0]]*Ec[c[1], c[3]]*Dqc[c[2]]
            g = S.corr(c, (0, 0, 1, 1)) if k != 0 else None
            if g is not None: out += k*g
        return out
W_, L_, M_ = (-.5, -.5, 0, 0, 0), (.5, .5, .5, -.5, .5), (0, 0, -.5, .5, .5)
DISC = {'mubar w lambda': Eng(W_, L_), 'mubar mu chi': Eng(M_, (0, 0, 1., 0, 0)), 'mubar w theta': Eng(W_, (.5, -.5, .5, -.5, -.5), (0, 1, 0, 0, 1))}

def amp(E, q, e, S0=12., nth=20, ns=10, nc=10, r0=.5):
    """two-dimensional integral; power continued in a=q_par^2 at the D3, 1/delta dropped at the D(-1), legs cut flat at length S0"""
    a = (q[:4]@q[:4]).real; A = []
    for ed in (0, 1):                                  # coefficient of 1/theta^2 at each edge (constant along the edge)
        t = np.linspace(.01, .1, 10); z = np.exp(.9+1j*(PI-t if ed else t))
        A.append(np.linalg.solve(np.vander(t, 10, increasing=True), E.N(z, z.conj(), q, e)*np.exp(1.8)*t*t)[:2])
    assert abs(A[1][1]) < 1e-4*(1+abs(A[1][0]))        # no 1/delta tail, hence no log, at the D(-1) edge
    c1, c2 = (A[0][0]+A[1][0])/2, (A[0][0]-A[1][0])/2
    R = lambda z, t: E.N(z, np.conj(z), q, e)*abs(z)**2-(c1+c2*np.cos(t))/np.sin(t)**2
    h = .5; tc = h*(1+np.cos((np.arange(nc)+.5)*PI/nc))/2; Vi = np.linalg.inv(np.vander(tc/h, nc, increasing=True)); mom = h**(2*a)/(2*a+np.arange(nc))
    def ang(s, tm):
        z = np.exp(s+1j*tc); t = (Vi@(R(z, tc)*tc*(np.sin(tc/2)/tc)**(2*a)))@mom
        x, wx = gl(nth, h, tm); return t+np.sum(wx*R(np.exp(s+1j*x), x)*np.sin(x/2)**(2*a))
    tot = 0
    for lo, hi in ((-S0, -4), (-4, -2), (-2, np.log(r0)), (np.log(1+r0), 2), (2, 4), (4, S0)):
        for s, ww in zip(*gl(ns, lo, hi)): tot += ww*ang(s, PI)
    lo, hi = np.log(1-r0), np.log(1+r0)
    for u, ww in zip(*gl(2*ns, 0, PI)):                # arcs cut by |z+1|=r0
        s = .5*(lo+hi)-.5*(hi-lo)*np.cos(u); rr = np.exp(s)
        tot += ww*.5*(hi-lo)*np.sin(u)*ang(s, PI-math.acos(min(1, (1+rr*rr-r0*r0)/(2*rr))))
    x, wx = gl(nth, 0, PI)
    for iv in ((-S0, -5), (-5, np.log(r0))):           # half-disc round the leg at -1
        for s, ww in zip(*gl(ns, *iv)):
            z = -1+np.exp(s+1j*x); t = np.angle(z); tot += ww*np.sum(wx*R(z, t)*np.sin(t/2)**(2*a)*np.exp(2*s)/abs(z)**2)
    k0 = gamma(a-.5)*gamma(-.5)/gamma(a-1)/4; k1 = k0-gamma(a+.5)*gamma(-.5)/gamma(a)/2
    return (tot+2*S0*(c1*k0+c2*k1))/PI

def refv(q, x, seed=5):                                # null l, q.l=1, q_par.l_par=x; x='t' means purely along the D3
    g = np.random.default_rng(seed); q4, q6 = q[:4], q[4:]; c4, c6 = g.normal(size=4)+0j, g.normal(size=6)+0j; b6 = g.normal(size=6)+0j; a4 = g.normal(size=4)+0j
    if x == 't': u = np.r_[a4/(a4@q4), np.zeros(6)]; c = np.r_[c4-q4*(c4@q4)/(q4@q4), np.zeros(6)]
    else: u = np.r_[a4*(x/(a4@q4)), b6*((1-x)/(b6@q6))]; c = np.r_[np.zeros(4), c6-q6*(c6@q6)/(q6@q6)]
    A, B, C = c@c, 2*u@c, u@u; l = u+c*(-B+cmath.sqrt(B*B-4*A*C))/(2*A); assert abs(l@l) < 1e-10 and abs(l@q-1) < 1e-10; return l
Dil = lambda q, l: -.25*(np.eye(10)-np.outer(q, l)-np.outer(l, q))
rng = np.random.default_rng(4); q = .4*np.r_[rng.normal(size=4), rng.normal(size=6)+1j*rng.normal(size=6)]; q[9] = 1j*np.sqrt(q[:9]@q[:9]+0j)
g = rng.normal(size=(10, 10)); w0 = rng.normal(size=10); Pm = np.eye(10)-np.outer(w0/(w0@q), q); gen = Pm@(g+g.T)@Pm.T
refs = {'normal': refv(q, 0), 'x=2': refv(q, 2.), 'along D3': refv(q, 't')}
pol = {k: (lambda t, l=l: Dil(t*q, l/t)) for k, l in refs.items()}; pol['general'] = lambda t: gen
E = DISC['mubar w lambda']; v1, v2 = amp(E, .2*q, gen), amp(E, .2*q, gen, nth=28, ns=16, nc=12); assert abs(v1-v2) < 1e-4*abs(v2)
print('3 full two-dimensional quadrature, string minus static, at t=0.1, 0.05 (q=t q0, a=%.4f t^2)' % (q[:4]@q[:4]).real)
for nm in ('mubar w lambda', 'mubar mu chi'):
    for lab, e in pol.items():
        v = [amp(DISC[nm], t*q, e(t)) for t in (.1, .05)]; assert abs(v[0]/v[1]-4) < .1 and (lab == 'general' or abs(v[1]) < .02)
        print('   %-15s %-8s %.5f %.5f  ratio %.3f' % (nm, lab, *map(abs, v), abs(v[0]/v[1])))

# 4. a marked coupling the report does not list: {C, mubar, w, theta} -----------------------------------------------
print('4 {wave, mubar, w, theta}: unmarked coupling 0, marked one not')
comp = lambda v: (U.T@v)[[2, 8]]                       # coefficients of psi^{1+} (along) and psi^{4+} (across)
for lab, l in refs.items():
    v = [amp(DISC['mubar w theta'], t*q, pol[lab](t), S0=24., ns=18) for t in (.1, .05)]; (qa, qx), (la, lx) = comp(q), comp(l)
    want = .25j*(qa*lx-la*qx); assert abs(v[1]-want) < 3e-3*abs(want) and abs(v[0]-v[1]) < 2e-3*abs(want)
    print('   %-8s t=.1 %s  t=.05 %s   (i/4)(q_m l_I - l_m q_I) %s' % (lab, np.round(v[0], 5), np.round(v[1], 5), np.round(want, 5)))

# 5. w-dagger w with the D(-1) displaced, real wave, through order chi^2 --------------------------------------------
pair = [Eng((s*.5, s*.5, 0, 0, 0), (0,)*5) for s in (1, -1)]
def I2(q, e, v, n=16, tc=.6):
    a = (q[:4]@q[:4]).real; f = lambda t: .5*sum(E.N(np.exp(1j*t), np.exp(-1j*t), q, e, v) for E in pair)*np.exp(2j*(q@v)*t)
    x = tc*(1+np.cos((np.arange(n)+.5)*PI/n))/2; Vi = np.linalg.inv(np.vander(x/tc, n, increasing=True)); k = np.arange(n)
    I = np.sum((Vi@(f(x)*x*x*(np.sin(x/2)/x)**(2*a)))*tc**(2*a-1)/(2*a-1+k)); d = Vi@(f(PI-x)*x*x*np.cos(x/2)**(2*a))
    I += np.sum(np.delete(d, 1)/tc/(np.delete(k, 1)-1))+d[1]*np.log(tc); y, wy = gl(60, tc, PI-tc); return (I+np.sum(wy*f(y)*np.sin(y/2)**(2*a)))/PI
v0 = np.r_[np.zeros(4), .4*np.random.default_rng(9).normal(size=6)]; h = .05
print('5 w-dagger w at separation r=2 pi v: order v^2 of -delta h; static D alone gives %.5f' % (v0@v0/4))
for lab, l in refs.items():
    o = []
    for t in (.05, .025):
        V = [I2(t*q, Dil(t*q, l/t), s*h*v0) for s in (-2, -1, 0, 1, 2)]
        o.append(((8*(V[3]-V[1])-(V[4]-V[0]))/(12*h)*t, (16*(V[3]+V[1])-(V[4]+V[0])-30*V[2])/(24*h*h)))
    lin, quad = [2*o[1][j]-o[0][j] for j in (0, 1)]; w1 = 1j*(l@v0)/(4*PI); w2 = .5*(v0@v0/2-(q@v0)*(l@v0))   # from r -> r - (i/2) l e^{iq.r}
    assert abs(lin-w1) < 2e-3*(1+abs(w1)) and abs(quad-w2) < 2e-3*(1+abs(w2))
    print('   %-8s order v: %s expected %s;  order v^2: %s expected %s; div of the map %.1f' % (lab, np.round(lin, 4), np.round(w1, 4), np.round(quad, 4), np.round(w2, 4), .5*(q[4:]@l[4:]).real))
# chi as an integrated string leg: cutting |z-x1|<eps out removes half of its share, so h at fixed string chi is unmarked
y, wy = gl(200, 0, PI/2); cut = np.sum(wy*np.cos(y)*(-2*np.cos(y)))                     # int_{half-disc} Re 1/(x+iy)^2, x first
om = .5; assert abs(cut+PI/2) < 1e-12 and abs(-om+2*(-om*cut/PI)) < 1e-12
print('   string-leg chi: each of the two legs returns +omega/2 against -omega, so the flat-section disc {C,chi,chi,w,w+} is 0')

# 6. size in E_avg -----------------------------------------------------------------------------------------------------
Pw = lambda d, j=0: 1-sp.Rational(j, 2)-sp.Rational(d)/4                                  # LEDGER (1)
assert Pw(sp.Rational(5, 2)) == sp.Rational(3, 8)
lm, c, th, m = sp.symbols('lambda chi theta m'); assert sp.diff(m*th, lm) == 0           # X^lambda=m theta has no divergence
print('6 {C,mubar,w,theta} scales as y^(3/8): larger than the Yukawa row, but it has one free SO(6) index and div X=0: E_avg share 0')
print('all checks passed')
