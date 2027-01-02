"""Referee checks for MICRO-HOLOMORPHY.md, Test 1.  Run: python -B check_referee_micro.py  (numpy, scipy, sympy; seconds)
Independent of check_micro_holomorphy.py.  [alg] exact identity at random points, [sym] symbolic, [num] quadrature,
[count] enumeration of light-field contents under stated selection rules (not a proof that string vertices are finite).
Order is measured by E: eps = y^(-1/4), a sector is y^(-2) eps^E.  c_half needs E = -2."""
import itertools
from fractions import Fraction as Fr
import numpy as np, sympy as sp
from scipy.integrate import quad
rng = np.random.default_rng(431)
c = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)
an = lambda a, b: a[0] * b[1] - a[1] * b[0]

# ---- A. power bookkeeping: target and controls (SWY 2.26, 3.5, 3.13) ----
w, chi, mu, lam = Fr(1), Fr(1), Fr(3, 2), Fr(3, 2)          # eps-weights of C^(-1/2)w, chi, C^(-1/2)mu, lambda
assert [-4 + 4*w, -4 + 2*w + 2*chi, -4 + 2*mu + chi, -4 + mu + w + lam] == [0]*4          # whole light action O(1)
light = Fr(-7, 2) + 3 * Fr(1, 2)                                            # y^(-7/2) * int dW0 W0^2 -> y^-2
assert light == -2
canon = light + 4 * (Fr(-1, 2) + Fr(1, 2)); assert canon == -2               # SWY (3.16): canonical photon g_o * W
E = lambda e: light - Fr(e) / 4
ctrl = {'F+F+F-F- (h)': E(4*-2), 'taubar F-^4 (dh/dtau)': E(4*-2), 'tau F+F+F-F-': E(4*-2),
        'R F-F- (f1)': E(2*-2) + 1, 'R^2 (F)': E(0) + 2}                      # a graviton on the bare disc is y^1
print('[count] controls, powers of y (all should be 0):', {k: str(v) for k, v in ctrl.items()})
assert all(v == 0 for v in ctrl.values()) and E(-2) == Fr(-3, 2)

# ---- B. supervertex: delta^8(Q)*([12]^2[34]^2+...) ; phi^4, taubar F-^4 and 4-photon components ----
def vec(l, lt): return np.outer(l, lt)
l = [c(2) for _ in range(4)]; lt = [c(2) for _ in range(2)]
P12 = vec(l[0], lt[0]) + vec(l[1], lt[1])                                    # solve lt3, lt4: p = 0
lt += list(np.linalg.solve(np.array([l[2], l[3]]).T, -P12))
a = lambda i, j: an(l[i], l[j]); b = lambda i, j: an(lt[i], lt[j])
S = (b(0,1)*b(2,3))**2 + (b(0,2)*b(1,3))**2 + (b(0,3)*b(1,2))**2
s, t, u = a(0,1)*b(0,1), a(0,2)*b(0,2), a(0,3)*b(0,3)
assert abs(s + t + u) < 1e-9
# phi12 phi12 phi34 phi34 component of delta^8(Q) is <12>^2<34>^2
assert np.isclose(a(0,1)**2 * a(2,3)**2 * S, s**2 * (s**2+t**2+u**2))
# photons 1,2 lowered: <12>^4 * S = (<12>^2[34]^2)(s^2+t^2+u^2), the D4F4 amplitude
assert np.isclose(a(0,1)**4 * S, a(0,1)**2*b(2,3)**2*(s**2+t**2+u**2))
# xi^8 component: coefficient 1, state norm sqrt(det k_par ^4) = (k^2)^2
k = c(2, 2); G = np.kron(k, np.eye(4)); assert np.isclose(np.linalg.det(G), np.linalg.det(k)**4)
X, Y = sp.symbols('X Y'); Z = Y - X                                         # Schouten: one relation
al, be, ga = sp.symbols('al be ga')                                         # leg swaps 2<->3 and 2<->4
q = al*X**2 + be*X*Y + ga*Y**2
sol = sp.solve(sp.Poly(q - q.subs({X: Y, Y: X}, simultaneous=True), X, Y).coeffs()
               + sp.Poly(q - q.subs({X: -Z, Y: -Y}, simultaneous=True), X, Y).coeffs(), [al, be, ga], dict=True)
assert len(sol[0]) == 2
print('[alg] one supervertex: phi^4 -> s^2(s^2+t^2+u^2), 4 photons -> D4F4, bulk top state -> (k^2)^2 S; invariant unique')
# tree exchange can never reach the top Grassmann sector (16 for tau F+^4): max = 16-4I for I open propagators
def top(I):
    best = -1
    for nb in range(1, 5 + 2*I):
        for ns in itertools.combinations_with_replacement(range(4, 5 + 2*I), I):
            if nb + sum(ns) == 4 + 2*I: best = max(best, (6 if nb == 1 else 4*nb) + sum(4*n - 8 for n in ns) - 4*I)
    return best
assert all(top(I) < 16 for I in range(1, 4)); print('[count] top Grassmann degree with one open exchange:', top(1), '< 16 (two or more: no graph): no poles')

# ---- C. the missing bulk steps: Q' = Q+ + eta eta.Q-,  {Q+_aA,Q-_bB} = eps_ab P_AB,  Q+ tau = 0 ----
n = 8; I2, sz, sm = np.eye(2), np.diag([1., -1.]), np.array([[0., 1.], [0., 0.]])
def op(i):
    m = np.ones((1, 1))
    for j in range(n): m = np.kron(m, sz if j < i else sm if j == i else I2)
    return m
ann = [op(i) for i in range(n)]; cre = [x.T for x in ann]                    # cre[2A+a] = Q-_{aA}
P = c(4, 4); P = P - P.T; pf = P[0,1]*P[2,3] - P[0,2]*P[1,3] + P[0,3]*P[1,2]
ep = np.array([[0, 1], [-1, 0]]); eta = c(2); up = np.array([eta[1], -eta[0]])
def Qp(al_, A):
    m = sum(ep[al_, be_] * P[A, B] * ann[2*B + be_] for be_ in range(2) for B in range(4)).astype(complex)
    return m + eta[al_] * sum(up[be_] * cre[2*A + be_] for be_ in range(2))
vac = np.zeros(2**n, complex); vac[0] = 1
assert np.allclose(Qp(0,1)@Qp(1,2) + Qp(1,2)@Qp(0,1), 0)                     # Q' anticommute
v2 = (Qp(0,0) @ Qp(1,1) @ vac)[0]; v4 = (Qp(0,0) @ Qp(1,1) @ Qp(0,2) @ Qp(1,3) @ vac)[0]
assert abs(v2) > 1e-3 and np.isclose(abs(v2), abs(eta[0]*eta[1]*P[0,1])) and np.isclose(abs(v4), abs((eta[0]*eta[1])**2*pf))
print('[alg] <tau|Q\'Q\'|tau> = F P, <tau|Q\'^4|tau> = F^2 Pf(P) ~ F^2 p_perp^2: NON-ZERO. The note has neither.')
# theta integral of (2,2; zeta^4): per SU(4) colour one eta and one lambda_i
def lev(p): return round(np.linalg.det(np.eye(4)[list(p)]))
l1, l2, e = c(3, 2); V1, V2 = c(4, 4), c(4, 4); V1 -= V1.T; V2 -= V2.T
top22 = sum(lev(p)*V1[p[0],p[1]]*V2[p[2],p[3]]/4 for p in itertools.permutations(range(4))) * (an(l1,e)*an(l2,e))**2
assert abs(top22) > 1e-3; print('[alg] (2,2;zeta^4) theta integral = <1e>^2<2e>^2 (V1.V2), the structure of S itself')

# ---- D. enumeration.  (n1,n2;z,j): z theta's on the bulk leg, j of them left as Q-;  (z-j)/2 factors F P_perp ----
# F's used on bulk (z+j)/2, rest r need (eta.q)^2 each: count momenta -> r poles 1/s are necessary.
secs = [(a_, 8-z-a_, z, j) for z in range(5) for j in range(z % 2, z+1, 2) if (z+j)//2 <= 2 for a_ in range(4, 3-z, -1) if 8-z-a_ <= 4 and a_ >= 8-z-a_]
fields = [(nw, nm, nl, nc) for nw in range(7) for nm in range(4) for nl in range(4) for nc in range(4)]
wt = lambda f: f[0] + f[3] + Fr(3, 2)*(f[1] + f[2])
quart = lambda f: (f[1] - f[2] + 2*f[3]) % 4                                # SU(4) quartic charge: mu +1, lambda -1, chi 2
def disc(ch, ferm, bulk=False):
    for f in fields:
        m = f[0] + f[1]
        if m % 2 or (f[1] + f[2]) % 2 != ferm % 2 or quart(f) != ch % 4: continue
        if not bulk and m == 0: continue                                    # a D3 leg needs a mixed pair
        yield f, wt(f) - (0 if bulk else 4)
charge = {4: 0, 3: 1, 2: 2}
print('[count] sector (n1,n2;z,j): poles needed, min E')
res = {}
for n1, n2, z, j in secs:
    r = 2 - (z + j)//2; nP = (z - j)//2
    if n2 < 2: res[n1,n2,z,j] = 'zero: no invariant, <22>=0'; print('  ', (n1,n2,z,j), res[n1,n2,z,j]); continue
    if r: res[n1,n2,z,j] = f'{r} pole(s) 1/s'; print('  ', (n1,n2,z,j), res[n1,n2,z,j]); continue
    out = []
    lo = lambda g, k=60: sorted(g, key=lambda x: x[1])[:k]
    for p in {nP, 0} if nP == 2 else {nP}:                                  # P.P may also pair with k1.k2 (one disc)
        B = lo([x for x in disc(-j + 2*p, j, True) if x[0][3] >= p and (x[0][0] + x[0][1] or x[0][2] >= j)])   # Q- kills the bare disc: needs j lambdas
        if not (nP == 2 and p == 0):
            for (f, ef), (g, eg), (h, eh) in itertools.product(lo(disc(charge[n1], n1)), lo(disc(charge[n2], n2)), B):
                if f[1]+g[1]+h[1] <= f[2]+g[2]+h[2]: out.append((ef+eg+eh, 'separate', f, g, h))
        for (f, ef), (h, eh) in itertools.product(lo(disc(charge[n1]+charge[n2], n1+n2)), B):
            if f[1]+h[1] <= f[2]+h[2]: out.append((ef+eh, 'one disc', f, h))
    res[n1,n2,z,j] = min(out, key=lambda x: x[0]); print('  ', (n1,n2,z,j), 'E =', *res[n1,n2,z,j])
assert res[2,2,4,0][0] == -2 and res[2,2,4,0][1] == 'one disc'
assert all(v[0] >= 0 for k_, v in res.items() if not isinstance(v, str) and k_ != (2,2,4,0))

# ---- E. the critical coefficient: disc <phi(k1) phi(k2) wbar w>, singlet part, order alpha' k1.k2 ----
# x = 2 alpha' k1.k2, z = (1-sqrt r)/(1+sqrt r); [1/(1-r)^2 - x(1+r)/(2 sqrt r (1-r)^2)] z^x dr, V1.V2 stripped
zz = sp.symbols('z', positive=True); x = sp.symbols('x')
rr = ((1-zz)/(1+zz))**2
jac = sp.simplify(-sp.diff(rr, zz)/(1-rr)**2)
integrand = sp.simplify(jac*(1 - x*(1+rr)/(2*(1-zz)/(1+zz)))*zz**x)
assert sp.simplify(integrand + sp.diff(zz**(x-1) + zz**(x+1), zz)/4) == 0   # total derivative for every x
val = lambda X_: quad(lambda r: (1/(1-r)**2 - X_*(1+r)/(2*np.sqrt(r)*(1-r)**2))*((1-np.sqrt(r))/(1+np.sqrt(r)))**X_, 0, 1, limit=400)[0]
nums = [val(X_) for X_ in (2., 2.5, 3.5)]
assert np.allclose(nums, -0.5, atol=1e-6)
print('[sym]+[num] <phi phi wbar w> = -1/2 V1.V2 for ALL k1.k2:', np.round(nums, 8), '-> no alpha\' k1.k2 term, E=-2 piece = 0')
# translation check: constant phi decouples, <-2W + (2 chi W)^2> = 0 with <chi chi> = 1/(2W)
W = sp.symbols('W', positive=True); assert sp.simplify(-2*W + 4*W**2/(2*W)) == 0
# ---- F. Coulomb region chi ~ 1 (D(-1) a string length away): y^(-7/2), i.e. E = +6 ----
assert (Fr(-7, 2) - light) * -4 == 6
print('[count] boundary region chi~1 enters at E=+6'); print('all assertions passed')
