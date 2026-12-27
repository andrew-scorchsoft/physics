"""Independent checks for the referee report on Gravity 28 (about 10 s).

A. Einstein tensor and energy-condition entries quoted in the lower bound.
B. Integrability: exact (g_2, M) fixes z algebraically iff det(M + K g_2) != 0.
C. Upper bound on a geometry with s != 0 and non-constant M (authors test only
   s=0, constant M), forward data from the physical wave equation, all sign
   patterns of the coefficient and reading errors.
D. Two steep readings per component attain sqrt(delta*eta) with constant -> 1,
   and one-sided differentiation gives the matching lower constant.
E. Gradient-budget exponents, q in {1, 4/3, 2, 4, inf}.
"""
import itertools
import numpy as np
import sympy as sp

# ---------- A ----------
u, v, th, ph = sp.symbols('u v theta phi')
X = [u, v, th, ph]

def einstein(s, R):
    g = sp.zeros(4)
    g[0, 1] = g[1, 0] = -sp.exp(2*s)
    g[2, 2] = R**2
    g[3, 3] = R**2*sp.sin(th)**2
    gi = g.inv()
    G = [[[sum(gi[a, d]*(sp.diff(g[d, b], X[c])+sp.diff(g[d, c], X[b])
          - sp.diff(g[b, c], X[d])) for d in range(4))/2
          for c in range(4)] for b in range(4)] for a in range(4)]
    def ric(b, c):
        return sum(sp.diff(G[a][b][c], X[a])-sp.diff(G[a][b][a], X[c])
                   + sum(G[a][a][d]*G[d][b][c]-G[a][c][d]*G[d][b][a]
                         for d in range(4)) for a in range(4))
    Ric = sp.Matrix(4, 4, lambda b, c: sp.simplify(ric(b, c)))
    S = sum(gi[a, b]*Ric[a, b] for a in range(4) for b in range(4))
    return (Ric-g*S/2).applyfunc(sp.simplify)

f, be = sp.Function('f')(u), sp.symbols('beta')
R = 1-be*v+f
E = einstein(sp.Integer(0), R)
assert sp.simplify(E[0, 0]+2*sp.diff(f, u, 2)/R) == 0
assert sp.simplify(E[0, 1]-(1-2*be*sp.diff(f, u))/R**2) == 0
assert all(sp.simplify(E[i, j]) == 0 for i, j in [(1, 1), (2, 2), (3, 3)])
print("A  Einstein tensor of the lower family confirmed")

# ---------- B ----------
s, R = sp.Function('s')(u, v), sp.Function('R')(u, v)
Muu = (R.diff(u, 2)-2*s.diff(u)*R.diff(u))/R
Mvv = (R.diff(v, 2)-2*s.diff(v)*R.diff(v))/R
V = R.diff(u, v)/R
g12 = -sp.exp(2*s)
K = sp.simplify(2*sp.exp(-2*s)*s.diff(u, v))        # Gauss curvature of g_2
zu, zv = R.diff(u)/R, R.diff(v)/R
# (nabla_v M)_{uu}-(nabla_u M)_{uv}, using Gamma^u_uu=2s_u, Gamma^v_vv=2s_v
D1 = Muu.diff(v)-(V.diff(u)-2*s.diff(u)*V)
D2 = V.diff(v)-2*s.diff(v)*V-Mvv.diff(u)
best = None
for sg in (1, -1):
    e1 = D1+Muu*zv-(V+sg*K*g12)*zu
    e2 = D2+(V+sg*K*g12)*zv-Mvv*zu
    ok = sp.simplify(e1) == 0 and sp.simplify(e2) == 0
    print("B  identity with N = M %+d K g2 holds:" % sg, ok)
    best = sg if ok else best
assert best is not None

# ---------- C ----------
# s=.2 sin(2u+v)+.1uv ; log R = -.3u-.42v+.4uv+.5u^2-.35v^2+.2 sin(2u-v)
S = .2*sp.sin(2*u+v)+sp.Rational(1, 10)*u*v
W = -.3*u-.42*v+.4*u*v+.5*u**2-.35*v**2+.2*sp.sin(2*u-v)
RR = sp.exp(W)
ex = dict(R=RR, Wu=W.diff(u), Wv=W.diff(v), su=S.diff(u), sv=S.diff(v),
          a=(RR.diff(u, 2)-2*S.diff(u)*RR.diff(u))/RR,
          b=RR.diff(u, v)/RR,
          c=(RR.diff(v, 2)-2*S.diff(v)*RR.diff(v))/RR)
F = {k: sp.lambdify((u, v), e, 'numpy') for k, e in ex.items()}
z = np.array([float(ex['Wu'].subs({u: 0, v: 0})),
              float(ex['Wv'].subs({u: 0, v: 0}))])

def forward(h, A, B0):
    """phi_uv + W_v phi_u + W_u phi_v = 0 on the grid of the traces, midpoint."""
    n = len(A)-1
    x = np.linspace(-h, 0, n+1); m = (x[1:]+x[:-1])/2; d = h/n
    p = np.zeros((n+1, n+1)); p[:, 0] = A; p[0] = B0
    U, VV = np.meshgrid(m, m, indexing='ij')
    q, r = F['Wu'](U, VV)*d/2, F['Wv'](U, VV)*d/2   # coefficients of phi_v, phi_u
    for k in range(2, 2*n+1):
        i = np.arange(max(1, k-n), min(n, k-1)+1); j = k-i
        Q, T = q[i-1, j-1], r[i-1, j-1]
        p[i, j] = ((1+Q-T)*p[i, j-1]+(1-Q+T)*p[i-1, j]
                   - (1-Q-T)*p[i-1, j-1])/(1+Q+T)
    return p[-1, -1]

def predictor(h, A, B0, err, n):
    """Authors' map: transport u first then v with M+err, then Volterra."""
    x = np.linspace(-h, 0, n+1); d = h/n
    def rhs(Y, uu, vv, way):
        O = np.zeros_like(Y)
        a, b, c = F['a'](uu, vv)+err[0], F['b'](uu, vv)+err[1], F['c'](uu, vv)+err[2]
        if way == 0:
            O[0] = Y[1]; O[1] = a*Y[0]+2*F['su'](uu, vv)*Y[1]; O[2] = b*Y[0]
        else:
            O[0] = Y[2]; O[1] = b*Y[0]; O[2] = c*Y[0]+2*F['sv'](uu, vv)*Y[2]
        return O
    def rk(Y, uu, vv, way):
        e = (np.array([d, 0]) if way == 0 else np.array([0, d]))
        g = lambda t, y: rhs(y, uu-t*e[0], vv-t*e[1], way)
        k1 = g(0, Y); k2 = g(.5, Y-d/2*k1); k3 = g(.5, Y-d/2*k2); k4 = g(1, Y-d*k3)
        return Y-d/6*(k1+2*k2+2*k3+k4)
    Y = np.eye(3)[:, :, None]*np.ones(1)
    top = np.zeros((3, 3, n+1)); top[:, :, n] = np.eye(3)
    for i in range(n, 0, -1):
        top[:, :, i-1] = rk(top[:, :, i][:, :, None], x[i], 0., 0)[:, :, 0]
    Z = top.copy()
    left = np.zeros((3, n+1)); left[:, n] = Z[0, :, 0]
    for j in range(n, 0, -1):
        Z = rk(Z, x, x[j], 1)
        left[:, j-1] = Z[0, :, 0]
    bottom = Z[0]
    Ug, Vg = np.meshgrid(x, x, indexing='ij'); b = F['b'](Ug, Vg)+err[1]
    out = []
    for k in range(3):
        P0 = (bottom[k]*A)[:, None]+(left[k]*B0)[None]-bottom[k, 0]*A[0]
        P = P0
        for _ in range(12):
            q = b*P
            c = np.zeros_like(q)
            c[1:, 1:] = np.cumsum(np.cumsum((q[1:, 1:]+q[:-1, 1:]+q[1:, :-1]
                                  + q[:-1, :-1])/4, 0), 1)*d*d
            P = P0+c
        out.append(P[-1, -1])
    return np.array(out)

print("C  worst |error|/(delta/h+eta h) over all sign patterns, s!=0, M varying")
n = 60
for eta, delta in [(0, 1e-5), (.1, 1e-5), (1, 1e-5), (1, 1e-7), (.01, 1e-7)]:
    h = min(.15, np.sqrt(delta/eta)) if eta else .15
    x = np.linspace(-h, 0, n+1); ramp = 1+x/h; o = np.zeros(n+1)
    d0 = np.array([forward(h, ramp, o), forward(h, o, ramp)])
    w = 0
    for e in itertools.product((-1, 1), repeat=3):
        L = np.array([predictor(h, ramp, o, eta*np.array(e), n),
                      predictor(h, o, ramp, eta*np.array(e), n)])
        for t in itertools.product((-1, 1), repeat=2):
            zz = np.linalg.solve(L[:, 1:], d0+delta*np.array(t)-L[:, 0])
            w = max(w, abs(zz-z).max())
    print("   eta=%-5g delta=%-6g h=%.4g ratio=%.3f" % (eta, delta, h, w/(delta/h+eta*h)))

# ---------- D ----------
# Traces from -1 to +1 on the last twentieth of one edge, constant -1 on the other:
# output = 2 r(-h,0) - 1 + lower order.
print("D  worst error / sqrt(delta eta), +-1 steep traces; limit 1 as ramp width -> 0 (here h/20)")
n = 200
for delta in (1e-4, 1e-5, 1e-6, 1e-7):
    eta = 1.; h = np.sqrt(delta/eta)
    x = np.linspace(-h, 0, n+1); st = -1+2*np.clip(1+x/(h/20), 0, 1); o = -np.ones(n+1)
    d0 = np.array([forward(h, st, o), forward(h, o, st)]); w = 0
    for e in itertools.product((-1, 1), repeat=3):
        L = np.array([predictor(h, st, o, eta*np.array(e), n),
                      predictor(h, o, st, eta*np.array(e), n)])
        for t in itertools.product((-1, 1), repeat=2):
            zz = np.linalg.solve(L[:, 1:], d0+delta*np.array(t)-L[:, 0])
            w = max(w, abs(zz-z).max())
    print("   delta=%g ratio=%.4f" % (delta, w/np.sqrt(delta*eta)))
# Matching pair: f_pm = -eta u^2/2 +- g/2 with g = 2 sqrt(delta eta) u + eta u^2 up to
# its minimum -delta at u=-sqrt(delta/eta), constant beyond (mollify slightly).
eta, delta = .3, 1e-5
t = np.linspace(-1, 0, 400001); l = np.sqrt(delta/eta)
g = np.where(t > -l, 2*np.sqrt(delta*eta)*t+eta*t*t, -delta)
gpp = np.where(t > -l, 2*eta, 0)
assert np.max(abs(2*g)) <= 2*delta*(1+1e-9)       # output gap <= 2 delta for every trace
assert np.max(-eta+gpp/2) <= 0 and np.max(gpp/2) <= eta  # f''<=0, within eta of midpoint
print("   lower pair: half slope gap / sqrt(delta eta) =",
      (g[-1]-g[-2])/(t[-1]-t[-2])/2/np.sqrt(delta*eta))

# ---------- E ----------
print("E  gradient budgets: fitted exponent of delta in min_h(delta/h^(1+sigma)+eta h)")
for q in (1, 4/3, 2, 4, np.inf):
    sg = 1-1/q
    H = np.geomspace(1e-7, 1, 40001); D = np.array([1e-10, 1e-8])
    m = [np.min(d/H**(1+sg)+H) for d in D]
    print("   q=%-6.3g fitted %.4f  claimed %.4f" % (q, np.log(m[1]/m[0])/np.log(100), 1/(2+sg)))
