"""Checks behind ORIGINS-ASSESSMENT.md (G = c = 1). Runs in under a minute. Nobody has refereed these checks.

A. Schwarzschild interior stretching rates.   B. Shell of infalling light, Vaidya.
C. D84: does R plus the matched data fix the transverse expansion?
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad
from scipy.optimize import minimize_scalar

print("A. Schwarzschild interior, M = 1")
r, M = sp.symbols("r M", positive=True)
g = 2*M/r - 1
# homogeneous-slice observers (t = const): dtau = -dr/sqrt(g)
Hp = sp.simplify(-sp.sqrt(g)*sp.diff(sp.log(g)/2, r)); Ht = -sp.sqrt(g)/r
assert sp.simplify(Hp - M/(r**2*sp.sqrt(g))) == 0
assert sp.simplify((Hp + 2*Ht) - (2 - 3*M/r)/(r*sp.sqrt(g))) == 0
assert sp.simplify((Hp - Ht)/((Hp + 2*Ht)/3) - 3*(3*M - r)/(2*r - 3*M)) == 0
f = sp.lambdify(r, Hp.subs(M, 1))
m = minimize_scalar(f, bounds=(.1, 1.99), method="bounded")
print(f"  slice observers: least radial rate {m.fun:.6f} at r = {m.x:.5f}"
      f"  (exact {4/(3*3**.5):.6f} at 1.5); rate at r=1.999: {f(1.999):.1f}, at 0.01: {f(.01):.0f}")
# rain: fall from rest far away, dr/dtau = -sqrt(2M/r)
v = -sp.sqrt(2*M/r); Hr = sp.diff(v, r); Hs = v/r
assert sp.simplify((Hr**2 + v*sp.diff(Hr, r)) - 2*M/r**3) == 0   # radial tide
assert sp.simplify((Hs**2 + v*sp.diff(Hs, r)) + M/r**3) == 0     # sideways tide
print("  rain at horizon: radial", Hr.subs(r, 2*M), " sideways", Hs.subs(r, 2*M))
# independent check: separate two rain clocks numerically
eps = 1e-6
s = solve_ivp(lambda t, y: -np.sqrt(2/y), (0, .5), [2, 2+eps], rtol=1e-12, atol=1e-14)
gap = (s.y[1, -1]-s.y[0, -1])/eps
print(f"  radial gap after 0.5M: {gap:.5f}; sqrt(r0/r) = {np.sqrt(2/s.y[0, -1]):.5f}")

print("B. Vaidya: shell of infalling light, M = 1, met by a rain observer")
win = quad(lambda x: 1/(np.sqrt(2/x)*(1+np.sqrt(2/x))), 0, 2)[0]
print(f"  advanced time from horizon to singularity {win:.5f} M; closed form {4*(5/6-np.log(2)):.5f}")
def run(dm, rc, width):
    """Geodesic with m(v) = 1 + dm*step. Returns jumps in sideways and radial rates, time left."""
    vd0 = 1/(1+np.sqrt(2/rc))
    vc = 20*width                       # pulse centre, observer starts at v = 0, r near rc
    r0 = rc + np.sqrt(2/rc)*vc/vd0
    vd0 = 1/(1+np.sqrt(2/r0))
    mf = lambda v: 1+dm*.5*(1+np.tanh((v-vc)/width))
    mv = lambda v: dm*.5/width/np.cosh(min(abs((v-vc)/width), 300))**2
    # y = v, vdot, r, rdot, J, Jdot  (J = radial gap)
    def rhs(t, y):
        V, vd, R, rd, J, Jd = y; mm = mf(V)
        vdd = -mm/R**2*vd**2
        F = 1-2*mm/R; Fr = 2*mm/R**2; Fv = -2*mv(V)/R
        # v-equation: d/dtau(-F vd + rd) = -Fv vd^2/2
        rdd = F*vdd + (Fv*vd+Fr*rd)*vd - Fv*vd**2/2
        return [vd, vdd, rd, rdd, Jd, 2*mm/R**3*J]
    y0 = [0, vd0, r0, -np.sqrt(2/r0), 1, np.sqrt(1/(2*r0**3))]
    ev = lambda t, y: y[2]-1e-4
    ev.terminal = True
    return solve_ivp(rhs, (0, 5), y0, events=ev, rtol=1e-10, atol=1e-12,
                     dense_output=True, max_step=2*width), vc
for dm in (0.01, 0.1):
    for rc in (2.0, 1.0):
        w = 2e-4
        a, vc = run(dm, rc, w); b, _ = run(0, rc, w)
        t1 = np.interp(vc+8*w, a.y[0], a.t)
        A, B = a.sol(t1), b.sol(t1)
        kick = A[3]/A[2]-B[3]/B[2]; jr = A[5]/A[4]-B[5]/B[4]
        pred = -dm/rc**2/(1+np.sqrt(2/rc))
        print(f"  dm={dm} r={rc}: sideways-rate kick {kick:.6f} (thin shell {pred:.6f}); "
              f"radial-rate change {jr:.1e}; life lost {b.t[-1]-a.t[-1]:.5f} of {b.t[-1]-t1:.4f}")

print("C. D84")
T, X, e = sp.symbols("T X e"); 
u_, v_ = sp.symbols("u v"); R = sp.Function("R")(u_, v_); S = sp.Function("s")(u_, v_)
th, ph = sp.symbols("theta phi")
x = [u_, v_, th, ph]
G = sp.Matrix([[0, -sp.exp(2*S), 0, 0], [-sp.exp(2*S), 0, 0, 0],
               [0, 0, R**2, 0], [0, 0, 0, R**2*sp.sin(th)**2]]); Gi = G.inv()
Ga = [[[sum(Gi[a, d]*(sp.diff(G[d, b], x[c])+sp.diff(G[d, c], x[b])-sp.diff(G[b, c], x[d]))
        for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
def ric(b, c):
    return sum(sp.diff(Ga[a][b][c], x[a])-sp.diff(Ga[a][b][a], x[c])
               + sum(Ga[a][a][d]*Ga[d][b][c]-Ga[a][c][d]*Ga[d][b][a] for d in range(4)) for a in range(4))
Ric = sp.Matrix(4, 4, lambda b, c: sp.simplify(ric(b, c)))
Rs = sp.simplify(sum(Gi[a, b]*Ric[a, b] for a in range(4) for b in range(4)))
Ein = (Ric - G*Rs/2)
h2 = -2*sp.exp(-2*S)                      # h^{uv} counted twice
box = h2*sp.diff(R, u_, v_); gr2 = h2*sp.diff(R, u_)*sp.diff(R, v_)
trT = h2*Ein[0, 1]/(8*sp.pi)              # h^{ab}T_ab = p_r - rho
assert sp.simplify(R*box + gr2 - 1 - 4*sp.pi*R**2*trT) == 0
print("  identity: (grad R)^2 = 1 - R^2[U + 4 pi (rho - p_r)] holds for every spherical metric")
# contracting flat universe with a massless scalar: two sphere centres on one radial line
N = (-T)**sp.Rational(1, 3)               # collapse, T < 0
def M2(R):                                # Hessian of R over R on h = -dT^2 + N^2 dX^2
    Nt = sp.diff(N, T)
    return [sp.simplify(q/R) for q in (sp.diff(R, T, 2), sp.diff(R, T, X)-Nt/N*sp.diff(R, X),
                                       sp.diff(R, X, 2)-N*Nt*sp.diff(R, T))]
R1, R2 = N*X, N*(X+3)
assert all(sp.simplify(a-b) == 0 for a, b in zip(M2(R1), M2(R2)))
out = [sp.N((sp.diff(q, T)+sp.diff(q, X)/N).subs({T: -1, X: 1})) for q in (R1, R2)]
print("  scalar collapse, same h, same M, same field: outgoing dR =", out, "-> untrapped / trapped")
# de Sitter: same h and M, spheres future trapped or past trapped at the same radial point
a = sp.symbols("a")
def dS(n):                                # R = n.Y on -Y0^2+Y1^2+Y2^2=1, H = 1
    Y = sp.Matrix([sp.sinh(T), sp.cosh(T)*sp.cos(X), sp.cosh(T)*sp.sin(X)])
    return sp.expand(-n[0]*Y[0]+n[1]*Y[1]+n[2]*Y[2])
for n0 in (1, -1):
    q = dS((n0, sp.sqrt(2), 0)); at = {T: 0, X: 0}
    print("  de Sitter R =", sp.N(q.subs(at)), " dR along both rays:",
          [sp.N((sp.diff(q, T)+s_*sp.diff(q, X)/sp.cosh(T)).subs(at)) for s_ in (1, -1)])
# One matter theory, both signs: a cloud of radial strings, rho = -p_r = a/(8 pi R^2), p_perp = 0
t, a_ = sp.symbols("t a")
for sign in (1, -1):
    Rc = 1 - v_/8 + sign*t*u_
    E1 = (Ein.subs(S, 0).doit().subs(R, Rc).doit()).applyfunc(sp.simplify)
    a_v = sp.simplify(E1[0, 1]*Rc**2)             # G_uv = 8 pi rho when g_uv = -1, p_r = -rho
    rest = [sp.simplify(E1[i, j]) for i in range(4) for j in range(i, 4) if (i, j) != (0, 1)]
    print("  string cloud: a =", a_v, " other Einstein components:", set(rest), " dR/du =", sign*t, " dR/dv = -1/8")
# Perfect fluid: rho - p_r follows from the matched data (l.n = -1)
rho, p, b = sp.symbols("rho p b", positive=True)
Tl, Tn, Tln = (rho+p)/(2*b**2), (rho+p)*b**2/2, (rho+p)/2 - p
assert sp.simplify(2*Tln - (2*sp.sqrt(Tl*Tn) - 2*p)) == 0
print("  perfect fluid: rho - p = 2 sqrt(T_ll T_nn) - 2p, all matched")
