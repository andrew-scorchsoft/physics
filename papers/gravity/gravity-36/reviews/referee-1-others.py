"""Low modes on the other symmetric spaces and along the flag curve, with the same own code as referee-1-spectrum.py. numpy only.
Usage: python3 referee-1-others.py"""
import numpy as np
import importlib.util, os
_s = importlib.util.spec_from_file_location("spec", os.path.join(os.path.dirname(os.path.abspath(__file__)), "referee-1-spectrum.py"))
_m = importlib.util.module_from_spec(_s); _s.loader.exec_module(_m); globals().update({k: v for k, v in vars(_m).items() if not k.startswith("_")})

def struct(g):                                                    # real matrices or complex, orthonormal up to one scale
    n2 = np.trace(g[0]@g[0].conj().T).real
    return np.array([[[np.trace((X@Y - Y@X)@Z.conj().T).real/n2 for Z in g] for Y in g] for X in g])
def rank2(T, sign, lo, hi):                                       # eigenspace of the Casimir on the (anti)symmetric square
    d = len(T[0]); I = np.eye(d); T2 = [np.kron(t, I) + np.kron(I, t) for t in T]
    S = np.eye(d*d).reshape(d, d, d, d).transpose(1, 0, 2, 3).reshape(d*d, d*d); cas = -sum(t@t for t in T2)
    w, v = np.linalg.eigh(cas + 1000*(np.eye(d*d) - sign*S)); k = (w > lo) & (w < hi); v = v[:, k]
    return [v.conj().T@t@v for t in T2]
low = lambda s: modes(s)[:2]

print("== Flag curve")
us = np.concatenate([np.linspace(8, 36-4*31**.5, 25), np.geomspace(36+4*31**.5, 5000, 40)])
m8 = []; m1 = []
for u in us:
    A = shape(u); f = fluxes(A)[0]; m8.append(spectrum(A, f, "8")[0]); m1.append(spectrum(A, f, "1")[0])
m8 = np.array(m8); m1 = np.array(m1); print("highest value of the lowest mode in the 8:", m8.max(), "at u =", us[m8.argmax()])
g = np.linspace(9.4, 9.8, 41); v = [spectrum(shape(q), fluxes(shape(q))[0], "8")[0] for q in g]; q = g[int(np.argmax(v))]; a = shape(q)
print("refined: %.5f at u = %.3f, (s1, s2) = (%.4f, %.4f)" % (max(v), q, a[2]/a[0], a[2]/a[1]))
b = m1 < -4 - 1e-9; print("uniform modes break the bound for u in", [round(float(x), 2) for x in us[b]])
def edge(a, b):
    g = lambda u: spectrum(shape(u), fluxes(shape(u))[0], "1")[0] + 4
    for _ in range(40):
        c = (a+b)/2; a, b = (c, b) if g(a)*g(c) > 0 else (a, c)
    return round(float(a), 3)
print("edges of those ranges:", edge(9.4, 9.95), edge(60, 66), edge(145, 300)); second = [float(np.sum(spectrum(shape(u), fluxes(shape(u))[0], "8") < -4)) for u in us[::6]]; print("number of modes of the 8 below -4 at sample points:", second)

print("== Products of two-spheres (radius from the Einstein equation), fluxes w = (w1, w2, w3) in an orthonormal frame")
su2 = [np.array([[0, 1], [-1, 0]], complex), np.array([[0, 1j], [1j, 0]]), np.array([[1j, 0], [0, -1j]])]; c2 = struct(su2)
def spin(l):                                                      # spin l, matching [X, Y] = c2 Z
    m = np.arange(-l, l+1); Jp = np.diag(np.sqrt(l*(l+1) - m[:-1]*(m[:-1]+1)), -1); S = [-1j*(Jp+Jp.T)/2, -1j*(Jp-Jp.T)/2j, -1j*np.diag(m).astype(complex)]
    k = c2[0, 1, 2]; S = [k*x for x in S]; assert abs(S[0]@S[1]-S[1]@S[0]-k*S[2]).max() < 1e-12; return S
adj = spin(1)
def spheres(w, reps, mom=None):                                   # reps: spin for each factor; a torus factor has mom
    w = np.array(w, float); k = 2 if mom is not None else 3; ric = w@w/3 - w**2/2
    C = np.zeros((6+k,)*3); idx = [[2*i, 2*i+1, 6+i] for i in range(k)]
    for i in range(k): C[np.ix_(idx[i], idx[i], idx[i])] = c2
    dims = [2*r+1 for r in reps]; rho = [None]*(6+k)
    for i in range(k):
        for a in range(3):
            m = np.eye(1)
            for j in range(k): m = np.kron(m, spin(reps[j])[a] if j == i else np.eye(dims[j]))
            rho[idx[i][a]] = m.astype(complex)
    if mom is not None:
        for a in range(2): rho[4+a] = 1j*mom[a]*np.eye(int(np.prod(dims)), dtype=complex)
    # c2[0,1,2]^2 / A is the curvature: Ric = c2_012 * c2_201 / A
    K = abs(c2[0, 1, 2]*c2[2, 0, 1]); A = [K/r if r > 1e-12 else 1. for r in ric for _ in (0, 1)]
    s = Space(C, rho, A, planes(w)); assert einstein_gap(s) < 1e-10, einstein_gap(s); return s
print("equal: singlet", low(spheres([1, 1, 1], [0, 0, 0])), " (3,1,1)", low(spheres([1, 1, 1], [1, 0, 0])), " 12-4 sqrt17 =", 12-4*17**.5)
rng = np.random.default_rng(3); worst = -99
for t in range(40):
    w = rng.uniform(.0, 1, 3); w[0] = 1
    if min(w@w/3 - w**2/2) < 1e-3: continue
    worst = max(worst, min(low(spheres(w, r))[0] for r in ([0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [2, 0, 0], [0, 2, 0], [0, 0, 2], [3, 0, 0], [0, 3, 0], [0, 0, 3])))
print("unequal, random ratios: highest value of the lowest mode found", worst)
for w in ([1, 1, 1.5], [1, 1, 1.9], [1, 1, 1.99], [1, 1.02, 1.9], [1, 1, .5]):
    v = {r: round(float(low(spheres(w, r))[0]), 5) for r in list(it.product((0, 1), repeat=3)) + [(0, 0, j) for j in range(2, 9)]}; k = min(v, key=v.get); print("  w =", w, "lowest mode found:", v[k], "in", k, "| singlet", v[(0, 0, 0)])
print("== S2 x S2 x T2")
for w1, w2 in ((1, 1), (1, .6), (1, .2), (1, .95)):
    wT = (2*(w1**2+w2**2))**.5; ric = (w1**2+w2**2) - w1**2/2; print("  w = (%g, %g): uniform" % (w1, w2), low(spheres([w1, w2, wT], [0, 0], (0, 0))), "(3,1)", low(spheres([w1, w2, wT], [1, 0], (0, 0))), "(1,3)", low(spheres([w1, w2, wT], [0, 1], (0, 0))), "(3,3)", low(spheres([w1, w2, wT], [1, 1], (0, 0))))
    if w1 == w2: print("    momentum k r / sqrt2 -> lowest uniform mode:", [(z, round(float(low(spheres([1, 1, 2], [0, 0], (z*(2*ric)**.5, 0)))[0]), 5)) for z in (.1, .5, .9, 1, 1.1, 1.5)], " (r = radius of the spheres)")
print("== CP2 x S2 and CP2 x T2")
s2 = pair(0, 1) + pair(1, 2) + pair(2, 0) + car
u2 = [s2[i] for i in (2, 3, 4, 5, 0, 1, 6, 7)]; c3 = struct(u2)   # m = planes (12),(20); L = u(2)
ad3 = [c3[a].T.astype(complex) for a in range(8)]
def cp2(w, wT, r3, r2, mom=None):
    n = 6 + 4 + (0 if mom is not None else 1); C = np.zeros((n,)*3); i3 = [0, 1, 2, 3, 6, 7, 8, 9]; C[np.ix_(i3, i3, i3)] = c3
    R3 = ad3 if r3 else [np.zeros((1, 1), complex)]*8; R2 = adj if r2 else [np.zeros((1, 1), complex)]*3; d3, d2 = len(R3[0]), len(R2[0]); rho = [None]*n
    for a, i in enumerate(i3): rho[i] = np.kron(R3[a], np.eye(d2))
    tot = 2*w*w + wT*wT; K3 = tot/3 - w*w/2; K2 = tot/3 - wT*wT/2
    if mom is None:
        i2 = [4, 5, 10]; C[np.ix_(i2, i2, i2)] = c2
        for a, i in enumerate(i2): rho[i] = np.kron(np.eye(d3), R2[a]).astype(complex)
    else:
        for a in range(2): rho[4+a] = 1j*mom[a]*np.eye(d3, dtype=complex)
    best = None
    for sg in (1, -1):                                            # relative orientation of the two planes in the Kaehler form
        J = planes([w, sg*w, wT]); A = np.array([1.]*4 + [abs(c2[0, 1, 2]*c2[2, 0, 1])/K2 if mom is None else 1.]*2)
        R = ricci(Space(C, [np.zeros((1, 1))]*n, A, J))[0, 0]; A[:4] = R/K3
        s = Space(C, rho, A, J); t = Space(C, [np.zeros((1, 1), complex)]*n, A, J); inv = max(abs(J@t.adH[h] + t.adH[h].T@J).max() for h in range(t.nh))
        if inv < 1e-10: best = s
    assert einstein_gap(best) < 1e-9; return best
for x in (1, .5, .8, 1.3, 1.6, 1.9): print("  CP2xS2 flux ratio %.1f:" % x, "singlet", low(cp2(1, x, 0, 0)), "(8,1)", low(cp2(1, x, 1, 0)), "(1,3)", low(cp2(1, x, 0, 1)))
print("  CP2xT2: singlet", low(cp2(1, 2, 0, 0, (0, 0))), "8:", modes(cp2(1, 2, 1, 0, (0, 0)))[:4], " 8 with momentum:", low(cp2(1, 2, 1, 0, (.3, .1))), "singlet with momentum:", low(cp2(1, 2, 0, 0, (.3, .1))))
print("== SO(5) spaces")
def L(i, j): m = np.zeros((5, 5)); m[i, j] = 1; m[j, i] = -1; return m
q = [L(0, 3), L(0, 4), L(1, 3), L(1, 4), L(2, 3), L(2, 4), L(0, 1), L(1, 2), L(0, 2), L(3, 4)]
s = Space(struct(q), [x.astype(complex) for x in q], [1]*6, planes([1, 1, 1])); s = Space(struct(q), [x.astype(complex) for x in q], [np.real(ricci(s)[0, 0])/.5]*6, planes([1, 1, 1]))
print("  quadric: Einstein gap %.1e, 5:" % einstein_gap(s), low(s), " 28/3 - 4 sqrt(35/3) =", 28/3 - 4*(35/3)**.5)
h = 2**-.5; sd = lambda e: [h*(L(0, 1) + e*L(2, 3)), h*(L(0, 2) - e*L(1, 3)), h*(L(0, 3) + e*L(1, 2))]
P, M_ = sd(1), sd(-1); g5 = [L(0, 4), L(1, 4), L(2, 4), L(3, 4), P[1], P[2], P[0]] + M_
Cc = struct(g5); r14 = rank2([x.astype(complex) for x in g5], 1, 1e-6, 500); triv = [np.zeros((1, 1), complex)]*10
def cp3(sz, sg, rho):
    A = np.array([1, 1, 1, 1, sz, sz], float)
    # closed invariant two-form a(l01 + l23) + b l45: fix b/a by d w = 0
    def dw(b):
        s = Space(Cc, triv, A, planes([1, 1, 0])); w = planes([1, 1, b/sz])[None, ..., None].astype(complex); n = s.nab(w)
        return (n + np.moveaxis(n, 1, 3) + np.moveaxis(np.moveaxis(n, 1, 3), 1, 3)).ravel()
    d0, d1 = dw(0.), dw(1.); b = -(np.vdot(d1-d0, d0)/np.vdot(d1-d0, d1-d0)).real; assert abs(dw(b)).max() < 1e-10
    J = planes([1, 1, b/sz]); R = np.diag(ricci(Space(Cc, triv, A, J))).real; tot = 2 + (b/sz)**2; c = R.sum()/tot
    return Space(Cc, rho, A, J*c**.5)
grid = np.linspace(.2, 6, 5801); gap = np.array([einstein_gap(cp3(z, 1, triv)) for z in grid[::20]])
near = [round(float(grid[::20][i]), 3) for i in range(1, len(gap)-1) if gap[i] < gap[i-1] and gap[i] < gap[i+1]]; print("  CP3, fibre size where the Einstein equations are closest to solved:", near)
for z in (2, 4):
    if einstein_gap(cp3(z, 1, triv)) < 1e-9: print("  CP3 size %g solves them. 1:" % z, low(cp3(z, 1, triv)), "14:", low(cp3(z, 1, r14)), "dim", len(r14[0]))
