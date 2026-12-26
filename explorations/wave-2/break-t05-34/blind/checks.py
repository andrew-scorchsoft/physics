"""Independent checks for REPORT.md. Runs in under a minute; needs numpy, sympy.

A  invariant Hermitian forms on conserved stress tensors at a spacelike momentum
B  the spin (transverse vector) mode: how small can the invariant D be made by
   choosing what the source does after the record is finished?
C  a covariant, non-linear, trace-only metric whose static field is linearised
   Schwarzschild
D  sign of the DeWitt form for "spin up minus spin down"
"""
import numpy as np, sympy as sp

print("A. forms on Sym^2 of k-perp, signature (-,+,+), invariant under SO(2,1)")
eta = sp.diag(-1, 1, 1)
gens = [sp.Matrix([[0,1,0],[1,0,0],[0,0,0]]), sp.Matrix([[0,0,1],[0,0,0],[1,0,0]]),
        sp.Matrix([[0,0,0],[0,0,1],[0,-1,0]])]
idx = [(i, j) for i in range(3) for j in range(i, 3)]
def unit(a):
    m = sp.zeros(3); i, j = idx[a]; m[i, j] = m[j, i] = 1; return m
def rep(G):
    R = sp.zeros(6)
    for a in range(6):
        X = G*unit(a) + unit(a)*G.T
        for b, (i, j) in enumerate(idx): R[b, a] = X[i, j]
    return R
s = sp.symbols('s0:21'); Q = sp.zeros(6); c = 0
for i in range(6):
    for j in range(i, 6): Q[i, j] = Q[j, i] = s[c]; c += 1
eqs = [e for G in gens for e in list(rep(G).T*Q + Q*rep(G))]
sol = sp.solve(eqs, s, dict=True)[0]; Qs = Q.subs(sol)
free = sorted(Qs.free_symbols, key=str)
tr = sp.Matrix([eta[i, j] for (i, j) in idx]); trtr = tr*tr.T
print("   number of independent invariant forms:", len(free))
light = sp.Matrix([1, 1, 0]); ll = light*light.T; v = sp.Matrix([ll[i, j] for i, j in idx])
print("   value of every invariant form on a null beam l l:", sp.simplify((v.T*Qs*v)[0]))
span = sp.Matrix([[ (l*l.T)[i, j] for i, j in idx] for l in
        [sp.Matrix(x) for x in [(1,1,0),(1,-1,0),(1,0,1),(1,0,-1),(5,3,4),(5,4,3)]]])
print("   rank of span of null beams:", span.rank(), " all traceless:", (span*tr).T)
kill = sp.solve(list(Qs*v), free, dict=True)[0]
print("   what is left once null beams are in the radical is a multiple of trace x trace:",
      sp.Matrix.hstack(Qs.subs(kill).reshape(36, 1).subs({x: 1 for x in free}), trtr.reshape(36, 1)).rank() == 1)

print("B1. spin mode, T^{0x}=q(t)cos(kz), k=1. q rises smoothly to 1 on -6<t<0; q on 0<t<L is ours to choose")
def run(L, h, kind):
    t = np.arange(-6, L + h/2, h); n = len(t)
    past = t <= 1e-12
    q0 = np.where(past, 0.5*(1 - np.cos(np.pi*np.clip((t+6)/3, 0, 1))), 0.0)
    S = np.diag(np.full(n, 2/h)) + np.diag(np.full(n-1, -1/h), 1) + np.diag(np.full(n-1, -1/h), -1)
    M = np.diag(np.full(n, 2*h/3)) + np.diag(np.full(n-1, h/6), 1) + np.diag(np.full(n-1, h/6), -1)
    if kind == "invariant":            # weight (w^2-1)_+ : finite, positive, boost invariant
        x, w = np.polynomial.legendre.leggauss(400)
        W = w*(1-x**2)*(h*np.sinc(x*h/(2*np.pi))**2)**2/(2*np.pi)
        ph = np.outer(t, x); C, Sn = np.cos(ph), np.sin(ph)
        G = S - M + (C*W) @ C.T + (Sn*W) @ Sn.T
    else: G = S + M                    # preferred frame: |T^{0i}|^2+|T^{ij}|^2
    p = np.where(past)[0]; f = np.where(~past)[0][:-1]
    b = G[np.ix_(f, p)] @ q0[p]
    y = np.linalg.lstsq(G[np.ix_(f, f)], -b, rcond=1e-14)[0]
    return q0[p] @ G[np.ix_(p, p)] @ q0[p] + 2*b @ y + y @ G[np.ix_(f, f)] @ y
for h in (0.1, 0.05):
    for L in (1, 2, 4, 8, 16):
        print(f"   step={h:4} L={L:2}  min D invariant={run(L, h, 'invariant'):.4f}   min D preferred frame={run(L, h, 'frame'):.4f}")

print("B2. same minimisation in 80-digit arithmetic (Cholesky); past rise takes 1 unit of time, past fixed, L=20")
import mpmath as mp
mp.mp.dps = 80
def nodes(n):
    X, W = [], []
    for a in np.polynomial.legendre.leggauss(n)[0]:
        z = mp.mpf(float(a))
        for _ in range(4):
            p0, p1 = mp.mpf(1), z
            for k in range(2, n+1): p0, p1 = p1, ((2*k-1)*z*p1-(k-1)*p0)/k
            dp = n*(z*p1-p0)/(z*z-1); z -= p1/dp
        X.append(z); W.append(2/((1-z*z)*dp*dp))
    return X, W
XN, WN = nodes(90)
def gram(t):
    n = len(t); H = [t[i+1]-t[i] for i in range(n-1)]; S = [[mp.mpf(0)]*n for _ in range(n)]
    for i, h in enumerate(H):
        S[i][i] += 1/h-h/3; S[i+1][i+1] += 1/h-h/3; S[i][i+1] += -1/h-h/6; S[i+1][i] = S[i][i+1]
    A = []
    for x, w in zip(XN, WN):
        E = [mp.expj(x*a) for a in t]; sl = [(E[i+1]-E[i])/H[i] for i in range(n-1)]
        c = mp.sqrt(w*(1-x*x)/(2*mp.pi))/(x*x)
        v = [c*((sl[i] if i < n-1 else 0)-(sl[i-1] if i > 0 else 0)) for i in range(n)]
        A.append([z.real for z in v]); A.append([z.imag for z in v])
    At = list(zip(*A))
    for i in range(n):
        for j in range(i, n): S[i][j] += mp.fdot(At[i], At[j]); S[j][i] = S[i][j]
    return S
def minD(tau, hu, L):
    past = [-mp.mpf(tau)*i/(10*tau) for i in range(10*tau, -1, -1)]
    t = past + [mp.mpf(hu)*k for k in range(1, int(round(L/float(hu)))+1)]; G = gram(t); P = len(past)
    q = [(1-mp.cos(mp.pi*min(mp.mpf(1), 2*(a+tau)/tau)))/2 for a in past]; F = range(P, len(t)-1)
    b = [-mp.fsum(q[i]*G[i][f] for i in range(1, P)) for f in F]
    D = mp.fsum(q[i]*q[j]*G[i][j] for i in range(1, P) for j in range(1, P)); Lm, y = [], []
    for a in range(len(F)):
        r = []
        for c in range(a): r.append((G[F[a]][F[c]]-mp.fdot(r, Lm[c][:c]))/Lm[c][c])
        r.append(mp.sqrt(G[F[a]][F[a]]-mp.fdot(r, r))); Lm.append(r); y.append((b[a]-mp.fdot(r[:a], y))/r[a])
    return mp.nstr(D-mp.fdot(y, y), 5)
for hu in ("0.4", "0.2", "0.1"): print(f"   future step {hu}: min D invariant = {minD(2, mp.mpf(hu), 20)}")

print("B3. no clever future: spin up smoothly over time tau, hold for 10 tau, spin down (units: 1/k)")
w = np.linspace(1e-6, 60, 2_000_001); dw = w[1]-w[0]
for tau in (1, 2, 4, 8):
    q2 = 4*np.sin(5*tau*w)**2/w**2*np.exp(-(w*tau)**2/2)
    print(f"   tau={tau}  D invariant={np.sum(np.clip(w**2-1, 0, None)*q2)*dw/np.pi:.2e}   D preferred frame={np.sum((1+w**2)*q2)*dw/np.pi:.1f}")

print("C. h = -2 f eta + 4 f df df/(df.df), f=M/r, against linearised Schwarzschild")
T, X, Y, Z, Ms = sp.symbols('t x y z M', positive=True); co = [T, X, Y, Z]; e4 = sp.diag(-1, 1, 1, 1)
r = sp.sqrt(X**2+Y**2+Z**2); f = Ms/r; d = [sp.diff(f, q) for q in co]
n2 = sp.simplify(sum(e4[i, i]*d[i]**2 for i in range(4)))
H = sp.Matrix(4, 4, lambda m, n: -2*f*e4[m, n] + 4*f*d[m]*d[n]/n2)
GR = sp.diag(*[2*Ms/r]*4)
E = H - GR
def riem(h, a, b, c, g): return (sp.diff(h[a, g], co[b], co[c]) + sp.diff(h[b, c], co[a], co[g])
                               - sp.diff(h[a, c], co[b], co[g]) - sp.diff(h[b, g], co[a], co[c]))/2
pt = {X: sp.Rational(3, 7), Y: sp.Rational(5, 3), Z: sp.Rational(-2, 5), Ms: 1}
prs = [(a, b) for a in range(4) for b in range(a+1, 4)]
print("   largest |linearised Riemann(h - GR)| at a test point:",
      max(abs(sp.N(riem(E, a, b, c, g).subs(pt), 30)) for a, b in prs for c, g in prs))
print("   scale of Riemann(GR) there:", max(abs(float(riem(GR, a, b, c, g).subs(pt))) for a, b in prs for c, g in prs))

print("D. steady axisymmetric body, difference between spin +J and -J: only T^{0i} differs")
j, a, b = sp.symbols('j alpha beta', positive=True)
Dl = sp.zeros(4); Dl[0, 2] = Dl[2, 0] = 2*j
low = e4*Dl*e4; print("   alpha T.T - beta (trace)^2 =", sp.simplify(a*sum(Dl[m, n]*low[m, n] for m in range(4) for n in range(4)) - b*(e4*Dl).trace()**2))
