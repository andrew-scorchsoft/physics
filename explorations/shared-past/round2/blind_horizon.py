"""Zero-frequency noise at a static lab outside a black hole (Unruh state) and at
an accelerated lab in the Minkowski vacuum.  Companion to BLIND-HORIZON.md.

Run:  OPENBLAS_NUM_THREADS=1 python blind_horizon.py      (about a minute)
Units M = G = hbar = c = 1 in the code; Maxwell action -F^2/4 (E = q/4 pi r^2).
All ratios are S(black hole)/S(accelerated lab) per unit proper time at equal
proper acceleration a = 1/(r^2 sqrt f).
"""
import math
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

mp.mp.dps = 30
PI = math.pi
RADII = [2.2, 3.0, 4.0, 6.0, 20.0]
REF = {  # accelerated lab, divided by the power of a (checked in part A)
    "phi": 1/(4*PI**2), "E": 1/(6*PI**2),
    "Tzz": 32/(15*PI), "Tzx": 8/(5*PI), "Txy": 8/(5*PI)}


# --- closed forms for the ratios -------------------------------------------
def closed(name, r):
    """T_* are the electric tidal components, n = axis along the acceleration"""
    r = mp.mpf(r); x = r - 1; f = 1 - 2/r; ell = -mp.log(f)
    if name in ("phi", "E_tan", "T_nA", "T_TF", "J", "E_r-phi/r"):
        return mp.mpf(1)
    if name == "E_r":
        return 1 + 3*r*f - 1.5*r**2*f**2*ell
    if name == "T_rr":      # Regge-Wheeler gauge; also magnetic rr component
        return (-7.5*x**3 + 60*x**2 - 137.5*x + 176 - 180/(x+1)
                + 3.75*(x-5)*(x-1)**3*ell)
    if name == "T_rA":      # Regge-Wheeler gauge and axis
        return (-11.25*x**3 + 41.25*x - 29
                + 5.625*(x-1)**2*(x**2+2*x-1)*ell)
    if name == "T_rr|N":    # lab moved so that its redshift is unchanged
        return (22.5*x**4 - 52.5*x**3 + 22.5*x**2 + 27.5*x - 19
                - 3.75*(x-1)**3*(x+1)*(3*x-1)*ell)
    if name == "T_rr|a":    # lab moved so that its acceleration is unchanged
        y = 2*x - 1
        return (mp.mpf(15)/16*x**3 + mp.mpf(15)/16*x**2 - mp.mpf(115)/64*x
                + mp.mpf(7)/32 + 315/(128*y) - 225/(128*y**2)
                - 15*(x-1)**3*(x+1)**3/(8*y**2)*ell)
    raise KeyError(name)


# --- part A: accelerated lab, from the two-point functions directly ---------
def part_A():
    print("A. Accelerated lab, a=1: contour-shifted proper-time integrals")
    X = sp.symbols("X0:4")
    s2 = -X[0]**2 + X[1]**2 + X[2]**2 + X[3]**2
    D = 1/(4*sp.pi**2*s2)
    cache = {}

    def der(idx):
        idx = tuple(sorted(idx))
        if idx not in cache:
            e = D
            for i in idx:
                e = sp.diff(e, X[i])
            cache[idx] = sp.lambdify(X, e, "numpy")
        return cache[idx]
    eta = np.diag([-1., 1, 1, 1])
    h = 0.05; us = np.arange(-20, 20 + h/2, h)
    tot = dict(phi=0, Ez=0, Ex=0, Tzz=0, Tzx=0, Txy=0, Txx_yy=0)
    for u in us:
        t = (u - 1j*PI)/2
        # both points on x=(sinh,0,0,cosh); separation and frames
        pos = lambda q: np.array([np.sinh(q), 0, 0, np.cosh(q)])
        U = lambda q: np.array([np.cosh(q), 0, 0, np.sinh(q)])
        Z = lambda q: np.array([np.sinh(q), 0, 0, np.cosh(q)])
        XX = np.array([0, 1, 0, 0]); YY = np.array([0, 0, 1, 0])
        d = pos(t) - pos(-t)
        T0 = der(())(*d)
        T2 = np.zeros((4, 4), complex); T4 = np.zeros((4,)*4, complex)
        for a in range(4):
            for b in range(a, 4):
                T2[a, b] = T2[b, a] = der((a, b))(*d)
        for i in np.ndindex(4, 4, 4, 4):
            T4[i] = der(i)(*d)
        tot["phi"] += h*T0
        # <F_ab F_cd'>, <A_a A_b'> = eta_ab D, d/dx' = -d/dx
        F = -(np.einsum("ac,bd->abcd", T2, eta) - np.einsum("ad,bc->abcd", T2, eta)
              - np.einsum("bc,ad->abcd", T2, eta) + np.einsum("bd,ac->abcd", T2, eta))
        e2 = lambda V, W: np.einsum("abcd,a,b,c,d", F, V(t), U(t), V(-t), U(-t))
        tot["Ez"] += h*e2(Z, Z)
        cx = lambda q: XX
        tot["Ex"] += h*e2(cx, cx)
        # <h_ab h_cd'> = 16 pi (eta eta + eta eta - eta eta) D ; tidal tensor
        P = 16*PI*(np.einsum("ac,bd->abcd", eta, eta) + np.einsum("ad,bc->abcd", eta, eta)
                   - np.einsum("ab,cd->abcd", eta, eta))

        def curv(U1, A1, B1):
            """list of (coefficient, derivative pair, h pair) for R_{u A u B}"""
            return [(.5, (A1, U1), (U1, B1)), (.5, (U1, B1), (A1, U1)),
                    (-.5, (U1, U1), (A1, B1)), (-.5, (A1, B1), (U1, U1))]

        def tid(A, B, C, E_):
            s = 0
            for c1, dd, hh in curv(U(t), A(t), B(t)):
                for c2, ee, kk in curv(U(-t), C(-t), E_(-t)):
                    s += c1*c2*np.einsum("abcd,a,b,c,d", T4, *dd, *ee) \
                        * np.einsum("abcd,a,b,c,d", P, *hh, *kk)
            return s
        cy = lambda q: YY
        tot["Tzz"] += h*tid(Z, Z, Z, Z)
        tot["Tzx"] += h*tid(Z, cx, Z, cx)
        tot["Txy"] += h*tid(cx, cy, cx, cy)
        tot["Txx_yy"] += h*(tid(cx, cx, cx, cx) + tid(cy, cy, cy, cy)
                            - tid(cx, cx, cy, cy) - tid(cy, cy, cx, cx))/4
    ref = dict(phi="phi", Ez="E", Ex="E", Tzz="Tzz", Tzx="Tzx", Txy="Txy", Txx_yy="Txy")
    for k, v in tot.items():
        print(f"   {k:7s} {v.real:.10f}  closed {REF[ref[k]]:.10f}  imag {abs(v.imag):.0e}")


# --- static mode functions ---------------------------------------------------
def Q01(l, x):
    """Legendre Q_l and its derivative, x>1 (l may be non-integer)."""
    x = mp.mpf(x)

    def q(n):
        n = mp.mpf(n)
        return (mp.sqrt(mp.pi)*mp.gamma(n+1)/mp.gamma(n+1.5)/(2*x)**(n+1)
                * mp.hyp2f1((n+1)/2, (n+2)/2, n+1.5, 1/x**2))
    a, b = q(l), q(l+1)
    return a, (l+1)*(b - x*a)/(x**2-1)


def polar(L, x, q0, q1):
    """H, H', H'', K, K' for H=(x^2-1)Q'', K=H+2Q' given Q=q0, Q'=q1."""
    D = x**2-1
    q2 = (L*q0-2*x*q1)/D
    q3 = ((L-2)*q1-4*x*q2)/D
    q4 = ((L-6)*q2-6*x*q3)/D
    H = D*q2; H1 = 2*x*q2+D*q3; H2 = 2*q2+4*x*q3+D*q4
    return H, H1, H2, H+2*q1, H1+2*q2


def tidal(L, r, q0, q1):
    x = r-1; f = 1-2/r; f1 = 2/r**2; f2 = -4/r**3
    H, H1, H2, K, K1 = polar(L, x, q0, q1)
    rr = -(f*H2+2*f1*H1+f2*H)/2
    rA = -(mp.sqrt(f)/(2*r))*(H1+(f1/f-1/r)*H)
    nA = rA - 3*mp.sqrt(f)/(2*r**2)*H
    TF = -H/(2*r**2)
    N = rr+3*f/r**2*H
    da = -H/2-H1*f/f1
    acc = rr-da/(-2/r-1/(r**2*f))*6/r**4
    dN = -H/2                                   # delta N/N, N^2 = -g_tt
    # J = T_nn + 4|DN|^2/(1-N^2), zero on the background; varied from its definition
    J = rr+2/r**3*(2*da+2*dN*(1+f/(1-f)))
    return dict(T_rr=rr, T_rA=rA, T_nA=nA, T_TF=TF, J=J, **{"T_rr|N": N, "T_rr|a": acc})


def zm(L, r, q0, q1):
    """Zerilli-Moncrief function of the static polar solution."""
    x = r-1; f = 1-2/r
    H, H1, H2, K, K1 = polar(L, x, q0, q1)
    return 2*r/L*(K+2*f/(L-2+6/r)*(H-r*K1))


GW = dict(T_rr=lambda L: 1, T_rA=lambda L: L/2, T_nA=lambda L: L/2,
          T_TF=lambda L: L*(L-2)/8, J=lambda L: 1)
GW["T_rr|N"] = GW["T_rr|a"] = GW["T_rr"]
GREF = dict(T_rr="Tzz", T_rA="Tzx", T_nA="Tzx", T_TF="Txy", J="Tzz")
GREF["T_rr|N"] = GREF["T_rr|a"] = "Tzz"


def finish(r, acc):
    """turn sums of (2l+1)|amplitude|^2/w^2 into ratios"""
    f = 1-2/r; a = 1/(r**2*math.sqrt(f)); T = 1/(8*PI)
    out = {}
    for k, v in acc.items():
        S = math.sqrt(f)*T/2/(4*PI)*float(v)
        if k == "phi": ref = REF["phi"]*a
        elif k[0] == "E": ref = REF["E"]*a**3
        else: ref = REF[GREF.get(k, "Tzz")]*a**5
        out[k] = S/ref
    return out


def static_sum(r, lmax=60):
    rr = mp.mpf(r); x = rr-1; f = 1-2/rr
    acc = {}
    add = lambda k, v: acc.__setitem__(k, acc.get(k, 0)+v)
    for l in range(lmax+1):
        L = l*(l+1); w = 2*l+1; q0, q1 = Q01(l, x)
        add("phi", w*16*q0**2)
        if l >= 1:
            u = rr*q0-(x**2-1)*q1/L
            add("E_r", w*L*16*u**2/rr**4)
            add("E_tan", w*16*((x-1)*q1)**2/(2*rr**2*f))
            # potential phi = -(x-1)Q'/sqrt(L), E_r = -d phi/dr = sqrt(L) u/r^2
            add("E_r-phi/r", w*16*(mp.sqrt(L)*u/rr**2+(x-1)*q1/mp.sqrt(L)/rr)**2)
        if l >= 2:
            Lam = L*(L-2)
            for k, v in tidal(L, rr, q0, q1).items():
                add(k, w*GW[k](L)*256*PI/Lam*v**2)
            p2p = (x**2-1)*(L*q0-2*x*q1)   # Delta^2 Q''
            u = rr*q0-4*(x**2-1)*q1/L+6*p2p/(rr*Lam)
            add("B_rr", w*4*PI*Lam*16*u**2/rr**6)
    return finish(r, acc)


# --- route 2: radial equations at small frequency, no static input ------------
def up_modes(kind, ls, w, radii):
    ls = np.array(ls, float); L = ls*(ls+1)

    def V(r):
        f = 1-2/r
        if kind == "Z":
            n = (ls-1)*(ls+2)/2
            return 2*f*(n**2*(n+1)*r**3+3*n**2*r**2+9*n*r+9)/(r**3*(n*r+3)**2)
        return f*(L/r**2+2*(1-kind**2)/r**3)
    r0 = 1000/w
    p = np.sqrt(w**2-V(r0)+0j); h = r0*1e-4
    dp = (np.sqrt(w**2-V(r0+h)+0j)-np.sqrt(w**2-V(r0-h)+0j))/(2*h)*(1-2/r0)
    y0 = np.concatenate([1+0*p, 1j*p-dp/(2*p)])
    n = len(ls)

    def rhs(y, u):
        r = 2+math.exp(y)
        return np.concatenate([r*u[n:], r*(V(r)-w**2)*u[:n]])
    yh = math.log(1e-9)
    te = [math.log(r-2) for r in sorted(radii, reverse=True)]+[yh]
    s = solve_ivp(rhs, (math.log(r0-2), yh), y0, t_eval=te, method="DOP853",
                  rtol=1e-9, atol=1e-200)
    psi, dpsi = s.y[:n], s.y[n:]
    A = abs(psi[:, -1]+dpsi[:, -1]/(1j*w))/2       # outgoing part at the horizon
    trans = 1/A**2
    return ({r: (psi[:, i]/A, dpsi[:, i]/A) for i, r in
             enumerate(sorted(radii, reverse=True))}, trans)


def dynamic_sum(w=5e-4, lmax=26):
    ls = list(range(lmax+1))
    s0, G0 = up_modes(0, ls, w, RADII)
    s1, G1 = up_modes(1, ls[1:], w, RADII)
    s2, G2 = up_modes(2, ls[2:], w, RADII)
    sZ, GZ = up_modes("Z", ls[2:], w, RADII)
    res = {}
    for r in RADII:
        f = 1-2/r; acc = {}
        add = lambda k, v: acc.__setitem__(k, acc.get(k, 0)+v/w**2)
        for l in ls:
            L = l*(l+1); g = 2*l+1
            add("phi", g*abs(s0[r][0][l])**2/r**2)
            if l >= 1:
                p, d = (z[l-1] for z in s1[r])
                add("E_r", g*L*abs(p)**2/r**4)
                add("E_tan", g*abs(d)**2/(2*r**2*f))
                add("E_r-phi/r", g*abs(math.sqrt(L)*p/r**2+d/math.sqrt(L)/r)**2)
            if l >= 2:
                Lam = L*(L-2)
                add("B_rr", g*4*PI*Lam*abs(s2[r][0][l-2])**2/r**6)
                p, d = (z[l-2]*math.sqrt(64*PI/Lam) for z in sZ[r])
                # invert (Psi, dPsi/dr) for (Q, Q') amplitudes, l by l
                R = mp.mpf(r); X = R-1
                m = mp.matrix(2, 2)
                e = mp.mpf(10)**-8
                for j, (a, b) in enumerate([(1, 0), (0, 1)]):
                    m[0, j] = zm(L, R, mp.mpf(a), mp.mpf(b))
                    q2 = (L*a-2*X*b)/(X**2-1)
                    up = zm(L, R+e, a+e*b+e*e*q2/2, b+e*q2+e*e*((L-2)*b-4*X*q2)/(X**2-1)/2)
                    q3 = ((L-2)*b-4*X*q2)/(X**2-1)
                    dn = zm(L, R-e, a-e*b+e*e*q2/2, b-e*q2+e*e*q3/2)
                    m[1, j] = (up-dn)/(2*e)
                q = mp.lu_solve(m, mp.matrix([mp.mpc(p), mp.mpc(d/f)]))
                for k, v in tidal(L, R, q[0], q[1]).items():
                    add(k, g*GW[k](L)*float(abs(v)**2))
        res[r] = finish(r, acc)
    return res, dict(s0=G0, s1=G1, s2=G2, Z=GZ), w


# --- route 3 (Maxwell): soft photons through the horizon -----------------------
def copson(r):
    """(radial, tangential) ratios from the closed-form field of a displaced charge"""
    b0 = mp.mpf(r); f = 1-2/b0

    def At(rr, c, b):
        D = mp.sqrt((rr-1)**2+(b-1)**2-2*(rr-1)*(b-1)*c-(1-c*c))
        return (((rr-1)*(b-1)-c)/D+1)/(4*mp.pi*b*rr)
    Er = lambda c, b: -mp.diff(lambda z: At(z, c, b), 2)       # at the horizon
    mp.mp.dps = 20
    tail = lambda c, b: 4*mp.quad(lambda z: Er(z, b), [c, 1]) if c < 1 else mp.mpf(0)
    # A_theta sin(theta) = 4 int_0^theta E_r sin   (area form of radius 2)
    kap = mp.mpf(1)/4

    def At_num(c, b):  # closed quadrature by Gauss-Legendre inside tail
        return tail(c, b)/mp.sqrt(1-c*c)
    h = mp.mpf(10)**-5
    rad = lambda c: ((At_num(c, b0+h)-At_num(c, b0-h))/(2*h))**2*f
    nodes = np.polynomial.legendre.leggauss(24)
    I = 0; J = 0
    for t, wt in zip(*nodes):
        c = mp.mpf(t)
        I += wt*rad(c)
        A = At_num(c, b0); s = mp.sqrt(1-c*c)
        dA = 4*Er(c, b0)-c/s*A            # dA_theta/dtheta
        J += wt*(dA**2+A**2/(s*s))/2/b0**2   # move the source sideways by 1/b0
    mp.mp.dps = 30
    S = [kap/mp.pi*2*mp.pi*z/f for z in (I, J)]
    a = 1/(b0**2*mp.sqrt(f)); ref = REF["E"]*a**3
    return [float(mp.sqrt(f)*z/ref) for z in S]


# --- part D: the summation identity, Reissner-Nordstrom, D dimensions -----------
def identities():
    print("D1. sum_{l>=s}(2l+1)(d^s Q_l/dx^s)^2 (x^2-1)^(2s+1) against 4^s s!^2/(2s+1)")
    x = mp.mpf("1.35")
    for s in range(5):
        t = mp.mpf(0)
        for l in range(s, 90):
            L = l*(l+1); d = [*Q01(l, x)]
            for k in range(s-1):
                d.append(((L-k*(k+1))*d[k]-2*(k+1)*x*d[k+1])/(x**2-1))
            t += (2*l+1)*d[s]**2
        print(f"   s={s}: {mp.nstr(t*(x*x-1)**(2*s+1), 14)}  {mp.nstr(mp.mpf(4)**s*mp.factorial(s)**2/(2*s+1), 14)}")
    print("D1b. sum (2l+1)(l+m)!/(l-m)! Q_l^2 (x^2-1)^(m+1), m=0,1,2 (expected 1, 2/3, 32/15)")
    print("    ", [mp.nstr(sum((2*l+1)*mp.rf(l-m+1, 2*m)*Q01(l, x)[0]**2 for l in range(m, 90))
                            * (x*x-1)**(m+1), 12) for m in range(3)])


def rn():
    print("D2. Reissner-Nordstrom, test fields. ratio of static mode sum to S = b^(2s+1) c_s,"
          "\n    b = eps/(r^2 sqrt f); then S/S(accelerated) = (b/a)^(2s+1)")
    for q in (0.6, 0.95):
        eps = math.sqrt(1-q*q); rp = 1+eps
        for r in (1.1*rp, 3*rp):
            f = 1-2/r+q*q/r**2; x = (r-1)/eps; T = eps/(2*PI*rp**2)
            s0 = s1 = 0
            for l in range(0, 60):
                q0, q1 = map(float, Q01(l, x))
                s0 += (2*l+1)*4*(rp/eps)**2*q0**2
                if l: s1 += (2*l+1)*4*rp**2*((x*x-1)*q1/r)**2/(2*r*r*f)
            c = math.sqrt(f)*T/2/(4*PI); b = eps/(r*r*math.sqrt(f)); a = (1-q*q/r)/(r*r*math.sqrt(f))
            print(f"   Q={q} r={r:.4f}: scalar {c*s0/(b/4/PI**2):.10f}  tangential E {c*s1/(b**3/6/PI**2):.10f}"
                  f"  b/a={b/a:.5f}")


def dims():
    print("D3. scalar, D dimensions: ratio at r/r_h = 1.02, 1.1, 1.5, 2, 4")
    for D in (4, 5, 6, 7):
        n = D-3; row = []
        Om = 2*mp.pi**(mp.mpf(D-1)/2)/mp.gamma(mp.mpf(D-1)/2)
        cR = (mp.gamma(mp.mpf(D)/2-1)/(4*mp.pi**(mp.mpf(D)/2))*mp.sqrt(mp.pi)
              * mp.gamma(mp.mpf(D-2)/2)/mp.gamma(mp.mpf(D-1)/2)/2**(D-3))
        for y in (1.02, 1.1, 1.5, 2, 4):
            y = mp.mpf(y); f = 1-y**-n; z = 2*y**n-1; kap = mp.mpf(n)/2
            tot = 0
            for l in range(400):
                deg = (2*l+n)*mp.gamma(l+n)/mp.gamma(l+1)/mp.gamma(n+1)
                t = deg*Q01(mp.mpf(l)/n, z)[0]**2; tot += t
                if l > 5 and t < 1e-12*tot: break
            S = mp.sqrt(f)*tot/(mp.pi*kap*Om)
            a = n*y**-(n+1)/2/mp.sqrt(f)
            row.append(mp.nstr(S/(cR*a**(D-3)), 8))
        print(f"   D={D}:", *row)


def symbolic():
    print("S. symbolic checks (each should be 0 / as stated)")
    r, L, m0, m1 = sp.symbols("r L q0 q1")
    x = r-1; f = 1-2/r
    q2 = (L*m0-2*x*m1)/(x**2-1)
    d = lambda e: sp.diff(e, r)+sp.diff(e, m0)*m1+sp.diff(e, m1)*q2
    Z = zm(L, r, m0, m1)
    n = (L-2)/2
    V = 2*(n**2*(n+1)*r**3+3*n**2*r**2+9*n*r+9)/(r**3*(n*r+3)**2)
    print("   Zerilli equation, static:", sp.simplify(d(f*d(Z))-V*Z))
    psi = r*m0-4*(x**2-1)*m1/L+6*(x**2-1)**2*q2/(r*L*(L-2))
    print("   Regge-Wheeler s=2, static:", sp.simplify(d(f*d(psi))-(L/r**2-6/r**3)*psi))
    # use P_l to second order about the horizon for the removable pole
    s = sp.symbols("s"); c2 = L*(L-2)/16; c3 = L*(L-2)*(L-6)/288
    Pl = 1+L/2*s+c2*s**2+c3*s**3
    sub = lambda e: sp.limit(sp.together(e.subs({m0: Pl, m1: sp.diff(Pl, s)}).subs(r, 2+s)), s, 0)
    print("   horizon value with Q->P_l: Psi_ZM =", sp.simplify(sub(Z)), "(expect 4);  psi_RW =",
          sp.simplify(sub(psi)), "(expect 2)")
    # axial static perturbation: g_{t phi} = k(r) sin(th) Y'(th): curvature B_rr
    t, R, th, ph, e = sp.symbols("t R theta phi e")
    k = sp.Function("k")(R); Y = 3*sp.cos(th)**2-1           # l=2
    F = 1-2/R; w = k*sp.sin(th)*sp.diff(Y, th)
    g = sp.diag(-F, 1/F, R**2, R**2*sp.sin(th)**2); g[0, 3] = g[3, 0] = e*w
    c = [t, R, th, ph]
    g0i = sp.diag(*[1/g[i, i] for i in range(4)]); gi = g0i-e*g0i*g.diff(e)*g0i
    o1 = lambda z: sp.series(sp.expand(z), e, 0, 2).removeO() if z != 0 else z
    Gam = [[[sp.expand(sum(gi[i, l]*(sp.diff(g[l, j], c[n_])+sp.diff(g[l, n_], c[j])
             - sp.diff(g[j, n_], c[l]))/2 for l in range(4))) for n_ in range(4)]
            for j in range(4)] for i in range(4)]
    def Rie(a, b, i, j):  # R_{ab ij}
        up = [sp.diff(Gam[l][b][j], c[i])-sp.diff(Gam[l][b][i], c[j])
              + sum(Gam[l][i][n_]*Gam[n_][b][j]-Gam[l][j][n_]*Gam[n_][b][i] for n_ in range(4))
              for l in range(4)]
        return sum(g[a, l]*up[l] for l in range(4))
    B = sp.expand(Rie(2, 3, 1, 0)).coeff(e, 1)/(R**2*sp.sin(th))
    print("   B_rr / [L (h_t' - 2 h_t/r) Y/(2 r^2)], l=2:",
          sp.simplify(B/(6*(sp.diff(k, R)-2*k/R)*Y/(2*R**2))))


def main():
    symbolic()
    part_A()
    print("B. ratios S(black hole)/S(accelerated): closed | static mode sum | small-w integration")
    dyn, G, w = dynamic_sum()
    for r in RADII:
        st = static_sum(r)
        print(f"  r={r}M")
        for k in ["phi", "E_tan", "E_r-phi/r", "E_r", "T_TF", "T_nA", "J", "T_rA", "T_rr", "B_rr", "T_rr|N", "T_rr|a"]:
            c = closed("T_rr" if k == "B_rr" else k, r)
            print(f"    {k:9s} {float(c):13.9f} | {st[k]:13.9f} | {dyn[r][k]:12.7f}")
        cp = copson(r)
        print(f"    horizon photon count: radial {cp[0]:.8f}  tangential {cp[1]:.8f}")
    print(f"C. transmission at w={w}: numeric / [16 w^2 (2w)^(2l) ((l-s)!(l+s)!/((2l)!(2l+1)!!))^2]")
    for name, s in (("s0", 0), ("s1", 1), ("s2", 2), ("Z", 2)):
        for i in range(2):
            l = s+i
            th = 16*w**2*(2*w)**(2*l)*(math.factorial(l-s)*math.factorial(l+s)
                                       / (math.factorial(2*l)*float(sp.factorial2(2*l+1))))**2
            print(f"   {name} l={l}: {G[name][i]/th:.6f}", end="")
        print()
    identities(); rn(); dims()


if __name__ == "__main__":
    main()
