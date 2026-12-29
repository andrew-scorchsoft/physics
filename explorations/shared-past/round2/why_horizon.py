"""Why soft noise along the sphere outside Schwarzschild equals uniform acceleration.
Checks for WHY-HORIZON.md.  Run: OPENBLAS_NUM_THREADS=1 python why_horizon.py   (about a minute)
G = c = hbar = 1, Heaviside-Lorentz.  z = (r-M)/d, d = half the gap between the two horizon roots."""
import numpy as np, mpmath as mp
from math import factorial
import sympy as sp
from scipy.integrate import solve_ivp, quad
mp.mp.dps = 30
pi = np.pi
def head(t): print("\n== " + t)

# ---------------------------------------------------------------- Legendre Q and derivatives
def Qs(l, s, z):
    """(-1)^s d^s Q_l/dz^s from the integral (3) of the note, any l >= 0 (l may be half-integral)."""
    z = mp.mpf(z); x = 2/(z+1)
    c = 2**l * mp.gamma(l+s+1)*mp.gamma(l+1)/mp.gamma(2*l+2)
    return c*(z+1)**(-l-s-1)*mp.hyp2f1(l+s+1, l+1, 2*l+2, x)
def cs(s): return mp.mpf(4)**s*factorial(s)**2/(2*s+1)
def lmax(z): return int(30/np.log(float(z)+np.sqrt(float(z)**2-1)))+12

head("1. identity: sum/(c_s/(z^2-1)^(2s+1)); then the same with l<s kept")
for z in (1.3, 3, 40):
    a, b = [], []
    for s in range(5):
        t = [(2*l+1)*Qs(l, s, z)**2 for l in range(0, lmax(z)+s)]
        rhs = cs(s)/(mp.mpf(z)**2-1)**(2*s+1)
        full = factorial(s)**2/mp.mpf(2*(2*s+1))*((mp.mpf(z)-1)**(-2*s-1)-(mp.mpf(z)+1)**(-2*s-1))
        a.append(mp.nstr(sum(t[s:])/rhs, 15)); b.append(mp.nstr(sum(t)/rhs, 6)+" (%s)" % mp.nstr(full/rhs, 6))
    print(z, a, "\n    all l kept (closed form):", b)
print("derivative check, l=3 s=2 z=2:", mp.nstr(mp.diff(lambda y: mp.legenq(3, 0, y, type=3), 2, 2).real, 12), mp.nstr(Qs(3, 2, 2), 12))
print("kernel (2): l-th coefficient from the boosted lowest multipole, relative error:")
def dss(l, s, m):   # Wigner d^l_{ss} as a function of m = cos(angle)
    return ((1+m)/2)**s*mp.jacobi(l-s, 0, 2*s, m)
for l, s in ((1, 1), (4, 1), (2, 2), (5, 2), (5, 3)):
    z = mp.mpf('1.7')
    I = mp.quad(lambda m: factorial(s)*(1+m)**s/((z+1)**s*(z-m)**(s+1))*dss(l, s, m), [-1, 0, 1])/2
    print("  l,s =", l, s, mp.nstr(I/Qs(l, s, z)-1, 3))

head("2. Reissner-Nordstrom, modes integrated numerically (no Legendre functions): noise/uniform, and prediction (own pull/total pull)^(2s+1)")
def rn(Q, r0, s):
    M = 1.; d = np.sqrt(M*M-Q*Q); rp = M+d; kap = d/rp**2; D = lambda r: r*r-2*M*r+Q*Q
    N = np.sqrt(D(r0))/r0; acc = (M*r0-Q*Q)/(r0**3*N)
    tot = 0
    for l in range(s, 45):
        # integrate inwards in y = ln(r-r+); keep the log derivative out of it by integrating the pair
        R = 400*r0; e = 1e-9
        if s == 0:   # (D phi')' = l(l+1) phi ; phi ~ -kappa r* near the horizon
            f = lambda y, v: [v[1]*(np.exp(y))/D(rp+np.exp(y)), l*(l+1)*v[0]*np.exp(y)]
            v0 = [1., -(l+1)*D(R)/R]
        else:        # (r^2 A')' = l(l+1) r^2 A / D ; A(r+) = 1
            f = lambda y, v: [v[1]*np.exp(y)/(rp+np.exp(y))**2, l*(l+1)*(rp+np.exp(y))**2*v[0]*np.exp(y)/D(rp+np.exp(y))]
            v0 = [1., -(l+1)*R]
        Y = [np.log(R-rp), np.log(r0-rp), np.log(e)]
        S = solve_ivp(f, (Y[0], Y[2]), v0, t_eval=[Y[1], Y[2]], rtol=1e-10, atol=0, method='DOP853')
        v, h = S.y[0]
        w = S.y[1, 1]
        t = (2*l+1)*(v/w)**2*d*d if s == 0 else (2*l+1)*(v/h)**2
        tot += t
        if t < 1e-11*tot: break
    if s == 0: noise = N/(kap*rp**2)*tot/(4*pi**2); uni = acc/(4*pi**2)
    else: noise = .75*N*kap*tot/D(r0)/(6*pi**2); uni = acc**3/(6*pi**2)
    return noise/uni, (d/(M-Q*Q/r0))**(2*s+1)
for Q in (0., .6, .95):
    for r0 in (2.3, 4., 12.):
        print(f"  Q={Q} r={r0}: scalar %.7f (%.7f)   tangential light %.7f (%.7f)" % (rn(Q, r0, 0)+rn(Q, r0, 1)))

head("3. Schwarzschild radial electric noise / uniform: closed form, mode sum, Gralla-Wei eq (151)")
for r in (2.02, 2.5, 4., 10., 1000.):
    z = mp.mpf(r)-1; q0 = mp.log((z+1)/(z-1))/2; D = z*z-1; R = z+1
    S, dS = 2*z*q0-2, 2*q0-2*z/D
    closed = 1+1.5*D**2*(S/R**2-dS/R)
    # A_l = B_l/r with B_l = (z^2-1)Q_l' ; weight (2l+1)/(l(l+1)) ; B_l' = l(l+1) Q_l
    ms = 1.5*D**2*sum((2*l+1)/mp.mpf(l*(l+1))*(l*(l+1)*Qs(l, 0, z)+D*Qs(l, 1, z)/R)**2 for l in range(1, lmax(z))) if r < 100 else mp.nan
    N = mp.sqrt(1-2/mp.mpf(r)); a = 1/(r*r*N)
    gw = 4/(3*mp.pi*mp.mpf(r)**5)*2/mp.mpf(r-2)*(3*r-5) + 4/(mp.pi*mp.mpf(r)**5)*(r-2)*mp.log(1-2/mp.mpf(r))
    print("  r=%-7g" % r, mp.nstr(closed, 9), mp.nstr(ms, 9), mp.nstr(gw/4/N/(2/(3*mp.pi)*a**3), 9))

head("4. Kerr, static observer on the axis (a = spin, r0 = radius)")
def kerr(a, r0, s):
    """noise/(own-pull law) for helicity s: only m = -s reaches the axis, horizon-frame frequency k, |k|/kappa = p."""
    d = np.sqrt(1-a*a); z = mp.mpf((r0-1)/d); p = mp.mpf(s*a/d); tot = 0; ref = 0
    for l in range(s, lmax(z)+s):
        A = lambda x: mp.hyp2f1(l+1+1j*p, l+1-s, 2*l+2, x)
        F1 = mp.gamma(2*l+2)*mp.gamma(s-1j*p)/mp.gamma(l+1-1j*p)/mp.gamma(l+1+s)
        R = (z+1)**(-l-1)*(z-1)**(-s)*A(2/(z+1))/(mp.mpf(2)**(-l-1)*F1)   # |R (z-1)^s| -> 1
        tot += (2*l+1)*abs(R)**2
        ref += (2*l+1)*(Qs(l, s, z)*2/factorial(s-1))**2
    # flux through the horizon per unit |leading term|^2, relative to k -> 0
    g = (mp.pi*p*mp.coth(mp.pi*p) if p else 1)*(1+p*p if s == 2 else 1)
    return tot*g/ref, (mp.pi*p*mp.coth(mp.pi*p) if p else 1)*(1+p*p)*(1+p*p/4 if s == 2 else 1)
for a in (.3, .8):
    d = np.sqrt(1-a*a)
    for r0 in (1.05*(1+d), 4., 20.):
        print("  a=%g r=%.3f scalar noise/uniform = %.6f;" % (a, r0, d*(r0**2+a*a)/(r0**2-a*a)),
              "helicity 1, 2 over (own pull)^(2s+1):", *("%s (rotating-frame uniform %s)" % tuple(mp.nstr(x, 8) for x in kerr(a, r0, s)) for s in (1, 2)))

head("5. D = 5 hole, scalar: modes Q_{l/2}, weights (l+1)^2; ratio to uniform a^2, set to 1 at the horizon")
def d5(r0):   # rh = 1, kappa = 1, z = 2r^2-1
    z = mp.mpf(2*r0*r0-1); N = mp.sqrt(1-1/mp.mpf(r0)**2); a = 1/(mp.mpf(r0)**3*N)
    S = N*mp.nsum(lambda l: (l+1)**2*Qs(l/2, 0, z)**2, [0, mp.inf]) if r0 > 1.2 else N*sum((l+1)**2*Qs(mp.mpf(l)/2, 0, z)**2 for l in range(int(2.2*lmax(z))))
    return S/a**2
h = d5(1.0005)
print("  horizon value", mp.nstr(h, 8), " ratios r=1.05,1.5,3,10:", [mp.nstr(d5(r)/h, 6) for r in (1.05, 1.5, 3, 10)])

head("6. Schwarzschild-de Sitter, light along the sphere (M = 1); columns: 27H^2, place between horizons, noise/a^3, noise/(a^2+H^2)^(3/2)")
def sds(H2, frac, M=1.):
    rt = np.roots([-H2, 0, 1, -2*M]); rt = np.sort(rt[np.abs(rt.imag) < 1e-9].real); rt = rt[rt > 0]; rb, rc = rt
    f = lambda r: 1-2*M/r-H2*r*r; fp = lambda r: 2*M/r**2-2*H2*r
    r0 = rb+frac*(rc-rb); N = np.sqrt(f(r0)); acc = abs(fp(r0))/2/N
    w0 = rc-rb; q = lambda r: -H2*(r+rb+rc)/r     # f = (r-rb)(r-rc) q
    def solve(l, side):   # regular (vanishing) solution at the far horizon, then ratio at r0 to its value at the near one
        g = lambda x, v: [v[1]/(rb+w0*x)**2*w0, l*(l+1)*v[0]/(w0*x*(x-1)*q(rb+w0*x))]
        e = 1e-10
        if side == 'b': S = solve_ivp(g, (1-e, e), [e, -rc**2/w0], t_eval=[frac, e], rtol=1e-10, atol=0, method='DOP853')
        else: S = solve_ivp(g, (e, 1-e), [e, rb**2/w0], t_eval=[frac, 1-e], rtol=1e-10, atol=0, method='DOP853')
        return S.y[0][0]/S.y[0][1]
    tot = 0
    for l in range(1, 60):
        t = (2*l+1)*(abs(fp(rb))/2*solve(l, 'b')**2+abs(fp(rc))/2*solve(l, 'c')**2); tot += t
        if t < 1e-9*tot: break
    n = .75*N*tot/(r0*r0*f(r0)); return n/acc**3, n/(acc**2+H2)**1.5
for x, fr in ((1e-6, .003), (.3, .1), (.3, .5), (.9, .1), (.9, .5), (.9999, .1), (.9999, .3), (.9999, .5)):
    print("  27H^2=%g  %.3f   %.6g   %.6f" % ((x, fr)+sds(x/27, fr)))

head("7. two uncharged holes on a line held by a strut (Weyl rods), scalar, observer on the axis: noise/uniform")
rods = ((-3., 1.), (2., .5))   # centre, half-length (= mass)
for Z in (3., 8., -5., 0., .8):
    own = [m/((Z-c)**2-m*m) for c, m in rods]; pull = [np.sign(Z-c)*o for (c, m), o in zip(rods, own)]
    print("  Z=%g: %.6f" % (Z, sum(own)/abs(sum(pull))))

head("8. finite frequency, Schwarzschild, Unruh state: S(w)/S(0) - 1 against uniform acceleration, same proper frequency w")
def rs(r): return r+2*np.log(r/2-1)
def modes(l, W, r0, light):
    V = lambda r: (1-2/r)*(l*(l+1)/r**2+(0 if light else 2/r**3))
    g = lambda r, v: [v[1]/(1-2/r), (V(r)-W*W)*v[0]/(1-2/r)]
    # outgoing wave at large R through a series in 1/r: psi = e^{iWr*} sum c_n r^-n
    R = (40+4*l*l)/W; c = [1+0j]; L = l*(l+1); b = 0 if light else 2
    for n in range(1, 25):
        cm = c[n-2] if n > 1 else 0
        c.append((((n-1)*n-L)*c[n-1]+(-(2*(n-2)*(n-1)+2*(n-2))-b)*cm)/(2j*W*n))
    P = sum(k*R**-n for n, k in enumerate(c)); dP = sum(-n*k*R**(-n-1) for n, k in enumerate(c))*(1-2/R)
    ph = np.exp(1j*W*rs(R)); S = solve_ivp(g, (R, 2+1e-7), [P*ph, (dP+1j*W*P)*ph], t_eval=[r0, 2+1e-7], rtol=1e-10, atol=0, method='DOP853')
    e = 2+1e-7; amp = (S.y[0, 1]+S.y[1, 1]/(1j*W))/2*np.exp(-1j*W*rs(e))
    up = S.y[:, 0]/amp
    T = solve_ivp(g, (e, R), [np.exp(-1j*W*rs(e)), -1j*W*np.exp(-1j*W*rs(e))], t_eval=[r0, R], rtol=1e-10, atol=0, method='DOP853')
    # incoming amplitude by Wronskian with the outgoing solution
    o, do = P*ph, (dP+1j*W*P)*ph; y, dy = T.y[:, 1]
    inc = (o*dy-do*y)/(-2j*W); return up, T.y[:, 0]/inc
def noise(w, r0, light):   # symmetrised noise per proper time, up and in parts
    N = np.sqrt(1-2/r0); W = w*N; k = .25; u = i = 0
    for l in range(1 if light else 0, 16):
        U, I = modes(l, W, r0, light)
        q = (lambda v: abs(v[1])**2+W*W*abs(v[0])**2) if light else (lambda v: abs(v[0])**2)
        du = (2*l+1)*q(U); u += du; i += (2*l+1)*q(I)
        if l > 1 and du < 1e-10*u: break
    c = N/(8*pi)/(2*W)/r0**2/(N*N if light else 1)
    return c*u/np.tanh(pi*W/k), c*i
for light in (False, True):
    for r0 in (3., 6.):
        N = np.sqrt(1-2/r0); a = 1/(r0*r0*N); S0 = a**3/(3*pi**2) if light else a/(4*pi**2)
        for x in (.05, .1, .2):
            w = x*a; u, i = noise(w, r0, light)
            R = ((w**3+a*a*w)/(3*pi) if light else w/(4*pi))/np.tanh(pi*x)
            print("  %s r=%g w/a=%.2f: horizon part %+.6f  infinity part %+.6f  uniform %+.6f | (horizon-1)/x^2=%.4f, uniform %.4f; infinity part/(N^2 w/4pi)=%.4f" % (
                "light " if light else "scalar", r0, x, u/S0-1, i/S0, R/S0-1, (u/S0-1)/x**2, (R/S0-1)/x**2, i/(N*N*w/4/pi)))

head("9. gravity by a second route: static Regge-Wheeler modes, unit flux at the horizon, helicity-2 part (rX)''/r^2")
rr, L = sp.symbols('r L'); X, X1 = sp.symbols('X X1'); F = 1-2/rr
X2 = ((L/rr**2-6/rr**3)*X-sp.diff(F, rr)*X1)/F               # f (f X')' = V X
Dt = lambda e: sp.diff(e, rr)+sp.diff(e, X)*X1+sp.diff(e, X1)*X2
Rt = sp.simplify(Dt(Dt(rr*X))/rr**2); Dl = rr*(rr-2)
print("  (rX)''/r^2 obeys the static helicity-2 equation; residual:", sp.simplify(Dt(Dl**3*Dt(Rt))/Dl**2-(L-6)*Rt))
g2 = sp.lambdify((rr, L, X, X1), Rt)
def grav(r0):
    tot = 0
    for l in range(2, 45):
        f = lambda y, v: [v[1]*np.exp(y)/(1-2/(2+np.exp(y))), np.exp(y)*(l*(l+1)/(2+np.exp(y))**2-6/(2+np.exp(y))**3)*v[0]]
        R = 400*r0; e = 1e-9
        S = solve_ivp(f, (np.log(R-2), np.log(e)), [1., -(l+1)/R], t_eval=[np.log(r0-2), np.log(e)], rtol=1e-11, atol=0, method='DOP853')
        x = S.y[0, 0]/S.y[1, 1]; x1 = S.y[1, 0]/S.y[1, 1]/(1-2/r0)   # slope 1 in r* at the horizon
        t = (2*l+1)*g2(r0, l*(l+1), x, x1)**2; tot += t
        if t < 1e-12*tot: break
    N = np.sqrt(1-2/r0); a = 1/(r0*r0*N)
    # leading term at the horizon is -(r-2)^-2 for every l; Rindler normalisation: value of c_2 with Q'' ~ (1/2)(z-1)^-2
    return N**5*tot/(4*64/5)/a**5
print("  noise/uniform:", *("r=%g: %.7f" % (r0, grav(r0)) for r0 in (2.3, 4., 12.)))
