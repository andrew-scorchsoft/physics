"""Author's own check of the referee's improvement, and of the referee's other new numbers.  Shares nothing with referee-code/.

1. If |g2| <= 1 at every real w:  f = |g2|+Im g2 obeys (Re g2)^2 = f(|g2|-Im g2) <= 2f, and T = (2/pi) int (1-Re g2) dw/w^2.
   So T >= (2/pi) int (1-sqrt(2f))_+ dw/w^2, with f held down by the sky: for each photon energy, int A(E,w) f(w) dw <= 1.
   Largest int sqrt(2f)/w^2 is a concave problem.  Its dual gives a true bound for ANY weights lam >= 0 (weak duality).
"""
import numpy as np
from scipy.optimize import minimize
import glow_limit as gl
from law import step, g2
hb = 6.582119569e-16; G = 6.6743e-11; c = 299792458.; Tpsr = 1e-28
print("CHECK of the algebra on known filters: max of (Re g)^2 - 2f where |g| <= 1, and the sum rule against the true delay")
w = np.geomspace(1e-5, 1e5, 400001)
def filt(name):
    if name == "4 stages": return g2(w, 1., 4, 1), 4.
    if name == "damped spring, |g|<=1": return 1/(1-1.6j*w-w**2), 1.6                        # kernel changes sign
    if name == "4 stages x sign-changing": return g2(w, 1., 2, 1)/(1-1.5j*w-w**2), 3.5
for n in ("4 stages", "damped spring, |g|<=1", "4 stages x sign-changing"):
    g, T = filt(n); f = abs(g)+g.imag; I = lambda y: 2/np.pi*np.trapezoid(y/w**2, w)
    print(f"   {n:26s} max|g| = {abs(g).max():.4f}  max(Re^2-2f) = {(g.real**2-2*f).max():.1e}  T = {T}: sum rule {I(1-g.real):.4f}, bound {I(np.maximum(1-np.sqrt(2*f), 0)):.4f}")
def kernel(kap, W, E0):
    """flux(E0)/budget(E0) for f = 1 in each w cell; sharp cut-off s < kap^2, weight f(w)"""
    z = np.linspace(0, 1, 21); A = np.zeros((len(E0), len(W)-1))
    wz = np.full(len(z), z[1]-z[0]); wz[0] = wz[-1] = wz[0]/2
    for i, e in enumerate(E0):
        for x, q in zip(z, wz):
            E = e*(1+x)
            for a, b in ((.5-.5/3**.5, .5), (.5+.5/3**.5, .5)):                             # Gauss points in each cell
                u = W[:-1]+a*np.diff(W); h = np.minimum(np.maximum(4*E*(u-E), 0), kap**2)
                A[i] += q*(1+x)**-3/gl.Hz(x)*gl.G/(4*np.pi**3)*h**2/2*b*np.diff(W)
        A[i] *= gl.c/(4*np.pi)/(gl.hbc*100)**3/gl.budget(e)
    return A
def bound(L, nW=700, nE=45):
    kap = gl.hbc/L; K = {52e-6: 6e5, 40e-6: 6e5, 10e-6: 1.3e5, 1.: 9.5e10}[L]
    W = np.geomspace(K*3e-3, K*3e3, nW); E0 = np.geomspace(K*2e-3, K*30, nE); A = kernel(kap, W, E0)
    cj = 1/W[:-1]-1/W[1:]                                                                  # int dw/w^2 over the cell
    def dual(l):
        lam = np.exp(l); m = A.T@lam; f = np.minimum(.5, (cj/np.maximum(m, 1e-300))**2/2)     # argmax of c sqrt(2f) - m f
        val = lam.sum()+(cj*np.sqrt(2*f)-m*f).sum(); return val, (1-A@f)*lam, f
    best = None
    for s in (0, -5, 3):
        r = minimize(lambda l: [x/cj.sum()*1e3 for x in dual(l)[:2]], np.full(nE, np.log(cj.sum()/nE)+s), jac=True, method="L-BFGS-B", bounds=[(-90, 20)]*nE, options=dict(maxiter=20000, maxfun=40000, ftol=1e-14, gtol=1e-12))
        if best is None or r.fun < best.fun: best = r
    v, _, f = dual(best.x); worst = (A@f).max()
    lo = 2/np.pi*(cj.sum()-v)                                                            # beyond the grid: drop it (safe)
    hi = 2/np.pi*(cj.sum()-(cj*np.sqrt(2*f/max(worst, 1))).sum())+2/np.pi/W[-1]              # a feasible f, so the optimum is below this
    return lo*hb, hi*hb, worst
print("\n1. LEAST DELAY FOR ANY CAUSAL FILTER WITH |g2| <= 1")
for L in (40e-6, 10e-6, 1.):
    for nW, nE in ((700, 45), (1500, 80)):
        lo, hi, wst = bound(L, nW, nE); print(f"   {L:.0e} m, grid {nW}x{nE}: T >= {lo:.3e} s (dual, safe), optimum below {hi:.3e} s;  over the pulsar's 1e-28 s: {lo/Tpsr:.1e}")
print("\n2. TUNING, T_pulsar/tau: " + ", ".join(f"1/tau = {e:.1e} eV: {Tpsr*e/hb:.1e}" for e in (2.76e4, 2e-4, 1e-4)))
print("\n3. CUBIC DRAG.  a = (4 pi G/5) 40 tau^3 v^3 int|grad rho|^2/M;  double pulsar orbit, no drift through the frame (the weakest case)")
r = np.linspace(0, 1, 200001); M = 1.3*1.989e30; R = 12e3
GM, P = 2.587*1.32712e20, 8834.5; u = (GM*2*np.pi/P)**(1/3); m1, m2 = 1.338/2.587, 1.249/2.587; Glim = 6.1e-21
for n, y in (("1-(r/R)^2", 1-r**2), ("sin(x)/x", np.sinc(r)), ("(1-(r/R)^2)^2", (1-r**2)**2)):
    yp = np.gradient(y, r); I = lambda q: np.trapezoid(4*np.pi*r*r*q, r); rc = M/R**3/I(y); g = rc**2*R*I(yp**2)/M          # int|grad rho|^2/M
    C = lambda e: 4*np.pi*G/5*40*(hb/e)**3*g                                                  # a = C v^3
    a = [C(e)*3.7e5**3 for e in (2.76e4, 1e-4)]
    edge = lambda k: 1e-4*(C(1e-4)*k/Glim)**(1/3); k0 = u*u*(m1**3+m2**3); V = 3.7e5; k1 = k0+V*V*(1+2/2)               # u.a/u^2, V in the plane, orbit average
    print(f"   {n:14s}: a = {a[0]:.1e} at 28 keV, {a[1]:.1e} m/s^2 at 1e-4 eV;  1/tau > {edge(k0):.1e} eV (no drift), {edge(k1):.1e} eV (370 km/s drift in the plane)")
print("\n4. WITHOUT LIGHT.  Pions at order G^2, kicks keep 3/4 each if w T <= 1/4, w <= 0.272 GeV: T >= %.1e s, over the pulsar's: %.0f" % (hb/(4*.272e9), hb/(4*.272e9)/Tpsr))
print("   1 metre, 95 GeV: T >= %.1e s, ratio %.0f" % (hb/(4*95e9), hb/(4*95e9)/Tpsr))
K = 1.; kap = gl.hbc/40e-6
zz = np.linspace(0, 1, 400); path = np.trapezoid((1+zz)**-5/gl.Hz(zz), zz)
e = gl.G*kap**4*K**3/(48*np.pi**3)/2*path/(gl.hbc*100)**3; print("   unseen glow, critical density 4.8e3 eV/cm^3 since z = 1: T >= %.0e s" % (hb/(4*K*(4.8e3/e)**(1/3))))
