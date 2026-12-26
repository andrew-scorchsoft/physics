"""Checks the algebra and numbers in PROOF.md, then tests each step on random clouds.
Run: python scripts/verify.py   (needs numpy, scipy, sympy; about a minute)"""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp

# ---- algebra ----
u, v, k, f, p, U, S, C, Y = sp.symbols('u v k f p U S C Y')
vp, up = v*(u-1), u*(3-k*v-u)
fp, pp = k*p-3*f, -4*v*f + k*v*p        # (rho p)' = -4 v rho f with rho'/rho = -k v
q, n = v*f-p, u*p
def D(e): return sum(sp.diff(e, a)*b for a, b in ((u, up), (v, vp), (f, fp), (p, pp)))
zero = lambda e: sp.simplify(e) == 0
assert zero(D(q)-(u*q+n)) and zero(D(n)+4*u*q+(1+u)*n), 'mode equations (3)'
m = sp.Symbol('m')
assert zero(D(n*f)+u*n*f-u*(k*p**2-4*v*f**2)), 'energy identity (5)'
K = lambda a: S**2+(1+2*a)*S*C+4*a*C**2
d = (U-u)/(U-1)
assert zero(K(u)-(1-d)*K(U)-d*(S**2+3*S*C+4*C**2)), 'comparison (6)'
F = 1-1/u; P1 = (sp.diff(F, u)*up+sp.diff(F, v)*vp+3*F).subs(k, 1)
assert zero(u*P1/(v*F-P1)-(2*u-v)/(v-2)), 'isothermal mode'
# sharpness: completing the square around f0 = 1-1/U, n0 = 2U-v on the isothermal curve
g, gp = sp.symbols('g gp')
f0, n0 = F, 2*u-v; Dk = lambda e: D(e).subs(k, 1)
h1 = (gp*f0-g*Dk(f0))/f0**2
assert zero(u*((gp+3*g)**2-4*v*g**2)-u*f0**2*h1**2-(u*g**2*n0/f0+2*g*gp*n0/f0+g**2*Dk(n0/f0))), 'sharpness'
# the pulsation equation at zero frequency, straight from the force balance on a shell
r, G, e = sp.symbols('r G epsilon'); mm = sp.Symbol('mm'); xi = sp.Function('xi')(r); DP = sp.Function('DP')(r); rho = sp.Function('rho')(r)
# d(P)/dm = -G m/(4 pi r^4) on every shell, so d(DP)/dr = 4 pi r^2 rho * (4 G m xi/(4 pi r^5)) = -4 P_r xi/r
lhs = 4*sp.pi*r**2*rho*sp.diff(-G*mm/(4*sp.pi*(r+e*xi)**4), e).subs(e, 0)
assert zero(lhs-(-4*(-G*mm*rho/r**2)*xi/r)), 'force balance sign'
c = 3-v-u-U-U*(3-v-U)/(U-1)
assert zero(u*(3-v-u)-(u-1)/(U-1)*U*(3-v-U)-c*(u-U)), 'Lemma 1'
print('algebra: all identities hold; discriminant', sp.discriminant(Y**2+3*Y+4, Y))

# ---- isothermal curve ----
v0 = 1e-7
rhs = lambda x, y: [y[0]*(y[1]-1), y[1]*(3-y[0]-y[1])]
e1 = lambda x, y: 2*y[1]-y[0]
e2 = lambda x, y: y[1]-1
e2.terminal = True
iso = solve_ivp(rhs, [0, 40], [v0, 3-.6*v0], events=[e1, e2], rtol=1e-12, atol=1e-14, method='DOP853', dense_output=True)
vs, Us = iso.y_events[0][0]; vm = iso.y_events[1][0][0]
print('v* = %.8f  U(v*) = %.8f  v_max = %.8f  mass factor = %.7f' % (vs, Us, vm, (vs**3*Us/4/np.pi)**.5))
xg = np.linspace(0, iso.t[-1], 40001); VG, UG = iso.sol(xg)
Uof = lambda a: np.interp(a, VG, UG)
def T(a):                                # isothermal angle, continuous
    b = Uof(a); t = np.arctan2(2*b-a, a-2); return np.where(t > 0, t-2*np.pi*(t > 1e-12), t)-0.0
def Tang(a):                             # (q,n) direction (2-v, v-2U): q>0,n<0 at the centre
    b = Uof(a); t = np.arctan2(a-2*b, 2-a); return np.where(t > 1e-9, t-2*np.pi, t)

# ---- random clouds: layers of softness k >= 1 plus density drops, all solved at once with RK4 ----
# A drop multiplies u by a factor below 1 and leaves v and the angle alone.
def run(N, seed, dx=.004, x_end=20.):
    rng = np.random.default_rng(seed); L = 6
    edges = np.sort(rng.uniform(3, 16, (N, L)), axis=1)
    ks = np.where(rng.random((N, L+1)) < .4, 1., 1+rng.exponential(1, (N, L+1))*rng.choice([.1, 1, 10], (N, L+1)))
    ks = np.minimum(ks, 60)
    drops = np.where(rng.random((N, L)) < .4, rng.exponential(1, (N, L))*rng.choice([.05, .5, 3], (N, L)), 0.)
    y = np.array([np.full(N, np.log(1e-5)), np.full(N, np.log(3-.6e-5)), np.full(N, -np.arctan(3.))])
    def g(y, k):
        w, c, s = np.exp(y[1]), np.cos(y[2]), np.sin(y[2])
        return np.array([w-1, 3-w-k*np.exp(y[0]), -(s*s+(1+2*w)*s*c+4*w*c*c)])
    layer = np.zeros(N, int); idx = np.arange(N)
    bad = np.zeros(4, int); best = 0.; reached = np.zeros(N, bool); peak = np.zeros(N); dip = np.zeros(N, bool); wmax = -9.
    for x in np.arange(0, x_end, dx):
        new = (edges < x).sum(1); ch = new > layer
        while ch.any():
            y[1, ch] -= drops[idx[ch], layer[ch]]; layer[ch] += 1; ch = new > layer
        k = ks[idx, layer]
        a, b, t = np.exp(y[0]), np.exp(y[1]), y[2]
        reached |= a >= vs
        peak = np.maximum(peak, a); dip |= (~reached) & (a < peak*.999)
        ok = ~reached
        w = np.where(ok, t-Tang(np.minimum(a, vs)), -1); wmax = max(wmax, w.max())
        bad += [np.sum((a < vm-1e-3) & (b > Uof(np.minimum(a, vm))+1e-6)), np.sum(w > 1e-6), np.sum(a > vm+1e-6), np.sum(a**3*b > vs**3*Us+1e-6)]
        st = t > -np.pi; best = max(best, a[st].max())
        k1 = g(y, k); k2 = g(y+dx/2*k1, k); k3 = g(y+dx/2*k2, k); k4 = g(y+dx*k3, k); y = y+dx/6*(k1+2*k2+2*k3+k4)
    print('%d random clouds, %d with a dip in m/r: violations of [Lemma 1, w<=0, v_max, mass] = %s' % (N, dip.sum(), bad))
    print('largest GM/(R s^2) at any radius that is still stable: %.7f   largest w: %.1e' % (best, wmax))
    assert not bad.any() and best <= vs+1e-6
run(5000, 1)
