"""A filter g(w,k) that is causal, never above 1, dark, and brakes nothing slower than c_s.  PROOF.md section 5, "The loophole".  Unrefereed.

   g = [(1 + a Z(c_s)) (1 + a Z(1))]^-n,     Z(c) = sqrt(k^2 - (w/c)^2),  Re Z >= 0.
"""
import numpy as np
import glow_limit as gl
from rays import least
hb = 6.582119569e-16; c = 299792458.; trap = np.trapezoid
Z = lambda w, k2, cs: np.sqrt(k2-(np.asarray(w, complex)/cs)**2)
g = lambda w, k2, a, cs, n: ((1+a*Z(w, k2, cs))*(1+a*Z(w, k2, 1.)))**-n
rng = np.random.default_rng(1)
print("1. FORWARD TUBE.  a million random points, w = (r + i)*size, |Im k| < Im w")
m = 10**6; sz = 10**rng.uniform(-4, 4, m); u = lambda: (lambda v: v/np.linalg.norm(v, axis=1)[:, None])(rng.normal(size=(m, 3)))
k = 10**rng.uniform(-3, 3, m)[:, None]*u()+1j*(1-10**rng.uniform(-6, 0, m))[:, None]*u(); w = rng.normal(size=m)*10**rng.uniform(-3, 3, m)+1j; k2 = (k*k).sum(1)
for cs in (.5, .1):
    q = Z(w*sz, k2*sz**2, cs); print(f"   c_s = {cs}: least Re Z/|Z| = {(q.real/abs(q)).min():.1e} (never negative), largest |g| = {abs(g(w*sz, k2*sz**2, 1., cs, 1)).max():.6f}")
print("\n2. SECOND METHOD.  1/(1+aZ) as a wave of speed c_s on a half-line: u_tt = c_s^2(u_yy - k^2 u), u - a u_y = S(t) at y = 0.  Local, so causal by construction.")
def fdtd(w, k, a, cs, periods=40):
    dy = min(.02*2*np.pi/max(w/cs, k), .1*a); T = periods*2*np.pi/w; Ly = cs*T/2+5/k; dt = .9*dy/cs/np.sqrt(1+(k*dy/2)**2); N = int(Ly/dy)+2
    u0 = np.zeros(N); u1 = np.zeros(N); t = 0; C = (cs*dt/dy)**2; rec = []
    for i in range(int(T/dt)):
        t += dt; u2 = np.zeros(N); u2[1:-1] = 2*u1[1:-1]-u0[1:-1]+C*(u1[2:]-2*u1[1:-1]+u1[:-2])-(cs*k*dt)**2*u1[1:-1]
        S = np.sin(w*t)*(1-np.exp(-(w*t/30)**2)); u2[0] = (S+a/dy*(2*u2[1]-.5*u2[2]))/(1+1.5*a/dy); u0, u1 = u1, u2; rec.append((t, u2[0]))
    t, y = np.array(rec).T; s = t > T*.7; M = np.stack([np.sin(w*t[s]), np.cos(w*t[s])], 1); p = np.linalg.lstsq(M, y[s], rcond=None)[0]; return p[0]-1j*p[1]
for w_, k_, a_, cs in ((.1, 1., .5, .5), (.3, 1., .5, .5), (.8, 1., .5, .5), (.9, 1., 2., .3)):
    e = 1/(1+a_*Z(w_+1e-12j, k_**2, cs)); print(f"   w = {w_}, k = {k_}, a = {a_}, c_s = {cs}: simulated {fdtd(w_, k_, a_, cs):.4f}, formula {complex(e):.4f}"+("   <- slower than c_s: no lag" if w_ < cs*k_ else ""))
def excess(a, cs, n, L=None):
    """largest (photon flux made)/(measured sky).  L: optional sharp softening, pair mass < hbar c/L"""
    top = cs/a; E0 = np.geomspace(top*1e-2, top*3e3, 40); W = np.geomspace(top*3e-3, top*1e6, 700); s_ = np.linspace(-26, 0, 400); r = []
    s = np.minimum(W**2, (gl.hbc/L)**2 if L else np.inf)[:, None]*np.exp(s_)
    h = ((1-1j*a*np.sqrt(W[:, None]**2*(cs**-2-1)+s))*(1-1j*a*np.sqrt(s)))**-n                  # Z = -i sqrt(w^2/c_s^2-k^2), k^2 = w^2-s
    I = np.cumsum(s*s*(abs(h)+h.imag), 1)*(s_[1]-s_[0])
    def j(E):
        o = W > E*(1+1e-9); x = np.log(4*E*(W[o]-E)/s[o, -1]); i = np.clip(((x-s_[0])/(s_[1]-s_[0])).astype(int), 0, len(s_)-1)
        return gl.G/(4*np.pi**3)*trap(np.where(x > s_[0], I[o, i], 0), W[o])
    r = [gl.flux(j, e)/gl.budget(e) for e in E0]; return max(r), E0[int(np.argmax(r))]
def amin(cs, n, L=None):
    lo, hi = -16., 1.                                                                        # log10 of a in 1/eV
    for _ in range(30):
        m = (lo+hi)/2; lo, hi = (lo, m) if excess(10**m, cs, n, L)[0] < 1 else (m, hi)
    return 10**hi
def newton(r, a, n, x=np.linspace(1e-6, 400, 400001)):
    y = (1+a*x/r)**(-2*n)*np.exp(-(x/150)**2); return 2/np.pi*trap(np.sinc(x/np.pi)*y, x)-2/np.pi*trap(np.sinc(x/np.pi)*np.exp(-(x/150)**2), x)
print("\n3. THE SMALLEST a THE SKY ALLOWS.  Newton's pull changes by about -(4 n a/pi)/r.  Limit 4.5e-4 at 1 mm on a 1/r^2 potential (hep-ph/0611223) means 4 n a/pi < 4.5e-7 m")
print("   softening     c_s     n    a (m)      delay for light n a/c_s   shift 4na/pi (m)   Newton at 52 um    at 1 mm")
for L in (None, 40e-6):
    for cs in (.5, .1, .01):
        for n in (8, 12):
            a = amin(cs, n, L); am = a*gl.hbc; print(f"   {'none' if not L else '40 um':8s}  {cs:6.2f}  {n:4d}  {am:.1e}   {n*am/cs/c:.1e} s   {4*n*am/np.pi:.1e}   {newton(52e-6, am, n):+.1e}   {-4*n*am/np.pi/1e-3:+.1e}", flush=True)
print("\n4. A STAR.  Self-force on a uniform motion v along x, all k: drag is the odd part, Im g at w = k.v")
for v in (1e-3, .05, .3):
    x = np.linspace(-1, 1, 4001); print(f"   v = {v}, c_s = 0.1: largest |Im g| over directions = {abs(g(v*x+0j, 1., .3, .1, 8).imag).max():.1e}")
print("   in orbit, sound carried off/gravitational waves ~ (delay) Omega/c_s^5: least c_s for 1.3e-4, delay 2e-15 s: %.1e;  double pulsar orbit speed about 1e-3" % ((2e-15*2*np.pi/8834.5/1.3e-4)**.2))
print("\n5. OVERSHOOT CAN BE TINY.  g(w) = h(w) (1-i w b t0)/(1-i w t0), b = 1+T/t0: no term linear in w, |g| <= b")
T, t0 = 5e-21, 5e-7; w = 2*np.pi*3.7e5/1.2e4; print(f"   T = {T} s, t0 = {t0} s: overshoot {T/t0:.0e}; star (w about {w:.0f}/s) feels the delay times (w t0)^2 = {T*(w*t0)**2:.1e} s, limit 1e-28 s")
