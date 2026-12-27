"""Can drag alone hide the glow, with the pull relativistic at every boost?  Two tests.

A. THE POISSON BOUND.  Z(p) = -i w chi(p).  If the hidden medium is locally passive, Re Z >= 0 in the forward tube, so
     Re Z(iY,0) >= int P_Y(q) w D(q) d^4q,   P_Y = (8/pi^3) Y^4 / |q^2 - (w+iY)^2|^4.
   Checks the kernel (norm; reproduces a known function) and shows that D ~ k^4 rho(s) breaks passivity in the sense of PROOF.md section 7 (the medium itself is sound).
B. AIR SHOWERS.  The drag that lets matter hand momentum P to the medium also acts in every collision.
   D = (8 pi G/s) Dh(s,k).  A collision emits  dn/dlnk = N_s(k) B,   N_s = int ds Dh/(pi s),
   where B is the number of gravitons per unit ln k that Einstein's theory gives, B = (4G/pi)|t|(ln(S/|t|)+1).
   Glow: int s ds |g|^2/(2 Dh) >= (int |g| ds)^2/(2 pi N_s)  (Cauchy-Schwarz).  So quiet vacuum <-> loud showers.
"""
import numpy as np
from scipy.integrate import quad, dblquad
from law import step
rng = np.random.default_rng(5)
print("A. Poisson kernel")
def P(w, k, Y): return 8/np.pi**3*Y**4/np.abs(k*k-(w+1j*Y)**2)**4
# with u = w+k, v = w-k:  |q^2-(w+iY)^2|^2 = (u^2+Y^2)(v^2+Y^2), so the integral factorises; do it numerically
h = lambda n: quad(lambda x: x**n/(1+x*x)**2, -np.inf, np.inf)[0]
nrm = 8/np.pi**3*4*np.pi/4*.5*.5*(2*h(2)*h(0)-2*h(1)**2)
print("   integral of the kernel (should be 1): %.6f" % nrm)
# test function, bounded and analytic in the tube: f = 1/(1 + M^2 + p^2 - 2 i w)  (damped wave)
f = lambda w, k: 1/(2+k*k-w*w-2j*w)
v = dblquad(lambda k, w: 4*np.pi*k*k*P(w, k, .7)*f(w, k).real, -60, 60, 0, 60, epsabs=1e-7)[0]
print("   reproduces 1/(2+p^2-2iw) at w = 0.7i: %.6f, exact %.6f" % (v, f(.7j, 0).real))
kap = 1.
def Zk4(w, kv):                                                 # chi = (k.k)^2 X(p^2), X = 1/(Q(kap+Q)), Q = sqrt(p^2)
    k2 = (kv**2).sum(-1); Q = np.sqrt(k2-w*w+0j); return -1j*w*k2**2/(Q*(kap+Q))
a = rng.normal(size=(200000, 4))*3; b = rng.normal(size=(200000, 4)); b[:, 0] = np.linalg.norm(b[:, 1:], axis=1)*(1+rng.exponential(1, 200000))
z = Zk4(a[:, 0]+1j*b[:, 0], a[:, 1:]+1j*b[:, 1:]); z0 = Zk4(a[:, 0]+1j*b[:, 0], a[:, 1:]+0j)
print("   drag D ~ k^4 rho(s): least Re Z/|Z| for real k = %.2e (never negative: total energy is fine)" % (z0.real/abs(z0)).min())
print("                        least Re Z/|Z| in the whole tube = %.2f (negative: not locally passive)" % (z.real/abs(z)).min())

print("\nB1. Soft emission by brute force: quanta per ln k from a 2->2 collision, over (G |t|), against (4/pi)(ln(S/|t|)+1)")
L_ = np.longdouble
def emit(E, pt, k, s, n=3000):
    """massless hard particles, cm frame, energy E each, transverse kick pt; quantum of energy k, mass^2 s"""
    E, pt, k, s = L_(E), L_(pt), L_(k), L_(s); th = 2*np.arcsin(pt/(2*E)); q = E*np.array([[1, 0, 0, 1], [1, 0, 0, -1], [1, np.sin(th), 0, np.cos(th)], [1, -np.sin(th), 0, -np.cos(th)]]); sg = np.array([-1, -1, 1, 1])
    kk = np.sqrt(k*k-s); eta = np.diag([-1., 1, 1, 1]).astype(L_)
    # log grid about each axis: use polar angle about z with fine log spacing, both hemispheres
    lt = np.linspace(np.log(1e-3*th), np.log(L_(np.pi)/2), n); ph = (np.arange(180)+.5)*2*np.pi/180
    tot = 0
    for hemi in (0, 1):
        T_, PH = np.meshgrid(np.exp(lt), ph, indexing='ij'); c = np.cos(T_)*(1 if hemi == 0 else -1); sn = np.sin(T_)
        Pv = np.stack([np.full_like(c, k), kk*sn*np.cos(PH), kk*sn*np.sin(PH), kk*c], -1)
        T = 0
        for i in range(4):
            d = -q[i, 0]*Pv[..., 0]+(q[i, 1:]*Pv[..., 1:]).sum(-1)
            T = T+sg[i]*np.einsum('a,b,ij->ijab', q[i], q[i], 1/d)
        Tl = np.einsum('ac,ijcd,db->ijab', eta, T, eta); TT = (T*Tl).sum((-1, -2)); tr = np.einsum('ab,ijab->ij', eta, T)
        I = TT-(tr**2)/(2 if s == 0 else 3)
        w = sn*T_*(lt[1]-lt[0])*2*np.pi/180; w[0] /= 2; w[-1] /= 2
        tot += (I*w).sum()
    return 8*np.pi*tot*kk*k/((2*np.pi)**3*2)/(pt*pt)
for E, pt in ((10, 1), (30, 1), (100, 1), (300, 1)):
    S = 4*E*E; print(f"   S/|t| = {S/pt**2:8.0e}: massless {emit(E, pt, 1e-2*E, 0):6.2f}, light quantum {emit(E, pt, 1e-2*E, (1e-5*pt)**2):6.2f}, formula {4/np.pi*(np.log(S/pt**2)+1):6.2f}")

MP = 1.220890e28; G = 1/MP**2; hbc = 1.973270e-7; H0 = 67.4e3/299792458/(3.085678e22/hbc)
zz = np.linspace(0, 1, 400); path = np.trapezoid((1+zz)**-5/(H0*np.sqrt(.315*(1+zz)**3+.685)), zz); cm3 = (hbc*100)**3
sm = np.geomspace(1e-10, 1e12, 200001); g1 = abs(step(1/(1-1j*np.sqrt(sm)), 6, 3)); I1 = np.trapezoid(g1, sm); I1c = np.trapezoid(np.minimum(g1, 1), sm)
print("\nB2. int |g1| ds = %.2f kap^2 with overshoot, %.2f with g1 capped at 1; sharp cut-off: 1" % (I1, I1c))
print("   Air shower of energy E: nucleon target, |t| = (0.5 GeV)^2.  Energy share lost to the medium per collision = N_s B <= f")
def glow(K, L, f, E, pt=5e8):
    B = 4*G/np.pi*pt**2*(np.log(2*9.4e8*E/pt**2)+1); Ns = f/B; kap = hbc/L
    e = G/(8*np.pi**3)*kap**4/(2*np.pi*Ns)*K**3/4             # sharp cut-off in s; best split over k (Cauchy-Schwarz again)
    return e*path*cm3**-1, B, Ns
BUD = 5.8e-7
print("     E (eV)   length    B         N_s allowed   least glow energy (eV/cm^3)   over the 5.8e-7 budget by")
for E in (1e18, 1e19, 1e20):
    for L in (10e-6, 40e-6):
        e, B, Ns = glow(E, L, 1., E); print(f"    {E:.0e}   {L*1e6:4.0f} um   {B:.1e}   {Ns:.1e}       {e:.1e}                      {e/BUD:.0e}")
e = glow(1e20, 10e-6, 1., 1e20)[0]; print("   length at which 1e20 eV showers stop closing it: %.1e m" % (10e-6*(e/BUD)**.25))
e = glow(1e19, 10e-6, 1., 1e19)[0]; print("   same with 1e19 eV showers: %.1e m" % (10e-6*(e/BUD)**.25))
print("   time for such a pair to form, 2K/kap^2, K = 1e20 eV, 10 um: %.1e s" % (2e20/(hbc/10e-6)**2*6.58e-16))
