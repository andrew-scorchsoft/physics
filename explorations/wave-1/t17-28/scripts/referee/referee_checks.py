"""Referee's independent checks for T17-28. Needs numpy and scipy. Under a minute.

R1  Count covariant kernels with spinors and two separate little-group phases.
R2  A helicity-two "energy tensor" on slices that is a covariant, conserved tensor at every
    depth, whose energy in a box L = c R tends to the true energy with a uniform bound.
    So tying L to R is not enough for the theorem. It fails when R and L grow independently.
R3  The author's logarithm (check C), redone with exact massless kinematics.
R4  An exact free-field failure of "integrate the bulk tensor first" (no perturbation theory).
"""
import numpy as np
from itertools import product
from scipy.integrate import quad
from scipy.special import erfcx
from scipy.linalg import expm

ok = True
def check(name, passed, info=""):
    global ok; ok &= bool(passed)
    print(("PASS  " if passed else "FAIL  ") + name + "  " + info)

# ---------------------------------------------------------------- R1
# lambda -> e^{ia} lambda, lambda' -> e^{ib} lambda'. Expand each spinor slot in the basis
# (lambda, lambda'); the coefficient is a power of <l l'> and [l l'] times a function of s.
def count(two_h, slots):
    n = 0
    for und in product((0, 1), repeat=slots):          # 0 = lambda, 1 = lambda'
        for dot in product((0, 1), repeat=slots):
            a = und.count(0) - dot.count(0); b = und.count(1) - dot.count(1)
            # kernel needs charges (2h, -2h); <ll'>^m gives (m, m), [ll']^m gives (-m, -m)
            m = two_h - a
            n += (b + m == -two_h)
    return n
T = [count(k, 2) for k in range(6)]; J = [count(k, 1) for k in range(6)]
check("R1 kernels for 2h=0..5", T == [6, 4, 1, 0, 0, 0] and J == [2, 1, 0, 0, 0, 0], f"T {T}  J {J}")

# ---------------------------------------------------------------- R2
# One-particle packet a(p) = <lambda xi>^{2h} exp(-p.K), K timelike, k = xi xi^dagger null.
# phi0(u,n) = int w dw a(w n) e^{iwu}, so |phi0|^2 ~ (n.k)^{2h} / [(n.K)^2+(n.x)^2]^{2+h}.
# Slice tensor: T^{mu nu}(x,y) = k(y) tau^{mu nu}(x), T^{y nu} = 0,
#   tau^{mu nu}(x) = int d^2n n^mu n^nu |phi0(n.x,n)|^2  (n = (1, unit vector)).
# Its matrix element is supported on parallel momenta, so step 2 says nothing about it.
h = 2
g = np.diag([1., -1, -1, -1])
ct, wt = np.polynomial.legendre.leggauss(80); ph = 2*np.pi*np.arange(120)/120
C, P = np.meshgrid(ct, ph, indexing="ij"); Sn = np.sqrt(1-C**2)
N = np.stack([np.ones_like(C), Sn*np.cos(P), Sn*np.sin(P), C], -1).reshape(-1, 4)
W = np.repeat(wt, 120)*2*np.pi/120
def dens(x, K, k): return (N@g@k)**(2*h)/((N@g@K)**2+(N@g@x)**2)**(2+h)
def tau(x, K, k): return np.einsum("i,ia,ib->ab", W*dens(x, K, k), N, N)
rng = np.random.default_rng(1); worst = cons = 0
K0 = np.array([1.5, .2, -.1, .3]); k0 = np.array([1., .6, 0, .8])
for _ in range(5):
    A = rng.normal(size=(4, 4))*.35; L = expm((A-A.T)@g)          # random Lorentz matrix
    assert np.allclose(L.T@g@L, g)
    x = rng.normal(size=4); a = tau(L@x, L@K0, L@k0); b = L@tau(x, K0, k0)@L.T
    worst = max(worst, abs(a-b).max()/abs(b).max())
    e = 1e-4; D = sum(g[m, m]*g[m, m]*(tau(x+e*np.eye(4)[m], K0, k0)-tau(x-e*np.eye(4)[m], K0, k0))[m]/(2*e) for m in range(4))
    cons = max(cons, abs(D).max()/abs(b).max())
check("R2 helicity-2 slice tensor is covariant, conserved", worst < 1e-6 and cons < 1e-5, f"defects {worst:.1e}, {cons:.1e}")

# Smooth cut-off: 1 for |t|<1, 0 for |t|>2, as H3 asks.
def cut(t):
    t = np.clip(np.abs(t), 1+1e-12, 2-1e-12) if np.ndim(t) else min(max(abs(t), 1+1e-12), 2-1e-12)
    return 1/(1+np.exp(np.clip(1/(2-t)-1/(t-1), -700, 700)))
# depth profile k = -d^2/dy^2 (1+y^2)^{-1/2}: integral zero, tail -2/|y|^3
kprof = lambda y: (1-2*y*y)/(1+y*y)**2.5
def depth(Lc):  # int chi(y/L) k = -2 int_L^{2L} (1-chi) k, since int k = 0
    return -2*(quad(lambda y: (1-cut(y/Lc))*kprof(y), Lc, 2*Lc, limit=200)[0] + quad(kprof, 2*Lc, np.inf)[0])
x0, w0 = np.polynomial.legendre.leggauss(400)
F = lambda s: 2*np.pi*sum(w0*np.sqrt(4-s*s)/2*cut(np.sqrt(s*s+((x0+1)*np.sqrt(4-s*s)/2)**2))*(x0+1)*np.sqrt(4-s*s)/2) if abs(s) < 2 else 0.
sg = np.linspace(-60, 60, 6001)
def box(scale, R, Lc):      # energy found in box, packet D_kappa psi has K -> kappa K
    K = np.array([scale, 0, 0, 0.]); k = np.array([1, 0, 0, 1.])
    # direction integral at fixed s depends on n only through (n.k); amplitude normalised below
    dirn = np.sum(W*(N@g@k)**(2*h)); prof = 1/(scale**2+sg**2)**(2+h)
    Fv = np.interp(sg/R, *Ftab)*R*R
    return depth(Lc)*dirn*np.trapezoid(Fv*prof, sg)
tt = np.linspace(-2, 2, 801); Ftab = (tt, np.array([F(t) for t in tt]))
def true_energy(scale):     # int d^2n int w^2 |a|^2 dw, up to the same constant (Parseval)
    from math import factorial
    m = 2*h+2; dirn = np.sum(W*(N@g@np.array([1, 0, 0, 1.]))**(2*h))
    return 2*np.pi*dirn*factorial(m)/(2*scale)**(m+1)/factorial(1+h)**2
ref = box(1., 160., 160.)/true_energy(1.)
rows = [(R, box(1., R, R)/true_energy(1.)/ref, box(2., R, R)/true_energy(2.)/ref) for R in (10., 40., 160.)]
print("      box L=R: (energy found)/(true energy) for two packets, one overall constant:")
for r in rows: print("        R=%5.0f  %.4f  %.4f" % r)
check("R2 tied box L=R gives the right energy for helicity 2", all(abs(v-1) < .01 for v in rows[-1][1:]))
cs = [box(1., 160., c*160.)/true_energy(1.)/ref for c in (.5, 1, 2)]
check("R2 but the answer depends on the shape L/R", abs(cs[0]-4) < .05 and abs(cs[2]-.25) < .01, "L/R=1/2,1,2: "+", ".join(f"{c:.3f}" for c in cs))
bound = max(box(sc, R, R)/true_energy(sc)/ref for sc in (.1, .3, 1, 3, 9) for R in (2, 5, 20, 80))
check("R2 tied box obeys a uniform bound by C * H", bound < 2, f"largest ratio {bound:.3f}")

# ---------------------------------------------------------------- R3
# extra = -1 - < (|q|^2-k^2) A(k,L) >, q Gaussian of width 1/R, k^2 = |q|^2-(|p+q|-|p|)^2 exactly.
def extra(R, Lc, E=1.):
    A = lambda k: Lc*np.sqrt(np.pi/2)*erfcx(k*Lc/np.sqrt(2))/k
    q = np.linspace(1e-3, 7, 300)/R; c, w = np.polynomial.legendre.leggauss(300)
    th = np.pi*(c+1)/2; Q, Th = np.meshgrid(q, th, indexing="ij")
    k = np.sqrt(np.maximum(Q**2-(np.sqrt(E*E+2*E*Q*np.cos(Th)+Q*Q)-E)**2, 1e-300))
    wt3 = 2*np.pi*Q**2*np.sin(Th)*np.exp(-Q**2*R**2/2)*R**3/(2*np.pi)**1.5
    return -1-np.trapezoid(((wt3*(Q**2-k**2)*A(k))@(w*np.pi/2)), q)
v = [extra(300., r*300.) for r in (3, 10, 30)]
sl = np.diff(v)/np.diff(np.log([3, 10, 30]))
check("R3 logarithmic drift survives exact kinematics", abs(sl[-1]+1) < .02, f"values {v[0]:.2f} {v[1]:.2f} {v[2]:.2f}, slopes {sl[0]:.3f} {sl[1]:.3f}")

# ---------------------------------------------------------------- R4
# Free 5D scalar with potential V = u''/u, u^2 = 1/(pi(1+z^2)): V -> 0 (gapless), -d^2+V >= 0,
# edge mode u normalisable. Add v (d^M d^N - eta^{MN} box)(c(z) :Phi^2:) with c = pi(1+z^2).
# <p'|c Phi^2|p> = 2 c u^2 = 2 at every depth, so the extra T^00 is -2 v |q|^2 at every depth.
z = np.linspace(-6, 6, 7); u = lambda z: 1/np.sqrt(np.pi*(1+z*z)); c = lambda z: np.pi*(1+z*z)
V = lambda z: (2*z*z-1)/(1+z*z)**2; e = 1e-3
check("R4 free edge mode: u''=Vu, u normalised, c u^2 = 1 at every depth",
      np.allclose((u(z+e)-2*u(z)+u(z-e))/e**2, V(z)*u(z), atol=1e-5) and abs(quad(lambda s: u(s)**2, -np.inf, np.inf)[0]-1) < 1e-9
      and np.allclose(c(z)*u(z)**2, 1), "so int dz T'^00 diverges like L|q|^2 for every q != 0")
print("\nALL PASS" if ok else "\nSOMETHING FAILED"); raise SystemExit(0 if ok else 1)
