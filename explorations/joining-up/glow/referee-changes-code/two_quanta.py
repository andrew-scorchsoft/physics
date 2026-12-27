"""Section 4, Theorem 2.  Own code, shares nothing with the other folders.
A. Pair amplitude for two unequal moving kicks, from second-order time evolution of the field modes, for each kind of noise.
B. The two-quanta chance as a norm.  Record quanta f and decoherence quanta x overlap: <f|x> = -iF/2.  Check the matrix against the
   positivity of the record's weight, then compare the chance with and without pair spin 0.
C. The floor at fixed pair momentum P, in several frames.
Run: OMP_NUM_THREADS=1 python two_quanta.py   (about 15 s)"""
import numpy as np
from scipy.integrate import solve_ivp
rng = np.random.default_rng(11)
m = 1.

print("A. kicks (w1, k) and (w2, -k), pair energy w1+w2.  Amplitude over exact X, or X + 2 m^2 for two decoherence kicks")
def amplitude(c, w1, w2, k, kind, tau=60.):
    """second-order coefficient of a1 a2 in the mode equation  u'' + E^2 u + m^2[(1+f)^2 - 1 + 2x(1+f)] u = 0"""
    w = (w1+w2)/2; q = np.sqrt(w*w-m*m)
    Ea2 = w*w+k*k+2*q*k*c; Eb2 = w*w+k*k-2*q*k*c               # line between the kicks after kick 1, after kick 2
    contact = 0. if kind == "xx" else 2.                       # f^2 -> 2 f1 f2;  2 x f -> 2 x1 f2;  x x -> nothing
    def rhs(t, y):
        g = np.exp(-t*t/2/tau**2); k1 = g*np.exp(-1j*w1*t); k2 = g*np.exp(-1j*w2*t); u0 = np.exp(1j*w*t)
        a, da, b, db, z = y
        u2 = -m*m*(2*k1*b+2*k2*a+contact*k1*k2*u0)             # source of the second-order mode
        return [da, -Ea2*a-2*m*m*k1*u0, db, -Eb2*b-2*m*m*k2*u0, u2*np.exp(1j*w*t)]
    s = solve_ivp(rhs, (-6*tau, 6*tau), np.zeros(5, complex), rtol=1e-9, atol=1e-11, max_step=.5)
    return s.y[4, -1]/(np.sqrt(np.pi)*tau)                     # pulses overlap for sqrt(pi) tau
def dd(c, w1, w2, k):
    w = (w1+w2)/2; q = np.sqrt(w*w-m*m); a = k*k+w1*w2; return a-2*q*k*c, a+2*q*k*c
w1, w2, k = 2.1, .7, 2.6
for c in (0., .45, .95):
    d1, d2 = dd(c, w1, w2, k); X = 4*m**4*(1/d1+1/d2)-2*m*m
    print(f"   cos {c:.2f}: X = {X:8.4f};  ff {amplitude(c,w1,w2,k,'ff').real:8.4f}   fx {amplitude(c,w1,w2,k,'fx').real:8.4f}"
          f"   xx {amplitude(c,w1,w2,k,'xx').real:8.4f} (X+2 = {X+2:.4f})")

print("B. overlap matrix G = [[M,-iF/2],[iF/2,D]]: positive exactly when the weight of (histories, record) is")
bad = 0
for _ in range(400):
    M, F = rng.uniform(.2, 2, 2); D = F*F/4/M*rng.choice([.9, 1.1]); z = np.linspace(-1.5, 1.5, 9)
    K = np.exp(-(.3-F*(z[:, None]+z)/2)**2/2/M-.5*D*(z[:, None]-z)**2)      # weight at record value 0.3
    K = K/np.sqrt(np.outer(np.diag(K), np.diag(K)))
    bad += (np.linalg.eigvalsh(K)[0] > -1e-13) != (np.linalg.eigvalsh([[M, -.5j*F], [.5j*F, D]])[0] > 0)
print("   disagreements in 400:", bad)
x, wx = np.polynomial.legendre.leggauss(40); wx = wx/2
def chance(M1, D1, F1, M2, D2, F2, Xn):
    """sum over directions of |X(n) B1 B2 + 2 m^2 x1 x2|^2 with B = f + x, by explicit tensors; returns all, without spin 0"""
    G1, G2 = [np.array([[M, -.5j*F], [.5j*F, D]]) for M, D, F in ((M1, D1, F1), (M2, D2, F2))]
    B = np.ones(2); e = np.array([0, 1.]); psi = np.array([v*np.outer(B, B)+2*np.outer(e, e) for v in Xn])
    nrm = lambda p: sum(a*np.einsum('ij,ik,jl,kl', v.conj(), G1, G2, v).real for a, v in zip(wx, p))
    return nrm(psi), nrm(psi-np.einsum('n,nij->ij', wx, psi))
lo_all, lo_cut, worst = 9e9, 9e9, 0
for _ in range(6000):
    k = 10**rng.uniform(-1, 1); w1, w2 = rng.uniform(-k, k, 2)
    if w1+w2 < 2.02: continue
    d1, d2 = dd(x, w1, w2, k); Xn = 4*(1/d1+1/d2)-2; Xc = Xn-wx@Xn
    F1, F2 = rng.choice([-1, 1], 2)*10**rng.uniform(-1, 1, 2); r1, r2 = 10**rng.uniform(-1.5, 1.5, 2)
    M1, M2 = abs(F1)*r1/2, abs(F2)*r2/2; D1, D2 = F1*F1/4/M1, F2*F2/4/M2       # least decoherence allowed
    a, b = chance(M1, D1, F1, M2, D2, F2, Xn); f = abs(F1*F2)
    lo_all = min(lo_all, a/(f*(wx@Xn**2))); lo_cut = min(lo_cut, b/(f*(wx@Xc**2)))
    worst = max(worst, abs(b/((M1+D1)*(M2+D2)*(wx@Xc**2))-1))
print(f"   without spin 0: chance = N1 N2 sum|X'|^2 to {worst:.0e};  least chance/floor = {lo_cut:.4f} (theorem: >= 1)")
print(f"   with spin 0 kept: least chance/(|F1 F2| sum|X|^2) = {lo_all:.4f}   (below 1 means the old bound is false)")

print("C. floor for F = 1/Q^2 and F = 1/Q (pure friction): (1/2) int d4p1 |F1 F2| <|X'|^2>, kicks with Q > 0.1 m, pair mass 3 m")
def floor(rap, pw, n=400000):
    """P has rapidity rap.  Kicks are drawn in the LAB frame's own invariants, amplitude from invariants d1, d2."""
    r = np.random.default_rng(5); ms = 3.; P = np.array([ms*np.cosh(rap), 0, 0, ms*np.sinh(rap)])
    # sample (Q1^2, Q2^2) and the direction in the pair frame, then boost everything and rebuild d1, d2 from four-vectors
    A, B = (.01*np.exp(r.uniform(0, 12, (2, n)))); w1 = (B-A+ms*ms)/2/ms; kk = np.sqrt(A+w1*w1)
    jac = np.pi*kk/ms*A*B*144                                  # d4p1 = (pi k/sqrt s) dQ1^2 dQ2^2
    q = np.sqrt(ms*ms/4-1); cs = x
    ch, sh = np.cosh(rap), np.sinh(rap); bo = lambda e, z: (e*ch+z*sh, z*ch+e*sh)
    ct = r.uniform(-1, 1, n); st = np.sqrt(1-ct*ct); p1 = np.array([*bo(w1, kk*ct)[:1], kk*st, 0*kk, bo(w1, kk*ct)[1]])
    out = []
    for c in cs:                                               # pair direction at angle c to k1
        s_ = np.sqrt(1-c*c); nz = c*ct-s_*st; nx = c*st+s_*ct
        e, z = bo(ms/2, q*nz); l = np.array([e, q*nx, 0*nx, z])-p1
        d1 = 1-l[0]**2+l[1]**2+l[3]**2; l2 = np.array([P[0]-e, -q*nx, 0*nx, P[3]-z])-p1
        d2 = 1-l2[0]**2+l2[1]**2+l2[3]**2; out.append(4*(1/d1+1/d2))
    X = np.array(out); X = X-wx@X
    f = jac*(A*B)**(-pw/2)*(wx@X**2)/2; return f.mean(), f.std()/np.sqrt(n)
for pw in (2, 1): print(f"   1/Q^{pw}: " + "   ".join("rapidity %g: %.4g +- %.1g" % (r, *floor(r, pw)) for r in (0, 1, 3)))
