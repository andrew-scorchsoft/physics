#!/usr/bin/env python3
"""Independent finite-rank controls for GIANT-PAPER-DRAFT (hostile review A).

No code from d425 is used.  Three separately coded routes to C_{k,N}(y):
 (L) localisation: every coloured partition, the weight (B.1)-(B.2) of 1912.13365 and the
     higher-source character (2.31) of 1507.05426, integrated against the Gaussian
     ensemble at tensor Gauss-Hermite nodes.  The round limit is a mean over a circle in
     delta and the mass derivative a circle in u=m^2 (both on the path u independent of
     delta, NOT the manuscript's path u=-delta^2).
 (R) the manuscript's rectangle sum (3.5) with J_N from (4.4), (5.2), (5.3) (U(N)) and
     (6.1)-(6.2) (SU(N)), recoded here.
 (S) the Fourier mode of the published spectral formula 2603.20083 PDF (10),(11),(14),(15),(33),
     multiplied by -2.  As printed, that overlap is short by exactly this constant compared
     with the same paper's own perturbative series (12) and large-N result (25);
     printed_normalisation() below tests this inside that paper, without localisation.
Exit status is nonzero if any comparison fails.
"""
import itertools, math, os, sys
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(_v, '1')
import numpy as np, mpmath as mp
from functools import lru_cache
mp.mp.dps = 25
fails = []
def check(name, a, b, tol):
    ok = abs(a-b) <= tol*max(1, abs(b))
    print(f"{'ok  ' if ok else 'FAIL'} {name}: {complex(a).real:.12g} {complex(b).real:.12g} diff {abs(a-b):.1e}", flush=True)
    if not ok: fails.append(name)

# ---------- (L) ----------
def parts(n, m=None):
    m = n if m is None else m
    if n == 0: yield (); return
    for a in range(min(n, m), 0, -1):
        for r in parts(n-a, a): yield (a,)+r
def coloured(k, N):
    if N == 1:
        for p in parts(k): yield (p,)
        return
    for j in range(k+1):
        for p in parts(j):
            for r in coloured(k-j, N-1): yield (p,)+r
def transpose(Y): return tuple(sum(1 for c in Y if c > b) for b in range(Y[0])) if Y else ()
def at(Y, i): return Y[i] if i < len(Y) else 0
def weight(x, Ys, e, f, u):
    """product over (i,j), boxes s in Y_i, of W(E); E as in (B.2), eps1=e, eps2=f."""
    T = [transpose(Y) for Y in Ys]; w = 1.0
    for i, Yi in enumerate(Ys):
        for al, col in enumerate(Yi):
            for be in range(col):
                for j in range(len(Ys)):
                    h = at(T[j], be)-(al+1); v = col-(be+1)
                    E = 1j*(x[j]-x[i]) - e*h + f*(v+1)
                    w = w*((E-1)**2+u)/(E*(E-e-f))
    return w
def dressed_powers(x, Ys, e, f, N):
    p = []
    for J in range(1, N+1):
        s = sum(xx**J for xx in x).astype(complex)
        for i, Y in enumerate(Ys):
            for al, col in enumerate(Y):
                for be in range(col):
                    c = x[i]/1j + al*e + be*f
                    s = s - 1j**J*(c**J+(c+e+f)**J-(c+e)**J-(c+f)**J)
        p.append(s)
    return p
def D_from_powers(p, N, var):
    e_ = [1.0]
    for m in range(1, N+1):
        e_.append(sum((-1)**(r-1)*e_[m-r]*p[r-1] for r in range(1, m+1))/m)
    dbl = lambda n: 0 if n % 2 else math.prod(range(1, n, 2))*var**(n//2)
    return sum((-1)**m*e_[m]*dbl(N-m) for m in range(N+1))
def localisation(k, N, y, SU=False, nodes=44, nd=16, rd=0.2, ru=0.3):
    nu = k*N+2                            # the summed sector is a polynomial of degree <= kN in u
    sig2 = 1/(4*math.pi*y); t, w = np.polynomial.hermite_e.hermegauss(nodes)
    t = t*math.sqrt(sig2); w = w/w.sum()
    idx = np.array(list(itertools.combinations(range(nodes), N))).T
    x = t[idx]; W = np.prod(w[idx], axis=0)
    for i in range(N):
        for j in range(i): W = W*(x[i]-x[j])**2
    W = W/W.sum()
    X = x-x.mean(axis=0) if SU else x; var = sig2*(1+1/N) if SU else sig2
    D = D_from_powers([sum(xx**J for xx in X) for J in range(1, N+1)], N, var)
    h = (W*D*D).sum(); num = 0; dis = 0
    for a in range(nd):
        dl = rd*np.exp(2j*math.pi*(a+.37)/nd); e, f = 1+dl, 1-dl
        for Ys in coloured(k, N):
            dr = D_from_powers(dressed_powers(X, Ys, e, f, N), N, var)
            for b in range(nu):
                u = ru*np.exp(2j*math.pi*b/nu); z = weight(X, Ys, e, f, u)/u
                num = num+2*(W*D*z*dr).sum()/h/(nd*nu); dis = dis+2*(W*z).sum()/(nd*nu)
    return num-dis

# ---------- (R) ----------
GH = {}
def gh(M):
    if M not in GH:
        t, w = np.polynomial.hermite_e.hermegauss(M); GH[M] = (t, w/w.sum())
    return GH[M]
def hermfun(n, t):                       # orthonormal polynomials H_j/sqrt(j!) at t (unit variance)
    H = [np.ones_like(t), t]
    for j in range(1, n): H.append((t*H[j]-math.sqrt(j)*H[j-1])/math.sqrt(j+1))
    return np.array(H[:n])
def U(n, A, B, sig, M=180, K=240):
    """(5.3)"""
    t, w = gh(M); psi = hermfun(n, t)*np.sqrt(w); C = A+B; L = 2.0
    th = (np.arange(K)+.5)*math.pi/K-math.pi/2; u = L*np.tan(th); tot = 0
    for ui, thi in zip(u, th):
        f1 = -A*B/((ui-sig*t)**2+C*C/4)
        tot = tot+(np.linalg.det(np.eye(n)+(psi*f1)@psi.T)-1)*L/np.cos(thi)**2
    return tot*(math.pi/K)/(-2*math.pi*A*B/C)
xs, ws = np.polynomial.legendre.leggauss(400)
def laplace(C, A, B):
    smax = 45/min(complex(A).real, complex(B).real)     # slowest decay is exp(-min(A,B) s)
    return (xs+1)*smax/2, ws*smax/2
def T_U(N, A, B, sig):
    """(5.2)"""
    C = complex(A+B); s, w = laplace(C, A, B)
    def I(d):
        term = np.ones_like(s, dtype=complex); S = term.copy()
        for j in range(1, N+1): term = term*s*(d+sig**2*s)/j; S += term
        return (w*np.exp(-C*s-sig**2*s*s)*S).sum()
    if abs(A-B) < 1e-9:                  # removable: circle average in A-B at fixed C
        return sum(T_U(N, A+r, B-r, sig) for r in 0.1*np.exp(2j*np.pi*(np.arange(12)+.2)/12))/12
    return 1-A*B*(I(A)-I(B))/(A-B)
def T_SU(N, A, B, sig, M=120):
    """(6.2) with the conditional average and divided by h_s/h_N of (6.1)"""
    if abs(A-B) < 1e-9:
        return sum(T_SU(N, A+r, B-r, sig, M) for r in 0.1*np.exp(2j*np.pi*(np.arange(12)+.2)/12))/12
    lam = -1/N; z, wz = gh(M); C = complex(A+B); s, w = laplace(C, A, B)
    # coefficients of 1/(t-xi), xi=z*sig+iC, in orthonormal Hermites
    osc = np.exp(1j*np.outer(z*sig, s))*(w*np.exp(-C*s-sig**2*s*s/2))
    c = []; pw = np.ones_like(s, dtype=complex)
    for j in range(N+1):
        if j: pw = pw*(-1j*sig*s)/math.sqrt(j)
        c.append(1j*(osc@pw))
    def H(t): return hermfun(N+1, t)
    Ha, Hb, Hz = H(z+1j*A/sig), H(z+1j*B/sig), H(z+0j)
    al, be, xi = z*sig+1j*A, z*sig+1j*B, z*sig+1j*C
    const = xi-al-be                     # g=t+const-AB/(t-xi)
    ga = al+const-A*B*sum(c[j]*Ha[j] for j in range(N+1))
    gb = be+const-A*B*sum(c[j]*Hb[j] for j in range(N+1))
    Ka = sum(lam**j*Hz[j]*Ha[j] for j in range(N+1)); Kb = sum(lam**j*Hz[j]*Hb[j] for j in range(N+1))
    r = sum((-1/N)**j for j in range(N+1))
    return (wz*(ga*Kb-gb*Ka)/(al-be)).sum()/r
def J(N, A, B, y, SU=False):
    sig = 1/math.sqrt(4*math.pi*y)
    return 1+U(N+1, A, B, sig)-U(N, A, B, sig)-2*(T_SU if SU else T_U)(N, A, B, sig)
def rect(k, N, y, SU=False, nd=8, rd=0.1):
    tot = 0
    for a in range(nd):
        d = rd*np.exp(2j*math.pi*(a+.31)/nd); e, f = 1+d, 1-d
        for p in range(1, k+1):
            if k % p == 0:
                q = k//p; tot = tot+2*(q*f-p*e)/(k*e*f*(e-f))*J(N, p*e, q*f, y, SU)/nd
    return tot

# ---------- (S) ----------
@lru_cache(None)
def overlap(N, t, SU):
    s = mp.mpf(1)/2+1j*mp.mpf(t)
    f = N*mp.pi/mp.sin(mp.pi*s)*mp.hyp3f2(1-N, 1-s, s, 2, 2, 1)
    def hh(s):
        ser = sum(mp.rf(-N-1, j)*mp.rf(-s, j)/mp.rf(-N-s, j)/mp.factorial(j)*mp.mpf(-1)**j/mp.mpf(N)**j for j in range(N+2))
        return mp.pi*ser*mp.binomial(N+s, s)/(mp.sin(mp.pi*s)*(1-2*s)*(1+mp.mpf(1)/N)**s)
    if SU: return complex((f+hh(s)+hh(1-s))*(2*s-1)**2)
    return complex((f+mp.pi*(mp.binomial(N+1-s, 1-s)-mp.binomial(N+s, s))/((2*s-1)*mp.sin(mp.pi*s)))*(2*s-1)**2)
def spectral(k, N, y, SU=False, h=0.06, tm=14):
    tot = 0
    for i in range(int(tm/h)):
        t = (i+.5)*h; s = .5+1j*t
        sg = sum(d**(1-2*s) for d in range(1, k+1) if k % d == 0)
        bes = complex(mp.besselk(1j*t, 2*mp.pi*k*y)*mp.exp(2*mp.pi*k*y))
        tot += 2*(overlap(N, t, SU)*2*math.sqrt(y)*k**(s-.5)*sg*bes).real*h/(2*math.pi)
    return -2*tot
def printed_normalisation():
    """Coefficient of 1/y at weak coupling from (10) with (14)-(15) against (12), SU(N) rational part,
    and the one-instanton mode at large N against (25).  Both ratios should be one; both are -2."""
    N = 40
    def g1(s):
        h = lambda s: mp.pi*mp.fsum(mp.rf(-N-1, j)*mp.rf(-s, j)/mp.rf(-N-s, j)/mp.factorial(j)*(-mp.mpf(1)/N)**j for j in range(N+2))*mp.gamma(N+s+1)*mp.rgamma(s+1)/mp.factorial(N)/(mp.sin(mp.pi*s)*(1-2*s)*(1+mp.mpf(1)/N)**s)
        return N*mp.pi/mp.sin(mp.pi*s)*mp.hyp3f2(1-N, 1-s, s, 2, 2, 1)+h(s)+h(1-s)
    with mp.workdps(40):
        nn = 24; res = mp.fsum(mp.mpf('.05')*w*g1(-1+mp.mpf('.05')*w) for w in [mp.expjpi(2*(j+mp.mpf('.3'))/nn) for j in range(nn)])/nn
        xi3 = mp.zeta(3)/(2*mp.pi)
        printed = res*9*2*xi3              # coefficient of 1/y, closing the contour to the left
        own = N*3*mp.zeta(3)/(2*mp.pi**2)*N*4*mp.pi   # (12) with lambda=4 pi N/y
    return complex(own/printed).real
def su2_lattice(k, y):
    """Dorigoni-Green-Wen SU(2) lattice sum, B_2=(9t-30t^2+9t^3)/(1+t)^5; C_D=(8/3)G_2."""
    B = lambda t: (9*t-30*t**2+9*t**3)/(1+t)**5
    tot = mp.mpf(0)
    for n in range(1, k+1):
        if k % n == 0:
            c = mp.mpf(k)/n
            tot += 2*mp.quad(lambda r: 2*mp.sqrt(y)*mp.exp(-mp.pi*y*(c/r-n*r)**2)*B(r*r), [0, .5*mp.sqrt(c/n), mp.sqrt(c/n), 2*mp.sqrt(c/n), 20])
    return float(tot/2*mp.mpf(8)/3)

if __name__ == '__main__':
    check('2603.20083: its (12) divided by the 1/y term of its (10),(14),(15)', printed_normalisation(), -2, 1e-9)
    print('U(N): all coloured partitions vs rectangle/Hermite formula vs 2603.20083 (33)')
    for N, k, y in [(1,2,1.),(2,1,1.),(2,2,1.),(2,3,1.),(2,4,1.),(2,2,.6),(3,1,1.),(3,2,1.),(3,3,1.5)]:
        n = {1: 60, 2: 50, 3: 26}[N]
        L = localisation(k, N, y, nodes=n); R = rect(k, N, y); S = spectral(k, N, y)
        check(f'U({N}) k={k} y={y} L-S', L, S, 3e-6 if N == 3 else 1e-7); check(f'U({N}) k={k} y={y} R-S', R, S, 1e-7)
    print('U(N), larger rank and charge: rectangle formula vs published spectral mode')
    for N, k, y in [(5,4,1.),(6,6,.8),(8,2,1.),(12,1,.5)]:
        check(f'U({N}) k={k} y={y} R-S', rect(k, N, y), spectral(k, N, y), 1e-6)
    print('SU(2): all coloured partitions vs rectangle formula vs known lattice sum')
    for k in (1, 2, 3):
        L = localisation(k, 2, 1., SU=True, nodes=50); R = rect(k, 2, 1., SU=True); S = su2_lattice(k, 1.)
        check(f'SU(2) k={k} L-lattice', L, S, 1e-7); check(f'SU(2) k={k} R-lattice', R, S, 1e-7)
    L = localisation(2, 3, 1., SU=True, nodes=26); check('SU(3) k=2 L-R', L, rect(2, 3, 1., SU=True), 3e-6)
    print('SU(N): rectangle formula vs (14)-(15) alone, whose omitted g^(2) is O(N^-N)')
    for N, k, y in [(8,1,1.),(9,2,1.),(10,3,1.)]:
        check(f'SU({N}) k={k} R-S', rect(k, N, y, SU=True), spectral(k, N, y, SU=True), 2e-5)
    print('FAILED '+', '.join(fails) if fails else 'all finite-rank comparisons pass')
    sys.exit(bool(fails))
