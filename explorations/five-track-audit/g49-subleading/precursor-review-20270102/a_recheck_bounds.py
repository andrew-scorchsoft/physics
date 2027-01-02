"""Attacks on the proof core of GIANT-PAPER-DRAFT: (3.6) at J=1, (5.2)-(5.4) at complex shifts and
far outside the bulk, size of T_N, the N^-1/2 term of section 8, and (6.1).
Imports only a_recheck_table.py (same author, this folder)."""
import sys, math, os
import numpy as np, sympy as sp
import a_recheck_table as r
from scipy.special import kv
bad = []
def ok(n, c, s=""): print(("ok   " if c else "FAIL ")+n, s); (None if c else bad.append(n))

# (3.5) -> (3.6) symbolically, with a general symmetric J to first order
p, q, d, J0, D = sp.symbols("p q d J0 D"); e, f = 1+d, 1-d
pair = 2*(q*f-p*e)/(p*q*e*f*(e-f))*(J0+d*D)+2*(p*f-q*e)/(p*q*e*f*(e-f))*(J0-d*D)
lim = sp.limit(sp.together(sp.expand(pair)), d, 0)
ok("(3.6) from (3.5)", sp.simplify(lim-(-2*(p+q)/(p*q)*J0+2*(q-p)/(p*q)*D)) == 0)
for k in range(1, 61):
    s = sum(-sp.Rational(2, a) if a*a == k else -sp.Rational(2*(a+k//a), k) for a in range(1, k+1) if k % a == 0 and a*a <= k)
    if s != -2*sp.divisor_sigma(k, 1)/sp.Integer(k): bad.append("J=1")
ok("J=1 gives -2 sigma_-1(k), k<=60", "J=1" not in bad)

# (5.4) with explicit constants, real and complex shifts, u inside, at the edge and far outside
t, w = np.polynomial.hermite_e.hermegauss(180); w = w/w.sum(); sg = .6
NN = 50; H = np.zeros((NN+1, len(t))); H[0] = 1; H[1] = t
for j in range(2, NN+1): H[j] = t*H[j-1]/math.sqrt(j)-math.sqrt((j-1)/j)*H[j-2]
grid = np.concatenate([np.linspace(-60, 60, 4001), np.geomspace(60, 1e6, 200), [0]])
worst = 0
for A, B in [(1, 1), (1, 2), (1+.1j, 2-.1j), (.95-.07j, 1.02+.08j), (2+.15j, 3+.1j)]:
    C = A+B; ph = lambda s: 1-A*B/(s*s+C*C/4); L = lambda s: 1/(1+s*s)
    gam = min((1-abs(ph(grid)))*(1+grid**2)); K = max(abs(1-ph(grid))*(1+grid**2)); K = max(K, abs(A*B))
    ok(f"gamma>0 for {A},{B}", gam > 0, f"gamma={gam:.3f} K={K:.3f}")
    C0 = math.exp(.5)*(K+K*K)
    for n in (1, 2, 5, 15, 40):
        for u in [0, .3, 1, 2*sg*math.sqrt(n), 2*sg*math.sqrt(n)+1, 10, 50, 1e3]:
            s = u-t*sg; M1 = (H[:n+1]*w*ph(s))@H[:n+1].T
            d1, d0 = np.linalg.det(M1), np.linalg.det(M1[:n, :n])
            M = (w*L(s)*(H[:n]**2).sum(0)).sum(); m = (w*L(s)*H[n]**2).sum()
            worst = max(worst, abs(d1-d0)/(C0*math.exp(-gam*M/2)*m), abs(d0)/math.exp(-gam*M/2))
            S = np.linalg.svd(M1[:n, :n], compute_uv=False)
            worst = max(worst, np.prod(S[:-1])/(math.exp(.5-gam*M/2)) if n > 1 else 0)
ok("bounds of section 5.2 hold, largest ratio to bound <=1", worst <= 1, f"{worst:.3f}")

# T_N ~ exp(-min(A,B) sqrt(N)/sigma) at fixed y
from mpmath import mp, mpf, quad, exp as mexp, factorial, linspace
mp.dps = 30
def TN(N, A, B, sg):
    C = A+B
    def dd(j): return sum(mpf(0) for _ in ())
    # tail form: T_N = AB * divided difference of the j>N tail of I
    def integrand(s):
        def tail(d):
            z = s*(d+sg**2*s); term = z**(N+1)/factorial(N+1); tot = term; j = N+1
            while term > tot*mpf(10)**-25: j += 1; term = term*z/j; tot += term
            return tot
        return mexp(-C*s-sg**2*s*s)*(tail(A)-tail(B))/(A-B)
    return A*B*quad(integrand, linspace(0, 12+4*math.sqrt(N)/sg, 9))
sg = mpf(1)/mp.sqrt(4*mp.pi)
prev = None
for N in (25, 100, 400):
    T = TN(N, mpf(1), mpf(2), sg); rate = -mp.log(T)/(mp.sqrt(N)/sg)
    print("    N", N, "T_N", mp.nstr(T, 6), "-log T sigma/sqrt N =", mp.nstr(rate, 5)); prev = rate
ok("T_N = exp(-O(sqrt N)), rate tends to min(A,B)=1", 0.8 < prev < 1.2)

# N^-1/2 term of section 8
for k, y in [(1, 1.), (2, 1.), (4, 1.5)]:
    sgy = 1/math.sqrt(4*math.pi*y); a = []
    for N in (20, 40):
        tot = 0
        for P in range(1, k+1):
            Q = k//P
            if k % P or P > Q: continue
            dU = lambda A, B: r.Ufun(N+1, A, B, sgy)-r.Ufun(N, A, B, sgy)
            if P == Q: tot += -2*dU(P, P)/P
            else:
                h = 1e-3; F = lambda x: dU(P*(1+x), Q*(1-x))
                tot += -2*(P+Q)/k*F(0)+2*(Q-P)/k*(8*(F(h)-F(-h))-F(2*h)+F(-2*h))/(12*h)
        a.append(complex(tot).real*math.sqrt(N))
    sig2 = sum(1/x**2 for x in range(1, k+1) if k % x == 0)
    want = -4/math.sqrt(math.pi)*k*sig2*math.sqrt(y)*kv(1, 2*math.pi*k*y)*math.exp(2*math.pi*k*y)
    ext = 2*a[1]-a[0]
    ok(f"N^-1/2 coefficient k={k} y={y}", abs(ext/want-1) < 2e-3, f"{a[0]:.5f} {a[1]:.5f} -> {ext:.5f} vs {want:.5f}")
# (6.1) exactly for N=2,3 from moments in X-space (single traceless Gaussian matrix, E tr X^2 etc.)
# N=2: D_s=-tr X^2/2+const, Var(tr X^2)=2*3 sigma^4;  N=3: D_s=tr X^3/3, <(tr X^3)^2>=3(N^2-1)(N^2-4)/N sigma^6
ok("(6.1) N=2", sp.Rational(6, 4)/2 == 1-sp.Rational(1, 2)+sp.Rational(1, 4))
ok("(6.1) N=3", sp.Rational(3*8*5, 3)/9/6 == sum(sp.Rational(-1, 3)**j for j in range(4)))
if bad: print("FAILED", bad); sys.exit(1)
print("all passed")
