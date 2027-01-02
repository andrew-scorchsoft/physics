"""Fresh check of the normalisation of arXiv:2603.20083v2, eqs (10),(14),(15),(33).

Written without using the repository's other scripts.  Three separate tests of the overall constant, none of which uses the instanton character of 1507.05426 (k=1 uses (A3)):
 (a) one-loop term of definition (7)-(8), worked out by Wick contraction;
 (b) residue at s=1 of the paper's own large-N data (21)-(22), against (25),(28);
 (c) one-instanton term of (7)-(8) with the paper's own weight (A3), done as a
     direct Gaussian integral, against the k=1 Fourier mode of (10),(11),(33).
Each returns the number by which (10) has to be multiplied.
"""
import sys
import mpmath as mp
from mpmath import mpf, pi, gamma, zeta, binomial, sin, hyp3f2, hyp2f1, besselk, quad, exp, sqrt
mp.mp.dps = 25
bad = []
def ok(name, a, b, tol):
    e = abs(mpf(a)-mpf(b)); print(f"{name}: {mp.nstr(a,15)} vs {mp.nstr(b,15)}"); 
    if e > tol*(1+abs(b)): bad.append(name); print("   FAIL")

xi = lambda s: pi**(-s/2)*gamma(s/2)*zeta(s)
def f(N, s): return N*pi/sin(pi*s)*hyp3f2(1-N, 1-s, s, 2, 2, 1)
def h_half(N, s, J=None):
    # 2F1(-N-1,-s;-N-s;-1/N) is a terminating series.  At s -> 1-s with integer s the lower
    # parameter is a non-positive integer: terms j > J=N+1-s then have an extra pole, and
    # contribute pieces of relative size N^-N, not rational functions of N.  These belong to the
    # paper's g^(2) class.  The rational-in-N part, which (13)-(15) is meant to give, is j <= J.
    J = N+1 if J is None else J
    F = mp.fsum(mp.rf(-N-1, j)*mp.rf(-s, j)/mp.rf(-N-s, j)/mp.factorial(j)*(-mpf(1)/N)**j for j in range(J+1))
    return pi*F*binomial(N+s, s)/(sin(pi*s)*(1-2*s)*(1+mpf(1)/N)**s)
gSU1 = lambda N, s, J=None: f(N, s)+h_half(N, s)+h_half(N, 1-s, J)
gU = lambda N, s: f(N, s)+pi*(binomial(N+1-s, 1-s)-binomial(N+s, s))/((2*s-1)*sin(pi*s))

def residue(F, s0, r=mpf(1)/8, n=64):
    return mp.fsum(F(s0+r*mp.expjpi(2*mpf(j)/n))*r*mp.expjpi(2*mpf(j)/n) for j in range(n)).real/n

print("(a) one-loop.  C_D|1-loop = 24 zeta(3) c_N/(4 pi y), c_N = N^2 for SU(N), N^2-1 for U(N)")
# E* zero mode is symmetric, so the integral is twice the xi(2s-1) y^{1-s} half, closed to the right.
for N in (2, 3, 5, 8):
    loop = lambda g: -2*residue(lambda s: g(N, s)*(2*s-1)**2*xi(2*s-1), mpf(2))     # coefficient of 1/y
    ok(f"  U({N}) factor", 24*zeta(3)*(N**2-1)/(4*pi)/loop(gU), -2, 1e-12)
    ok(f"  SU({N}) factor, rational-in-N part, one loop", 24*zeta(3)*N**2/(4*pi)/loop(lambda N, s: gSU1(N, s, N-1)), -2, 1e-12)
    two = -2*residue(lambda s: gSU1(N, s, N-2)*(2*s-1)**2*xi(2*s-1), mpf(3))         # coefficient of 1/y^2
    want = -(mpf(3*N*(N+1)**2+2)/(N*(N+1)))*15*zeta(5)*(4*pi*N)**2/(32*pi**4)         # first bracket of (12)
    ok(f"  SU({N}) factor, rational-in-N part, two loops", want/two, -2, 1e-12)
    print(f"    (literal continuation of (15) at SU({N}), one loop: {mp.nstr(24*zeta(3)*N**2/(4*pi)/loop(gSU1), 12)})")
    # tie this to (12):  N*3 zeta(3) lambda/(2 pi^2), lambda = 4 pi N/y
    ok(f"  (12) itself at N={N}", N*3*zeta(3)*(4*pi*N)/(2*pi**2), 24*zeta(3)*N**2/(4*pi), 1e-15)
    # finite at s=1, and no O(y^0) term at weak coupling: C(N) must be rescaled as well
    ok(f"  U({N}) g(1) finite", residue(lambda s: gU(N, s), mpf(1)), 0, 1e-15)

print("(b) large-N residue at s=1 using (21),(22)")
fl = lambda s: mp.tan(pi*s)*gamma(s-1)**2/(2**(2*s)*sqrt(pi)*gamma(s+mpf(1)/2))
hl = lambda s: gamma(s-1)/(1-2*s)
# check (21)-(22) against (14),(33) first, so that the large-N data share their normalisation
s = mpf('0.5')+mpf('1.3')*mp.j
for N in (200,):
    lead = sum(N**(1-t)*(fl(t)+hl(t)) for t in (s, 1-s))
    ok("  (33)/(21)+(22) at N=200, s=1/2+1.3i", (gU(N, s)/lead).real, 1, 2e-2)
y = mpf(1); k = 1
def Ek(s, k=1): return 2*sqrt(y)*mpf(k)**(s-mpf(1)/2)*mp.fsum(mpf(d)**(1-2*s) for d in range(1, k+1) if k % d == 0)*besselk(s-mpf(1)/2, 2*pi*k*y)*exp(2*pi*k*y)
for k in (1, 2, 3, 4):
    r = -2*residue(lambda s: (fl(s)+hl(s))*(2*s-1)**2*Ek(s, k), mpf(1))
    ok(f"  charge {k}: factor to get -2 sigma_-1", -2*mp.fsum(mpf(1)/d for d in range(1, k+1) if k % d == 0)/r, -2, 1e-12)
# same for the next term, c_1^(1)=1/2 of the appendix: pole at s=3/2
r = -2*residue(lambda s: (fl(s)+hl(s))*(2*s-1)**2*Ek(s, 1), mpf(3)/2)
ok("  E(3/2): factor to get -1/2 E(3/2)", -Ek(mpf(3)/2, 1)/gamma(mpf(3)/2)/r, -2, 1e-12)
# constant (28): -2[g(1)] + 2N.. compare -2*(C(N) - constant part of the s=1 residue) with 2N-logN-2+2(1/12... )
for N in (60,):
    g1 = gU(N, mpf(1)+mpf('1e-9')).real
    zero = lambda s: xi(2*s)*y**s+xi(2*s-1)*y**(1-s)
    resid = -2*residue(lambda s: N**(1-s)*(fl(s)+hl(s))*(2*s-1)**2*zero(s), mpf(1))
    E1hat = pi*y/3+2*mp.euler-mp.log(4*pi*y)
    Ct = -2*(g1+resid)+E1hat
    print("  -2*(C(N)+res)+E1hat  minus (2N-log N-2) at N=60:", mp.nstr(Ct-(2*N-mp.log(N)-2), 8), "(should be O(1/N))")
    if abs(Ct-(2*N-mp.log(N)-2)) > 0.1: bad.append("C tilde")

print("(c) one instanton, U(2): (7)-(8) with weight (A3)")
def spectral(g, N, k, y, T=14):
    F = lambda t: (g(N, mpf(1)/2+mp.j*t)*(2*mp.j*t)**2*2*sqrt(y)*mp.fsum(mpf(d)**(-2*mp.j*t) for d in range(1, k+1) if k % d == 0)
                   * mpf(k)**(mp.j*t)*besselk(mp.j*t, 2*pi*k*y)).real
    return quad(F, mp.linspace(0, T, 8))*2/(2*pi)*exp(2*pi*k*y)
def one_inst_U2(y):
    # variables a1,a2; weight exp(-2 pi y a^2) a12^2; D = a1 a2 + c, c fixed by orthogonality to 1
    # A3: -m^2 sum_l [(a+i)^2]/[(a+i)^2+1] at m=0, a=a_{lj}.  Sources: a^p -> a^p - [a^p+(a+2i)^p-2(a+i)^p]
    sg2 = 1/(4*pi*y)
    c = sg2             # <a1 a2> = -sigma^2 for the U(2) Gaussian with squared Vandermonde (checked below)
    # work with u=a12, v=(a1+a2)/2;  v has variance sg2/2, u has weight e^{-u^2/(4 sg2)} u^2
    wu = lambda u: exp(-u*u/(4*sg2))*u*u
    Zu = quad(wu, mp.linspace(-13*sqrt(2*sg2), 13*sqrt(2*sg2), 14))
    Ev2 = sg2/2; Ev4 = 3*Ev2**2
    av = lambda F: quad(lambda u: wu(u)*F(u), mp.linspace(-13*sqrt(2*sg2), 13*sqrt(2*sg2), 14))/Zu
    ok("   orthogonality", av(lambda u: Ev2-u*u/4)+c, 0, 1e-18)
    DD = av(lambda u: Ev4-2*Ev2*u*u/4+u**4/16+2*c*(Ev2-u*u/4)+c*c)
    # p2 -> p2+2, p1 fixed, so e2 -> e2-1; the same 2 comes from (1/(i pi)) d/dtau acting on exp(2 pi i tau)
    # (u+i)^2/(u(u+2i)) + (u-i)^2/(u(u-2i)) = 2(u^2+3)/(u^2+4): the u=0 pole cancels in the sum
    W = lambda u: 2*(u*u+3)/(u*u+4)
    Wc = av(W)
    # E_v[ D (D-1) ] and E_v[D^2]
    EDD = lambda u: Ev4-2*Ev2*u*u/4+u**4/16+2*c*(Ev2-u*u/4)+c*c
    ED = lambda u: Ev2-u*u/4+c
    ins = av(lambda u: W(u)*(EDD(u)-ED(u)))/DD
    return -2*(ins-Wc)
for y0 in (mpf(1), mpf('0.7')):
    d = one_inst_U2(y0); s0 = spectral(gU, 2, 1, y0)
    print("   direct", mp.nstr(d, 15), " printed (10)+(33)", mp.nstr(s0, 15))
    ok(f"   factor at y={y0}", d/s0, -2, 1e-10)
print("(d) two side checks on the same paper, for the record")
# (32) at its weak-coupling pole s=-1 against the one-loop term of (12), coefficient of N lambda
c = 2*residue(lambda s: (2*s-1)**2*(fl(s)+hl(s))*xi(2*s), mpf(-1))
ok("  (32) as printed, with (lambda/4 pi^2)^-s: factor", 3*zeta(3)/(2*pi**2)/(c/(4*pi**2)), -2*pi, 1e-12)
ok("  (32) with (lambda/4 pi)^-s, which is what (10) gives: factor", 3*zeta(3)/(2*pi**2)/(c/(4*pi)), -2, 1e-12)
# (9) at N=2 in the units of (9), <tr a^2> = 3/2: <D>=0 needs +3/4, not -3/4
ok("  (9), N=2: constant needed for <D>=0", mpf(1)/2*mpf(3)/2, mpf(3)/4, 1e-15)
p2, p22, p4 = mpf(15)/2, mpf(255)/4, mpf(15*29)/16          # SU(4) Gaussian moments at sigma^2=1/2
ok("  (9), N=4: <D> with the printed constants", -p4/4+p22/8-mpf(5)/16*p2+mpf(75)/64, 0, 1e-15)
if bad: print("FAILED", bad); sys.exit(1)
print("all passed: (10) with (14)-(15) or (33) must be multiplied by -2 (C(N) included)")
