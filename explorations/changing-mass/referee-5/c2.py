"""Theorem C2: W from its exact power series in the volume against the Bessel form, and the size of the remainder."""
from mpmath import mp, mpf, sqrt, besseli, besselj, quad, pi, factorial, sin, cos
mp.dps = 60
# a chain kernel V^m/m!^2 composed with V^n/n!^2 gives V^(m+n+1)/(m+n+1)!^2, so W has generating function a/(1-lam*x*a)
def series(mu0, lam, n):
    # g^2 = (1/4) J0(sqrt(2 mu0 V))^2 = 1/4 sum_n (-mu0/2)^n V^n/n!^2 * C(2n,n)
    a = [mpf(1)/4*(-mpf(mu0)/2)**k*factorial(2*k)/factorial(k)**2 for k in range(n)]
    w = []
    for k in range(n): w.append(a[k]+lam*sum(a[i]*w[k-1-i] for i in range(k)))
    return w
for mu0, lam in [(1, .1), (1, 1), (1, 10), (.01, 1), (5, .5), (.2, 6)]:
    mu0, lam = mpf(mu0), mpf(lam); c = lam/2; D = sqrt(4*mu0**2+c*c); k = sqrt(D-2*mu0)
    assert abs(k*sqrt(k*k+4*mu0)-c) < mpf(10)**-40
    w = series(mu0, lam, 220); worst = 0; werr = 0
    for i in range(0, 61):
        t = mpf(i)/5; V = t*t/2
        W = sum(w[n]*V**n/factorial(n)**2 for n in range(220))
        r = W - c*besseli(0, k*t)/(4*D); worst = max(worst, abs(r))
        if i in (0, 7, 40):   # nu = 4mu0 sin^2(th): s = 2 mu0 sin 2th, dnu = 4 mu0 sin 2th dth
            I = quad(lambda th: (2*mu0*sin(2*th))*besselj(0, 2*sqrt(mu0)*sin(th)*t)/((2*mu0*sin(2*th))**2+c*c)*4*mu0*sin(2*th), [0, pi/8, pi/4, 3*pi/8, pi/2])/(4*pi)
            werr = max(werr, abs(I-r))
    print(f"mu0={float(mu0)} lambda={float(lam)}: kappa={float(k):.4f}  max remainder {float(worst):.5f}  bound 0.25  sharper bound (1-c/D)/4={float((1-c/D)/4):.5f}  cut integral error {float(werr):.1e}")
