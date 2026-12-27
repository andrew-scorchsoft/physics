"""Exact one-variable form of the two-frame tensor, and its sign.
For a light-like p, a = u.p, b = u'.p, w = u.u':
   Pi(p) = (g^2/12 pi^2) [ P(w)/2 (a+b)^2 + N(w)/2 (a-b)^2 ].
P, N = -3i * int d(theta) of rational functions, z+1 = w sin(theta), along the
line theta = asin(1/w) + i t, t>0, on which nothing is singular (30 digits)."""
import mpmath as mp
mp.mp.dps = 30
def num(z, w, s):
    e = w**2*z**3+9*w**2*z**2+18*w**2*z+12*w**2+5*z**5+31*z**4+83*z**3+117*z**2+84*z+24
    o = -w**3*z**2-2*w*z**4-25*w*z**3-77*w*z**2-90*w*z-36*w
    return e+s*o
def val(w, s):
    w = mp.mpf(w); th = mp.asin(1/w)
    def g(t):
        z = w*mp.sin(th+1j*t)-1
        return num(z, w, s)*z/(6*(z+2)**3*((z+1)**2-w**2)**2)*1j
    c = mp.sqrt(1-1/w**2)
    return -3j*mp.quad(g, sorted({mp.mpf(0), c/100, c/10, c/3, c, mp.mpf(2), mp.mpf(4), mp.mpf(8), mp.mpf(20), mp.mpf(50)}))
P = lambda w: val(w, 1)
N = lambda w: val(w, -1)
if __name__ == '__main__':
    ok = True; lim = mp.mpf(0)
    pts = [1+mp.mpf(10)**(mp.mpf(k)/8) for k in range(-40, 65)]
    for w in pts:
        p, n = P(w), N(w)
        ok &= p.real > 0 and abs(n.real) < p.real and p.imag < 0 and n.imag < 0
        lim = max(lim, abs(n.real)/p.real)
    print(len(pts), 'values of w-1 from 1e-5 to 1e8. Re P>0, |Re N|<Re P, Im P<0, Im N<0 at all:', ok, ' max |Re N|/Re P', mp.nstr(lim, 6))
    for w in (1.00001, 1.1, 2, 10, 100, 1e4, 1e6):
        w = mp.mpf(w); p, n = P(w), N(w)
        print(mp.nstr(w, 6), 'P', mp.nstr(p, 8), 'N', mp.nstr(n, 8), ' w^2 Re P', mp.nstr(w*w*p.real, 6), ' w Im P', mp.nstr(w*p.imag, 6))
