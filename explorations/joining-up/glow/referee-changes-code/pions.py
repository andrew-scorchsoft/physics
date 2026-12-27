"""Section 6: pions, with and without pair spin 0, and the least favourable mix (pair spin 4 and above).
Run: python pions.py   (about 5 s)"""
import numpy as np
x, wx = np.polynomial.legendre.leggauss(60); wx = wx/2; rng = np.random.default_rng(1)
def Xsq(q2, cut):
    w2 = 1+q2; X = 4*w2/(w2*w2-(w2*q2)*x*x)-2             # d1 + d2 = 4 w^2, d1 d2 = 4 w^4 - 4 w^2 q^2 c^2, m = 1
    return wx@(X-cut*(wx@X))**2
# the kick integral at finite Q, exact kinematics, against (pi/2) dQ1^2 dQ2^2
def exact(q2, lo, hi, n=200000):
    s = 4*(1+q2); rs = np.sqrt(s); A, B = np.exp(rng.uniform(2*np.log(lo), 2*np.log(hi), (2, n))); L = 2*np.log(hi/lo)
    w1 = (s+B-A)/2/rs; k = np.sqrt(A+w1**2); a = k*k+w1*(rs-w1); c = 2*np.sqrt(q2)*k
    X = 4*(1/(a-c*x[:, None])+1/(a+c*x[:, None])); X = X-wx@X
    return np.mean(np.pi*k/rs*L*L*(wx@X**2)), np.pi/2*L*L*Xsq(q2, 1)
for q2 in (.05, .5, 5.): e, f = exact(q2, 1e-3, 1e-2); print(f"kick integral at q^2 = {q2}: exact {e:.4e}, log formula {f:.4e}, ratio {e/f:.4f}")
G = 1/1.22089e28**2; hc = 1.97327e-7; hb = 6.58212e-16; age = 13.8e9*3.15576e7/hb; m = 1.349768e8
def lam(y, amp2, lo, hi):                                      # rate per d4P/(2 pi)^4; y = pair mass/m
    L = 2*np.log(lo/hi); q2 = y*y/4-1; ph = np.sqrt(q2)/(y/2)/(8*np.pi)
    return .5*(np.pi/2)*(4*np.pi*G)**2*L*L/(2*np.pi)**4*m**4*.5*amp2(q2)*ph
def dens(K, amp2, lo=1., hi=52e-6, ymax=1e9):
    a = np.geomspace(1e-7, min(K/m, ymax)-2, 700); y = 2+a; v = np.array([lam(t, amp2, lo, hi) for t in y])
    f = v*y*m*m*4*np.pi/3*np.maximum(K*K-(y*m)**2, 0)**1.5/(2*np.pi)**4   # d4P P0 = (ds/2) d3k
    return np.sum((f[1:]+f[:-1])/2*np.diff(a))*age/(100*hc)**3
def mixtable():
    """least over constant mixes with Newton's pull of int |t(n)|, spin 4 and above, over the trace-only value; nearly lightlike kicks"""
    eta = np.diag([-1., 1, 1, 1]); xx, w8 = np.polynomial.legendre.leggauss(24); nph = 8; out = []
    ph = 2*np.pi*(np.arange(nph)+.5)/nph; ds = [(c, f) for c in xx for f in ph]; W = np.repeat(w8/2/nph, nph)
    N = np.array([(np.sqrt(1-c*c)*np.cos(f), np.sqrt(1-c*c)*np.sin(f), c) for c, f in ds])
    mono = np.array([N[:, 0]**i*N[:, 1]**j*N[:, 2]**k for i in range(4) for j in range(4) for k in range(4) if i+j+k <= 3]).T
    U, sv, _ = np.linalg.svd(np.sqrt(W)[:, None]*mono, full_matrices=False); U = U[:, sv > 1e-9*sv[0]]
    for q2 in (.003, .03, .1, .3, 1., 3., 10., 100.):
        w = np.sqrt(1+q2); eps = 1e-2; k = np.sqrt(w*w+eps**2)     # Q = 0.01 m
        p1, p2 = np.array([w, 0, 0, k]), np.array([w, 0, 0, -k]); X = []
        for v in N:
            q, qq = np.array([w, *(np.sqrt(q2)*v)]), np.array([w, *(-np.sqrt(q2)*v)]); tot = 0
            def V(o, l): lo, ll = eta@o, eta@l; return np.outer(lo, ll)+np.outer(ll, lo)-eta*(o@eta@l+1)
            for a, b, sw in ((q, qq, 0), (qq, q, 0)):          # kick 1 on the leg of a, kick 2 on the leg of b
                l = a-p1; d = l@eta@l+1; tot = tot+np.einsum('ab,cd->abcd', V(a, l), V(b, -l))/d
            X.append(tot)
        X = np.array(X); Y = np.sqrt(W)[:, None]*X.reshape(len(N), -1); Y = (Y-U@(U.T@Y)).reshape(X.shape)/np.sqrt(W)[:, None, None, None, None]
        cons = abs(np.einsum('nabcd,a->nbcd', Y, p1)).max()/abs(Y).max()/w
        up = np.einsum('nabcd,ae,bf,cg,dh->nefgh', Y, eta, eta, eta, eta)
        tt = np.einsum('nabcd,nabcd->n', Y, up); r1 = np.einsum('nabcd,ab->ncd', Y, eta); r2 = np.einsum('nabcd,cd->nab', Y, eta)
        z1 = np.einsum('ncd,nef,ce,df->n', r1, r1, eta, eta); z2 = np.einsum('ncd,nef,ce,df->n', r2, r2, eta, eta); zz = np.einsum('ncd,cd->n', r1, eta)**2
        f = lambda g, h: W@abs(4*(g*h*tt-(g-.5)*h*z1-g*(h-.5)*z2+(g-.5)*(h-.5)*zz))
        g = np.linspace(-1.5, 1.5, 121); v = np.array([[f(a, b) for b in g] for a in g]); i = np.unravel_index(v.argmin(), v.shape)
        out.append((q2, v.min(), f(0, 0), f(1, 1), g[i[0]], g[i[1]], cons))
    return np.array(out)
T = mixtable(); print("q^2, worst mix, trace only, Einstein, f2 at each kick, conservation error"); print(np.array2string(T, precision=3))
mix = lambda q2: np.exp(np.interp(np.log(max(q2, 1e-9)), np.log(T[:, 0]), np.log(T[:, 1]))) if q2 > T[0, 0] else T[0, 1]*(q2/T[0, 0])**4
for name, amp in (("no pair spin 0", lambda q: Xsq(q, 1)), ("everything", lambda q: Xsq(q, 0)), ("any mix, spin 4 up", mix)):
    Ks = 2*m*(1+np.geomspace(1e-5, 1, 400)); D = np.array([dens(K, amp) for K in Ks]); B = 6.24e-5, 5.8e-7
    ex = [np.log10(dens(hc**2*age/f, amp, ymax=4.)/B[0]) for f in (1, 13.8e9/3.2616e8, 13.8e9/3.2616e4)]
    print(f"{name:20s} by 0.3 GeV {dens(3e8, amp):.1e} eV/cm3; passed at", [f"{Ks[np.argmax(D > b)]/1e9:.4f}" for b in B], "GeV; excess", np.round(ex, 1),
          f"; kicks 52 to 104 um only: {dens(3e8, amp, lo=104e-6):.1e}")
print(f"boost at 52 um: {1.35e8*52e-6/hc:.1e}, at 104 um {1.35e8*104e-6/hc:.1e}")
