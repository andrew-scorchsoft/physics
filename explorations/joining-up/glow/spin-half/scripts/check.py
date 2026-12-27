"""Checks for PROOF.md (spin-half).  Run: OMP_NUM_THREADS=1 python check.py   (about a minute)"""
import numpy as np
from dirac import *
rng = np.random.default_rng(5)
def setting(lo=-1.5, hi=.6):
    w = 1+10**rng.uniform(lo, hi); w1 = rng.uniform(.4, 1.6)*w; k = max(w1, 2*w-w1)*(1+10**rng.uniform(-2, 0)); return w, *kicks(w, w1, k)
def rdir(N): v = rng.normal(size=(N, 3)); return v/np.linalg.norm(v, axis=1)[:, None]
print("1. Ward identity on each leg: pure coordinate shift + T(P) on the moved second kick = 0.  Relative size of the sum:")
for t in range(4):
    w, p1, p2 = setting(); n = rdir(5); m = 1.
    if t: # general kicks, not along z
        R = np.linalg.qr(rng.normal(size=(3, 3)))[0]; p1 = np.r_[p1[0], R@p1[1:]]; p2 = np.r_[p2[0], R@p2[1:]]
    xi = rng.normal(size=4); h = rng.normal(size=(4, 4)); h = h+h.T        # xi upper, h lower
    r = []
    for leg in (1, 2):
        a, b = (p1, p2) if leg == 1 else (p2, p1); al, bl, xl = eta@a, eta@b, eta@xi
        pure = np.outer(al, xl)+np.outer(xl, al); hx = h@xi
        moved = (xi@bl)*h+np.outer(al, hx)+np.outer(hx, al)
        o = []
        for wc in (True, False):
            X = amp(n, w, p1, p2, with_contact=wc)[0]
            lhs = np.einsum('nabcde,ab,cd->ne', X, *((pure, h) if leg == 1 else (h, pure)))/4
            rhs = np.einsum('nabe,ab->ne', one(n, w), moved)/2
            o.append(np.abs(lhs+rhs).max()/np.abs(lhs).max())
        r.append(o)
    print(f"   leg 1: {r[0][0]:.0e} (without the contact term {r[0][1]:.0e});  leg 2: {r[1][0]:.0e} ({r[1][1]:.0e})")
print("2. Total angular momentum: J <= 2 part removed")
for t in range(3):
    w, p1, p2 = setting(); X = amp(DIRS, w, p1, p2)[0]; X0 = amp(DIRS, w, p1, p2, with_contact=False)[0]; H = highJ(X)
    div = lambda Z, p, i: np.abs(np.tensordot(Z, eta@p, (i, 0))).max()/np.abs(Z).max()
    print(f"   p1.X {div(X,p1,1):.1e} -> {div(H,p1,1):.0e},  p2.X {div(X,p2,3):.1e} -> {div(H,p2,3):.0e},  contact term's share of J>=3: {np.abs(highJ(X-X0)).max()/np.abs(X).max():.0e},  J>=3 part {np.abs(H).max()/np.abs(X).max():.1e}")
print("3. Spin sum by explicit spinors against gamma traces (full X, relative difference)")
w, p1, p2 = setting(); n = rdir(6); F1, F2 = form(p1, 1.3, -2.), form(p2, .4, 5.)
a = trace(amp(n, w, p1, p2)[0], F1, F2)
q, r, _, _ = spinors(n.astype(complex), w, 1.); M, _, _ = core(q, r, p1, p2, 1.); g0 = gU[0]; Mb = np.einsum('ij,nabcdkj,kl->nabcdil', g0, M.conj(), g0)
b = np.einsum('nli,nabcdij,njk,nefghkl,abef,cdgh->n', slash(q)+I4, M, slash(r)-I4, Mb, F1, F2, optimize=True)
print(f"   {np.abs(a-b).max()/np.abs(a).max():.0e}")
print("4. Double pole at d1 = 0 (complex direction), J >= 3 only:  d1^2 t  against  -A(Q1) A(Q2)/2")
for t in range(5):
    m = 1.; f2, f0 = rng.uniform(-4, 4, 2); g2, g0_ = rng.uniform(-4, 4, 2); w, p1, p2 = setting(-.5, .5); X = amp(DIRS, w, p1, p2)[0]; c = lowJ(X)
    k = p1[3]; qq = np.sqrt(w*w-1); c0 = (-dot(p1, p1)+2*w*p1[0])/(2*qq*k); v = []; a = rng.uniform(0, 6.28); gap = min(c0-1, abs(2*c0))
    for th in 2*np.pi*(np.arange(12)+.5)/12:                 # mean of d1^2 t on a circle round the pole
        cc = c0+.3*gap*np.exp(1j*th); sn = np.sqrt(1-cc*cc); n = np.array([[sn*np.cos(a), sn*np.sin(a), cc]]); o = []
        for nn in (n, n.conj()):
            Zz, D, _ = amp(nn, w, p1, p2); o.append(Zz-np.einsum('kwxyz,kac,an->nwxyzc', c, BC, Yc(nn), optimize=True))
        v.append((trace(o[0], form(p1, f2, f0), form(p2, g2, g0_), o[1].conj())*amp(n, w, p1, p2)[1]**2)[0])
    lim = np.mean(v); Q1, Q2 = -dot(p1, p1), -dot(p2, p2)
    print(f"   pole {lim.real:12.4f} (imag {abs(lim.imag):.0e})   -A(Q1) A(Q2)/2 = {-A(Q1,f2,f0)*A(Q2,g2,g0_)/2:12.4f}")
print("5. Without the spin-connection part of the contact term the Ward identity fails:")
import dirac
keep = dirac.g3.copy(); w, p1, p2 = setting(); R = np.linalg.qr(rng.normal(size=(3, 3)))[0]; n = rdir(5); xi = rng.normal(size=4); h = rng.normal(size=(4, 4)); h = h+h.T
for on in (1, 0):
    dirac.g3 = keep*on; al, bl = eta@p1, eta@p2; hx = h@xi; pure = np.outer(al, eta@xi); pure = pure+pure.T; moved = (xi@bl)*h+np.outer(al, hx)+np.outer(hx, al)
    lhs = np.einsum('nabcde,ab,cd->ne', amp(n, w, p1, p2)[0], pure, h)/4; print(f"   spin connection {'on ' if on else 'off'}: {np.abs(lhs+np.einsum('nabe,ab->ne', one(n, w), moved)/2).max()/np.abs(lhs).max():.0e}")
