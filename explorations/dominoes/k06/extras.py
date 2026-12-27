"""K06: (1) the bound with no upper cut at the CMB scale: V continued up to Planck density. (2) PBH counts at the eternal border.
(1) If k(phi) > 0 and k s - sigma^2 k^2/2 + sigma^2 k'/2 >= lam everywhere, exp(-int k) proves lambda_1 >= lam."""
import json
import numpy as np
from model import solve, spectrum, slope, dslope
from pbh import LK, build, total, counts

t = json.load(open('tuned.json')); r = t['zeta1.0']; q = np.array(r['q']); m = solve(q, r['lnV0']); b = m['bg']
x = np.concatenate([np.arange(-60, q[0], 1e-3), np.arange(q[0], q[4] + 1e-3, 1e-6), np.arange(q[4] + 1e-3, b[-1, 0], 1e-3)])
s = np.array([slope(y, q) for y in x])
lnV = np.concatenate([[0], -np.cumsum((s[1:] + s[:-1])/2*np.diff(x))]); lnV += np.interp(0, b[:, 0], b[:, 2]) - np.interp(0, x, lnV)
sig2 = np.exp(lnV)/(3 - s*s/2)/4/np.pi**2; keep = (lnV < 0) & (s*s/2 < 1)
x, s, sig2, lnV = x[keep], s[keep], sig2[keep], lnV[keep]
smin = s[(x > q[0])].min(); k0 = smin/np.interp(q[4], x, sig2); k = np.minimum(k0, s/sig2)
W = k*s - sig2*k*k/2 + sig2*np.gradient(k, x)/2
print(f"(1) V = 1 at phi = {x[0]:.1f}, epsilon there {s[0]**2/2:.2f}; min s^2/(2 sigma^2) over all V < 1 = {np.min(s*s/2/sig2):.2f}; bound lambda_1 >= {W.min():.2f} (at phi = {x[W.argmin()]:.3f})")
infl = [f"{x[i]:.5f}" for i in np.where(np.diff(np.sign(s*s - np.array([dslope(y, q) for y in x]))) != 0)[0]]
print("    inflection points of V (V'' = 0) at phi =", infl)
print("(2) floor chosen so that (min s/sigma)^2/2 = 3")
lo, hi = np.log(1e-6), np.log(1e-5)
for _ in range(14):
    c = (lo + hi)/2; mm = build(np.exp(c)); qq = mm['q']; a = min(slope(y, qq) for y in np.linspace(qq[0], qq[4], 100001))/mm['sig']
    if a > 6**.5: hi = c
    else: lo = c
P = spectrum(mm, LK); print(f"    min s/sigma = {a:.3f}, peak P = {P.max():.3f}, slowest speed = {mm['vmin']:.2f} sigma")
for conv in t:
    print(f"    {conv:9s} beta_max = {np.nanmax(counts(P, a, conv)):.1e}  f_PBH = {total(P, a, conv)[0]:.1e}")
print("(3) light holes against the extragalactic gamma-ray limits of arXiv:2002.12778, eqs photon1/photon2, epsilon = 0.1")
Ms = 5e14
def fmax(M):     # beta' limits turned into f with the same Omega(beta) formula used for our counts; beta' taken as beta
    return 6.2e25/0.264/np.sqrt(M)*np.where(M > Ms, 5e-26*(M/Ms)**3.6, 5e-28*(M/Ms)**-2.7)
for conv, r in t.items():
    P = spectrum(solve(np.array(r['q']), r['lnV0']), LK); f, fm = total(P, r['alpha'], conv); dl = 2*(LK[1] - LK[0])
    M = 6.8e49*np.exp(-2*LK); w = fm*dl
    if conv.startswith('comp'):                              # spread each scale over the critical-collapse masses
        from pbh import var_comp
        Cc = float(conv[4:]); lc = 4/3*(1 - np.sqrt(1 - 1.5*Cc)); y = np.linspace(0, 1, 6001)[1:]**4*(4/3 - lc); xx = lc + y
        mass = 4*np.maximum(xx - .375*xx**2 - Cc, 1e-300)**.36; dx = np.gradient(xx); v = var_comp(P)
        w = dl*np.array([6.2e25/.264/np.sqrt(Mh)*mass*np.exp(-xx**2/2/s2)/np.sqrt(2*np.pi*s2)*dx for Mh, s2 in zip(M, v) if s2 > 1e-5]).ravel()
        M = np.array([mass*Mh for Mh, s2 in zip(M, v) if s2 > 1e-5]).ravel()
    lowM = (M > 2.5e13)
    print(f"    {conv:9s} f = {w.sum():.2f}, mean mass {np.sum(w*M)/w.sum():.1e} g, sum of f/limit over all masses above 2.5e13 g = {np.sum((w/fmax(M))[lowM]):.1e}")
