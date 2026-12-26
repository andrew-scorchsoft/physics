"""Q4: exact minimum of N/c by a radial linear programme (H^3), against the two proved bounds.
Radial reduction: averaging Lambda over rotations keeps every constraint.  Unknown: mass m(s) on shell s."""
import numpy as np
from scipy.optimize import linprog
def cap(r, s, d):      # fraction of the sphere of radius s lying within d of a point at distance r
    r, s = np.broadcast_arrays(np.asarray(r, float), np.asarray(s, float))
    den = np.sinh(r)*np.sinh(s)      # 1-cos(theta) = (cosh d - cosh(r-s))/(sinh r sinh s)
    with np.errstate(divide='ignore', invalid='ignore'):
        q = (np.cosh(d)-np.cosh(r-s))/den/2
    return np.where(den > 1e-12, np.clip(q, 0, 1), (np.maximum(r, s) <= d+1e-12)*1.)
V = lambda r: np.pi*(np.sinh(2*r)-2*r)
def bounds(h, d):
    if h <= d: return 1., 1.
    return V(h)/V(d), 2/(1-np.sqrt(1-(np.sinh(d)/np.sinh(h))**2))
def lp(h, d, n):
    r = np.linspace(0, h, n); s = np.linspace(0, h+d, n)
    w = 1+(np.sinh(s)/np.sinh(d))**2                       # rescaling only
    A = cap(r[:, None], s[None], d)
    k = w.max()
    a = linprog(w/k, A_ub=-A*w, b_ub=-np.ones(n), method='highs')     # covering
    if a.x is None: return np.nan, np.nan
    m = a.x*w; y = np.maximum(-a.ineqlin.marginals*k, 0)              # packing weights
    lo = y.sum()/(cap(r[:, None], np.linspace(0, h+d, 20*n)[None], d)*y[:, None]).sum(0).max()
    up = m.sum()/(cap(np.linspace(0, h, 20*n)[:, None], s[None], d)*m[None]).sum(1).min()
    return lo, up   # each repaired on a 20x finer grid
def shells(h, d):   # explicit cover: stack optimal shells outside in, then a point mass at the centre
    N, H = 0., h
    while H > d:
        c = np.sqrt(1-(np.sinh(d)/np.sinh(H))**2); N += 2/(1-c)
        s = np.arctanh(np.tanh(H)*c); H = 2*np.arctanh(np.tanh(s)*c)-H
    return N+(H > 0)
print('   d     h |  volume bd  sphere bd | LP low    LP high  | LP/best   shells/LP')
for d in (.1, .25, .5, 1., 1.5, 2., 3.):
    for h in (1., 2., 4., 6.):
        if h <= d: continue
        v, S = bounds(h, d); lo, up = lp(h, d, 1500 if d < .3 else 700)
        print(f'{d:5.2f} {h:5.1f} | {v:10.4g} {S:10.4g} | {lo:9.4g} {up:9.4g}| {lo/max(v,S):7.3f}..{up/max(v,S):.3f} {shells(h,d)/up:8.3f}')
print('worst gap between the exact minimum and the better proved bound (scan)')
print(max((lp(h, d, 500)[1]/max(bounds(h, d)), d, h) for d in np.arange(.05, 1.3, .05) for h in (d*1.05, d*1.3, d*1.6, d*2, d*2.5, d*3, d*4, d*6) if h < 5))
