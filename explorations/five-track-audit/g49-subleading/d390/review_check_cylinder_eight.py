#!/usr/bin/env python3
"""Checks for REVIEW-CYLINDER-EIGHT.md.  About a minute, one process.  Correlators: cyl_engine.py through long_cylinder_eight.py (the target's own engine).
New here: channel growth bounds, time-ordered pictures, the full state average, the raised-theta clusters, and a test of equality with no tail."""
import os, sys, time
t00 = time.time(); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from long_cylinder_eight import *
L8[7] = (3, -1)
def say(nm, x, lo, hi): print('%-118s %.4g' % (nm, x), flush=True); assert lo <= x <= hi, (nm, x, lo, hi)
T_ = [('t', i) for i in range(4)]


# ---- 1. growth of single channels at long strip: every theta function becomes a piecewise linear exponent, times = fractions of the strip
def eth(a, s): s = np.asarray(s, float); return np.max([-(n+a)**2/2-(n+a)*s for n in range(-9, 10)], axis=0)
eE = lambda s: eth(.5, s)+.125
def growth(ops, t):
    """largest exponent/X over channels and samples, factor exp(-hX) removed; zero = the physical threshold"""
    L = [XI]+ops; n = len(L); best = -99.; seen = set()
    for ch in channels(L, TGT):
        Q = np.array([c[1] for c in ch])
        if Q.tobytes() in seen: continue
        seen.add(Q.tobytes()); e0 = np.zeros(len(t[-1]))
        for k in range(n):
            for l in range(k+1, n):
                r = np.sum(Q[k, :5]*Q[l, :5])-Q[k, 5]*Q[l, 5]+Q[k, 6]*Q[l, 6]+Q[k, 7]*Q[l, 7]
                if abs(r) > 1e-9: e0 = e0+r*eE(t[k]-t[l])
        e0 = e0+eth(.5, sum(Q[m, 6]*t[m] for m in range(n))); W = sum((Q[m, 7]+Q[m, 5])*t[m] for m in range(n))
        for a in (0., .5):
            e = e0+sum(eth((a+(.5 if i < 2 else 0)) % 1, sum(Q[m, i]*t[m] for m in range(n))) for i in range(5))
            for m in range(n): e = e-Q[m, 7]*eth(a, W-t[m])
            best = max(best, e.max()+9/24)
    return best
up = lambda u, p: raiseR(u) if p == '+' else u
op = lambda c, j: lam(*L8[j]) if c == 'l' else theta(*TH[j])
def sample(lines, pics, times, V1, rng, two=False, x0=None):
    M = len(times[0]); t = [rng.random()*np.ones(M) if x0 is None else x0, .5*np.ones(M), np.zeros(M)]; ops = [B, V1]
    if two: ops.append(V2(.7)); t.append(rng.integers(0, 24, M)/24.)
    return ops+[up(op(*q), p) if isinstance(q, tuple) else q for q, p in zip(lines, pics)], t+list(times)
rng = np.random.default_rng(3); M = 400
def halves(pics): z = rng.integers(0, 24, M)/24.; return [(z+(p == '+')*rng.choice([.5, .417, .583], M)) % 1 for p in pics]      # bare lines meet, raised ones half a strip away
o = T_[::-1][1:3]+ls((0, 1, 2, 7))+[T_[0], T_[3]]; pc = '-+'*4
say('1 four theta, four lambda, pictures fixed along Re u: growth of the worst nesting tried', max(growth(*sample(q, p, halves(p), ph0(T1, k1one, 1), rng)) for q in (o, T_+ls((0, 1, 2, 7))) for p in (pc, pc[::-1])), .4, .51)
say('  bottom photon, six lambda', max(growth(*sample(ls(range(6)), p, [rng.integers(0, 24, M)/24. for _ in p], ph0(B1, k1one, 1), rng)) for p in ('-+-+-+', '+-+-+-')), -1e-9, 1e-9)
L8[7] = (3, -1); g = []; al = T_+ls(range(8))
for k in range(3):                                                # two photons, twelve lines, pictures alternate in TIME
    pm = rng.permutation(12); g.append(growth(*sample([al[i] for i in pm], '-+'*6, list(np.sort(rng.integers(0, 25, (M, 12)), axis=1).T/24.), ph0(T1, k1of(3.), 1), rng, True)))
say('  two photons, four theta, EIGHT lambda, pictures alternating in time', max(g), -1e-9, 1e-9)
al = T_+ls((0, 1, 2, 7)); g = []
for k in range(20):                                               # a wall: lines r, r+1 meet, changer replaced by xi on one of them, c on the other
    pm = rng.permutation(8); s = np.sort(rng.integers(0, 25, (M, 8)), axis=1)/24.; r = rng.integers(0, 7); s[:, r+1] = s[:, r]; q = [al[i] for i in pm]
    q[r] = [(c, v+E8(x=1), i, '') for c, v, i, _ in op(*q[r])]; q[r+1] = [(c, v+E8(c=1), i, '') for c, v, i, _ in op(*q[r+1])]
    ops, t = sample(al, '-+'*4, list(s.T), ph0(T1, k1one, 1), rng, x0=s[:, r].copy()); g.append(growth(ops[:2]+[u if not isinstance(u, tuple) else up(op(*u), p) for u, p in zip(q, '-+'*4)], t))
say('  the same at the walls where two lines swap (one photon, four lambda)', max(g), -1e-9, 1e-9)

# ---- 2. theta round the BOTTOM photon: picture +1/2 is not zero once lambda lines are present
S = 2.; X = 2.; T = X/2/np.pi; z1 = np.asarray(0j); y = np.asarray(.4j*T); tb = np.asarray((y+1j*T)/2+.031); r4 = np.random.default_rng(4)
def cl(ops, w): return np.array([np.sum(g*w) for g in corr(Cyl(X, 1., [(k1of(S), z1), (k2, y)], chi=chi_of(1.)), [(B, tb)]+ops, .123+.05j, per=True)])
L = [(up(lam(*L8[j]), p), np.asarray(q+1j*T*r4.random())) for j, p, q in zip((0, 5), '-+', place(2, 0))]; x1, w1 = circ(0j, .02, 20); x2, w2 = circ(complex(y), .02, 20); q0 = theta(*TH[0]); fx = (XF, np.asarray(.7j*T))
ref = abs(cl([(raiseR(q0), x1), (GA1, z1), (V2(.7), y)]+L, w1)).max()
say('2 raised theta round bottom photon 2 (picture +1/2), against the same theta round photon 1', abs(cl([(GA1, z1), (raiseR(q0), x2), (V2(.7), y)]+L, w2)).max()/ref, .2, .5)
say('  bare theta there with a free changer between the photons (picture -1/2)', abs(cl([(GA1, z1), fx, (q0, x2), (V2(.7), y)]+L, w2)).max()/ref, 0, 1e-9)
say('  that free-changer row is not empty: the same bare theta round photon 1', abs(cl([fx, (q0, x1), (GA1, z1), (V2(.7), y)]+L, w1)).max()/ref, .05, 50)

# ---- 3. theta-lambda contacts: one lambda order leaves a total derivative, the average dictated by the D(-1) state leaves nothing
H = np.array((.5, 2.)); U = 24*np.pi**3*KT; lo = (0, 1, 2, 7); D = lambda X, v: v*np.exp(H*X)/U
for X in (.8, 2.): say('3 one lambda order, four theta, X=%.1f: excess/(24 pi^3 k) against d/dX[X^3 e^(-hX)]' % X, float(np.max(abs(D(X, top1(X, H, lo, 2003)-bottom1(X, H, lo, 2003))/(X*X*(3-H*X))-1))), 0, 1e-3)
sq = [('l', 0), ('t', 0), ('l', 1), ('t', 1), ('t', 2), ('l', 2), ('t', 3), ('l', 7)]
v = np.array([amp(.6, H, q, 1009, 1, ph0(T1, k1one, 1), k1one) for q in lr(sq[1:], [sq[0]])])/(-1j*KT**2)
say('  theta and lambda added in mixed order, all 128 nestings averaged: what is left', float(np.max(abs(D(.6, v.mean(0))/(.36*(3-.6*H))))), 0, 1e-5)
say('   spread of single nestings (must be large)', float(np.ptp(D(.6, v)[:, 0].real/(.36*2.7))), 1, 99)

# ---- 4. short strip at S>0: exp(-2 pi^2 S/X) X
b = [bottom2(x, (1.,), ORA, 2003, 1, S=3.)[0]*np.exp(x) for x in (1.1, 1.25)]
say('4 bottom pair, eight lambda, S=3: d ln(b/X)/d(1/X) / (-2 pi^2 S)', float(np.log(abs(b[0]/b[1])*1.25/1.1)/(1/1.1-1/1.25)/(-6*np.pi**2)), .999, 1.001)

# ---- 5. equality without a tail.  exp(hX)(top/R-bottom) = D0+h D1+h^2 D2, a polynomial in h (four values of h; the h^3 term came out below 1e-8).
# Integrating by parts, equality at every h is the same as  D2 + int D1 + int int D0 = 0  at every X (for two tops D2=0 and it is D1 + int D0 = 0).
# Recorded run, S=3, lambda order ORA, N=8009, lattice seeds 1 and 2:  X: (bottom density, (D0 twice), (D1 twice), (D2 twice)), D's over the bottom density.
FOUR = {1.3: (-2.77386131e-10, (0.0477612, 0.0477614), (-0.0645956, -0.0645958), (0.0016289, 0.0016289)),
       1.6: (-1.748123847e-06, (0.0598764, 0.0598795), (-0.1004747, -0.1004794), (0.0037378, 0.0037378)),
       1.9: (-0.0007163995813, (0.0723929, 0.0724144), (-0.1453755, -0.1454111), (0.0074335, 0.0074332)),
       2.2: (-0.05815751108, (0.0852837, 0.0853770), (-0.1998137, -0.1999770), (0.0133642, 0.0133633)),
       2.5: (-1.670769682, (0.0984829, 0.0987783), (-0.2642581, -0.2647985), (0.0222907, 0.0222895)),
       2.8: (-23.6770306, (0.1118646, 0.1126055), (-0.3391108, -0.3405413), (0.0350844, 0.0350875)),
       3.1: (-202.9493168, (0.1252324, 0.1267754), (-0.4246896, -0.4279181), (0.0527221, 0.0527497)),
       3.4: (-1200.826131, (0.1383301, 0.1410674), (-0.5212065, -0.5276956), (0.0762725, 0.0763875))}
TT = {1.3: (-2.77386131e-10, (-1.0658583, -1.0658592), (0.0285382, 0.0285394), (-0.0000000, 0.0000000)),
       1.6: (-1.748123847e-06, (-1.0810533, -1.0810607), (0.0432247, 0.0432361), (-0.0000001, 0.0000001)),
       1.9: (-0.0007163995813, (-1.0962402, -1.0962725), (0.0609323, 0.0609904), (-0.0000008, 0.0000010)),
       2.2: (-0.05815751108, (-1.1114140, -1.1115124), (0.0816322, 0.0818285), (-0.0000038, 0.0000047)),
       2.5: (-1.670769682, (-1.1265793, -1.1268204), (0.1052783, 0.1057844), (-0.0000127, 0.0000176))}
def tail_free(tab, two):
    X = np.array(list(tab)); lb = np.log([-tab[x][0] for x in X])+6*np.pi**2/X-np.log(X); cb = np.polyfit(X, lb, 4); g = np.linspace(.5, X[-1], 8001); d = g[1]-g[0]
    b = np.exp(np.polyval(cb, g)-6*np.pi**2/g+np.log(g)); I = lambda f: np.concatenate([[0], np.cumsum((f[1:]+f[:-1])/2)*d]); res = []
    for s in (0, 1):
        D0, D1, D2 = [np.polyval(np.polyfit(X, [tab[x][1+j][s] for x in X], 4), g)*b for j in range(3)]; P0 = I(D0); P1 = I(D1+P0); res.append((D1+P0 if two else D2+P1, D1 if two else D2, P0, P1))
    at = lambda f: np.interp(X, g, f); m = np.mean(res, 0); se = abs(at(res[0][0]/b)-at(res[1][0]/b))/2
    for x, t, e, q in zip(X, at(m[0]/b), se, at(m[1]/b)): print('   X=%.1f  sum %9.6f +- %.6f   against the term it cancels %8.5f' % (x, t, e, q)); assert abs(t) < 3*e+1e-5
    if not two:
        for x in X[-2:]:
            k = np.argmin(abs(g-x)); f = lambda h: np.exp(-h*g[k])*(m[2][k]+h*m[3][k])/np.sum((b*np.exp(-h*g))[:k+1])/d
            print('   cut at X=%.1f: (top-bottom)/bottom over 0<X<cut = %.4f at h=0, slope in h %.4f, %.4f at h=1' % (x, f(0), (f(1e-4)-f(-1e-4))/2e-4, f(1.)))
    return abs(at(m[0]/m[1])).max()
print('5 four theta on the edge, eight lambda'); say('  largest |sum|/|term|', tail_free(FOUR, False), 0, .005)
print('  two tops, one theta of each on the edge, eight lambda'); say('  largest |sum|/|term|', tail_free(TT, True), 0, .005)
# one recorded point again, coarser lattice
e = np.exp(1.3*np.array((.2, 1., 2.))); q = four2(1.3, (.2, 1., 2.), ORA, 1009, 3, S=3.)*e/FOUR[1.3][0]; q = np.linalg.solve(np.vander((.2, 1., 2.), 3, increasing=True), q.real)
say('  X=1.3 recomputed here: D1/recorded', q[1]/np.mean(FOUR[1.3][2]), .99, 1.01); say('                         D2/recorded', q[2]/np.mean(FOUR[1.3][3]), .97, 1.03)
print('all checks passed in %.0f s' % (time.time()-t00))
