"""Recheck of the one-forms of section 4 and their dependence on the averaging circle.
Codes the displayed kernels M, G(a,b), G(b,a), W and D directly and averages on finite circles about the closed
puncture and its reflection, in the disc coordinate or in the flat strip coordinate.  Nonzero exit on failure."""
import numpy as np, sys
E = lambda w: 2*np.sin(w/2); C = lambda w: np.cos(w/2); F = lambda w: .5/np.tan(w/2)
N = 48; ph = np.exp(2j*np.pi*np.arange(16)/16); bad = []
def M(j, k, y, a, b): return C(a-b)*E(y-a)**2*E(y-b)**2/(E(a-b)**2*E(j-k)*C(j-k+2*y-a-b))
def G(j, k, y, a, b):
    f = lambda v: E(j-v)*E(k-b)*E(y-a)**4/(E(j-k)*E(j-b)*E(v-k)*E(v-b)*C(j+v-k-b+2*y-2*a))
    return sum(f(a+1e-3*p)/p for p in ph)/16e-3
def circle(c, c2, rad, kind):
    D = rad*np.exp(2j*np.pi*(np.arange(N)+.3)/N)
    if kind == 'flat': return c+D
    Z0, Z1 = np.exp(1j*c), np.exp(1j*c2); return c-1j*np.log((Z0-D*Z1)/(1-D)/Z0)
def val(H, a, b, slope, ky, kj, ry, rj, h=5e-3):
    W = lambda y: 1-slope*(F(y-a)-F(y-b)); Y = circle(a, b, ry, ky); tot = 0
    for j in circle(b, a, rj, kj):
        tot += np.mean(sum((W(Y)*H(j, Y+h*p, Y)+W(Y+h*p)*H(j, Y+h*p, Y+h*p))/p for p in ph)/16/h)
    return tot/N
res = {}
for ky, kj in (('disc', 'disc'), ('flat', 'flat'), ('flat', 'disc'), ('disc', 'flat')):
    for u in (.7, 1.2, 2.3):
        for ry, rj in ((.06, .1), (.09, .05)):
            a, b = u, -u; out = []
            for H in (M, G, lambda j, k, y, a, b: G(j, k, y, b, a)):
                K = lambda j, k, y: H(j, k, y, a, b)
                v0 = val(K, a, b, 0, ky, kj, ry, rj); out += [(val(K, a, b, 1, ky, kj, ry, rj)-v0)*2*np.tan(u), v0*2]
            m, mu, g1, g1u, g2, g2u = out                    # real multipliers +2,-2,-2 -> signs +,-,-
            first = np.array([8*m, 8*mu]); second = np.array([10*m-g1-g2, 10*mu-g1u-g2u])
            r = np.round(np.r_[first, second], 6).real
            if (ky, kj) in res and not np.allclose(r, res[ky, kj], atol=1e-5): bad.append('not constant')
            res[ky, kj] = r
for k, r in res.items(): print('  circles %-16s first: %g cot u dT + %g du ; second: %g cot u dT + %g du' % ((str(k),)+tuple(r)))
if not np.allclose(res['disc', 'disc'], [8, 0, 12, 4], atol=1e-5): bad.append('disc')
if not np.allclose(res['flat', 'flat'], [8, 0, 10, 4], atol=1e-5): bad.append('flat')
print('  finite parts: disc -12 pi + 4 pi = -8 pi ; flat -10 pi + 4 pi = -6 pi')
print('FAIL: %s' % bad if bad else 'PASS'); sys.exit(1 if bad else 0)
