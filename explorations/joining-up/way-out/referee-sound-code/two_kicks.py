"""[referee] Order G^2: two spacelike kicks make a pair of mass m.
Exact inequality used in the report: for spacelike p, |g| <= (1+b^2 a^2 k^2)^-4, and p1+p2 timelike with s >= 4m^2 needs |k1||k2| > m^2.
So |g1 g2| <= (1+b^2 a^2 m^2)^-8.  Here: Monte Carlo of the energy made, trace-only scalar (exact vertex) and a spin-2 estimate (pole part, vertices at right angles to each kick)."""
import numpy as np, sky
rng = np.random.default_rng(3); AGE = 4.35e17/sky.HB
def dot(a, b): return (a[..., 1:]*b[..., 1:]).sum(-1)-a[..., 0]*b[..., 0]
def gabs(w, k, om, a, cs):                                                                 # om = 1-|x|
    x = 1-om; q = k*k*om*(2-om); return ((1+a*np.sqrt(q))*np.where(x < cs, 1+a*k*np.sqrt(np.maximum(1-(x/cs)**2, 0)), np.sqrt(1+(a*k)**2*np.maximum((x/cs)**2-1, 0))))**-8.
def run(m, a, cs, N=4*10**6, K=(1e-4, 1e4)):
    tot = np.zeros(3); sq = np.zeros(3); mx = 0; low = np.inf
    for _ in range(5):
        lk = np.log(K[1]/K[0]); k1, k2 = (m*K[0]*np.exp(lk*rng.random(N)) for _ in "12")
        near = [rng.random(N) < .7 for _ in "12"]; om, jac = [], []
        for n in near:                                                                   # x = +-(1-om), mixture of flat and log in om
            l = np.log(1e10); o = np.where(n, np.exp(-l*rng.random(N)), rng.random(N)); om.append(o); jac.append(1/(.3+.7*np.where(o > 1e-10, 1/(o*l), 0)))
        s1, s2 = (np.where(rng.random(N) < .8, 1, -1) for _ in "12"); js = np.where(s1 > 0, 1/.8, 1/.2)*np.where(s2 > 0, 1/.8, 1/.2)
        w1, w2 = s1*(1-om[0])*k1, s2*(1-om[1])*k2; ct = 2*rng.random(N)-1; st = np.sqrt(1-ct*ct); z = 0*ct
        p1 = np.stack([w1, z, z, k1], 1); p2 = np.stack([w2, k2*st, z, k2*ct], 1); P = p1+p2; s = -dot(P, P); ok = (s > 4*m*m) & (P[:, 0] > 0)
        p1, p2, P, s, k1, k2, w1, w2 = (y[ok] for y in (p1, p2, P, s, k1, k2, w1, w2)); o1, o2 = om[0][ok], om[1][ok]; J = (jac[0]*jac[1]*js)[ok]; n = ok.sum()
        q1, q2 = k1**2*o1*(2-o1), k2**2*o2*(2-o2)                                        # p^2 > 0
        u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; M = np.sqrt(s); q = np.sqrt(s/4-m*m)
        P3 = P[:, 1:]; bu = (P3*u).sum(1); E = (P[:, 0]*M/2+q*bu)/M; v = q[:, None]*u+P3*((bu*q/(P[:, 0]+M)+M/2)/M)[:, None]; qa = np.concatenate([E[:, None], v], 1); qb = P-qa
        # int d4p1 d4p2 = 4 pi * 2 pi * k1^2 dk1 dw1 * k2^2 dk2 dct dw2 ;  dw = k d|x| (sign summed)
        meas = J*8*np.pi**2*k1**4*lk*k2**4*lk*2/(2*np.pi)**8; ph = q/(4*np.pi*M)/2                 # two-body phase space q/(4 pi M), identical 1/2
        d1, d2 = m*m+dot(qa-p1, qa-p1), m*m+dot(qa-p2, qa-p2); G = sky.G
        A = 4*np.pi*G/q1*4*np.pi*G/q2*(4*m**4*(1/d1+1/d2)-2*m*m)**2
        def Ne(q_, r, p, p2_, k):
            R = (q_+r)/2; R = R-p*(dot(R, p)/p2_)[:, None]; Re2 = (R[:, 0])**2*p2_/k**2; RR = dot(R, R); return 8*np.pi*G/p2_*(2*Re2+RR)**2
        B = np.maximum(Ne(qa, qa-p1, p1, q1, k1)*Ne(qb, qb-p2, p2, q2, k2)/d1**2, 0)*4             # x4: both orderings in phase
        g = gabs(w1, k1, o1, a, cs)*gabs(w2, k2, o2, a, cs); bound = (1+(1-cs*cs)*(a*m)**2)**-8.; mx = max(mx, (g/bound).max()); low = min(low, (k1*k2).min()/m**2)
        for i, y in enumerate((A*g, B*g, A*g*0+1)):
            t = .5*meas*ph*y*P[:, 0]; tot[i] += t.sum()/N/5; sq[i] += ((t*1e60)**2).sum()/N/N/25
    e = 1/(sky.HBC*100)**3*AGE; return tot[:2]*e, np.sqrt(sq[:2])*1e-60*e, mx, low, (1+(1-cs*cs)*(a*m)**2)**-8.
if __name__ == "__main__":
    np.seterr(over="ignore")
    print("energy made in 13.8 Gyr, eV/cm^3 (budgets are about 1e-7 to 1e-4; the critical density is 5e3)")
    for m, nm in ((.511e6, "electron"), (.135e9, "pion")):
        for a, cs in ((6.5e-10, .1), (6.6e-11, .01), (6.9e-9, .95)):
            t, e, mx, low, b = run(m, a/sky.HBC, cs); print(f"   {nm:9s} c_s = {cs}: trace-only {t[0]:.0e} +- {e[0]:.0e}, spin-2 estimate {t[1]:.0e} +- {e[1]:.0e};  largest |g1 g2|/bound = {mx:.2f} (bound {b:.0e}), least |k1||k2|/m^2 = {low:.2f}", flush=True)
