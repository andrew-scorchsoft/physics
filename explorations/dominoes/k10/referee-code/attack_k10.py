"""Referee checks written after REPORT.md was opened. Uses blind_k10.py.
1  is int du mu(u;E1,E2)/u positive entry by entry?  (needed if beta != beta')
2  power of u in the leading connected (double-trumpet) correction to mu
3  the report's own ramp-plateau integral: power of u between e^{S0/3} and e^{S0}
4  matrix-integral edge: E<0 share of the contact term, Airy density
"""
import numpy as np
from scipy.special import airy
import blind_k10 as b
D = b.D
eta = np.arange(0, 22, .02); w = np.full(len(eta), .02); w[0] = .01


def qtab(psis, lcmax=70):
    lc = np.arange(0, lcmax, .02)
    B = np.array([b.X**D*np.exp(-b.X*c)*.03*c**D for c in np.exp(lc)])
    return lc, B @ np.asarray(psis).T                       # c^D Q, columns = states


def forms(lc, q, u):                                        # rows eta, columns states
    l = np.log(np.cosh(u/2)) + np.log(np.cosh(eta))
    v = np.array([np.interp(l, lc, q[:, i]) for i in range(q.shape[1])]).T*np.exp(-D*l)[:, None]
    return v, np.sinh(u/2)**(2*D)/np.tanh(u/2)


print('1. kernel M(s1,s2) = int du mu/u, scaled to unit plateau weights')
s = np.array([.1, .3, .6, 1., 1.5, 2., 3., 4.])
P = np.array([b.Kcos(np.cos(2*x*b.T))*np.sqrt(np.sinh(2*np.pi*x)*x) for x in s])
lc, q = qtab(P); U = np.arange(.02, 110, .02); M = np.zeros((8, 8))
for u in U:
    v, f = forms(lc, q, u); M += f*(v.T*w) @ v/u*.02
print(np.round(M/np.sqrt(np.outer(np.diag(M), np.diag(M))), 3))
print('   smallest eigenvalue', np.linalg.eigvalsh(M)[0], ' entries < 0:', int((M < -1e-6*M.max()).sum()))

print('2. leading connected correction: local power of u')
beta = 1.; ds = .01; sg = np.arange(ds/2, 8, ds); bb = np.arange(.25, 60, .5)
# psi_b(x) = int ds cos(b s) e^{-beta s^2/2} K_{2is}(x); int over s done analytically
P = np.array([b.Kcos(.5*np.sqrt(np.pi/2/beta)*(np.exp(-(2*b.T+x)**2/2/beta)+np.exp(-(2*b.T-x)**2/2/beta))) for x in bb])
lc, q = qtab(P); us = np.array([5., 10., 20., 40.]); m = []
for u in us:
    v, f = forms(lc, q, u); m.append(f*np.dot(w, (v**2) @ (bb*.5)))
print('   u', us, '\n   mu_1', m, '\n   power', np.log(np.array(m[1:])/m[:-1])/np.log(2), '(REPORT implies 1; expected 2 with 1/u corrections)')

print('3. int ds e^{-s^2} gam/rho0 min(u/2pi, e^S0 rho0), power of u')
from scipy.special import loggamma
sg = np.geomspace(1e-9, 6, 200001); r = sg*np.sinh(2*np.pi*sg)/4/np.pi**2
g = np.exp(2*loggamma(D)+2*np.real(loggamma(D+2j*sg))-loggamma(2*D)-2*np.log(2))
def ext(u, S): return np.trapezoid(np.exp(-sg**2)*g/r*np.minimum(u/2/np.pi, np.exp(S)*r)*sg, np.log(sg))
S = 30.
for a in (.4, .6, .8, .9, 1.2):
    u = np.exp(a*S); print('   u = e^(%.1f S0): power %.3f, mu_extra/e^(-3S0/2)sqrt(u) = %.3f' % (a, np.log(ext(1.1*u, S)/ext(u/1.1, S))/2/np.log(1.1), ext(u, S)*np.exp(-S/2)/np.sqrt(u)))

print('4. contact term near an Airy edge: sum over levels of |sin(s u)/s|^2, E<0 part over E>0 part')
xi = np.arange(-60, 40, .001); ai, aip, _, _ = airy(xi); rho = aip**2-xi*ai**2   # xi>0 is E<0
print('   mean number of levels with E<0: %.4f' % (rho[xi > 0].sum()*.001))
for y in (1, 2, 4, 6, 8, 12):                               # y = u sqrt(2a), a = 2^{1/3} e^{-2S0/3}
    r = np.sqrt(np.abs(xi)+1e-12)
    neg = np.sum((rho*(np.sinh(np.minimum(r*y, 300))/r)**2)[xi > 0])*.001
    pos = np.sum((rho*(np.sin(r*y)/r)**2)[xi < 0])*.001
    print('   u = %4.1f * 2^(-2/3) e^(S0/3): E<0 %.3e  E>0 %.3e   exponent 4 sqrt2/3 u^1.5 e^(-S0/2) = %.1f, ln(E<0) = %.1f' % (y, neg, pos, 8/3*(y/2)**1.5, np.log(neg)))

print('5. both points near the crunch (t1 = t2): F against 2 L^2 int mu/u, leading density')
mu = b.Mu(b.psi_disc(1.)); ug = np.arange(.01, 40, .01); mg = np.array([mu(u) for u in ug]); mg /= mg.sum()*.01
Mu1 = np.sum(mg/ug)*.01
def F2(L):
    e = 2*np.exp(-L); tot = 0
    for n in range(1, int((2*L+12)/ug[0])+2):
        m = n*ug < 2*L+12
        # near z = 1 use Q_1 ~ (1/2) ln(2/|1-z|) - 1 with 1-z kept exactly
        d = e*e*(np.cosh(n*ug[m])-1); q = np.where(d < 1e-6, .5*np.log(2/np.abs(d+1e-300))-1, np.real(b.G(1+d)))
        tot += 2*np.sum(mg[m]*q)*.01
    return tot
Ls = np.array([10., 15., 20., 25.]); f = np.array([F2(L) for L in Ls])
print('   second difference / (4 int mu/u):', np.diff(f, 2)/25/(4*Mu1), '(expected 1)')
