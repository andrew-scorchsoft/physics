"""Ordinary floating-point check of hypothesis (H*) in PROOF.md, using the regular scaled system of section 6.
State (V, Y, t, Om, c) as a function of rho = 4 pi eps_c r^2 / s. Not a proof."""
import math, sys
import numpy as np
from scipy.integrate import solve_ivp

def pieces(s, th, rho, V, Y, t):
    Z = 1-th+Y; v = s*rho*V; q = math.sqrt(max(1-2*v, 1e-9)); nn = (V+s*Y)/q; n = s*rho*nn; a = q+n; y = s*s*rho*Y
    Pn = s*(2*Y-rho*nn*nn)/nn; d = (Z-V)/nn                     # P/n and (z-v)/n
    S, C = math.sin(t), math.cos(t)
    r = (1+2*y)*S*S+(1-2*n*n)*S*C+2*C*C                         # a cos^2 t R/n^2
    rn = (4*C*C-4*n*n*S*C-2*a*a*S*S)/r                          # n R_n/R
    ra = n/a*((a*a+n*n)*S*S-(1-2*n*n)*S*C-2*C*C)/r              # n R_a/R
    K0 = 2*s*Y/(nn*q)+(n-2*a)/q
    return dict(Z=Z, v=v, q=q, nn=nn, n=n, a=a, y=y, Pn=Pn, d=d, r=r, rn=rn, ra=ra, S=S, C=C, K0=K0)

def rhs(l, u, s, th):                                           # l = ln rho, d/dl = (1/2) d/dx, d/dtau = q d/dx
    V, Y, t, Om, c = u; rho = math.exp(l); p = pieces(s, th, rho, V, Y, t)
    Z, q, nn, n, a, Pn, d = (p[k] for k in ('Z', 'q', 'nn', 'n', 'a', 'Pn', 'd')); Nn = Pn+d; W = Z+s*Y
    zeta = (2*Z-rho*nn*W/q)/(Z-V)
    tt = p['r']/a-Nn*math.sin(2*t)
    Ot = rho*nn*(nn*q+W)/(Z-V)*1.0 + Om*(3*q-rho*nn-2*a+4*n+Nn-2*q*zeta) - Pn*Om*Om
    ct = (1-c*Pn)*(p['rn']+p['ra']+Om)-c*(2*a-4*n-Nn+d*p['rn'])
    return [.5*(Z-3*V), -.5*rho*nn*W/q, .5*tt/q, .5*Ot/q, .5*ct/q]

def star(s, th, l0=-14.):
    e1 = lambda l, u: u[1]
    def e2(l, u): return u[2]-math.pi-math.atan(pieces(s, th, math.exp(l), u[0], u[1], u[2])['K0'])
    e1.terminal = e2.terminal = True
    return solve_ivp(lambda l, u: rhs(l, u, s, th), (l0, 20), [1/3, th, math.pi/4, 0, .5], method='DOP853', rtol=1e-11, atol=1e-13, events=[e1, e2], dense_output=True, first_step=.01, max_step=.05)

if __name__ == '__main__':
    print('  s      min h     1/(1+3s)   min c    min c where P<=0   min (z-v)/v   max Om    min r')
    for s in [0, 1e-4, .001, .01, .03, .1, .2, 1/3, .45, .6, .8, 1]:
        mh = mc = mcn = mzv = mr = 9; mO = 0
        for th in np.concatenate([[1e-3, .01], np.linspace(.02, .98, 49), [.99, .999, 1]]):
            S = star(s, th)
            for l, u in zip(S.t, S.y.T):
                p = pieces(s, th, math.exp(l), *u[:3]); h = 1-u[4]*p['Pn']
                mh = min(mh, h); mc = min(mc, u[4]); mzv = min(mzv, (p['Z']-u[0])/u[0]); mO = max(mO, u[3]); mr = min(mr, p['r'])
                if p['Pn'] <= 0 and s > 0 or (s == 0 and 2*u[1] <= math.exp(l)*u[0]**2): mcn = min(mcn, u[4])
        print('%.4f  %.6f  %.6f  %.4f  %.4f  %.4f  %.3f  %.3f' % (s, mh, 1/(1+3*s), mc, mcn, mzv, mO, mr), flush=True)
