#!/usr/bin/env python3
"""D263 route D. The one q-theory dark-energy model with no free shape parameter, against DESI DR2 BAO.
Model: Klinkhamer 1005.2885 Eqs 2.1, 3.2-3.4: f(R) = R - |R|^(1/2)/L0, zero vacuum energy.
Data: DESI DR2 2503.14738 Table IV (13 numbers) and Eq. A1-A2 (theta*, wb, wbc) from the CMB.
Units: H in 100 km/s/Mpc, densities as omega. c = 1/L0^2 in the same units.  About 30 s."""
import os; os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy.integrate import solve_ivp, cumulative_simpson, quad
from scipy.optimize import minimize, brentq
C = 2997.92458; OR = 2.473e-5*(1+0.2271*3.044); ONU = 0.06/93.14
# --- expansion histories, returned as H(a) on a grid x = ln a ---
XG = np.linspace(-np.log(1200.), 0, 6001); AG = np.exp(XG)
def rho(x, om): return OR*np.exp(-4*x)+om*np.exp(-3*x)
def h_lcdm(om, h, w0=-1., wa=0.):
    de = (h*h-om-OR)*AG**(-3*(1+w0+wa))*np.exp(-3*wa*(1-AG)); return np.sqrt(np.maximum(rho(XG, om)+de, 1e-9))
def qcd(om, c, x0=-np.log(200.), full=False):
    """phi=s. Friedmann: h^2 s + h^2 s' = rho - u/6, u=-c/(4(1-s)); h h' = -2h^2 + c/(24(1-s)^2)."""
    R = 3*om*np.exp(-3*XG); y = .5*np.sqrt(c/R)                      # early adiabatic branch, y = 1-s
    had = np.sqrt((rho(XG, om)+c/(24*y))/np.maximum(1-2.5*y, .1))
    y0 = np.interp(x0, XG, y); H0 = np.interp(x0, XG, had)
    f = lambda x, v: [-2*v[0]+c/(24*(1-v[1])**2*v[0]), (rho(x, om)+c/(24*(1-v[1])))/v[0]**2-v[1]]
    s = solve_ivp(f, (x0, 0), [H0, 1-y0], method="LSODA", rtol=1e-8, atol=1e-10, dense_output=True)
    H = np.where(XG < x0, had, s.sol(np.maximum(XG, x0))[0]); S = np.where(XG < x0, 1-y, s.sol(np.maximum(XG, x0))[1])
    return (H, S) if full else H
# --- observables ---
def rs(z, ob, obc):                                                   # sound horizon, standard early universe
    g = lambda a: C/np.sqrt((OR+(obc+0*ONU)*a)*3*(1+31500*ob*(2.7255/2.7)**-4*a)); return quad(g, 0, 1/(1+z))[0]
def zstar(ob, obc):
    g1 = .0783*ob**-.238/(1+39.5*ob**.763); g2 = .56/(1+21.1*ob**1.81); return 1048*(1+.00124*ob**-.738)*(1+g1*obc**g2)
def dist(H):
    I = cumulative_simpson(C/(H*AG), x=XG, initial=0); chi = I[-1]-I; return lambda z: np.interp(-np.log(1+z), XG, chi)
CAL = 1.
def theta(H, ob, obc): z = zstar(ob, obc); return CAL*rs(z, ob, obc)/dist(H)(z)
CAL = 0.0104110/theta(h_lcdm(.02237+.12+ONU, .6736), .02237, .14237)  # Planck 2018 best fit fixes the fitting formula
B = [(.51, 13.588, .167, 21.863, .425, -.459), (.706, 17.351, .177, 19.455, .330, -.404), (.934, 21.576, .152, 17.641, .193, -.416),
     (1.321, 27.601, .318, 14.176, .221, -.434), (1.484, 30.512, .760, 12.817, .516, -.5), (2.33, 38.988, .531, 8.632, .101, -.431)]
MU = np.array([.01041, .02223, .14208])
CI = np.linalg.inv(1e-9*np.array([[.006621, .12444, -1.1929], [.12444, 21.344, -94.001], [-1.1929, -94.001, 1488.4]]))
def chi2(H, ob, obc, parts=False):
    rd = 147.05*(ob/.02236)**-.13*(obc/.1432)**-.23; D = dist(H); hz = lambda z: np.interp(-np.log(1+z), XG, H)
    z = .295; q = [((z*D(z)**2*C/hz(z))**(1/3)/rd-7.942)/.075]; b = q[0]**2
    for z, m, sm, k, sk, r in B:
        x, y = (D(z)/rd-m)/sm, (C/hz(z)/rd-k)/sk; b += (x*x+y*y-2*r*x*y)/(1-r*r); q += [x, y]
    d = np.array([theta(H, ob, obc), ob, obc])-MU; c = d@CI@d
    return (b, c, np.array(q)) if parts else b+c
def fit(model, p0, name):
    f = lambda p: chi2(model(p), p[0]/100, p[1]/10) if .01 < p[0]/100 < .04 and .1 < p[1]/10 < .2 else 1e6
    best = None
    for k in range(3):
        r = minimize(f, p0 if best is None else best.x, method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-4, maxiter=3000)); best = r
    H = model(r.x); b, c, q = chi2(H, r.x[0]/100, r.x[1]/10, True); h0 = H[-1]
    print(f"{name:26s} chi2={r.fun:7.2f} (BAO {b:6.2f}, CMB prior {c:6.2f})  h={h0:.4f}  Om={(r.x[1]/10+ONU)/h0**2:.4f}  extra={np.round(r.x[2:],3)}")
    return r, q
if __name__ == "__main__":
    # 1. check against the published numbers, matter only, omega_M=0.25: t H=0.917, wX=-0.662, z_inflection=0.523
    sv, OR = OR, 0.
    om = .1; c = brentq(lambda c: om/qcd(om, c)[-1]**2-.25, .05, 5.); H, S = qcd(om, c, full=True)
    t = np.trapezoid(1/H, XG)+2/3/H[0]; dl = np.gradient(np.log(H), XG); q = -1-dl
    print(f"check: tH={t*H[-1]:.3f} (0.917)  wX={-(2/3)*(-q[-1]+.5)/(.75):.3f} (-0.662)  z_infl={np.exp(-XG[np.where(q>0)[0][-1]])-1:.3f} (0.523)  s={S[-1]:.4f} (0.7259)")
    OR = sv
    a, qa = fit(lambda p: h_lcdm(p[1]/10+ONU, p[2]), [2.23, 1.42, .68], "LCDM")
    b, qb = fit(lambda p: h_lcdm(p[1]/10+ONU, p[2], p[3], p[4]), [2.23, 1.42, .64, -.45, -1.7], "w0waCDM (DESI: dchi2=-8.0)")
    d, qd = fit(lambda p: qcd(p[1]/10+ONU, p[2]), [2.23, 1.42, 1.0], "q-theory |R|^1/2")
    print("dchi2 w0wa-LCDM %.1f ; q-theory-LCDM %.1f (same number of parameters)" % (b.fun-a.fun, d.fun-a.fun))
    print("q-theory pulls (DV; then DM,DH per bin):", np.round(qd, 1))
    # robustness: other starts, a different starting redshift, and BAO alone with a free ruler length
    print("other starts:", [round(minimize(lambda p: chi2(qcd(p[1]/10+ONU, p[2]), p[0]/100, p[1]/10) if .01<p[0]/100<.04 and .1<p[1]/10<.2 and p[2]>0 else 1e6, s0, method="Nelder-Mead").fun, 1) for s0 in ([2.2, 1.3, .3], [2.3, 1.6, 2.])],
          " start at z=30:", round(chi2(qcd(d.x[1]/10+ONU, d.x[2], x0=-np.log(31.)), d.x[0]/100, d.x[1]/10), 1))
    def bao(H, f):                                                    # f rescales the ruler
        rd = 147.05*(.02223/.02236)**-.13*(.142/.1432)**-.23; o = rd/(147.05*f); return chi2(H, .02223*o**(1/.13), .142, True)[0]
    for nm, mk in (("LCDM", lambda p: h_lcdm(p[0], .68)), ("q-theory", lambda p: qcd(p[0], p[2] if len(p) > 2 else 1.))):
        r = minimize(lambda p: bao(mk(p), p[1]) if p[0] > .02 and .3 < p[1] < 3 else 1e6, [.14, 1.], method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-3))
        print(f"BAO alone, free ruler, {nm}: chi2={r.fun:.1f} for 13 points, Om={r.x[0]/mk(r.x)[-1]**2:.3f}")
    H, S = qcd(d.x[1]/10+ONU, d.x[2], full=True); om = d.x[1]/10+ONU; dl = np.gradient(np.log(H), XG)
    for z in (0, .3, .5, 1, 2, 5):
        i = np.argmin(abs(XG+np.log(1+z))); O = om*AG[i]**-3/H[i]**2; print(f"  z={z}: wX={(-1-2/3*dl[i])/(1-O):.3f}  fR={S[i]-1:+.3f}  fifth-force length {C/H[i]*np.sqrt(3*(1-S[i])/2/(12+6*dl[i])*1/max(S[i],.1)):.0f} Mpc")
