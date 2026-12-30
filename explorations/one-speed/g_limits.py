"""D269 - 29 December 2026 - Claude Code agent, sign-and-fingerprint solver.
Turns published limits (sources in G-SIGN.md) into limits on the step a, for E^2 = p^2 - lam a^2 f p^4, f = 1+sum n_i^4.
f runs from 4/3 (body diagonal) to 2 (axis).  Lattice axes unknown, so the weakest direction is used.
"""
import numpy as np
m_per = 1.973269804e-16; lam = 1/12; f = 4/3; lP = 1.616e-35
show = lambda s, a: print(f"{s:66s} a < {a:.2e} /GeV = {a*m_per:.1e} m = {a*m_per/lP:.1e} Planck lengths")
show("LHAASO GRB 221009A time of flight, E_QG,2 > 7.2e11 GeV", 1/(7.2e11*np.sqrt(lam*f)))
show("Lang et al. gamma-ray opacity, E_LIV,2 > 2.38e12 GeV", 1/(2.38e12*np.sqrt(lam*f)))
show("Gagnon-Moore cosmic rays, K1 > -(4e22 GeV)^-2, K = -lam f a^2/2", np.sqrt(2/(lam*f))/4e22)
# photon -> e+ e- with standard scalar-like photon (1/12) and massless-limit Wilson electron (1/3)
m = .51099895e-3; k = 1.14e6; x = np.linspace(1e-4, .5, 200001)
gain = f/2*(1/3*(x**3+(1-x)**3)-1/12)*k**3; cost = m*m/(2*k*x*(1-x)); ok = gain > 0
show("photon decay at 1.14 PeV, tree-level Wilson electron", np.sqrt((cost[ok]/gain[ok]).min()))
print("   closed form 8 m/(k^2 sqrt f) =", 8*m/k**2/np.sqrt(f), " at x =", x[ok][(cost[ok]/gain[ok]).argmin()])
# angular pattern in the vacuum SME: varsigma0 = lam a^2 f p^2/2
n = np.random.default_rng(0).normal(size=(2000000, 3)); n /= np.linalg.norm(n, axis=1)[:, None]; F = 1+(n**4).sum(1)
Y40 = 3/(16*np.sqrt(np.pi))*(35*n[:,2]**4-30*n[:,2]**2+3)
c00 = 4*np.pi*(F/np.sqrt(4*np.pi)).mean(); c40 = 4*np.pi*(F*Y40).mean()
print(f"c_00 = {c00/2:.4f} lam a^2 (exact 1.6 sqrt(pi) = {1.6*np.pi**.5:.4f});  c_40/c_00 = {c40/c00:.4f} (exact 1/12)")
