"""Strength of the false massless part of the averaged K_mu: kappa = 4 pi int tau kbar dtau (0 for the true wave, 1 for a massless one).
p^2-expansion of the transform: kappa/p^2 as p -> 0. Computed as a regulated sum."""
import numpy as np
from scipy.special import gammaln
def kappa(mu, rho):
    from modes import f
    # 4pi int tau E f dtau = pi c2 sum_n Gamma(n+1/2)/n! f(n) with c2 = sqrt(24/(pi rho)); Abel-type cut-off exp(-(eps tau)^2) then eps -> 0
    c2 = np.sqrt(24/(np.pi*rho)); n = np.arange(0, 4000000.); w = np.exp(gammaln(n+.5)-gammaln(n+1))*f(n, mu, rho); out = []
    for e in (.02, .01):   # cut-off in tau^2: exp(-e tau_n^2)
        out.append(1-np.pi*c2*np.sum(w*np.exp(-e*np.sqrt(24*n/(np.pi*rho)))))
    # exact continuum value with the same cut-off is exp(-mu/(4e)) -> 0, so any remainder is kappa + O(e)
    return 2*out[1]-out[0]
def kappa_log(mu, rho):
    '''kappa depends only on x = rho/mu^2 = 1/(m l)^4. The k=1 term of the series of f gives (c^2 mu^2/64) S1 with c^2 = 24/(pi rho) and
    S1 = reg sum Gamma(n+1/2) sqrt(n)/n! = const - (1/8) ln x; the constant 0.984 is fitted to the sums above at x = 1.'''
    return -24/(64*np.pi)*mu**2/rho*(.984+.125*np.log(rho/mu**2))
if __name__ == '__main__':
  for rho in (1, 4, 16, 64):
      for mu in (.5, 1, 2): 
        k = kappa(mu, rho); print(f"rho={rho:3d} mu={mu:3g}: kappa={k:9.5f}   kappa*rho/mu^2={k*rho/mu**2:8.4f}   log formula {kappa_log(mu, rho):9.5f}", flush=True)
