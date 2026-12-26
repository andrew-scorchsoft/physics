"""Independent check, at zero spin only, of the line width formula we borrow from arXiv:2007.13761.

Their width is (rate of Hawking quanta), counting photons, gravitons and three neutrino families.
We solve the one-dimensional scattering problem from scratch and compare with
M*Gamma = alpha_crit(0) * kappa/(8 pi). Units M = 1."""
import numpy as np
from scipy.integrate import solve_ivp, quad
from kerr_ladder import alpha_crit, kappa


def V(r, s, l):
    f = 1 - 2/r
    if s == 1: return f*l*(l+1)/r**2
    if s == 2: return f*(l*(l+1)/r**2 - 6/r**3)
    k = l + 0.5                                   # s = 1/2: superpotential W = k sqrt(f)/r
    W = k*np.sqrt(f)/r
    dW = f*k*(1/(r**3*np.sqrt(f)) - np.sqrt(f)/r**2)
    return W*W + dW


def greybody(w, s, l, rmax=None):
    rmax = rmax or max(60.0, 60/w)
    r0 = 2 + 1e-7
    def rhs(r, y): f = 1 - 2/r; return [y[1]/f, (V(r, s, l) - w*w)/f*y[0]]   # y1 = d psi/d r*
    y = solve_ivp(rhs, (r0, rmax), [1 + 0j, -1j*w], rtol=1e-8, atol=1e-10, method="DOP853").y[:, -1]
    # incoming amplitude from the local wavenumber at rmax
    q = np.sqrt(w*w - V(rmax, s, l)); inc = 0.5*(y[0] + 1j*y[1]/q)*np.sqrt(q/w)
    return 1/abs(inc)**2


def rate():
    ws = np.linspace(0.02, 0.9, 45); tot = {}; power = {}
    for s, js, mult in ((0.5, (0.5, 1.5, 2.5), 6), (1, (1, 2, 3), 2), (2, (2, 3), 2)):
        y = np.zeros_like(ws)
        for l in js: y += (2*l + 1)*mult*np.array([greybody(w, s, l) for w in ws])/(np.exp(8*np.pi*ws) + (1 if s == 0.5 else -1))
        tot[s] = np.trapezoid(y, ws)/(2*np.pi); power[s] = np.trapezoid(y*ws, ws)/(2*np.pi)
    return tot, power


if __name__ == "__main__":
    t, p = rate(); g = sum(t.values()); want = alpha_crit(0)*kappa(0)/(8*np.pi)
    print({k: float(f"{v:.3e}") for k, v in t.items()})
    print(f"rate of quanta, ours {g:.4e}  their fit {want:.4e}  ratio {g/want:.3f}")
    print(f"photons and gravitons only: {(t[1]+t[2]):.4e}")
    print("two neutrino families instead of three: ratio", round((t[0.5]*2/3 + t[1] + t[2])/want, 3))
    print("power by spin (three families):", {k: float(f"{v:.3e}") for k, v in p.items()})
