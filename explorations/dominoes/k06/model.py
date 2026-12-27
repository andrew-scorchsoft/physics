"""K06: one smooth monotone potential, exact background and exact linear perturbations. M_Pl = 1.

The field rolls towards larger phi. Slope s(phi) = -d ln V/d phi > 0. E-folds N are the clock:
    phi'' = -(3 - phi'^2/2)(phi' - s),   (ln V)' = -s phi',   H^2 = V/(3 - phi'^2/2).
s = CMB part * smooth step down + constant floor + smooth ramp up that ends inflation.
Pivot k = 0.05/Mpc leaves the horizon near phi = 0.
"""
import numpy as np
from numba import njit

C0, C1, PH0, W0 = 0.00774, 0.0161, -0.7, 0.3   # CMB part: C0 + C1 sqrt((phi-PH0)^2 + W0^2)
KPIV = 0.05

@njit(cache=True)
def slope(p, q):
    ph1, w, sf, kap, ph2, w2 = q[0], q[1], q[2], q[3], q[4], q[5]
    x = (p - ph1)/w
    down = 1/(1 + np.exp(min(2*x, 700.)))
    y = (p - ph2)/w2
    soft = y if y > 40 else np.log1p(np.exp(max(y, -700.)))
    dip = q[6]*np.exp(-((p - q[7])/q[8])**2/2) if len(q) > 6 else 0.0     # optional: a real minimum and maximum
    return (C0 + C1*np.sqrt((p - PH0)**2 + W0**2))*down + sf + kap*w2*soft - dip

@njit(cache=True)
def dslope(p, q):
    ph1, w, sf, kap, ph2, w2 = q[0], q[1], q[2], q[3], q[4], q[5]
    x = (p - ph1)/w
    r = np.sqrt((p - PH0)**2 + W0**2)
    down = 1/(1 + np.exp(min(2*x, 700.)))
    y = (p - ph2)/w2
    dip = q[6]*np.exp(-((p - q[7])/q[8])**2/2)*(p - q[7])/q[8]**2 if len(q) > 6 else 0.0
    return C1*(p - PH0)/r*down - (C0 + C1*r)*2/w*down*(1 - down) + kap/(1 + np.exp(min(-y, 700.))) + dip

@njit(cache=True)
def rhs(p, v, q):
    return -(3 - v*v/2)*(v - slope(p, q))

@njit(cache=True)
def background(q, lnV0, p0, h, nmax):
    """RK4 from slow roll at p0. Rows: phi, phi', ln V, ln H, at step h, until epsilon = 1."""
    out = np.zeros((nmax, 4))
    p, v, L = p0, slope(p0, q), lnV0
    for i in range(nmax):
        out[i, 0], out[i, 1], out[i, 2], out[i, 3] = p, v, L, 0.5*(L - np.log(3 - v*v/2))
        if v*v/2 >= 1:
            return out[:i+1]
        a1, b1, c1 = v, rhs(p, v, q), -slope(p, q)*v
        p2, v2 = p + h/2*a1, v + h/2*b1
        a2, b2, c2 = v2, rhs(p2, v2, q), -slope(p2, q)*v2
        p3, v3 = p + h/2*a2, v + h/2*b2
        a3, b3, c3 = v3, rhs(p3, v3, q), -slope(p3, q)*v3
        p4, v4 = p + h*a3, v + h*b3
        a4, b4, c4 = v4, rhs(p4, v4, q), -slope(p4, q)*v4
        p += h/6*(a1 + 2*a2 + 2*a3 + a4)
        v += h/6*(b1 + 2*b2 + 2*b3 + b4)
        L += h/6*(c1 + 2*c2 + 2*c3 + c4)
    return out

@njit(cache=True)
def ms(lnk, bg, q, h, deep, stop):
    """Exact Mukhanov-Sasaki in zeta: z'' + (3 - eps + eps'/eps) z' + (k/aH)^2 z = 0. a = e^(N), N = i h.
    Uses the background at steps of h, with modes stepped by 2h. Returns P_zeta."""
    n = bg.shape[0]
    i = 0
    while i < n - 3 and lnk - (i*h + bg[i, 3]) > np.log(deep):
        i += 1
    if i == 0:
        return np.nan
    f = np.empty(3); g = np.empty(3)
    def_co = np.empty(2)
    N = i*h
    v = bg[i, 1]
    dv = rhs(bg[i, 0], v, q)
    eps = v*v/2
    x = np.exp(lnk - N - bg[i, 3])
    # zeta = e^{-ik tau}/(a phi' sqrt(2k)); scaled by its own size and put back at the end
    z = 1.0 + 0j
    y = (-1j*x - 1 - dv/v)*z
    lnamp = 2*lnk - 2*N - 2*np.log(v) - np.log(4*np.pi**2)      # ln of k^3/(2 pi^2) |zeta|^2
    H2 = 2*h
    while i < n - 3:
        for j in range(3):
            v = bg[i+j, 1]
            f[j] = 3 - v*v/2 + 2*rhs(bg[i+j, 0], v, q)/v
            g[j] = np.exp(2*(lnk - (i+j)*h - bg[i+j, 3]))
        if g[0] < stop*stop and f[0] > 2.5 and lnk < (i*h + bg[i, 3]) - 12:
            break
        k1, l1 = y, -f[0]*y - g[0]*z
        zz, yy = z + h*k1, y + h*l1
        k2, l2 = yy, -f[1]*yy - g[1]*zz
        zz, yy = z + h*k2, y + h*l2
        k3, l3 = yy, -f[1]*yy - g[1]*zz
        zz, yy = z + H2*k3, y + H2*l3
        k4, l4 = yy, -f[2]*yy - g[2]*zz
        z += H2/6*(k1 + 2*k2 + 2*k3 + k4)
        y += H2/6*(l1 + 2*l2 + 2*l3 + l4)
        i += 2
    return np.exp(lnamp)*(z.real**2 + z.imag**2)

def solve(q, lnV0=None, h=5e-4, p0=-0.14):
    """Background, with V fixed so that P_zeta(pivot) = 2.1e-9. lnk is measured as ln(k/KPIV)."""
    q = np.asarray(q, float)
    lnV = np.log(1e-10) if lnV0 is None else lnV0
    bg = background(q, lnV, p0, h, int(66/h))
    N = h*np.arange(len(bg))
    lnaH = N + bg[:, 3]
    i0 = np.searchsorted(bg[:, 0], 0.0)
    lk0 = lnaH[i0]
    if lnV0 is None:
        lnV += np.log(2.1e-9/ms(lk0, bg, q, h, 100., 1e-3))
        return solve(q, lnV, h, p0)
    return dict(q=q, bg=bg, N=N - N[i0], lnaH=lnaH - lk0, lk0=lk0, h=h, lnV0=lnV, p0=p0, i0=i0)

def spectrum(m, lnk):
    return np.array([ms(x + m['lk0'], m['bg'], m['q'], m['h'], 100., 1e-3) for x in lnk])
