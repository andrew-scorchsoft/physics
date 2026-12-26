"""Second way to get the torque: add up the pull between points of the two foils in ordinary space, straight from
the force law. Shares only the foil dimensions with model.py: no Bessel functions and no sum of Yukawa forces."""
import sys
import numpy as np, model as M
from scipy.interpolate import CubicSpline
GX, GW = np.polynomial.legendre.leggauss(6)

def panels(edges):
    e = np.asarray(edges); h = np.diff(e) / 2; c = (e[1:] + e[:-1]) / 2
    return (c[:, None] + h[:, None] * GX).ravel(), (h[:, None] * GW).ravel()

def graded(width, first):
    """Panel edges from 0 to width, growing from `first`."""
    e = [0.0]; h = first
    while e[-1] + h < width: e.append(e[-1] + h); h *= 1.7
    return np.array(e[:-1] + [width]) if width - e[-1] < h / 4 and len(e) > 1 else np.array(e + [width])

def potential(L):
    """Newton: 1/r. Fat: the CHANGE in 1/r, by integrating the changed force inwards from far away."""
    if L == 0: return lambda r: 1 / r
    x = np.linspace(np.log(.01), np.log(80), 40001); r = np.exp(x)
    g = CubicSpline(x, ((1 - np.exp(-.914 * r / L)) ** 3 - 1) / r).antiderivative()        # force * dr, with dr = r dx
    v = CubicSpline(x, g(x[-1]) - g(x)); return lambda q: v(np.log(q))

def torque(h, s, L):
    N, m = M.HARM[h]; p = M.PAT[N]; V = potential(L); ri, ro = p["rp"]; qi, qo = p["ra"]
    # radius on the pendulum, finer at both rims
    half = graded((ro - ri) / 2, .04); r, wr = panels(np.concatenate([ri + half, (ro - half[::-1])[1:]]))
    # height: how much foil is a distance z apart
    tp, ta = p["tp"], p["ta"]; a, b = min(tp, ta), max(tp, ta)
    z, wz = panels(np.concatenate([[0], np.linspace(a/4, a, 4), [(a + b) / 2, b], np.linspace(b + a/2, a + b, 2)]))
    wz = wz * np.minimum.reduce([z, np.full(len(z), a), a + b - z]); z = z + s
    # angle: fine near zero, then six points every half wave
    n = np.arange(1, m + 1) * np.pi / m; th, wt = panels(np.concatenate([[0, .004*30/m, .012*30/m, .03*30/m, .05*30/m], n]))
    cs = wt * np.cos(m * th); sn = 4 * np.sin(th / 2) ** 2
    reach = 14 * ro / m; total = 0.0
    for R, w in zip(r, wr):
        up = min(qo - R, reach); dn = min(R - qi, reach); parts = []
        for sign, width in ((1, up), (-1, dn)):
            if width > 1e-9: u, wu = panels(graded(width, min(.03, width))); parts.append((R + sign * u, wu))
        q = np.concatenate([a for a, _ in parts]); wq = np.concatenate([b for _, b in parts])
        d2 = (R - q)[:, None] ** 2 + (R * q)[:, None] * sn
        for zz, ww in zip(z, wz): total += w * R * ww * ((wq * q) @ V(np.sqrt(d2 + zz * zz)) @ cs)
    out = m * M.G * 1e-6 / np.pi * 2 * total                       # 2: angle runs both ways; 1e-6: units, as model.py
    for t, mass, rr, bb in ((tp, p["mp"], p["rp"], p["bp"]), (ta, p["ma"], p["ra"], p["ba"])):
        hw = np.radians(bb) / 2; out *= (mass / (N * hw * (rr[1]**2 - rr[0]**2) * t) - M.RHO_GLUE) * 2 * N * np.sin(m * hw) / m
    return out * 1e12

if __name__ == "__main__":
    h = int(sys.argv[1]); L = float(sys.argv[2]) / 1e3
    X, WX = np.polynomial.legendre.leggauss(60); U = (X + 1) / 2
    for s in (.056, .1, .3):
        if L == 0: ref = M.torque("newton", 0, s, 0)[0, h]
        else: ref = sum(k * w / 2 * M.torque("yukawa", u * L / (.914 * n), s, 0)[0, h] for n, k in M.SHAPE for u, w in zip(U, WX))
        d = torque(h, s, L); print(f"harmonic {M.HARM[h][1]:3d} size {L*1e3:3.0f} um gap {s*1e3:3.0f} um: direct {d:+.6f}  model {ref:+.6f}  ratio {d/ref:.5f}", flush=True)
