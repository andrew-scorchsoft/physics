"""Referee's own refit of the 2020 torsion balance (2002.11761) for a Gaussian and a Yukawa-type blur.
Shares no code with force.py or fat-graviton. Set THESIS to the thesis PDF (hdl 1773/45542, appendix A.1).
The blurred potential of a plane wave is taken in closed form. Off-centre hanging and centring drift aren't
modelled: each harmonic gets its own free strength, and the 120 signal one per group of runs, which only weakens the limit."""
import os, re, subprocess
import numpy as np
from scipy.special import jv, erfcx
from scipy.optimize import brentq
txt = subprocess.run(["pdftotext", "-layout", os.environ["THESIS"], "-"], capture_output=True, text=True).stdout
txt = txt[txt.rindex("A.1   Data"):]
num = r"(-?\d+\.\d+) ± (\d+\.\d+)"
rows = np.array([[float(x) for x in r] for r in re.findall(r"[rk]un(\d+)[a-d]?\s+" + r"\s+".join([num]*4), txt)][:95])
run, s, ds = rows[:, 0], (rows[:, 1]+3.1)/1e3, rows[:, 2]/1e3       # mm. 3.1 um: the table's allowance for foil and glue, per fat-graviton/
T, dT = rows[:, [3, 5, 7]], rows[:, [4, 6, 8]]
group = np.digitize(run, [6500, 6722, 6795])
FOIL = {120: (.05433, .09858, 13.0, 23.0, 1.49), 18: (.05413, .09862, 23.505, 25.999, 9.982)}
k = np.linspace(.01, 150, 6000); dk = k[1]-k[0]
def radial(m, a, b):
    r = np.linspace(a, b, 3001); w = np.full(3001, r[1]-r[0]); w[[0, -1]] /= 2
    return np.array([np.sum(w*r*jv(m, q*r)) for q in k])
geo = {}
for N, m in ((120, 120), (18, 18), (18, 54)):
    geo[N, m] = radial(m, *FOIL[N][2:4])**2                        # both foils have nearly the same radii
x, w = np.polynomial.legendre.leggauss(12)
def lost(z, l, kind):
    """Newton's exp(-kz)/k minus the blurred one."""
    if kind == "yukawa":
        q = np.sqrt(k*k+1/l**2); return np.exp(-q*z)/q
    a = z/2/l-k*l; b = z/2/l+k*l; g = np.exp(-z*z/4/l/l-k*k*l*l)     # exp(-kz) erfc(a) = g erfcx(a)
    A = np.where(a > -5, g*erfcx(np.maximum(a, -5)), 2*np.exp(-k*z))
    return (A-g*erfcx(b))/2/k
def torque(gap, l=None, kind=None):
    out = []
    for (N, m), g in geo.items():
        tp, ta = FOIL[N][:2]; tot = 0
        if l is None: tot = np.exp(-k*gap)*(1-np.exp(-k*tp))*(1-np.exp(-k*ta))/k**3
        else:
            e = [0, tp, ta, tp+ta]
            for lo, hi in zip(e, e[1:]):
                for xx, ww in zip(x, w):
                    y = lo+(hi-lo)*(xx+1)/2; tot = tot+ww*(hi-lo)/2*min(y, tp, tp+ta-y)*lost(gap+y, l, kind)
        out.append(np.sum(k*g*tot)*dk)
    return np.array(out)
grid = np.geomspace(.045, 3.4, 60)
from scipy.interpolate import CubicSpline
def table(l=None, kind=None):
    v = np.array([torque(q, l, kind) if l is None or q < 16*l else np.zeros(3) for q in grid]); return CubicSpline(np.log(grid), v)
NEW = table()
def chi2(l=None, kind=None):
    d = None if l is None else table(l, kind); best = 1e9
    f = lambda q: NEW(np.log(q)) - (0 if d is None else d(np.log(q)))
    for sh in np.arange(-6, 6.01, .5)*1e-3:
        t = f(s+sh); slope = (f(s+sh+1e-4)-t)/1e-4; c = (sh/.0014)**2
        for h in range(3):
            for g in (range(4) if h == 0 else [None]):
                q = slice(None) if g is None else group == g
                y, e, tt, sl = T[q, h], dT[q, h], t[q, h], slope[q, h]; A = np.sum(y*tt/e**2)/np.sum(tt**2/e**2)
                for _ in range(3): er = e**2+(A*sl*ds[q])**2; A = np.sum(y*tt/er)/np.sum(tt**2/er)
                c += np.sum((y-A*tt)**2/er)
        best = min(best, c)
    return best
if __name__ == "__main__":
    c0 = chi2(); print("Newton: chi-squared %.1f for %d numbers" % (c0, T.size))
    for kind, ls in (("yukawa", (.02, .025, .03, .035, .04, .05)), ("gauss", (.025, .03, .035, .04, .045, .05))):
        c = np.array([chi2(l, kind)-c0 for l in ls]); print(kind, "rise at", [round(1e3*l) for l in ls], "um:", c.round(2))
        for r in (3.84, 6.17): print("   limit at rise %.2f: %.1f um" % (r, 1e3*np.interp(r, np.maximum.accumulate(c), ls)))
