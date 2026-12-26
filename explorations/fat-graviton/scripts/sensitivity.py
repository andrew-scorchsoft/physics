"""How far does the limit move when the main assumptions change?"""
import sys
import numpy as np, fit as F, fat
LS = np.array([20, 40, 60, 70, 78, 85, 92, 100, 110, 122, 140, 165, 200]) / 1e3
R0, D0 = F.ERAS.copy(), {k: v.copy() for k, v in F.D.items()}; SIG0 = F.SIG.copy(); era = np.searchsorted(R0, F.R); cache = {}

def run(name, eras=R0, sig=(1, 1, 1), dn=1, mask=None):
    F.ERAS = np.asarray(eras); F.R = F.ERAS[era]; F.OFF_N = F.off(F.R, F.S); F.SIG = SIG0 * sig
    e = D0["dN"] * dn
    if mask is not None: e = np.where(mask, e, 1e6)
    F.D["dN"] = e; key = tuple(F.ERAS)
    if key not in cache: cache[key] = [fat.change(L) for L in LS]
    c0 = F.solve()[0]; c = np.array([F.solve(x)[0] for x in cache[key]]); i = c.argmin()
    best, lo = (c0, 0) if c0 - .01 <= c[i] else (c[i], i)
    a, b = (np.interp(r, (c - best)[lo:], LS[lo:]) * 1e3 for r in (3.84, 6.17))
    print(f"{name:46s} newton chi2 {c0:7.2f}  best {'Newton' if c0 - .01 <= c[i] else f'{LS[i]*1e3:.0f} um ({c[i]-c0:+.2f})':15s} limit {a:5.1f} (3.84)  {b:5.1f} (6.17)", flush=True)

s = D0["s"]; one = np.ones((len(s), 3), bool); h = np.arange(3)
A = [("as used", {}), ("gap error doubled", dict(sig=(2, 1, 1))), ("gap error x5", dict(sig=(5, 1, 1))), ("edge error x3", dict(sig=(1, 1, 3))),
     ("scale error x3", dict(sig=(1, 3, 1))), ("all three errors x5", dict(sig=(5, 5, 5))), ("torque errors +20%", dict(dn=1.2)),
     ("runs closer than 60 um dropped", dict(mask=one & (s >= 60)[:, None])), ("runs closer than 70 um dropped", dict(mask=one & (s >= 70)[:, None]))]
B = [("off-centre distances all zero", dict(eras=R0 * 0 + np.arange(4) * 1e-9)), ("off-centre distances +10 um", dict(eras=R0 + .01)), ("off-centre distances -10 um", dict(eras=R0 - .01)),
     ("120 only", dict(mask=one & (h == 0))), ("120 left out", dict(mask=one & (h != 0))), ("18 left out", dict(mask=one & (h != 1))), ("54 left out", dict(mask=one & (h != 2))),
     ("runs before 6500 only", dict(mask=one & (D0["run"] < 6500)[:, None])), ("runs after 6500 only", dict(mask=one & (D0["run"] > 6500)[:, None]))]
for n, k in (A if sys.argv[1] == "A" else B): run(n, **k)
