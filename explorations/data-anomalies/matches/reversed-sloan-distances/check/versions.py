"""Is the reversal in the journal's own table, and does the maintainers' database hold the same numbers?

usage: python3 versions.py DATA_DIR
"""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import numpy as np
from common import *

d = sys.argv[1]
C, D, G = read_tsv(d + "/cf4.tsv"), read_sdss(d + "/SDSS_PV_public.dat"), read_tsv(d + "/grp.tsv")
f = lambda s: float(s) if s.strip() else np.nan
M = {int(l[:7]): (f(l[28:34]), f(l[65:71])) for l in open(d + "/mrt.txt") if len(l) > 180 and l[:7].strip().isdigit()}
V = np.array([M[int(p)] for p in C["PGC"]])
print(f"journal table against VizieR: {len(M)} and {len(C['PGC'])} rows, largest difference in DM {np.nanmax(abs(V[:,0]-C['DM']))}, in DMfp {np.nanmax(abs(V[:,1]-C['DMfp']))}")

j = index_by(D["PGC"], C["PGC"])
s = j >= 0
new = C["DM"] - 10 * np.where(s, D["logdist_corr"][j], 0)      # turn + 5 eta into - 5 eta
u, inv = np.unique(C["1PGC"].astype(int), return_inverse=True)
w = 1 / C["e_DM"] ** 2
avg = lambda x: np.bincount(inv, w * x) / np.bincount(inv, w)
k = index_by(G["1PGC"], u)
listed = np.where(k >= 0, G["DMzp"][k], np.nan)
a = listed - avg(C["DM"])
print(f"group averages rebuilt from the galaxies: offset {np.nanmedian(a):+.3f}, robust scatter {1.4826*np.nanmedian(abs(a-np.nanmedian(a))):.4f}")
turned = listed + avg(new) - avg(C["DM"])
fv = np.where(k >= 0, G["fV3k"][k], np.nan)
vp = lambda dm: (fv - 74.6 * 10 ** (dm / 5 - 5)) / (1 + 74.6 * 10 ** (dm / 5 - 5) / C_KMS)
for nm, dm in (("VizieR groups", listed), ("Sloan turned round", turned)):
    print(f"  {nm:20s} N={np.isfinite(dm).sum()} largest DM {np.nanmax(dm):.3f}, largest distance {np.nanmax(10**(dm/5-5)):.1f} Mpc, velocities {np.nanmin(vp(dm)):.0f} to {np.nanmax(vp(dm)):.0f} km/s")
print("  EDD groups (printed)  N=38057 largest DM 39.649, largest distance 850.7 Mpc, velocities -27617 to 13682 km/s")
for p, e in ((36319, 34.590), (38890, 32.542), (39659, 32.243)):
    q = np.where(u == p)[0][0]
    m = C["1PGC"] == p
    print(f"  group {p}: VizieR {listed[q]:.3f}, turned {turned[q]:.3f}, EDD {e:.3f}; {m.sum()} members, {(m & s).sum()} Sloan")
