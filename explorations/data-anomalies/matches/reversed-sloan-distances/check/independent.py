"""Do other distance measurements agree with the listed Sloan moduli, or with their mirror image?

Compares residuals from the Hubble flow, r = DM - mu(z), both taken at the same redshift.
A right-way-round distance gives a positive slope against another distance.
usage: python3 independent.py DATA_DIR
"""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import numpy as np
from common import *

d = sys.argv[1]
C, D, T = read_tsv(d + "/cf4.tsv"), read_sdss(d + "/SDSS_PV_public.dat"), read_tsv(d + "/J_AJ_152_50_table3.tsv")
rng = np.random.default_rng(2)


def show(name, a, b):
    k = np.isfinite(a) & np.isfinite(b)
    a, b = a[k], b[k]
    if len(a) < 8:
        return
    f = lambda i: np.corrcoef(a[i], b[i])[0, 1]
    e = np.std([f(rng.integers(0, len(a), len(a))) for _ in range(500)])
    s = lambda x: 1.4826 * np.median(abs(x - np.median(x)))
    print(f"  {name:52s} N={len(a):5d} corr {f(slice(None)):+.3f} +- {e:.3f}; robust scatter of difference: listed {s(a-b):.3f}, mirrored {s(a+b):.3f}")


jS, j3 = index_by(D["PGC"], C["PGC"]), index_by(T["PGC"], C["PGC"])
sl = jS >= 0
zc = np.where(sl, D["zcmb"][jS], C["Vcmb"] / C_KMS)
r = lambda dm, z: np.where(z > 0.01, dm - mu_z(np.clip(z, 1e-4, .3), np.clip(z, 1e-4, .3)), np.nan)

print("Same galaxy in Cosmicflows-3 (2016, before the Sloan sample existed)")
cf3 = np.where(j3 >= 0, T["DM"][j3], np.nan)
nosn = np.where(j3 >= 0, ~np.isfinite(T["DM-N"][j3]), False)
show("Sloan DMfp (CF4 listed) against CF3", np.where(sl, r(C["DMfp"], zc), np.nan), r(cf3, zc))
show("Sloan eq (6) from the ratio file against CF3", np.where(sl, -5 * D["logdist_corr"][jS], np.nan), r(cf3, zc))
show("control: non-Sloan DMfp (CF4 listed) against CF3", np.where(~sl, r(C["DMfp"], zc), np.nan), r(cf3, zc))
show("control: DMtf (CF4 listed) against CF3", np.where(~np.isfinite(C["DMfp"]), r(C["DMtf"], zc), np.nan), r(cf3, zc))

# Some Sloan galaxies also have an older FP distance averaged into the listed DMfp, which hides the sign here.
x, y, o = 5 * np.where(sl, D["logdist_corr"][jS], np.nan), np.where(sl, r(C["DMfp"], zc), np.nan), r(cf3, zc)
c0 = np.nanmedian(y - x)
k = np.isfinite(y) & np.isfinite(o)
A = np.c_[x[k], o[k], np.ones(k.sum())]
print(f"  how far off + 5 eta is the listed value? within 0.06 mag for {(abs(y-x-c0) < 0.06).sum()} of {np.isfinite(y).sum()} Sloan galaxies with z>0.01")
print(f"  for the {k.sum()} also in CF3: listed = {np.linalg.lstsq(A, y[k], rcond=None)[0].round(2)} . (5 eta, CF3 residual, 1)")
print("Same galaxy, other methods inside CF4")
for m in ("DMsnIa", "DMtf", "DMsbf"):
    show(f"Sloan DMfp against {m}", np.where(sl, r(C["DMfp"], zc), np.nan), r(C[m], zc))
    show(f"control: non-Sloan DMfp against {m}", np.where(~sl, r(C["DMfp"], zc), np.nan), r(C[m], zc))

print("Same group, averages (redshift = mean of the group's members in CF4)")
gid, inv = np.unique(C["1PGC"].astype(int), return_inverse=True)


def gmean(x, w, k):
    k = k & np.isfinite(x) & np.isfinite(w)
    n = np.bincount(inv[k], 1 / w[k] ** 2, len(gid))
    with np.errstate(all="ignore"):
        return np.bincount(inv[k], x[k] / w[k] ** 2, len(gid)) / n, np.bincount(inv[k], minlength=len(gid))


zg = np.bincount(inv, C["Vcmb"]) / np.bincount(inv) / C_KMS
S, nS = gmean(C["DMfp"], C["e_DMfp"], sl)
N, nN = gmean(C["DMfp"], C["e_DMfp"], ~sl)
for lab, mth in (("SNIa", "DMsnIa"), ("Tully-Fisher", "DMtf"), ("SBF", "DMsbf")):
    O, nO = gmean(C[mth], C["e_" + mth], np.ones(len(sl), bool))
    show(f"Sloan group mean against {lab}", r(S, zg), r(O, zg))
    show(f"control: non-Sloan FP group mean against {lab}", r(N, zg), r(O, zg))
show("Sloan group mean against non-Sloan FP group mean", r(S, zg), r(N, zg))
k = nS >= 5
O, nO = gmean(C["DMtf"], C["e_DMtf"], np.ones(len(sl), bool))
show("Sloan groups of 5+ against Tully-Fisher", np.where(k, r(S, zg), np.nan), r(O, zg))
