"""DESI DR1 log-distance ratios (public plot data, Zenodo 17602818) against the listed CF4 moduli.

Also the DESI early-data against Sloan ratios (Zenodo 13363598, Fig. 6).
usage: python3 desi.py DATA_DIR
"""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import numpy as np
from scipy.spatial import cKDTree
from common import *

d = sys.argv[1]
C, D = read_tsv(d + "/cf4.tsv"), read_sdss(d + "/SDSS_PV_public.dat")
eta, ra, de, z, err = np.load(d + "/desi/Figure_data_points_and_codes__Figure1__data_all_FP.npy").astype(float).T
tree = cKDTree(np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)])


def match(r, dd, zc):
    t, i = tree.query(sky(r, dd))
    ok = (np.degrees(t) * 3600 < 5) & (abs(zc - z[i]) < 0.003)
    return ok, i


ok, i = match(D["RA"], D["Dec"], D["zcmb"])
print(f"Sloan ratio against DESI ratio: N={ok.sum()} corr {np.corrcoef(eta[i[ok]], D['logdist_corr'][ok])[0,1]:+.3f}")
E = np.genfromtxt(d + "/desi/Fig.6__fig_6_fuji_sdss_data.csv", delimiter=",", names=True)
print(f"DESI early data against Sloan ratio, DESI's own file: N={len(E)} corr {np.corrcoef(E['logdist_x'], E['logdist_y'])[0,1]:+.3f}")

ok, i = match(C["RAJ2000"], C["DEJ2000"], C["Vcmb"] / C_KMS)
c, i = {k: v[ok] for k, v in C.items()}, i[ok]
mz = mu_z(z[i], z[i], om=0.3151, h=0.737)
sl, fp = index_by(D["PGC"], c["PGC"]) >= 0, np.isfinite(c["DMfp"])
for name, k in (("Sloan FP", sl), ("other FP", fp & ~sl), ("no FP (TF, SN, SBF)", ~fp)):
    x, r = eta[i][k], (c["DM"] - mz)[k]
    print(f"CF4 {name:20s} N={k.sum():5d}  corr(DESI ratio, listed DM - mu(z)) {np.corrcoef(x, r)[0,1]:+.3f}  slope {np.polyfit(x, r, 1)[0]:+.2f} ;"
          f" sd of CF4 - DESI with mu = mu(z) - 5 eta {np.std(r + 5*x):.3f} (mean {np.mean(r + 5*x):+.3f}), with + 5 eta {np.std(r - 5*x):.3f} (mean {np.mean(r - 5*x):+.3f})")
