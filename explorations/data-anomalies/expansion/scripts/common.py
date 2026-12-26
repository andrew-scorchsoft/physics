"""Shared loaders, cosmology and the shuffle machinery. Set EXPANSION_DATA to the download folder."""
import os, functools
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd
from pathlib import Path
from scipy.linalg import cho_factor, cho_solve
D = Path(os.environ.get("EXPANSION_DATA", "data"))
HERE = Path(__file__).resolve().parent
SEED = 20261226
C_KMS = 299792.458
SURV = {1:"SDSS",4:"SNLS",5:"CSP",10:"DES",15:"PS1MD",18:"CNIa0.02",50:"LOWZ/JRK07",51:"LOSS1",56:"SOUSA",57:"LOSS2",
        61:"CFA1",62:"CFA2",63:"CFA3S",64:"CFA3K",65:"CFA4p1",66:"CFA4p2",100:"HST",101:"SNAP",106:"CANDELS",150:"FOUND"}

def dm_shape(z, om, w0=-1., wa=0.):
    """Comoving distance x H0/c, flat universe."""
    g = np.linspace(0, max(np.max(z), .1)*1.001, 6001)
    de = (1-om)*(1+g)**(3*(1+w0+wa))*np.exp(-3*wa*g/(1+g))
    f = 1/np.sqrt(om*(1+g)**3+de)
    c = np.concatenate([[0], np.cumsum((f[1:]+f[:-1])/2*np.diff(g))])
    return np.interp(z, g, c)

def mu_shape(zhd, zhel, om, **k):
    return 5*np.log10((1+zhel)*dm_shape(zhd, om, **k))

@functools.cache
def load_pp():
    d = pd.read_csv(D/"pp.dat", sep=r"\s+")
    cov = np.fromstring((D/"pp.cov").read_text(), sep="\n")
    n = int(cov[0]); cov = cov[1:].reshape(n, n)
    d["name"] = d.CID.astype(str).str.lower()
    m = ((d.zHD > .01) & (d.IS_CALIBRATOR == 0)).values
    # the published Omega_m fit uses z>0.01 and drops only Cepheid calibrators at lower z
    m = (d.zHD > .01).values
    return d[m].reset_index(drop=True), cov[np.ix_(m, m)]

@functools.cache
def load_des():
    f = next(D.glob("des/4_DISTANCES_COVMAT/DES-Dovekie_HD.csv"))
    def rd(p): return pd.read_csv(p, sep=r"\s+", comment="#").drop(columns="VARNAMES:")
    h, md = rd(f), rd(f.parent/"DES-Dovekie_Metadata.csv")
    h["key"] = h.CID.astype(str); md["key"] = md.CID.astype(str)
    extra = [c for c in md.columns if c not in h.columns]
    d = h.merge(md[["key", "IDSURVEY"]+extra], on=["key", "IDSURVEY"], how="left", validate="1:1")
    z = np.load(f.parent/"STAT+SYS.npz", allow_pickle=False)
    n = int(z[z.files[0]][0]); ic = np.zeros((n, n)); iu = np.triu_indices(n)
    ic[iu] = z[z.files[1]]; ic = ic+ic.T-np.diag(ic.diagonal())
    d["name"] = d.key.str.lower()
    return d, np.linalg.inv(ic)

class GLS:
    """Residuals after removing nuisance terms (offset, matter density, anything extra) with the full covariance."""
    def __init__(s, y, cov, nuis):
        cf = cho_factor(cov); ic = cho_solve(cf, np.eye(len(y))); N = np.asarray(nuis)
        a = ic@N; s.P = ic-a@np.linalg.solve(N.T@a, a.T); s.P = (s.P+s.P.T)/2
        s.y = np.asarray(y); s.Py = s.P@s.y; s.chi2 = s.y@s.Py; s.dof = len(y)-N.shape[1]
        s.ic, s.cov = ic, cov
        s.res = s.y-N@np.linalg.solve(N.T@a, a.T@s.y)       # best-fit residual, mag
    def score(s, T):
        T = np.atleast_2d(np.asarray(T, float).T).T
        A = T.T@s.P@T; b = T.T@s.Py
        return float(b@np.linalg.pinv(A)@b), np.linalg.pinv(A)@b, np.sqrt(np.diag(np.linalg.pinv(A)))
    def shuffle(s, T, strata, n, rng):
        T = np.atleast_2d(np.asarray(T, float).T).T
        g = [np.flatnonzero(strata == k) for k in np.unique(strata)]
        out = np.empty(n)
        for i in range(n):
            ix = np.arange(len(T))
            for q in g: ix[q] = q[rng.permutation(len(q))]
            out[i] = s.score(T[ix])[0]
        return out

def om_nuis(d, om=.33):
    e = .01
    return (mu_shape(d.zHD.values, d.zHEL.values, om+e)-mu_shape(d.zHD.values, d.zHEL.values, om-e))/(2*e)

def strata(survey, z, nb=3):
    s = np.zeros(len(z), int)
    for k, v in enumerate(np.unique(survey)):
        i = np.flatnonzero(survey == v); q = min(nb, max(1, len(i)//8))
        r = np.argsort(np.argsort(np.asarray(z)[i])); s[i] = 1000*k+r*q//len(i)
    return s

def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)]
NGP = unit(192.85948, 27.12825); NEP = unit(270., 66.5607); CMBD = unit(167.94, -6.94)
def pval(obs, null): return (1+np.sum(np.asarray(null) >= obs))/(1+len(null))
