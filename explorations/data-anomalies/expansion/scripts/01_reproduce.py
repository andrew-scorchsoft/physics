"""Reproduce published matter densities (flat LambdaCDM): Pantheon+ 0.334+-0.018, DES-Dovekie 0.330+-0.015, DESI DR2 0.2975+-0.0086."""
from common import *
from scipy.optimize import minimize
def fit(f, x0):
    r = minimize(lambda p: f(p[0]), [x0], method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-5)); o = r.x[0]; e = .01
    return o, np.sqrt(2/((f(o+e)+f(o-e)-2*r.fun)/e**2)), r.fun
def sn(d, cov, y):
    ic = np.linalg.inv(cov); s = ic.sum(0); S = s.sum()
    def f(om):
        r = y-mu_shape(d.zHD.values, d.zHEL.values, om); return r@ic@r-(s@r)**2/S
    return fit(f, .33)
d, c = load_pp(); print("Pantheon+ Om=%.4f+-%.4f chi2=%.1f"%sn(d, c, d.m_b_corr.values), "N", len(d))
d, c = load_des(); print("DES-Dovekie Om=%.4f+-%.4f chi2=%.1f"%sn(d, c, d.MU.values), "N", len(d))
b = pd.read_csv(D/"dr2_desi_gaussian_bao_ALL_GCcomb_mean.txt", sep=r"\s+", comment="#", names=["z","v","q"]); C = np.loadtxt(D/"dr2_desi_gaussian_bao_ALL_GCcomb_cov.txt"); ic = np.linalg.inv(C)
def bao(om, b=b):
    z = b.z.values; dm = dm_shape(z, om); dh = 1/np.sqrt(om*(1+z)**3+1-om); dv = (z*dm**2*dh)**(1/3)
    return np.where(b.q == "DM_over_rs", dm, np.where(b.q == "DH_over_rs", dh, dv))
def f(om):
    m = bao(om); a = m@ic@b.v/(m@ic@m); r = b.v-a*m; return r@ic@r
print("DESI DR2 Om=%.4f+-%.4f chi2=%.1f"%fit(f, .3))
