"""Ordinary explanations for the claims that survived. Exploratory: uses both halves, after the locked run."""
from tests import *; from fits_mini import read
print("== P21: what the error table assumes about two looks at one supernova")
d, C = load_pp(); full = pd.read_csv(D/"pp.dat", sep=r"\s+"); S = np.fromstring((D/"pp_stat.cov").read_text(), sep="\n"); n = int(S[0]); S = S[1:].reshape(n, n); m = (full.zHD > .01).values; S = S[np.ix_(m, m)]
rows = []
for k, g in d.groupby("name"):
    i = g.index.values
    for a in range(len(i)):
        for b in range(a+1, len(i)): rows.append((i[a], i[b]))
I, J = np.array(rows).T; off = S[I, J]; v2 = d.m_b_corr_err_VPEC.values[I]*d.m_b_corr_err_VPEC.values[J]
print(f"{len(I)} pairs; statistical covariance between copies: median {np.median(off):.6f}, 5-95% {np.percentile(off, [5, 95]).round(6)}, exact values {pd.Series(off.round(6)).value_counts().head(4).to_dict()}")
print(f"share of pairs where it is smaller than the shared peculiar-motion term alone: {(off < v2).mean():.2f}; median peculiar-motion variance {np.median(v2):.5f}")
dm = (d.m_b_corr.values[I]-d.m_b_corr.values[J])
raw2 = d.m_b_corr_err_RAW.values[I]**2+d.m_b_corr_err_RAW.values[J]**2
print(f"rms difference {dm.std():.3f}; variance of difference / published expectation {np.mean(dm**2/(C[I,I]+C[J,J]-2*C[I,J])):.2f}; / light-curve noise only {np.mean(dm**2/raw2):.2f}")
fl = np.minimum(S[I, I]-d.m_b_corr_err_RAW.values[I]**2, S[J, J]-d.m_b_corr_err_RAW.values[J]**2)-v2
print(f"copies whose shared term is exactly zero: {(off == 0).sum()} pairs; elsewhere shared term / intrinsic-scatter floor = {np.median((off/fl)[(off > 0) & (fl > .002)]):.2f} (1 means the floor only, with peculiar motion left out)")
add = np.clip(v2+np.where(off == 0, np.clip(fl, 0, None), 0), 0, np.clip(.98*np.minimum(S[I, I], S[J, J])-off, 0, None)); C2 = C.copy(); C2[I, J] += add; C2[J, I] += add; print("smallest eigenvalue of corrected table %.5f"%np.linalg.eigvalsh(C2).min())
print(f"variance of difference / expectation after the correction {np.mean(dm**2/(C2[I,I]+C2[J,J]-2*C2[I,J])):.2f}")
from scipy.optimize import minimize_scalar
def om(C, y=d.m_b_corr.values):
    ic = np.linalg.inv(C); s = ic.sum(0)
    def f(o): r = y-mu_shape(d.zHD.values, d.zHEL.values, o); return r@ic@r-(s@r)**2/s.sum()
    r = minimize_scalar(f, bounds=(.1, .6), method="bounded"); o = r.x; return o, np.sqrt(2/((f(o+.01)+f(o-.01)-2*r.fun)/1e-4)), r.fun, s.sum()**-.5
print("matter density, error, chi2, offset error: published %.4f %.4f %.1f %.5f"%om(C)); print("  with copies treated as the paper's Eq. 5 says    %.4f %.4f %.1f %.5f"%om(C2))
lo = ((d.zHD > .0233) & (d.zHD < .15)).values; f = lambda C: np.linalg.inv(C[np.ix_(lo, lo)]).sum()**-.5; print(f"brightness zero point for 0.0233<z<0.15 (the H0 step): error {f(C)*1000:.2f} -> {f(C2)*1000:.2f} mmag")

print("\n== D14: is the westward shift in the supernovae or in the maps?")
h, _ = read(D/"des/0_DATA/DES-SN5YR_DES/DES-SN5YR_DES_HEAD.FITS.gz", ["SNID","RA","DEC","HOSTGAL_RA","HOSTGAL_DEC","SNTYPE","HOSTGAL_SNSEP","PEAKMJD","HOSTGAL_MAG_i"])
x = (h["RA"]-h["HOSTGAL_RA"])*np.cos(np.radians(h["DEC"]))*3600; y = (h["DEC"]-h["HOSTGAL_DEC"])*3600; r = np.hypot(x, y); ok = r < 30
def line(t, k):
    q = k & ok; se = lambda v: 1.253*(np.percentile(v, 84)-np.percentile(v, 16))/2/np.sqrt(len(v)); print(f"{t:46s} n={q.sum():6d} east {np.median(x[q])*1000:+5.0f}+-{se(x[q])*1000:.0f} mas  north {np.median(y[q])*1000:+5.0f}+-{se(y[q])*1000:.0f} mas")
sn, dd = load_des()[0], None; ids = set(sn.key[sn.IDSURVEY == 10]); isn = np.array([i.decode().strip() in ids for i in h["SNID"]])
line("cosmology supernovae", isn); line("everything else", ~isn); line("active galaxies (sit at the exact centre)", (h["SNTYPE"] == 80)|(h["SNTYPE"] == 180)); line("other transients, within 0.3 arcsec of host", ~isn & (r < .3)); line("other transients, 0.3 to 1 arcsec", ~isn & (r > .3) & (r < 1)); line("other transients, 1 to 5 arcsec", ~isn & (r > 1) & (r < 5))
yr = ((h["PEAKMJD"]-56440)//365).astype(int)
for a in range(5): line(f"all, season {a+1}, within 1 arcsec", (yr == a) & (r < 1))
f = np.array([("E" if a < 15 else "X" if a < 40 and b < 0 and b < -3 else "S" if a < 45 and b > -3 else "C") for a, b in zip(h["RA"], h["DEC"])])
for a in "XSCE": line(f"field group {a}, within 1 arcsec", (f == a) & (r < 1))

print("\n== P11: brighter, sharper data make a bad fit show up more")
p, c = load_pp(); i = np.sort(p.sort_values("m_b_corr_err_DIAG").drop_duplicates("name").index.values); p = p.loc[i].reset_index(drop=True); c = c[np.ix_(i, i)]; p = p.assign(ok=(p.NDOF > 0) & (p.FITCHI2 > 0))
g = GLS(p.m_b_corr-mu_shape(p.zHD.values, p.zHEL.values, .33), c, np.column_stack([np.ones(len(p)), om_nuis(p)])); st = strata(p.IDSURVEY.values, p.zHD.values); o = []
def one(res, lx, st, frac, sd):
    q = lambda v: v-pd.Series(v).groupby(st).transform("mean").values; R_, X = q(res), q(lx); b = R_@X/(X@X)*X.std(); return b, sd**2*1.842*frac/X.std()
for v in (1, 4, 10, 15, 150, "low"):
    k = (p.ok & ((p.IDSURVEY == v) if v != "low" else ~p.IDSURVEY.isin([1, 4, 10, 15, 150, 100, 101, 106]))).values; lx = np.log(p.FITCHI2[k]/p.NDOF[k]).values; ch = (p.FITCHI2[k]/p.NDOF[k]).median(); frac = max(0, 1-1/(p.FITCHI2[k].sum()/p.NDOF[k].sum()))
    q = g.res[k]-pd.Series(g.res[k]).groupby(st[k]).transform("mean").values; b, e = one(g.res[k], lx, st[k], frac, q.std()); print(f"{SURV.get(v, v):6s} n={k.sum():4d} median chi2/dof {ch:.2f} excess share {frac:.2f}: slope seen {b*1000:+.0f}+-{q.std()/k.sum()**.5*1000:.0f}, expected from flux alone about {-e*1000:+.0f} mmag per sd")
e, ce = load_des(); k = ((e.IDSURVEY == 10) & (e.PROBIA_BEAMS > .5)).values; e = e[k]; ge = GLS(e.MU-mu_shape(e.zHD.values, e.zHEL.values, .33), ce[np.ix_(k, k)], np.column_stack([np.ones(len(e)), om_nuis(e)])); lx = np.log(e.FITCHI2/e.NDOF).values; b, _ = one(ge.res, lx, strata(np.ones(len(e)), e.zHD.values, 5), 0, 0); print(f"DES 5-year n={len(e)} chi2/dof {e.FITCHI2.sum()/e.NDOF.sum():.2f}: slope seen {b*1000:+.0f}+-{ge.res.std()/len(e)**.5*1000:.0f} mmag per sd")

print("with extra nuisance terms, all Pantheon+ (survey offsets included):")
k = p.ok.values; q = p[k]; cc = c[np.ix_(k, k)]; y = (q.m_b_corr-mu_shape(q.zHD.values, q.zHEL.values, .33)).values; sv = q.IDSURVEY.values; o, n_ = np.unique(sv, return_counts=True); dum = [(sv == a)*1. for a, b in zip(o, n_) if b >= 8]; dum.append(np.ones(len(sv))-sum(dum)); T = stats.zscore(np.log(q.FITCHI2.values/q.NDOF.values)); sets = {"none": [], "colour and width": [q.c, q.c**2, q.x1, q.x1**2], "plus data quality": [q.c, q.c**2, q.x1, q.x1**2, np.log(q.m_b_corr_err_RAW), np.log(q.NDOF), q.PKMJDERR, q.biasCor_m_b]}
for nm, e_ in sets.items(): G = GLS(y, cc, np.column_stack(dum+[om_nuis(q)]+[np.asarray(a, float) for a in e_])); v, b_, s_ = G.score(T); print(f"  {nm:20s} {b_[0]*1000:+.0f}+-{s_[0]*1000:.0f} mmag per sd")
G = GLS(y, cc, np.column_stack(dum+[om_nuis(q)])); qs = pd.qcut(T, 5, labels=False); print("  by fifths, best fit to worst (mmag):", [int(round(np.average(G.res[qs == a], weights=1/np.diag(cc)[qs == a])*1000)) for a in range(5)])
print("  sources with chi2/dof under 1.5 only: %+.0f+-%.0f"%tuple(1000*v[0] for v in (lambda w: GLS(y[w], cc[np.ix_(w, w)], np.column_stack([np.ones(len(w)), om_nuis(q.iloc[w])]+[u[w] for u in dum[:-1]])).score(T[w])[1:])(np.flatnonzero(q.FITCHI2/q.NDOF < 1.5))))
E_ = e.assign(lx=lx, res=ge.res, name=e["name"]); M = q.assign(res=G.res, lx=T)[q.IDSURVEY == 10].merge(E_[["name", "lx", "res"]], on="name", suffixes=("_p", "_d")); print(f"  same {len(M)} DES supernovae in both catalogues: fit quality agrees r={M.lx_p.corr(M.lx_d):.2f}; slope Pantheon+ {np.polyfit(M.lx_p, M.res_p, 1)[0]*1000:+.0f}, DES 5-year {np.polyfit(stats.zscore(M.lx_d), M.res_d, 1)[0]*1000:+.0f}, each +-{M.res_p.std()/len(M)**.5*1000:.0f}")
for nm, w in (("spectroscopically confirmed", (E_.TYPE == 1).values), ("typed from light curve only", (E_.TYPE != 1).values)):
    st5 = strata(np.ones(w.sum()), E_.zHD.values[w], 5); b, _ = one(ge.res[w], lx[w], st5, 0, 0); print(f"  DES 5-year, {nm}: n={w.sum()} slope {b*1000:+.0f}+-{ge.res[w].std()/w.sum()**.5*1000:.0f}, median redshift {E_.zHD[w].median():.2f}")
w5 = strata(np.ones(len(E_)), E_.zHD.values, 5)
for a in range(5): w = w5 == a; print(f"  DES 5-year redshift fifth {a+1}: slope {np.polyfit(stats.zscore(lx[w]), ge.res[w], 1)[0]*1000:+.0f}+-{ge.res[w].std()/w.sum()**.5*1000:.0f}")
print("\n== P19: where the outliers live")
z = g.res/np.sqrt(np.diag(c)); 
for t, k in (("z<0.1", p.zHD < .1), ("0.1-0.4", (p.zHD > .1) & (p.zHD < .4)), ("z>0.4", p.zHD > .4), ("all", p.zHD > 0)): q = z[k.values]; print(f"{t:8s} n={len(q)} spread {q.std():.2f} kurtosis {stats.kurtosis(q):+.2f}+-{(24/len(q))**.5:.2f} skew {stats.skew(q):+.2f}")
s = pd.Series(z).groupby(st).transform("std").values; print("after rescaling each survey and redshift group to unit spread: kurtosis %.2f"%stats.kurtosis(z/s)); q = ge.res/np.sqrt(np.diag(ge.cov)); print("DES 5-year kurtosis %.2f skew %.2f n %d; kurtosis with P(Ia)>0.99: %.2f"%(stats.kurtosis(q), stats.skew(q), len(q), stats.kurtosis(q[(e.PROBIA_BEAMS > .99).values])))
print("\n== P19: why does Keeley et al. (2212.07917) find almost no excess (0.04)?")
P0, C0 = load_pp()
for t, sel in (("all light curves", np.arange(len(P0))), ("one per supernova", np.sort(P0.sort_values("m_b_corr_err_DIAG").drop_duplicates("name").index.values))):
    a, b = P0.loc[sel], C0[np.ix_(sel, sel)]; G = GLS(a.m_b_corr-mu_shape(a.zHD.values, a.zHEL.values, .33), b, np.column_stack([np.ones(len(a)), om_nuis(a)])); r = G.res; w, V = np.linalg.eigh(b)
    print(f"{t}: kurtosis of residual/own error {stats.kurtosis(r/np.sqrt(np.diag(b))):+.2f}; after Cholesky whitening {stats.kurtosis(np.linalg.solve(np.linalg.cholesky(b), r)):+.2f}; after eigenvector rotation {stats.kurtosis(V.T@r/np.sqrt(w)):+.2f}; after symmetric whitening {stats.kurtosis(V@(V.T@r/np.sqrt(w))):+.2f}")
print("without 5 most extreme supernovae: %.2f"%stats.kurtosis(np.sort(z)[np.argsort(-abs(np.sort(z)))[5:]]), "| names:", [(p["name"][i], round(float(z[i]), 1)) for i in np.argsort(-abs(z))[:6]])
print("\n== P19: stricter null, drawn from the full published error table with its correlations")
for h in ("open", "hidden"):
    s = Half(h); r = np.random.default_rng(SEED); Y = np.linalg.cholesky(s.ppc)@r.standard_normal((len(s.ypp), 4000)); Q = s.ppc@(s.gp.P@Y); k = stats.kurtosis(Q/np.sqrt(np.diag(s.ppc))[:, None], axis=0); v = stats.kurtosis(s.pr)
    print(f"{h}: kurtosis {v:+.2f}, null spread {k.std():.2f}, p = {pval(abs(v), abs(k)):.4f}")
