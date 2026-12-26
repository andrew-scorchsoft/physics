"""All the tests. Each returns (statistic, null draws or None, analytic p or None, effect text, n). Built for one half at a time."""
from common import *
from scipy import stats
NP = int(os.environ.get("NPERM", "4000"))

class Half:
    def __init__(s, which, tweak=None, seed=0):
        s.which, s.seed = which, seed
        h = pd.read_csv(HERE.parent/"SPLIT.csv", dtype=str).set_index("name").half
        rng = np.random.default_rng(SEED+7*(seed+1))
        # Pantheon+: one light curve per supernova (the most precise), except in the duplicate test
        d, c = load_pp(); m = (d.name.map(h) == which).values
        s.dup, s.dupcov = d[m].reset_index(drop=True), c[np.ix_(m, m)]
        i = np.sort(s.dup.sort_values("m_b_corr_err_DIAG").drop_duplicates("name").index.values)
        s.pp = s.dup.loc[i].reset_index(drop=True); s.ppc = s.dupcov[np.ix_(i, i)]
        # DES survey itself, dropping likely non-Ia
        e, c = load_des(); s.desall = e
        m = ((e.name.map(h) == which) & (e.PROBIA_BEAMS > .5)).values
        s.deslow, s.dc_all = e[m].reset_index(drop=True), c[np.ix_(m, m)]
        k = (s.deslow.IDSURVEY == 10).values
        s.des = s.deslow[k].reset_index(drop=True).merge(pd.read_csv(D/"des_obs.csv", dtype={"key": str}), on="key", how="left", validate="1:1")
        s.desc = s.dc_all[np.ix_(k, k)]
        # departures from a fiducial flat model; its matter density is refitted (linearised) in every test
        s.ypp, s.yd = s.pp.m_b_corr.values-mu_shape(s.pp.zHD.values, s.pp.zHEL.values, .33), s.des.MU.values-mu_shape(s.des.zHD.values, s.des.zHEL.values, .33)
        s.up = unit(s.pp.RA, s.pp.DEC)
        if tweak: tweak(s, rng)
        svy = s.pp.IDSURVEY.values; o, n = np.unique(svy, return_counts=True)
        dum = [(svy == q)*1. for q, k in zip(o, n) if k >= 8]
        rest = np.ones(len(svy))-sum(dum)
        if rest.sum(): dum.append(rest)
        s.gp = GLS(s.ypp, s.ppc, np.column_stack(dum+[om_nuis(s.pp)]))
        s.gp0 = GLS(s.ypp, s.ppc, np.column_stack([np.ones(len(svy)), om_nuis(s.pp)]))
        s.sp = strata(svy, s.pp.zHD.values)
        s.gd = GLS(s.yd, s.desc, np.column_stack([np.ones(len(s.yd)), om_nuis(s.des)]))
        s.sd = strata(np.ones(len(s.yd)), s.des.zHD.values, 5)
        s.rng = rng
        s.pr = s.gp.res/np.sqrt(np.diag(s.ppc)); s.dr = s.gd.res/np.sqrt(np.diag(s.desc))

    def tmpl(s, cat, T, use=None, n=None, base=None):
        """Generalised least squares fit of templates; null shuffles the template among supernovae of the same survey and similar redshift."""
        g, st = (s.gp, s.sp) if cat == "P" else (s.gd, s.sd); T = np.atleast_2d(np.asarray(T, float).T).T.copy()
        if use is not None:
            if not use.all():                              # refit on the usable subset
                d, C, y = (s.pp, s.ppc, s.ypp) if cat == "P" else (s.des, s.desc, s.yd); i = np.flatnonzero(use)
                sv = d.IDSURVEY.values[i]; o, k = np.unique(sv, return_counts=True); dm = [(sv == q)*1. for q, kk in zip(o, k) if kk >= 8]
                r = np.ones(len(i))-sum(dm)
                if r.sum(): dm.append(r)
                g = GLS(y[i], C[np.ix_(i, i)], np.column_stack(dm+[om_nuis(d)[i]])); T = T[i]; st = st[i]
        T = (T-T.mean(0))/T.std(0)
        q, b, e = g.score(T); null = g.shuffle(T, st, n or NP, s.rng)
        return q, null, None, " ".join(f"{x*1000:+.0f}+-{y*1000:.0f}" for x, y in zip(b, e))+" mmag per 1 sd", len(T)

    def ols(s, y, T, st, n=None):
        """Plain regression for shape/colour, demeaned within strata; null shuffles templates within strata."""
        y = pd.Series(y, dtype=float); y = (y-y.groupby(st).transform("mean")).values; T = np.atleast_2d(np.asarray(T, float).T).T; T = T-T.mean(0)
        g = [np.flatnonzero(st == k) for k in np.unique(st)]; v = y.var()
        f = lambda T: (lambda b: b@np.linalg.pinv((T.T@T))@b/v)(T.T@y)
        null = []
        for _ in range(n or NP):
            ix = np.arange(len(y))
            for q in g: ix[q] = q[s.rng.permutation(len(q))]
            null.append(f(T[ix]))
        return f(T), np.array(null), None, "coef "+np.array2string(np.linalg.pinv(T.T@T)@(T.T@y), precision=4), len(y)

def cs(x): return np.column_stack([np.cos(2*np.pi*x), np.sin(2*np.pi*x)])
def moon(mjd): return ((np.asarray(mjd)-51549.76)/29.530588) % 1
def onehot(v, minn=5):
    o, n = np.unique(v, return_counts=True); o = o[n >= minn]; return np.column_stack([(v == q)*1. for q in o[1:]])

R = {}
def test(i, desc):
    def w(f): R[i] = (desc, f); return f
    return w
P = lambda i, desc, fT: R.__setitem__(i, (desc, lambda s: s.tmpl("P", *fT(s))))
DD = lambda i, desc, fT: R.__setitem__(i, (desc, lambda s: s.tmpl("D", *fT(s))))

P("P01", "Brightness residual v distance from the Milky Way's plane (|sin b|)", lambda s: (abs(s.up@NGP.T),))
P("P02", "Residual v distance from the Solar System's plane (|sin ecliptic lat|)", lambda s: (abs(s.up@NEP.T),))
P("P03", "One side of the sky brighter than the other (dipole, all z)", lambda s: (s.up,))
P("P04", "Same dipole, only z>0.1", lambda s: (s.up, s.pp.zHD.values > .1))
P("P05", "Residual v phase of the Moon at peak", lambda s: (cs(moon(s.pp.PKMJD)),))
P("P06", "Residual v time of year at peak", lambda s: (cs(s.pp.PKMJD.values/365.2425),))
P("P07", "Residual v calendar date (slow drift)", lambda s: (s.pp.PKMJD.values,))
P("P08", "Residual v Milky Way dust", lambda s: (s.pp.MWEBV.values,))
P("P09", "Residual v host mass left over after correction (step at 10^10)", lambda s: ((s.pp.HOST_LOGMASS.values > 10)*1., s.pp.HOST_LOGMASS.values > 5))
P("P10", "Residual v distance of the supernova from its host's centre (log kpc)", lambda s: (np.log10(np.clip(s.pp.HOST_ANGSEP.values, .01, None)*dm_shape(s.pp.zHD.values, .33)/(1+s.pp.zHD.values)*4282.7*4.848), s.pp.HOST_ANGSEP.values > 0))
P("P11", "Residual v how badly the light-curve model fits (log chi2/dof)", lambda s: (np.log(np.maximum(s.pp.FITCHI2.values, 1e-9)/np.maximum(s.pp.NDOF.values, 1)), (s.pp.NDOF.values >= 1) & (s.pp.FITCHI2.values > 0)))
P("P12", "Leftover curvature in stretch and colour (x1^2, c^2)", lambda s: (np.column_stack([s.pp.x1**2, s.pp.c**2]),))
P("P13", "Residual v day of the week at peak", lambda s: (cs(s.pp.PKMJD.values/7),))
P("P14", "Residual v the peculiar-velocity correction applied (z<0.1)", lambda s: (s.pp.VPEC.values/299792.458/s.pp.zHD.values, s.pp.zHD.values < .1))

def wiggle(s, cat):
    d, g = (s.pp, s.gp) if cat == "P" else (s.des, s.gd); x = np.log(1+d.zHD.values); f = np.linspace(4, 60, 57)
    Q = [np.linalg.cholesky(np.linalg.inv(T.T@g.P@T)).T@T.T@g.P for T in (np.column_stack([np.cos(2*np.pi*k*x), np.sin(2*np.pi*k*x)]) for k in f)]
    A = np.stack(Q); stat = lambda y: (A@y)**2
    L = np.linalg.cholesky(g.cov); k = np.sqrt(g.chi2/g.dof); v = stat(g.res).sum(1); Y = L@s.rng.standard_normal((len(x), NP))*k
    null = np.concatenate([((A@Y[:, a:a+500])**2).sum(1).max(0) for a in range(0, NP, 500)])
    return v.max(), null, None, f"best frequency {f[v.argmax()]:.0f} cycles per unit ln(1+z)", len(x)
test("P15", "Repeating wiggle in distance against ln(1+z), best of 57 frequencies")(lambda s: wiggle(s, "P"))
test("D15", "Repeating wiggle in distance against ln(1+z), best of 57 frequencies")(lambda s: wiggle(s, "D"))

def pairs(s, r, st, W):
    r = (r-pd.Series(r).groupby(st).transform("mean").values); n0 = W.sum()/2; f = lambda q: (q@W@q)/2/n0/np.var(r)
    g = [np.flatnonzero(st == k) for k in np.unique(st)]; null = []
    for _ in range(NP):
        q = r.copy()
        for k in g: q[k] = r[k[s.rng.permutation(len(k))]]
        null.append(f(q))
    v = f(r); null = np.array(null); return abs(v-null.mean()), abs(null-null.mean()), None, f"pair correlation {v:+.3f} (shuffled {null.mean():+.3f}+-{null.std():.3f}), {int(n0)} pairs", len(r)
def spair(s):
    x = s.up*dm_shape(s.pp.zHD.values, .33)[:, None]*4282.7; u = np.flatnonzero(s.pp.zHD.values < .1); X = x[u]
    W = (np.sqrt(((X[:, None]-X[None])**2).sum(-1)) < 40)*1.; np.fill_diagonal(W, 0); return pairs(s, s.pr[u], s.sp[u], W)
test("P16", "Do near neighbours in space (<40 Mpc, z<0.1) share residuals?")(spair)
def tpair(s, cat="P"):
    d, r, st = (s.pp, s.pr, s.sp); t = d.PKMJD.values; W = ((abs(t[:, None]-t[None]) < 5) & (d.IDSURVEY.values[:, None] == d.IDSURVEY.values[None]))*1.; np.fill_diagonal(W, 0)
    return pairs(s, r, st, W)
test("P17", "Do supernovae seen by the same survey within 5 days share residuals?")(tpair)
test("P18", "Is the scatter larger on one side of the sky? (squared pull v dipole)")(lambda s: s.ols(s.pr**2, s.up, s.sp))
def shape(s, r, what, cov, res):
    f = stats.skew if what == "skew" else stats.kurtosis; z = s.rng.standard_normal((NP, len(r))); n = f(z, axis=1); v = f(r)
    return abs(v), abs(n), None, f"{what} {v:+.2f}, worst pulls {np.sort(r)[:2].round(1)} {np.sort(r)[-2:].round(1)}", len(r)
test("P19", "Excess of extreme outliers (kurtosis of pulls)")(lambda s: shape(s, s.pr, "kurtosis", 0, 0))
def svy(s):
    d = s.gp0.chi2-s.gp.chi2; k = s.gp0.dof-s.gp.dof; return d, None, stats.chi2.sf(d*s.gp.dof/s.gp.chi2, k), f"dchi2 {d:.1f} for {k} survey offsets", len(s.pp)
test("P20", "Do surveys disagree on overall brightness beyond the stated covariance?")(svy)
def dup(s):
    d, C = s.dup, s.dupcov; D1 = []; v = []
    for n, g in d.groupby("name"):
        i = g.index.values
        for a in range(1, len(i)): q = np.zeros(len(d)); q[i[a]] = 1; q[i[0]] = -1; D1.append(q)
    A = np.array(D1); r = A@d.m_b_corr.values; V = A@C@A.T; x = r@np.linalg.solve(V, r); p = 2*min(stats.chi2.sf(x, len(r)), stats.chi2.cdf(x, len(r)))
    return x, None, p, f"chi2 {x:.1f} for {len(r)} differences, rms {r.std():.3f} mag", len(r)
test("P21", "Same supernova seen by two surveys: do the differences match the errors?")(dup)
test("P22", "Are supernova colours different on one side of the sky?")(lambda s: s.ols(s.pp.c, s.up, s.sp))
test("P23", "Are light-curve widths different on one side of the sky?")(lambda s: s.ols(s.pp.x1, s.up, s.sp))
def spear(s, d, st):
    a = d.x1.groupby(st).rank(pct=True).values; b = d.c.groupby(st).rank(pct=True).values; q, n, _, _, k = s.ols(a, b, st); return q, n, None, f"rank correlation {np.corrcoef(a, b)[0,1]:+.3f}", k
test("P24", "Are width and colour linked at fixed survey and redshift?")(lambda s: spear(s, s.pp, s.sp))

DD("D01", "Do the ten DES fields disagree on brightness?", lambda s: (onehot(s.des.FIELD.str[:2].values),))
DD("D02", "Residual v distance from the camera centre (r, r^2)", lambda s: ((lambda r: np.column_stack([r, r**2]))(foc(s.des)[2]),))
DD("D03", "Residual v position across the camera (left-right, up-down)", lambda s: (np.column_stack(foc(s.des)[:2]),))
DD("D04", "Residual v observing season (5 years)", lambda s: (onehot(((s.des.PKMJD.values-56440)//365).astype(int)),))
DD("D05", "Residual v phase of the Moon at peak", lambda s: (cs(moon(s.des.PKMJD)),))
DD("D06", "Residual v host colour", lambda s: (s.des.HOST_COLOR.values,))
DD("D07", "Residual v host surface brightness at the supernova (i band)", lambda s: (s.des.HOST_SBMAG_i.values, s.des.HOST_SBMAG_i.values < 90))
DD("D08", "Residual v distance from host in units of its size", lambda s: (s.des.HOST_DDLR.values, s.des.HOST_DDLR.values >= 0))
DD("D09", "Residual v distance from the nearest edge of the chip", lambda s: (np.exp(-np.minimum.reduce([s.des.xpix.values, 2048-s.des.xpix.values, s.des.ypix.values, 4096-s.des.ypix.values])/200),))
def ccd(s):
    k = s.des.ccd.values; r = pd.Series(s.dr); f = lambda q: np.sum(np.bincount(k, q)**2/np.maximum(np.bincount(k), 1)); st = s.sd; g = [np.flatnonzero(st == j) for j in np.unique(st)]; r = s.dr-s.dr.mean(); null = []
    for _ in range(NP):
        q = r.copy()
        for j in g: q[j] = r[j[s.rng.permutation(len(j))]]
        null.append(f(q))
    b = np.bincount(k, r)/np.sqrt(np.maximum(np.bincount(k), 1)); return f(r), np.array(null), None, f"most deviant chips {np.argsort(-abs(b))[:3]} at {b[np.argsort(-abs(b))[:3]].round(1)} sd", len(r)
test("D10", "Do some of the camera's 62 chips give different brightnesses?")(ccd)
def dspair(s):
    d = s.des; z = d.zHD.values; x = unit(d.SNRA, d.SNDEC); ang = 2*np.arcsin(np.clip(np.sqrt(((x[:, None]-x[None])**2).sum(-1))/2, 0, 1)); W = ((abs(z[:, None]-z[None]) < .02) & (ang < np.radians(.5)))*1.; np.fill_diagonal(W, 0)
    return pairs(s, s.dr, s.sd, W)
test("D11", "Do neighbours in the same patch and at the same redshift share residuals?")(dspair)
test("D12", "Do colours differ between the ten fields?")(lambda s: s.ols(s.des.c, onehot(s.des.FIELD.str[:2].values), s.sd))
test("D13", "Lopsided brightness residuals (skewness of pulls)")(lambda s: shape(s, s.dr, "skew", 0, 0))
def pa(s):
    d = s.des; dy = d.SNDEC-d.HDEC; dx = (d.SNRA-d.HRA)*np.cos(np.radians(d.HDEC)); u = (np.hypot(dx, dy)*3600 > .3) & (np.hypot(dx, dy)*3600 < 10); t = np.arctan2(dx[u], dy[u]); n = u.sum()
    r = [abs(np.exp(1j*m*t).mean())**2*n for m in (1, 2)]; x = 2*sum(r); return x, None, stats.chi2.sf(x, 4), f"mean direction {np.degrees(np.angle(np.exp(1j*t).mean())):.0f} deg E of N, strength {np.sqrt(r[0]/n):.3f}; axis strength {np.sqrt(r[1]/n):.3f}", int(n)
test("D14", "Do supernovae sit in a preferred compass direction from their hosts?")(pa)
def nz(s):
    d = s.des; x = np.log(1+d.zHEL.values); f = np.arange(20, 401); st = lambda y: 2/len(y)*np.abs(np.exp(2j*np.pi*np.outer(f, y)).sum(1))**2; v = st(x); n = [st(x+s.rng.normal(0, .02, len(x))).max() for _ in range(min(NP, 1000))]
    return v.max(), np.array(n), None, f"best period in ln(1+z) {1/f[v.argmax()]:.4f}", len(x)
test("D16", "Do redshifts clump at regular intervals?")(nz)
def foc(d):
    ra, de = d.SNRA.values, d.SNDEC.values; f = d.FIELD.str[:2].values; c = {"X1":(34.4757,-4.9295),"X2":(35.6645,-6.4121),"X3":(36.45,-4.6),"C1":(54.2743,-27.1116),"C2":(54.2743,-29.0884),"C3":(52.6484,-28.1),"E1":(7.8744,-43.0096),"E2":(9.5,-43.998),"S1":(42.82,0.),"S2":(41.1944,-.9884)}
    x = np.array([(a-c[k][0])*np.cos(np.radians(b)) for a, b, k in zip(ra, de, f)]); y = np.array([b-c[k][1] for b, k in zip(de, f)]); return x, y, np.hypot(x, y)

def xcat(s):
    a = s.pp[["name","MU_SH0ES","zHD","IDSURVEY"]]; b = s.deslow[["name","MU","zHD","IDSURVEY"]]; m = a.merge(b, on="name"); r = (m.MU-m.MU_SH0ES).values; L = (m.IDSURVEY_y != 10).values
    v = r[L].mean()-r[~L].mean(); n = [(lambda q: r[q].mean()-r[~q].mean())(s.rng.permutation(L)) for _ in range(NP)]
    return abs(v), abs(np.array(n)), None, f"nearby minus distant shift {v*1000:+.0f}+-{1000*np.hypot(r[L].std()/L.sum()**.5, r[~L].std()/(~L).sum()**.5):.0f} mmag", len(r)
test("X01", "Same supernovae in DES and Pantheon+: does the gap between the two catalogues change from near to far?")(xcat)

def bao_read(v):
    b = pd.read_csv(D/f"{v}_desi_gaussian_bao_ALL_GCcomb_mean.txt", sep=r"\s+", comment="#", names=["z","v","q"]); return b, np.loadtxt(D/f"{v}_desi_gaussian_bao_ALL_GCcomb_cov.txt")
def bao(s):
    b, C = bao_read("dr1")
    if s.which == "open": return b, C
    c, E = bao_read("dr2"); t = lambda q: np.select([q.z < .4, q.z < .6, q.z < .8, q.z < 1.1, q.z < 1.4, q.z < 2], range(6), 6); i = []; j = []
    for k in range(len(b)):                                  # DR2 minus DR1 information, same tracers; quasars left out (different quantity in DR1)
        w = np.flatnonzero((t(c) == t(b)[k]) & (c.q == b.q[k]).values)
        if len(w): i.append(k); j.append(w[0])
    A, B = np.linalg.inv(C[np.ix_(i, i)]), np.linalg.inv(E[np.ix_(j, j)]); F = B-A; assert np.linalg.eigvalsh(F).min() > 0
    o = c.iloc[j].reset_index(drop=True); o["v"] = np.linalg.solve(F, B@c.v.values[j]-A@b.v.values[i]); return o, np.linalg.inv(F)
def bmod(b, om):
    z = b.z.values; dm = dm_shape(z, om); dh = 1/np.sqrt(om*(1+z)**3+1-om); return np.where(b.q == "DM_over_rs", dm, np.where(b.q == "DH_over_rs", dh, (z*dm**2*dh)**(1/3)))
def bfit(b, C, om=None):
    from scipy.optimize import minimize_scalar; ic = np.linalg.inv(C)
    def f(o): m = bmod(b, o); r = b.v.values-m*(m@ic@b.v.values)/(m@ic@m); return r@ic@r
    r = minimize_scalar(f, bounds=(.1, .6), method="bounded"); return r.x, r.fun
def x02(s):
    b, C = bao(s); o, x = bfit(b, C); return x, None, stats.chi2.sf(x, len(b)-2), f"Om {o:.3f}, chi2 {x:.1f} for {len(b)-2}", len(b)
test("X02", "Do DESI galaxy distances fit the standard model?")(x02)
def x03(s):
    b, C = bao(s); m = lambda o: bmod(b, o); ic = np.linalg.inv(C); f = np.linspace(.15, .55, 161); x = np.array([(lambda r: r@ic@r)(b.v.values-m(o)*(m(o)@ic@b.v.values)/(m(o)@ic@m(o))) for o in f])
    d = s.pp; g = GLS(s.ypp, s.ppc, np.ones((len(d), 1))); y = np.array([(lambda r: r@g.P@r)(s.ypp+mu_shape(d.zHD.values, d.zHEL.values, .33)-mu_shape(d.zHD.values, d.zHEL.values, o)) for o in f])
    v = (x+y).min()-x.min()-y.min(); return v, None, stats.chi2.sf(v, 1), f"Om {f[x.argmin()]:.3f} from galaxies, {f[y.argmin()]:.3f} from supernovae", len(b)+len(d)
test("X03", "Do supernovae (Pantheon+) and DESI galaxies want the same amount of matter?")(x03)
def x04(s):
    c = pd.read_csv(D/"cc.dat", names="z H e st met ref".split(), skiprows=1); w = c.ref.str.contains("2012").values; c = c[w if s.which == "open" else ~w].reset_index(drop=True)
    t = pd.read_csv(D/"cc_comp.dat", sep=r"\s+", comment="#", names="z a b c d".split()); C = np.diag(c.e.values**2)
    for k in "abd": q = np.interp(c.z, t.z, t[k])*c.H.values/100; C = C+np.outer(q, q)
    E = np.sqrt(.315*(1+c.z.values)**3+.685); ic = np.linalg.inv(C); r = c.H.values-E*(E@ic@c.H.values)/(E@ic@E); x = r@ic@r; k = len(c)-1; return x, None, 2*min(stats.chi2.sf(x, k), stats.chi2.cdf(x, k)), f"H0 {(E@ic@c.H.values)/(E@ic@E):.1f}, chi2 {x:.2f} for {k}", len(c)
test("X04", "Do galaxy ages (cosmic chronometers) scatter as their errors say?")(x04)
LENS = [("B1608",.6304,71.0,3.1),("RXJ1131",.295,78.2,3.4),("HE0435",.4546,71.7,4.65),("J1206",.745,68.9,5.25),("WFI2033",.6575,71.6,4.35),("PG1115",.311,81.1,7.55)]
def x05(s):
    z, h, e = np.array([l[1:] for l in LENS]).T; w = 1/e**2; zz = z-(w@z)/w.sum(); b = (w*zz)@h/((w*zz)@zz); sb = ((w*zz)@zz)**-.5; return abs(b/sb), None, 2*stats.norm.sf(abs(b/sb)), f"H0 slope {b:.0f}+-{sb:.0f} per unit lens redshift", 6
test("X05", "Does the expansion rate from lensed quasars drift with lens distance? (six lenses, no hidden half)")(x05)
