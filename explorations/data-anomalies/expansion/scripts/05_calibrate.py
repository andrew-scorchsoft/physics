"""Does the method find planted effects, and is it quiet on scrambled data? Uses open-half covariates with made-up brightnesses."""
from tests import *; import tests, sys
tests.NP = 200
def scramble(s, rng, plant=None):
    for y, d, c in (("ypp", s.pp, s.ppc), ("yd", s.des, s.desc)): setattr(s, y, np.linalg.cholesky(c)@rng.standard_normal(len(c))*.944)
    L = np.linalg.cholesky(s.dupcov+1e-10*np.eye(len(s.dupcov))); s.dup["m_b_corr"] = L@rng.standard_normal(len(L))
    for d in (s.pp, s.des):
        st = strata(d.IDSURVEY.values, d.zHD.values, 3); st = [np.flatnonzero(st == k) for k in np.unique(st)]
        for col in ("c", "x1"):
            v = d[col].values.copy()
            for q in st: v[q] = v[q[rng.permutation(len(q))]]
            d[col] = v
    d = s.des; a = rng.uniform(0, 2*np.pi, len(d)); r = np.hypot(d.SNRA-d.HRA, d.SNDEC-d.HDEC); d["SNDEC"] = d.HDEC+r*np.cos(a); d["SNRA"] = d.HRA+r*np.sin(a)/np.cos(np.radians(d.HDEC))
    if plant: plant(s, rng)
quiet = ["P01","P03","P05","P07","P08","P09","P11","P12","P15","P16","P17","P19","P20","P21","P22","P23","P24","D01","D03","D05","D07","D09","D10","D11","D12","D13","D14","D15"]
P = {i: [] for i in quiet}
for k in range(int(sys.argv[1])):
    s = Half("open", lambda s, r: scramble(s, np.random.default_rng(1000+k)), k)
    for i in quiet: q, null, p, _, _ = R[i][1](s); P[i].append(pval(q, null) if p is None else p)
A = np.array([P[i] for i in quiet]); o = [("quiet", i, "", len(P[i]), np.mean(np.array(P[i]) < .05), np.median(P[i])) for i in quiet]
print("scrambled: share of all tests under 0.05 = %.3f, under 0.01 = %.3f (%d tests)"%((A < .05).mean(), (A < .01).mean(), A.size))
def p03(a): return lambda s, r: s.__setattr__("ypp", s.ypp+a*(s.up@CMBD[0]))
def p11(a): return lambda s, r: s.__setattr__("ypp", s.ypp+a*stats.zscore(np.log(s.pp.FITCHI2.values/s.pp.NDOF.values)))
def d01(a): return lambda s, r: s.__setattr__("yd", s.yd+a*(s.des.FIELD.str[:2] == "X3").values)
def d10(a): return lambda s, r: s.__setattr__("yd", s.yd+a*r.standard_normal(63)[s.des.ccd.values])
def d15(a): return lambda s, r: s.__setattr__("yd", s.yd+a*np.sin(2*np.pi*20*np.log(1+s.des.zHD.values)))
def p15(a): return lambda s, r: s.__setattr__("ypp", s.ypp+a*np.sin(2*np.pi*20*np.log(1+s.pp.zHD.values)))
def d12(a): return lambda s, r: s.des.__setitem__("c", s.des.c+a*r.standard_normal(10)[pd.factorize(s.des.FIELD.str[:2])[0]])
def d14(a): return lambda s, r: s.des.__setitem__("SNRA", s.des.SNRA-a/3600)
def p19(a): return lambda s, r: s.__setattr__("ypp", s.ypp+np.where(r.random(len(s.ypp)) < .03, a*r.choice([-1, 1], len(s.ypp)), 0))
for i, f, u, amps in (("P03", p03, "mag dipole", (.02, .04)), ("P11", p11, "mag per sd", (.015, .03)), ("P15", p15, "mag wiggle", (.03, .06)), ("P19", p19, "mag outliers in 3%", (.4, .8)), ("D01", d01, "mag offset of one field", (.03, .05)), ("D10", d10, "mag chip scatter", (.05, .1)), ("D15", d15, "mag wiggle", (.03, .06)), ("D12", d12, "mag colour scatter between fields", (.015, .03)), ("D14", d14, "arcsec shift", (.05, .15))):
    for a in amps:
        v = []
        for k in range(int(sys.argv[2])):
            s = Half("open", lambda s, r: scramble(s, np.random.default_rng(5000+k), f(a)), k); q, null, p, _, _ = R[i][1](s); v.append(pval(q, null) if p is None else p)
        o.append(("planted", i, f"{a} {u}", len(v), np.mean(np.array(v) < .05), np.median(v))); print(o[-1], flush=True)
pd.DataFrame(o, columns=["kind","test","planted","runs","share_p_below_0.05","median_p"]).round(4).to_csv(HERE.parent/"CALIBRATION.csv", index=False)
