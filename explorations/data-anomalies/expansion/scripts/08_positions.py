"""D14: which position is wrong? Match both the transient's and the host's stated position to Pan-STARRS (MAST catalogue service). Exploratory."""
from tests import *; from fits_mini import read; import io; from urllib.request import urlopen
B = D/"des/0_DATA/DES-SN5YR_DES"; h, _ = read(B/"DES-SN5YR_DES_HEAD.FITS.gz", ["SNID","RA","DEC","HOSTGAL_RA","HOSTGAL_DEC","PEAKMJD","HOSTGAL_MAG_i","PTROBS_MIN"]); p, _ = read(B/"DES-SN5YR_DES_PHOT.FITS.gz", ["CCDNUM","FIELD"])
i = h["PTROBS_MIN"]-1; e = pd.DataFrame(dict(id=[s.decode().strip() for s in h["SNID"]], ra=h["RA"], dec=h["DEC"], hra=h["HOSTGAL_RA"], hdec=h["HOSTGAL_DEC"], mag=h["HOSTGAL_MAG_i"], yr=((h["PEAKMJD"]-56440)//365).astype(int)+1, ccd=p["CCDNUM"][i], f=[s.decode()[:2] for s in p["FIELD"][i]]))
as_ = lambda a, b, dec: (a-b)*np.cos(np.radians(dec))*3600
e["x"] = as_(e.ra, e.hra, e.dec); e["y"] = (e.dec-e.hdec)*3600; e["r"] = np.hypot(e.x, e.y); e = e[(e.r < 1.5) & (e.r > 1e-3) & e.yr.between(1, 5)]
g = e.groupby(["f", "ccd", "yr"]); t = g.x.agg(["median", "count", lambda v: 1.253*v.std()/len(v)**.5]).set_axis(["east", "n", "err"], axis=1); t = t[t.n >= 10]
rng = np.random.default_rng(SEED); sh = e.assign(x=rng.permutation(e.x.values)).groupby(["f", "ccd", "yr"]).x.median()[t.index]
print(f"{len(t)} field-chip-season groups with 10+ transients: spread of group medians {t.east.std():.3f} arcsec, {sh.std():.3f} if groups are shuffled"); print(t.sort_values("east").head(6).round(3)); print("by season", e.groupby("yr").x.median().round(3).to_dict())
s = e[(e.mag < 21.5) & e.f.str[0].isin(["S", "X"])].copy(); k = s.groupby(["f", "ccd", "yr"]).x.agg(["median", "count"]).query("count >= 8").sort_values("median").index
pick = list(k[:8])+list(k[np.argsort(-s.groupby(["f", "ccd", "yr"]).x.median()[k].values)[:8]]); s = s[[z in pick for z in zip(s.f, s.ccd, s.yr)]].groupby(["f", "ccd", "yr"]).head(15); F = D/"ps1.csv"
if not F.exists():
    o = []
    for r in s.itertuples():
        try: v = urlopen(f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra={r.hra}&dec={r.hdec}&radius=0.0006&nDetections.gt=5&columns=%5BraMean%2CdecMean%2CnDetections%5D", timeout=40).read().decode()
        except Exception as err: print("skip", type(err).__name__); continue
        if v.strip():
            q = pd.read_csv(io.StringIO(v))
            if len(q): o.append((r.id, *q.sort_values("nDetections").iloc[-1][["raMean", "decMean"]]))
    pd.DataFrame(o, columns=["id", "RAJ2000", "DEJ2000"]).to_csv(F, index=False)
m = s.merge(pd.read_csv(F, dtype={"id": str}), on="id"); print(len(s), "hosts looked up in the 8 most and 8 least shifted groups,", len(m), "matched")
m["hx"] = as_(m.hra, m.RAJ2000, m.dec); m["tx"] = as_(m.ra, m.RAJ2000, m.dec); m["hy"] = (m.hdec-m.DEJ2000)*3600; m["ty"] = (m.dec-m.DEJ2000)*3600
q = m.groupby(m.x.gt(-.3).map({True: "least shifted", False: "shifted >0.3 west"}))[["x", "hx", "tx", "hy", "ty"]].median().round(3); q["n"] = m.groupby(m.x.gt(-.3).map({True: "least shifted", False: "shifted >0.3 west"})).size(); print("median east (x) and north (y) in arcsec. h = host minus Pan-STARRS, t = transient minus Pan-STARRS"); print(q)
c = m.groupby(["f", "ccd", "yr"]).filter(lambda v: len(v) >= 4).groupby(["f", "ccd", "yr"])[["x", "hx", "tx"]].median(); print("group medians: transient-host v host error r=%.2f; v transient error r=%.2f (%d groups)"%(c.x.corr(c.hx), c.x.corr(c.tx), len(c))); print(c.sort_values("x").head(8).round(3))
from tests import Half
hs = [Half(w) for w in ("open", "hidden")]; n = pd.concat([pd.DataFrame(dict(id=v.des.key, res=v.gd.res, sep=v.des.HOST_DDLR)) for v in hs]).merge(e[["id", "f", "ccd", "yr"]], on="id").merge(t.east.reset_index(), on=["f", "ccd", "yr"])
print(f"does the shift matter for distances? {len(n)} DES supernovae in measured groups: residual v group shift {np.polyfit(n.east, n.res, 1)[0]*1000:+.0f}+-{n.res.std()/n.east.std()/len(n)**.5*1000:.0f} mmag per arcsec")
