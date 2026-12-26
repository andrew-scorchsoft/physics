"""Make the open/hidden split by supernova (not by light curve), shared between the two catalogues. No residuals are looked at."""
from common import *
a, _ = load_pp(); b, _ = load_des()
u = pd.concat([a[["name","IDSURVEY"]], b[["name","IDSURVEY"]]]).drop_duplicates("name").sort_values(["IDSURVEY","name"])
# link differently named entries at the same place and time
p = a[["name","RA","DEC","PKMJD"]].drop_duplicates("name"); q = b[["name","HOST_RA","HOST_DEC","PKMJD"]].set_axis(["name","RA","DEC","PKMJD"], axis=1)
al = pd.concat([p, q]).query("RA>-900").reset_index(drop=True); x = unit(al.RA, al.DEC); link = {}
for i in range(len(al)):
    j = np.flatnonzero((x@x[i] > np.cos(np.radians(30/3600))) & (abs(al.PKMJD-al.PKMJD[i]) < 20))
    for k in j:
        if al.name[k] != al.name[i]: link[max(al.name[i], al.name[k])] = min(al.name[i], al.name[k])
print("aliases linked", link)
u["g"] = u.name.map(lambda n: link.get(n, n)); g = u.drop_duplicates("g"); rng = np.random.default_rng(SEED); half = {}
for s, k in g.groupby("IDSURVEY"):
    o = rng.permutation(k.g.values); off = rng.integers(2)
    for i, n in enumerate(o): half[n] = "open" if (i+off) % 2 == 0 else "hidden"
u["half"] = u.g.map(half)
u[["name","half"]].sort_values("name").to_csv(HERE.parent/"SPLIT.csv", index=False)
h = dict(zip(u.name, u.half))
for n, d in (("Pantheon+", a), ("DES", b)):
    print(n, len(d), d.name.nunique(), d.name.map(h).value_counts().to_dict()); print(pd.crosstab(d.IDSURVEY.map(lambda i: SURV.get(i, i)), d.name.map(h)).T.to_string())
print("in both", len(set(a.name) & set(b.name)))
