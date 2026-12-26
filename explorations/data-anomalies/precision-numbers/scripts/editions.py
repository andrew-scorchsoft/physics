"""PDG averages through the editions, as chains of revisions."""
from common import *
import collections, re
def chains(half, vt=("AC",), start=1990):
    c = sqlite3.connect(os.path.join(D, "pdg/all26.sqlite")); sp = pdg_split()
    ch = collections.defaultdict(dict); info = {}
    for i, ty, desc, ed, v, ep, en, S in c.execute("""select p.pdgid,p.data_type,p.description,d.edition,d.value,d.error_positive,d.error_negative,d.scale_factor
        from pdgdata d join pdgid p on p.id=d.pdgid_id where d.value is not null and d.error_positive>0 and d.limit_type is null
        and d.value_type in (%s) order by p.pdgid,d.edition""" % ",".join("?" * len(vt)), vt):
        if sp.get(particle(i)) != half or not ed or int(ed) < start or not en: continue
        ch[i][int(ed)] = (v, (ep + abs(en)) / 2 / max(1, S or 1), S or 1); info[i] = (ty or "", desc)
    out = {}
    for i, e in ch.items():
        r = []; p = None
        for y in sorted(e):
            v = e[y]
            if p is None or abs(v[0] - p[0]) > 1e-3 * p[1] or abs(v[1] / p[1] - 1) > .02: r.append((y,) + v)
            p = v
        out[i] = r
    return out, info
def revisions(ch, shrink=.97):
    """New minus old in units of sqrt(old^2-new^2): unit spread if the old
    average was honest and the new one only added data."""
    out = []
    for i, r in ch.items():
        for a, b in zip(r, r[1:]):
            if b[2] < shrink * a[2] and .01 < abs(b[1] / a[1] if a[1] else 9) < 100:
                out.append((i, a[0], b[0], (b[1] - a[1]) / (a[2]**2 - b[2]**2)**.5, 1 if a[1] > 0 else -1, a[2] / b[2], a[3]))
    return out
