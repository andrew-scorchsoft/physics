"""Loaders and the open/hidden split. Set PN_DATA to the download folder
(it must hold pdg/all26.sqlite and ame/*.txt; see ../SOURCES.md)."""
import json, os, re, sqlite3
import numpy as np
D = os.environ["PN_DATA"]
SEED = 20261226

def pdg_rows():
    c = sqlite3.connect(os.path.join(D, "pdg/all26.sqlite"))
    q = """select m.pdgid,p.data_type,p.flags,r.document_id,r.publication_year,m.technique,m.charge,m.place,
      v.value,v.error_positive,v.error_negative,v.stat_error_positive,v.syst_error_positive,
      v.used_in_average,v.limit_type,v.value_text,m.event_count,m.comment,m.id,p.description,v.used_in_fit
      from pdgmeasurement m join pdgmeasurement_values v on v.pdgmeasurement_id=m.id
      join pdgreference r on r.id=m.pdgreference_id join pdgid p on p.id=m.pdgid_id
      where v.column_name='VALUE' and v.value is not null"""
    k = "id type flags doc year tech charge place x ep en stat syst used lim text evts comment mid desc fit".split()
    return [dict(zip(k, r)) for r in c.execute(q)]

def groups(rows, minn=2, used=True):
    """Quantities with at least minn measurements that PDG itself averages."""
    g = {}
    for r in rows:
        if r["lim"] or not r["ep"] or not r["en"]: continue
        if used and not (r["used"] and r["place"] == "U"): continue
        g.setdefault(r["id"], []).append(r)
    return {k: v for k, v in g.items() if len(v) >= minn and not twosign(v)}

def twosign(v):
    """True if one entry really holds two answers, such as the neutrino mass
    splitting listed for both mass orderings: clearly positive AND clearly
    negative values under one heading. Those are not disagreements."""
    s = [r["x"] / (r["en"] if r["x"] > 0 else r["ep"]) for r in v]
    s = [abs(a) * (1 if r["x"] > 0 else -1) for a, r in zip(s, v)]
    return max(s) > 5 and min(s) < -5

def particle(i): return i[:4]

def pdg_split(rows=None):
    """The recorded split. It was drawn by make_split() before any test ran, and
    is read from file so that later cleaning rules can't reshuffle it."""
    f = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "split-pdg.json")
    j = json.load(open(f)); return {k: h for h in ("open", "hidden") for k in j[h]}

def make_split(rows=None):
    """Pair particles by how many usable measurements they have; a fair coin
    sends one of each pair to 'open'. Uses counts only, never values."""
    rows = rows or pdg_rows()
    n = {}
    for r in rows: n.setdefault(particle(r["id"]), 0)
    for k, v in groups(rows).items(): n[particle(k)] += len(v)
    ks = sorted(n, key=lambda k: (-n[k], k))
    rng = np.random.default_rng(SEED); out = {}
    for i in range(0, len(ks), 2):
        f = rng.random() < .5
        for j, k in enumerate(ks[i:i+2]): out[k] = "open" if (j == 0) == f else "hidden"
    return out

def ame(name):
    """{(Z,N): (mass_excess_keV, err_keV, extrapolated)}"""
    out = {}; w20 = name == "mass20.txt"; go = False
    for l in open(os.path.join(D, "ame", name), encoding="latin1"):
        if l.startswith("1N-Z"): go = True; continue
        if not go or len(l) < 60 or not re.match(r"^[01 ]", l): continue
        try: N, Z, A = int(l[4:9]), int(l[9:14]), int(l[14:19])
        except ValueError: continue
        if N + Z != A: continue
        s = l[28:54] if w20 else l[28:53]
        t = s.replace("#", ".").split()
        # fields can carry '#' in place of the decimal point
        m = re.match(r"\s*(-?\d+[.#]?\d*)\s+(\d+[.#]?\d*)", s)
        if not m: continue
        out[(Z, N)] = (float(m[1].replace("#", ".")), float(m[2].replace("#", ".")), "#" in s)
    return out

def tile_half(Z, N, size=6):
    """Nuclear chart cut into 6x6 blocks, each block sent to a half at random."""
    rng = np.random.default_rng([SEED, Z // size, N // size])
    return "open" if rng.random() < .5 else "hidden"

def wmean(x, s):
    w = 1 / s**2; return (w * x).sum() / w.sum(), w.sum()**-.5

def side_err(x, ep, en, m):
    """Asymmetric errors: use the error on the side facing the mean."""
    return np.where(x > m, en, ep)

def loo_pulls(v, floor=0):
    """Each measurement against the weighted mean of the OTHERS, in sigma."""
    x = np.array([r["x"] for r in v]); ep = np.array([r["ep"] for r in v]); en = np.array([abs(r["en"]) for r in v])
    s = (ep + en) / 2
    m, _ = wmean(x, s)
    for _ in range(5):
        s = side_err(x, ep, en, m); m, _ = wmean(x, s)
    z = np.empty(len(x))
    for i in range(len(x)):
        k = np.arange(len(x)) != i
        mo, so = wmean(x[k], s[k]); z[i] = (x[i] - mo) / np.hypot(s[i], so)
    return z, x, s, m
