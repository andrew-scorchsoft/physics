"""Loaders, the open/hidden split and small statistics helpers.
Set HES_DATA to the folder holding the downloads (see SOURCES.md)."""
import csv, hashlib, os, re, sys
import numpy as np

D = os.environ["HES_DATA"]
SEED = "20261226"
GPS0 = 44244.0  # MJD of the GPS epoch; leap seconds (13 to 18 s) are ignored


def is_open(key):
    """Fixed rule for the split: first byte of sha256(seed:key), even = open half."""
    return hashlib.sha256(f"{SEED}:{key}".encode()).digest()[0] % 2 == 0


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def pick(t, keys, half):
    """Keep one half of a dict of equal-length arrays. half = 'open', 'hidden' or 'all'."""
    if half == "all":
        return t
    m = np.array([is_open(k) for k in keys])
    if half == "hidden":
        m = ~m
    return {k: v[m] for k, v in t.items()}


def csvtab(path):
    with open(os.path.join(D, path), newline="", encoding="utf-8", errors="replace") as fh:
        rows = list(csv.reader(fh))
    return {h: np.array([r[i] for r in rows[1:]], dtype=object) for i, h in enumerate(rows[0])}


def num(a):
    return np.array([f(x) for x in a])


# ---------- Auger ----------
def auger(kind="SD1500", half="open"):
    t = csvtab(f"auger/summary/dataSummary{kind}.csv")
    _, i = np.unique(t["id"], return_index=True)  # one row per shower (multi-eye events repeat)
    t = {k: v[np.sort(i)] for k, v in t.items()}
    keys = t["sdid"]
    t = {k: num(v) for k, v in t.items()}
    t["mjd"] = GPS0 + t["gpstime"] / 86400
    return pick(t, keys, half)


# ---------- CHIME ----------
def chime(half="open", clean=True):
    t = csvtab("chimefrbcat2.csv")
    rep = np.array([str(x).strip() for x in t["repeater_name"]])
    name = np.array([str(x).strip() for x in t["tns_name"]])
    keys = np.where(rep != "", rep, name)  # all bursts of a repeater stay in one half
    text = {"tns_name", "previous_name", "repeater_name", "ra_dec_notes", "exp_notes", "fluence_notes", "notes_fitb"}
    o = {k: (v if k in text else num(v)) for k, v in t.items()}
    o["rep"], o["key"] = rep != "", keys
    o["mjd"] = o["mjd_400"]
    o = pick(o, keys, half)
    if clean:
        m = (o["excluded_flag"] == 0) & (o["sidelobe_flag"] == 0)
        o = {k: v[m] for k, v in o.items()}
    return o


def first_sub(o, oneoff=True):
    """One row per burst; optionally drop known repeaters."""
    m = o["sub_num"] <= 1
    if oneoff:
        m &= ~o["rep"]
    _, i = np.unique(o["tns_name"].astype(str), return_index=True)
    k = np.zeros(len(m), bool); k[i] = True
    m &= k
    return {a: v[m] for a, v in o.items()}


# ---------- HEASARC text tables ----------
def heasarc(name):
    rows, head = [], None
    with open(os.path.join(D, name + ".txt"), encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("|"):
                p = [x.strip() for x in line.rstrip("\n").split("|")[1:-1]]
                if head is None:
                    head = p
                elif len(p) == len(head):
                    rows.append(p)
    return {h: np.array([r[i] for r in rows], dtype=object) for i, h in enumerate(head)}


def hms(s, hours):
    p = s.split()
    if len(p) != 3:
        return np.nan
    v = abs(f(p[0])) + f(p[1]) / 60 + f(p[2]) / 3600
    return (v * 15 if hours else v) * (-1 if s.strip().startswith("-") else 1)


def iso_mjd(s):
    try:
        return np.datetime64(s.strip().replace(" ", "T")).astype("datetime64[ms]").astype(float) / 86400e3 + 40587
    except ValueError:
        return np.nan


def fix(t, tcol):
    t["ra"] = np.array([hms(x, True) for x in t["ra"]])
    t["dec"] = np.array([hms(x, False) for x in t["dec"]])
    t["mjd"] = np.array([iso_mjd(x) for x in t[tcol]])
    return t


def gbm(half="open"):
    """GBM bursts joined to the trigger table (spacecraft pointing and position)."""
    b = fix(heasarc("fermigbrst"), "trigger_time")
    g = heasarc("fermigtrig")
    ix = {n: i for i, n in enumerate(g["name"])}
    ix.update({n.replace("bn", "GRB"): i for i, n in enumerate(g["trigger_name"])})
    j = np.array([ix.get(n, -1) for n in b["name"]])
    keep = j >= 0
    keys = b["name"][keep]
    out = {}
    for k, v in b.items():
        out[k] = v[keep] if k in ("name", "ra", "dec", "mjd") or "model" in k else num(v[keep])
    for k in ("ra_scx", "dec_scx", "ra_scz", "dec_scz", "geo_lat", "geo_long", "phi", "theta", "trigger_timescale", "channel_low", "channel_high"):
        a = g[k][j[keep]]
        if k.startswith("ra_") or k.startswith("dec_"):
            a = np.array([hms(x, k.startswith("ra")) if " " in x else f(x) for x in a])
        else:
            a = num(a)
        out[k] = a
    return pick(out, keys, half)


def gbm_trig(kind, half="open"):
    t = heasarc("fermigtrig")
    m = t["trigger_type"] == kind
    t = {k: v[m] for k, v in t.items()}
    t = fix(t, "trigger_time")
    for k in ("geo_lat", "geo_long"):
        t[k] = num(t[k])
    return pick(t, t["trigger_name"], half)


# ---------- FITS (binary tables only) ----------
def fits_table(path, ext=1):
    b = open(os.path.join(D, path), "rb").read()
    pos = 0
    for h in range(ext + 1):
        cards = {}
        while True:
            blk = b[pos:pos + 2880].decode("ascii"); pos += 2880
            end = False
            for i in range(0, 2880, 80):
                c = blk[i:i + 80]
                if c.startswith("END "):
                    end = True; break
                if c[8:10] == "= ":
                    v = c[10:].split(" /")[0].strip().strip("'").strip()
                    cards[c[:8].strip()] = v
            if end:
                break
        n = [int(cards[f"NAXIS{i+1}"]) for i in range(int(cards.get("NAXIS", 0)))]
        size = abs(int(cards["BITPIX"])) // 8 * int(np.prod(n)) if n else 0
        size += int(cards.get("PCOUNT", 0) or 0)
        if h == ext:
            break
        pos += (size + 2879) // 2880 * 2880
    code = {"A": "S", "E": ">f4", "D": ">f8", "I": ">i2", "J": ">i4", "K": ">i8", "L": "S1", "B": "u1"}
    dt = []
    for i in range(1, int(cards["TFIELDS"]) + 1):
        r, c = re.match(r"(\d*)([A-Z])", cards[f"TFORM{i}"]).groups()
        r = int(r or 1); nm = cards[f"TTYPE{i}"]
        dt.append((nm, f"S{r}") if c == "A" else ((nm, code[c]) if r == 1 else (nm, code[c], (r,))))
    a = np.frombuffer(b, dtype=np.dtype(dt), count=n[1], offset=pos)
    out = {}
    for nm in a.dtype.names:
        v = a[nm]
        out[nm] = np.char.strip(np.char.decode(v, "latin1")) if v.dtype.kind == "S" else v.astype(float)
    return out


def fgl(half="open"):
    t = fits_table("gll_psc_v35.fit")
    return pick(t, t["Source_Name"], half)


# ---------- astronomy ----------
def vec(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], -1)


def radec(v):
    return np.degrees(np.arctan2(v[..., 1], v[..., 0])) % 360, np.degrees(np.arcsin(np.clip(v[..., 2], -1, 1)))


GAL = np.array([[-0.0548755604, -0.8734370902, -0.4838350155],
                [0.4941094279, -0.4448296300, 0.7469822445],
                [-0.8676661490, -0.1980763734, 0.4559837762]])


def gal(ra, dec):
    return radec(vec(ra, dec) @ GAL.T)


def ecl(ra, dec):
    e = np.radians(23.4393)
    return radec(vec(ra, dec) @ np.array([[1, 0, 0], [0, np.cos(e), np.sin(e)], [0, -np.sin(e), np.cos(e)]]).T)


def gmst(mjd):
    """Greenwich sidereal time, degrees."""
    return (280.46061837 + 360.98564736629 * (np.asarray(mjd) - 51544.5)) % 360


def sun(mjd):
    n = np.asarray(mjd) - 51544.5
    L = 280.460 + 0.9856474 * n; g = np.radians(357.528 + 0.9856003 * n)
    lam = np.radians(L + 1.915 * np.sin(g) + 0.020 * np.sin(2 * g)); e = np.radians(23.4393)
    return radec(np.stack([np.cos(lam), np.cos(e) * np.sin(lam), np.sin(e) * np.sin(lam)], -1))


def moon(mjd):
    """Low-precision Moon direction, good to about half a degree."""
    n = np.asarray(mjd) - 51544.5
    L = 218.316 + 13.176396 * n; M = np.radians(134.963 + 13.064993 * n); F = np.radians(93.272 + 13.229350 * n)
    Dm = np.radians(297.850 + 12.190749 * n); Ms = np.radians(357.528 + 0.9856003 * n)
    lam = np.radians(L + 6.289 * np.sin(M) + 1.274 * np.sin(2 * Dm - M) + 0.658 * np.sin(2 * Dm) - 0.186 * np.sin(Ms))
    b = np.radians(5.128 * np.sin(F)); e = np.radians(23.4393)
    x, y, z = np.cos(b) * np.cos(lam), np.cos(b) * np.sin(lam), np.sin(b)
    return radec(np.stack([x, np.cos(e) * y - np.sin(e) * z, np.sin(e) * y + np.cos(e) * z], -1))


# ---------- statistics ----------
def harm(ph_deg, k=1, w=None):
    """Harmonic amplitude 2|mean exp(ik phi)|."""
    w = np.ones(len(ph_deg)) if w is None else w
    return 2 * abs(np.sum(w * np.exp(1j * k * np.radians(ph_deg)))) / np.sum(w)


def pval(obs, sims):
    sims = np.asarray(sims, float)
    if not (np.isfinite(obs) and np.isfinite(sims).all()):
        raise ValueError("statistic is not finite")
    return (1 + np.sum(sims >= obs)) / (1 + len(sims))


def ranks(x):
    from scipy.stats import rankdata
    return rankdata(x)


def detrend(y, *xs, bins=12):
    """Remove from y the average trend with each x in turn (quantile bins), twice."""
    y = np.array(y, float)
    for _ in range(2):
        for x in xs:
            q = np.clip(np.searchsorted(np.quantile(x, np.linspace(0, 1, bins + 1)[1:-1]), x), 0, bins - 1)
            for b in range(bins):
                if np.any(q == b):
                    y[q == b] -= np.mean(y[q == b])
    return y


def log(rows, path):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        if new:
            w.writerow(["id", "data", "question", "n", "statistic", "value", "null", "p"])
        w.writerows(rows)


# ---------- IceCube ten-year track events (HEASARC table icecubepsc) ----------
def icecube(half="open"):
    a = np.loadtxt(os.path.join(D, "ic_events.txt"), delimiter="|")
    a = a[np.argsort(a[:, 0], kind="stable")]
    t = dict(zip(("mjd", "ra", "dec", "energy", "err", "az", "zen"), a.T))
    keys = [f"IC{x:.8f}" for x in t["mjd"]]
    return pick(t, keys, half)


def alerts():
    """IceCube gold/bronze alerts from the GCN page, latest revision of each event."""
    import html
    s = open(os.path.join(D, "amon.html"), errors="replace").read()
    seen, o = set(), []
    for r in re.findall(r"<tr.*?(?=<tr|</table)", s, flags=re.S | re.I):
        c = [html.unescape(re.sub("<[^>]+>", "", x)).strip() for x in re.findall(r"<t[dh][^>]*>(.*?)(?=<t[dh]|</tr|$)", r, flags=re.S)]
        k = next((i for i, x in enumerate(c) if re.fullmatch(r"\d\d/\d\d/\d\d", x)), None)
        if k is None or (c[k], c[k + 1]) in seen:
            continue
        seen.add((c[k], c[k + 1]))
        o.append((iso_mjd("20" + c[k].replace("/", "-") + " " + c[k + 1]), f(c[k + 3]), f(c[k + 4]), f(c[k + 5]) / 60, f(c[k + 7]), f(c[k + 8]), c[k + 2] == "GOLD"))
    a = np.array(o, float)
    a = a[np.isfinite(a[:, :3]).all(1) & (a[:, 0] > 58653)]  # earlier rows (April to June 2019) are a test stream
    return dict(zip(("mjd", "ra", "dec", "err90", "energy", "signal", "gold"), a.T))
