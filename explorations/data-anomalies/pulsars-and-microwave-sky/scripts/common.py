"""Shared loading and splitting code. Set DATA to the folder that fetch.sh filled."""
import glob, os, re, functools
import numpy as np

SEED = 20261226
DATA = os.environ.get('DATA', 'data')
HERE = os.path.dirname(os.path.abspath(__file__))
NG = os.path.join(DATA, 'ng/x/NANOGrav15yr_PulsarTiming_v2.1.0')


def pulsar_names():
    out = sorted(os.path.basename(p).split('_')[0] for p in glob.glob(NG + '/residuals/*.avg.res'))
    return [n for n in out if not n.endswith(('ao', 'gbt'))]


def split_pulsars(half):
    """Seeded split by pulsar name: 'open' or 'hidden'."""
    names = np.array(pulsar_names())
    order = np.random.default_rng(SEED).permutation(len(names))
    cut = len(names) // 2
    return sorted(names[order[:cut] if half == 'open' else order[cut:]])


def split_patches(half):
    """Seeded split of the 192 HEALPix nside=4 (NESTED) sky patches, each about 15 degrees wide."""
    order = np.random.default_rng(SEED + 1).permutation(192)
    return np.sort(order[:96] if half == 'open' else order[96:])


def split_ell(ell, half, width=100):
    """Seeded split of multipoles by blocks 100 wide. Same blocks for every experiment and spectrum."""
    blocks = np.random.default_rng(SEED + 2).permutation(100)
    # pair neighbouring blocks (0-1, 2-3, ...) and give one of each pair to each half
    pick = blocks[:50] % 2
    b = (np.asarray(ell) // width).astype(int)
    is_open = (b % 2) == pick[np.clip(b // 2, 0, 49)]
    return is_open if half == 'open' else ~is_open


def par(name, folder='narrowband'):
    f = [p for p in glob.glob(f'{NG}/{folder}/par/{name}_PINT_*.par')]
    d = {}
    for line in open(f[0]):
        w = line.split()
        if w and not w[0].startswith('#') and w[0] not in d:
            d[w[0]] = w[1:]
    return d


def fitted(d, key):
    """(value, error) of a fitted parameter, or None."""
    if key in d and len(d[key]) >= 3 and d[key][1] == '1':
        return float(d[key][0]), float(d[key][2])
    return None


def position(d):
    """Unit vector in ICRS-like equatorial axes from ecliptic coordinates (IERS2010 obliquity)."""
    lam, bet = (float((d.get(a) or d.get(b))[0]) for a, b in (('ELONG', 'LAMBDA'), ('ELAT', 'BETA')))
    lam, bet = np.radians([lam, bet])
    v = np.array([np.cos(bet) * np.cos(lam), np.cos(bet) * np.sin(lam), np.sin(bet)])
    e = np.radians(84381.406 / 3600)
    return np.array([[1, 0, 0], [0, np.cos(e), -np.sin(e)], [0, np.sin(e), np.cos(e)]]) @ v, np.degrees(lam), np.degrees(bet)


@functools.lru_cache(None)
def averaged(name):
    """Epoch-averaged residuals: mjd, freq, raw, white, err, telescope. Times in microseconds."""
    a = np.loadtxt(f'{NG}/residuals/{name}_NG15yr_nb.avg.res')
    if a.shape[1] == 4:
        a = np.column_stack([a[:, :3], a[:, 2], a[:, 3]])
    full = full_table(name)
    i = np.clip(np.searchsorted(full['mjd'], a[:, 0]), 1, len(full['mjd']) - 1)
    i -= (a[:, 0] - full['mjd'][i - 1]) < (full['mjd'][i] - a[:, 0])
    tel = full['tel'][i]
    a, tel = a[np.argsort(a[:, 0], kind='stable')], tel[np.argsort(a[:, 0], kind='stable')]
    return dict(mjd=a[:, 0], freq=a[:, 1], raw=a[:, 2], white=a[:, 3], err=a[:, 4], tel=tel)


@functools.lru_cache(None)
def full_table(name):
    mjd, fr, raw, wh, err, flag = [], [], [], [], [], []
    for line in open(f'{NG}/residuals/{name}_NG15yr_nb.full.res'):
        if line.startswith('#'):
            continue
        w = line.split()
        white = w[3] if len(w) == 7 else w[2]
        mjd.append(float(w[0])); fr.append(float(w[1])); raw.append(float(w[2])); wh.append(float(white))
        err.append(float(w[-3])); flag.append(w[-1])
    o = np.argsort(mjd, kind='stable')
    flag = np.array(flag)[o]
    tel = np.array(['V' if 'YUPPI' in f else 'G' if ('GASP' in f or 'GUPPI' in f) else 'A' for f in flag])
    return dict(mjd=np.array(mjd)[o], freq=np.array(fr)[o], raw=np.array(raw)[o], white=np.array(wh)[o],
                err=np.array(err)[o], flag=flag, tel=tel)


@functools.lru_cache(None)
def sessions(name):
    """One whitened, scaled value per telescope visit (points under 0.25 day apart are merged)."""
    a = averaged(name)
    out = []
    for t in 'AGV':
        k = np.where(a['tel'] == t)[0]
        if len(k) == 0:
            continue
        grp = np.concatenate([[0], np.cumsum(np.diff(a['mjd'][k]) > 0.25)])
        for g in range(grp[-1] + 1):
            j = k[grp == g]
            w = a['err'][j] ** -2
            out.append((np.average(a['mjd'][j], weights=w), np.sum(w * a['white'][j]) / w.sum(), w.sum() ** -0.5,
                        ord(t), np.sum(w * a['raw'][j]) / w.sum()))
    out = np.array(sorted(out))
    z = out[:, 1] / out[:, 2]
    # local robust scale: error bars omit some jitter, so divide by the pulsar's own scatter per telescope
    for t in np.unique(out[:, 3]):
        k = out[:, 3] == t
        s = 1.4826 * np.median(np.abs(z[k] - np.median(z[k])))
        z[k] = (z[k]) / (s if s > 0 and k.sum() > 5 else np.std(z[k]) + 1e-9)
    return dict(mjd=out[:, 0], us=out[:, 1], err=out[:, 2], tel=out[:, 3].astype(int), raw=out[:, 4], z=z)
