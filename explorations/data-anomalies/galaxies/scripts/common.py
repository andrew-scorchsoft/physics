"""Shared helpers: data folder, open/hidden split, statistics, test log.
Set GALDATA to the folder holding the downloads (see SOURCES.md)."""
import os, csv, hashlib, numpy as np
DATA = os.environ.get('GALDATA', 'data')
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SALT = 'galaxies-20261226'            # the fixed seed of the split, chosen before any analysis
C = 299792.458

def is_open(keys):
    """True = open half. Decided only by a hash of the key, so it cannot depend on the data."""
    memo = {}
    def f(k):
        if k not in memo: memo[k] = hashlib.md5(f'{SALT}:{k}'.encode()).digest()[0] % 2 == 0
        return memo[k]
    return np.array([f(str(k)) for k in keys])

def pick(keys, half):
    o = is_open(keys)
    return {'open': o, 'hidden': ~o, 'all': np.ones(len(o), bool)}[half]

def cell(ra, dec, deg=10):
    """Equal-ish area sky cells, used so neighbours on the sky fall in the same half."""
    d = np.floor((np.asarray(dec)+90)/deg).astype(int)
    n = np.maximum(1, np.round(360/deg*np.cos(np.radians(-90+(d+.5)*deg)))).astype(int)
    r = np.floor((np.asarray(ra) % 360)/360*n).astype(int)
    return np.array([f'{a}_{b}' for a, b in zip(d, r)])

def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)]

# ICRS -> Galactic rotation (Hipparcos value)
GAL = np.array([[-0.0548755604, -0.8734370902, -0.4838350155],
                [0.4941094279, -0.4448296300, 0.7469822445],
                [-0.8676661490, -0.1980763734, 0.4559837762]])
def galactic(ra, dec):
    v = unit(ra, dec) @ GAL.T
    return np.degrees(np.arctan2(v[:, 1], v[:, 0])) % 360, np.degrees(np.arcsin(v[:, 2]))
def ecl_lat(ra, dec):
    e = np.radians(23.4392911); v = unit(ra, dec)
    return np.degrees(np.arcsin(-np.sin(e)*v[:, 1]+np.cos(e)*v[:, 2]))

def rank(x):
    x = np.asarray(x, float); _, inv, n = np.unique(x, return_inverse=True, return_counts=True)
    c = np.cumsum(n); return (c - (n-1)/2.)[inv]
def corr(a, b):
    a = a-a.mean(); b = b-b.mean(); return float(a@b/np.sqrt((a@a)*(b@b)))
def resid(y, X):
    """Residual of y after least squares on the columns X plus a constant."""
    A = np.c_[np.ones(len(y)), X]; return y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
def binresid(y, X, nb=8):
    """Residual after quadratic terms in every control: safer than straight lines."""
    X = np.asarray(X, float); X = X.reshape(len(y), -1); X = (X-X.mean(0))/X.std(0)
    cols = [X, X**2, X**3]+[X[:, [i]]*X[:, [j]] for i in range(X.shape[1]) for j in range(i)]
    return resid(y, np.hstack(cols))
def clip(y, k=4):
    m = np.median(y); s = 1.4826*np.median(abs(y-m)); return abs(y-m) < k*s

def perm_corr(y, x, groups=None, n=2000, seed=1):
    """Rank correlation and a two-sided p from shuffles. With groups, x is a group property
    (plate, sky cell): group means are correlated, weighted by size, and groups are shuffled."""
    rng = np.random.default_rng(seed)
    if groups is None:
        a, b = rank(y), rank(x); r = corr(a, b); a = a-a.mean(); b = b-b.mean(); d = np.sqrt((a@a)*(b@b))
        s = np.array([a[rng.permutation(len(a))]@b/d for _ in range(n)])
    else:
        _, g = np.unique(groups, return_inverse=True); w = np.bincount(g).astype(float)
        a = np.bincount(g, rank(y))/w; b = np.bincount(g, rank(x))/w
        def wc(a, b, w):
            a = a-(w@a)/w.sum(); b = b-(w@b)/w.sum(); return (w*a)@b/np.sqrt(((w*a)@a)*((w*b)@b))
        r = wc(a, b, w); s = []
        for _ in range(n):
            q = rng.permutation(len(a)); s.append(wc(a[q], b, w[q]))
            # value and its weight travel together; the sky/plate property stays put
        s = np.array(s)
    return float(r), pval(abs(r), abs(s)), float(s.std())
def pval(obs, sims): return (1+np.sum(np.asarray(sims) >= obs))/(1+len(sims))

def perm_dipole(y, v, groups=None, n=2000, seed=1):
    """Size of the best-fit sky dipole of y; null = values shuffled over directions (by group)."""
    rng = np.random.default_rng(seed); y = np.asarray(y, float)
    if groups is not None:
        _, g = np.unique(groups, return_inverse=True); w = np.bincount(g).astype(float)
        y = np.bincount(g, y)/w; v = np.c_[[np.bincount(g, v[:, i])/w for i in range(3)]].T
    else: w = np.ones(len(y))
    A = np.c_[np.ones(len(y)), v]
    def fit(y, w):
        W = A*w[:, None]; return np.linalg.solve(W.T@A, W.T@y)[1:]
    d = fit(y, w); s = []
    for _ in range(n):
        q = rng.permutation(len(y)); s.append(np.linalg.norm(fit(y[q], w[q])))
    return d, pval(np.linalg.norm(d), s), float(np.median(s))

LOG = []; ONLY = None      # ONLY = set of test ids: everything else is neither printed nor stored
def log(id, data, what, n, stat, p, note=''):
    if ONLY is not None and id not in ONLY: return
    LOG.append([id, data, what, int(n), stat, f'{p:.4g}', note]); print(f'{id:4s} n={n:<7} p={p:<8.4g} {stat} | {what} {note}', flush=True)
def save(name):
    os.makedirs(os.path.join(HERE, 'results'), exist_ok=True)
    with open(os.path.join(HERE, 'results', name), 'w', newline='') as f:
        w = csv.writer(f); w.writerow('id,dataset,question,n,statistic,p,note'.split(',')); w.writerows(LOG)
