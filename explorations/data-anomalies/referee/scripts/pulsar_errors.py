"""Referee's check of the pulsar mismatch (P27). The locked p-value treats every number as independent. Sky-motion errors aren't:
near the ecliptic one direction is measured far worse, so rotating to right ascension and declination links the two numbers.
Simulates honest error bars that keep that link. usage: NGDIR=folder EPTA=path/to/epta_published.py python3 -I pulsar_errors.py"""
import os, glob, runpy, numpy as np
from scipy import stats
T = runpy.run_path(os.environ['EPTA']); EQ, EL = T['EQ'], T['EL']; rng = np.random.default_rng(11); N = 200000
names = sorted({os.path.basename(p).split('_')[0] for p in glob.glob(os.environ['NGDIR']+'/residuals/*.avg.res')}); names = [n for n in names if not n.endswith(('ao', 'gbt'))]
o = np.random.default_rng(20261226).permutation(len(names)); hid = {names[i] for i in o[len(names)//2:]}
eps = np.radians(84381.406/3600)
def par(n):
    d = {}
    for l in open(glob.glob(os.environ['NGDIR']+f'/narrowband/par/{n}_PINT_*.par')[0]):
        w = l.split(); d.setdefault(w[0], w[1:]) if w else None
    return d
def angle(d):
    """angle between ecliptic and equatorial north at the source"""
    l, b = (np.radians(float((d.get(a) or d.get(a2))[0])) for a, a2 in (('ELONG', 'LAMBDA'), ('ELAT', 'BETA')))
    x, y, z = np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b); ra = np.arctan2(y*np.cos(eps)-z*np.sin(eps), x); de = np.arcsin(y*np.sin(eps)+z*np.cos(eps))
    ea = np.array([-np.sin(ra), np.cos(ra), 0]); ed = np.array([-np.sin(de)*np.cos(ra), -np.sin(de)*np.sin(ra), np.cos(de)])
    el = np.array([-np.sin(l), np.cos(l)*np.cos(eps), np.cos(l)*np.sin(eps)]); eb = np.array([-np.sin(b)*np.cos(l), -np.sin(b)*np.sin(l)*np.cos(eps)-np.cos(b)*np.sin(eps), -np.sin(b)*np.sin(l)*np.sin(eps)+np.cos(b)*np.cos(eps)])
    return np.array([[ea@el, ea@eb], [ed@el, ed@eb]]), np.degrees(b)
for half in ('open', 'hidden', 'both'):
    tot = 0; n = 0; sim = np.zeros(N); aligned = 0; na = 0; bad = 0; simr = np.zeros(N); lst = []
    for p in names:
        if half != 'both' and (p in hid) != (half == 'hidden') or not (p in EQ or p in EL): continue
        d = par(p); f = lambda *k: next((float(d[q][0]), float(d[q][2])) for q in k if q in d and len(d[q]) > 2); (ml, sl), (mb, sb) = f('PMELONG', 'PMLAMBDA'), f('PMELAT', 'PMBETA'); M, b = angle(d)
        t = EQ.get(p) or EL[p]; sN = np.diag([sl**2, sb**2]); e2 = np.array([t[1], t[3]])**2; eta = t[:4:2]
        if p in EL: M = np.eye(2)
        val = M@[ml, mb]; CN = M@sN@M.T; dN = np.diag(CN)
        # European ellipse: same ecliptic axes, sizes solved from the two printed errors where that gives a sensible answer; otherwise unlinked
        q = np.linalg.lstsq(M**2, e2, rcond=None)[0]; CE = M@np.diag(q)@M.T if (q > 0).all() else np.diag(e2); bad += not (q > 0).all()
        pull = (val-np.array(eta))/np.sqrt(dN+e2); tot += pull@pull; n += 2; Cor = (CN+CE)/np.sqrt(np.outer(dN+np.diag(CE), dN+np.diag(CE))); L = np.linalg.cholesky(Cor+1e-9*np.eye(2)); u = rng.standard_normal((N, 2))@L.T; sim += (u**2).sum(1)
        w = val-np.array(eta); aligned += w@np.linalg.solve(CN+CE, w); na += 2; lst.append((p, round(b), round(Cor[0, 1], 2)))
        if t[4] and 'PX' in d and len(d['PX']) > 2: x = (float(d['PX'][0])-t[4])**2/(float(d['PX'][2])**2+t[5]**2); tot += x; n += 1; g = rng.standard_normal(N)**2; sim += g; aligned += x; na += 1
    print(f'{half}: chi2 {tot:.1f} for {n}; p if independent {stats.chi2.sf(tot, n):.2g}; p allowing for linked errors {(np.sum(sim >= tot)+1)/(N+1):.2g}; proper chi2 with the full error ellipse {aligned:.1f} for {na}, p {stats.chi2.sf(aligned, na):.2g}; ellipses not solvable {bad}')
print('links between the two sky-motion numbers:', lst)
