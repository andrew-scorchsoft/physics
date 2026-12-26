"""Referee's own look at the three precision claims, with its own readers. Resamples PAPERS as well as particles, and uses enough draws to go below 1 in 2,000.
usage: PN_DATA=folder SPLIT=split-pdg.json python3 -I precision_own.py"""
import os, json, re, sqlite3, collections, numpy as np
from scipy import stats
D = os.environ['PN_DATA']; sp = json.load(open(os.environ['SPLIT'])); rng = np.random.default_rng(3); PW = {'DPWA', 'IPWA'}; SK = PW | {'RVUE', 'FIT', 'THEO', 'LATT', 'L+P'}
q = """select m.pdgid,r.document_id,r.publication_year,m.technique,v.value,v.error_positive,v.error_negative from pdgmeasurement m join pdgmeasurement_values v on v.pdgmeasurement_id=m.id
 join pdgreference r on r.id=m.pdgreference_id where v.column_name='VALUE' and v.value is not null and v.limit_type is null and v.used_in_average=1 and m.place='U'"""
rows = [r for r in sqlite3.connect('file:'+D+'/pdg/all26.sqlite?mode=ro', uri=True).execute(q) if r[5] and r[6]]
def pulls(half):
    g = collections.defaultdict(list); keep = set(sp[half])
    for r in rows:
        if r[0][:4] in keep: g[r[0]].append(r)
    out = []
    for k, v in g.items():
        v.sort(key=lambda r: r[2] or 0)
        sg = [r[4]/(abs(r[6]) if r[4] > 0 else r[5]) for r in v]
        if max(sg) > 5 and min(sg) < -5: continue          # two answers under one heading
        for i in range(2, len(v)):
            old = [r for r in v[:i] if r[2] < v[i][2]]
            if len(old) < 2: continue
            w = np.array([((r[5]+abs(r[6]))/2)**-2 for r in old]); x = np.array([r[4] for r in old]); m = (w*x).sum()/w.sum(); e = abs(v[i][6]) if v[i][4] > m else v[i][5]
            out.append((k[:4], v[i][1], v[i][2], v[i][3], (v[i][4]-m)/np.hypot(e, w.sum()**-.5)))
    return out
rs = lambda z: np.median(np.abs(z))/.6745
def boot(lab, val, stat, null, n=20000):
    """Resample whole clusters named by lab; one-sided p that the truth is at or beyond null."""
    u = np.unique(lab, return_inverse=True)[1].ravel(); by = [np.flatnonzero(u == i) for i in range(u.max()+1)]; o = stat(np.arange(len(u)))
    T = np.array([stat(np.concatenate([by[i] for i in rng.integers(0, len(by), len(by))])) for _ in range(n)]); T = T[np.isfinite(T)]
    s = np.sign(o-null); return o, T.std(), (np.sum(s*(T-null) <= 0)+1)/(len(T)+1), len(by)
for half in ('open', 'hidden'):
    R = pulls(half); A = [r for r in R if r[2] >= 2010 and (r[3] in PW or r[3] not in SK)]; z = np.array([r[4] for r in A]); pw = np.array([r[3] in PW for r in A])
    st = lambda i: np.log(rs(z[i][pw[i]])/rs(z[i][~pw[i]])) if pw[i].sum() > 5 and (~pw[i]).sum() > 5 else np.nan
    print(f'C2 {half}: partial-wave n={pw.sum()} from {len({r[1] for r in A if r[3] in PW})} papers, ratio {np.exp(st(np.arange(len(z)))):.2f}')
    for nm, lab in (('particle', [r[0] for r in A]), ('paper', [r[1] for r in A])): o, s, p, nc = boot(lab, z, st, 0, 4000); print(f'   resampling by {nm}: log ratio {o:.2f} +- {s:.2f}, p {p:.2g}')
    big = collections.Counter(r[1] for r in A if r[3] in PW).most_common(4); print('   results per paper, largest:', big)
    for d, _ in big[:3]: k = np.array([r[1] != d for r in A]); print(f'   without {d}: ratio {np.exp(np.log(rs(z[k&pw])/rs(z[k&~pw]))):.2f}')
    B = [r for r in R if r[2] >= 1990 and r[3] not in SK]; y = np.array([r[2] for r in B]); a = np.abs([r[4] for r in B]); sr = lambda i: stats.spearmanr(y[i], a[i]).statistic
    for nm, lab in (('particle', [r[0] for r in B]), ('paper', [r[1] for r in B])): o, s, p, nc = boot(lab, a, sr, 0, 4000); print(f'C1 {half}: n={len(B)} drift {o:+.3f} +- {s:.3f} by {nm}, p {p:.2g}')
def ame(f):
    out = {}; on = False
    for l in open(D+'/ame/'+f, encoding='latin1'):
        if l.startswith('1N-Z'): on = True; continue
        if not on or len(l) < 60: continue
        try: N, Z, A = int(l[4:9]), int(l[9:14]), int(l[14:19])
        except ValueError: continue
        t = l[28:].split(); 
        if N+Z == A and len(t) > 1:
            try: out[Z, N] = (float(t[0].replace('#', '.')), float(t[1].replace('#', '.')), '#' in t[0]+t[1])
            except ValueError: pass
    return out
T = {y: ame(f) for y, f in ((1995, 'mass_exp.mas95'), (2003, 'mass03.txt'), (2012, 'mass12.txt'), (2020, 'mass20.txt'))}; res = []
for a, b in ((1995, 2003), (2003, 2012), (2012, 2020)):
    for k, v in T[a].items():
        if v[2] and k in T[b] and not T[b][k][2] and k[0] > 7: half = 'open' if np.random.default_rng([20261226, k[0]//6, k[1]//6]).random() < .5 else 'hidden'; res.append((half, a, f'{k[0]//6},{k[1]//6}', k[0], (T[b][k][0]-v[0])/np.hypot(v[1], T[b][k][1]), (T[b][k][0]-v[0])))
for half in ('open', 'hidden'):
    s = [r for r in res if r[0] == half]; z = np.array([r[4] for r in s])
    for nm, lab in (('6x6 block', [r[2] for r in s]), ('element', [r[3] for r in s])): o, sd, p, nc = boot(lab, z, lambda i: rs(z[i]), 1, 20000); print(f'C3 {half}: n={len(z)}, spread {o:.3f} +- {sd:.3f} by {nm} ({nc}), p {p:.2g}')
    print('   by table', {a: round(rs(np.array([r[4] for r in s if r[1] == a])), 2) for a in (1995, 2003, 2012)}, 'plain standard deviation', round(z.std(), 2), 'beyond 2:', round(np.mean(abs(z) > 2), 3))
