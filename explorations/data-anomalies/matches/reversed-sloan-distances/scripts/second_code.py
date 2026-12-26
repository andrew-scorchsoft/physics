"""The locked numbers again by a separate route: own file reading, positions from RA/Dec, scipy distances, simple resampling. Doesn't use flow.py."""
import os, csv, numpy as np
from scipy.integrate import quad
D = os.environ['FLOWDATA']; c = 299792.458; rng = np.random.default_rng(7)
rows = list(csv.reader((l for l in open(f'{D}/cat/cf4.tsv') if l[0] != '#' and l.strip()), delimiter='\t')); h = rows[0]; r = [x for x in rows[3:] if x[h.index('DMfp')].strip()]
v, dm, e, ra, de = (np.array([float(x[h.index(n)]) for x in r]) for n in ('Vcmb', 'DMfp', 'e_DMfp', 'RAJ2000', 'DEJ2000')); pgc = [int(x[h.index('PGC')]) for x in r]
sl = {int(l.split()[0]) for l in open(f'{D}/cat/SDSS_PV_public.dat') if l[0] != '#'}
s = [x for x in csv.reader((l for l in open(f'{D}/cat/sixdf.tsv') if l[0] != '#' and l.strip()), delimiter='\t')][3:]; sr, sd = (np.array([float(x[i]) for x in s]) for i in (2, 3))
a, b = np.radians(ra), np.radians(de)
def sixdf(p, q): j = abs(sd-q) < .002; return j.any() and (np.hypot(((sr[j]-p+180) % 360-180)*np.cos(np.radians(q)), sd[j]-q) < 5/3600).any()
S = {'Sloan': np.array([p in sl for p in pgc]), '6dF': np.array([sixdf(p, q) for p, q in zip(ra, de)])}
# supergalactic axes: pole at l=47.37, b=+6.32, zero point at l=137.37, b=0; Galactic to J2000 matrix from the Hipparcos catalogue
M = np.array([[-.0548755604, -.8734370902, -.4838350155], [.4941094279, -.4448296300, .7469822445], [-.8676661490, -.1980763734, .4559837762]])
u = lambda l, b: np.array([np.cos(np.radians(b))*np.cos(np.radians(l)), np.cos(np.radians(b))*np.sin(np.radians(l)), np.sin(np.radians(b))])
Z, X = u(47.37, 6.32), u(137.37, 0); R = np.array([X, np.cross(Z, X), Z])@M; n = np.array([np.cos(b)*np.cos(a), np.cos(b)*np.sin(a), np.sin(b)]).T@R.T
zt = np.linspace(0, .08, 400); dt = np.array([quad(lambda q: c/75/np.sqrt(.31*(1+q)**3+.69), 0, z)[0] for z in zt]); d = lambda z: np.interp(z, zt, dt)
z = v/c; y = (5*np.log10(d(z)*(1+z))+25-dm)/5; out = []
for m in ('2MPP_redshift', '2MRS_redshift'):
    g = np.loadtxt(f'{D}/maps/{m}.txt', delimiter=',', skiprows=1, usecols=3).reshape((129,)*3); i = np.clip(np.floor((n*v[:, None]+20000)/312.5+.5).astype(int), 0, 128); pv = g[i[:, 0], i[:, 1], i[:, 2]]; x = np.log10(d(z)/d((1+z)/(1+pv/c)-1))
    for q, k in S.items():
        k = k & (v >= 3000) & (v <= 19900) & np.isfinite(x); k &= abs(y-np.median(y[k])) <= .5; cell = np.floor(de/10)*1000+np.floor(ra*np.cos(np.radians(np.floor(de/10)*10+5))/10); w = e**-2
        f = lambda j: np.linalg.lstsq(np.c_[x[j], np.ones(len(j)), z[j], z[j]**2]*w[j, None]**.5, y[j]*w[j]**.5, rcond=None)[0][0]
        I = np.where(k)[0]; G = [I[cell[I] == t] for t in np.unique(cell[I])]; B = [f(np.concatenate([G[t] for t in rng.integers(0, len(G), len(G))])) for _ in range(300)]; out.append([m, q, len(I), f'{f(I):+.4f}', f'{np.std(B):.3f}'])
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'second_code.csv'), 'w', newline='') as o: w_ = csv.writer(o); w_.writerow(['map', 'sample', 'galaxies', 'slope', 'error']); w_.writerows(out)
for t in out: print(*t)
