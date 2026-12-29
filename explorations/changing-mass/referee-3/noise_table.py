"""Noise tables from web.cpp output. Signal amplitude = sqrt2 * rms of the blurred true wave over one period centred on T."""
import sys, glob, re, os
from modes import *
from functools import lru_cache
D = sys.argv[1]; m = 2**.5; h = .05; rng = np.random.default_rng(1)
@lru_cache(None)
def sig(ts, T):
    # rho is irrelevant for the true wave; ask for the cheapest solve
    t, Dd, G = solve(Switch(ts), T+2.4, 1., h=h, nq=160); n = int(round(np.pi/m/h)); i = np.argmin(abs(t-T))
    return np.sqrt(2*np.mean(G[i-n:i+n+1]**2)), G[i], Dd[i]
@lru_cache(None)
def pamp(ts, T, a=1., b=2.):
    # single points: amplitude from the q-integral by stationary phase is messy; use the free-wave size (after switch) as the yardstick
    return b**.25/(4*np.pi)*np.sqrt(2/np.pi)*T**-1.5
names = ['frozen', 'sender', 'new only', 'old only', 'mean label', 'average mass', 'step', 'old+ins', 'new+ins', 'gen']
for f in sorted(glob.glob(D+'/*.txt'), key=lambda s: [float(v) for v in re.findall(r'[\d.]+', os.path.basename(s))[:3]]):
    mode, r, T, ts, full = re.match(r'(\w+)_r([\d.]+)_T([\d.]+)_ts([\d.]+)_f(\d)', os.path.basename(f)).groups(); T = float(T); ts = float(ts)
    try: d = np.loadtxt(f, ndmin=2)
    except Exception: continue
    if len(d) < 4: continue
    if mode == 'blur': s, g, av = sig(ts, T)
    else: s, g, av = pamp(ts, T), np.nan, np.nan
    print(f"\n{mode} rho={r} T={T:g} switch={ts:g} webs={len(d)} points~{d[:,1].mean():.0f} signal amp={s:.3e} true={g:.3e} averaged frozen rule at density 1 (modes)={av:.3e}")
    print("  rule           mean        noise/signal   (median|dev|/.6745)/signal   full rms error/signal   top 5% share")
    for i, n in enumerate(names):
        x = d[:, 2+i]
        if not np.any(x): continue
        dev = x-x.mean(); b = [np.std(rng.choice(x, len(x))) for _ in range(300)]
        k = max(1, len(x)//20); top = np.sort(dev**2)[-k:].sum()/np.sum(dev**2)
        print(f"  {n:12s} {x.mean():11.3e}  {x.std(ddof=1)/s:9.3f} ±{np.std(b)/s:7.3f}  {np.median(abs(x-np.median(x)))/.6745/s:9.3f}  {np.sqrt(np.mean((x-g)**2))/s if mode=='blur' else float('nan'):9.3f}   {top:.2f}")
