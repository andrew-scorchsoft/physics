"""Drift 1 -> 2 over the whole run: web results against the averaged solver and the true wave."""
import sys, os
from modes import *
D = sys.argv[1]; m = 2**.5; h = .05
for r, T in ((1, 8), (1, 12), (4, 8), (1, 16)):
    f = f"{D}/drift_r{r}_T{T}.txt"
    if not os.path.exists(f): continue
    d = np.loadtxt(f, ndmin=2)
    if len(d) < 5: continue
    t, A, G = solve(lambda t: 1+np.clip(np.asarray(t, float)/T, 0, 1), T+2.4, r, h=h, nq=160); i = np.argmin(abs(t-T)); n = int(round(np.pi/m/h)); s = np.sqrt(2*np.mean(G[i-n:i+n+1]**2))
    print(f"drift rho={r} T={T} webs={len(d)} signal={s:.3e} true={G[i]:.3e} averaged frozen={A[i]:.3e}   (webs keep the label at 2 after T; solver too)")
    for nm, c in (('frozen', 11), ('average mass 1.5', 7), ('step', 8), ('old+ins', 9), ('new+ins', 10)):
        x = d[:, c]; print(f"  {nm:17s} mean {x.mean():10.3e} ± {x.std()/len(x)**.5:.1e}  noise/signal {x.std(ddof=1)/s:8.3f}  full error/signal {np.sqrt(np.mean((x-G[i])**2))/s:8.3f}")
