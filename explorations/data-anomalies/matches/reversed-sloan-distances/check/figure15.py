"""Read the markers of DESI's Figure 15 (arXiv 2512.03226, DESI_vs_CF4_dm.png) and ask which signs were plotted.

usage: python3 figure15.py DATA_DIR FIGURE.png
"""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import numpy as np
from PIL import Image
from scipy import ndimage as nd
from desi import C, D, c, i, eta, mz, sl, fp  # prints the DESI comparison first
from common import *

im = np.asarray(Image.open(sys.argv[2]).convert("RGB")).astype(int)
R, G, B = im[..., 0], im[..., 1], im[..., 2]
# axis frame measured from the long dark lines: x 30..40 at columns 405..4125, y 40..30 at rows 91..2120
X = lambda p: 30 + 10 * (p - 405) / 3720
Y = lambda p: 40 - 10 * (p - 91) / 2029.5
print("\nFIGURE 15")

# 1. isolated orange markers (galaxies with no FP distance in CF4: their listed DM is not in dispute)
m = np.zeros(R.shape, bool)
m[650:2115, 410:4120] = ((R > 200) & (G > 90) & (G < 190) & (B < 140) & (R - B > 90))[650:2115, 410:4120]
L, n = nd.label(m, np.ones((3, 3)))
a = np.bincount(L.ravel())[1:]
cm = np.array(nd.center_of_mass(m, L, np.arange(1, n + 1)))
one = abs(a / 221 - 1) < 0.25            # 221 px = one whole marker
ox, oy = X(cm[one, 1]), Y(cm[one, 0])
k = ~((ox > 34.2) & (oy < 32.3)) & ~((ox < 34.5) & (oy > 35.5))   # legend, error bar
ox, oy = ox[k], oy[k]
print(f"isolated orange markers {len(ox)}; mean CF4 - DESI for mu>33: {np.mean((ox-oy)[oy>33]):+.3f}")


def peak(hx, hy):
    p, q = np.where(abs(ox[:, None] - hx[None]) < 0.205)
    dx, dy = hx[q] - ox[p], hy[q] - oy[p]
    cnt = {(u, v): int(((abs(dx - u) < .005) & (abs(dy - v) < .05)).sum()) for u in np.arange(-.2, .201, .005) for v in np.arange(-1, 1.01, .04)}
    b = max(cnt, key=cnt.get)
    away = [w for (u, v), w in cnt.items() if abs(u - b[0]) > .02]
    return cnt[b], b, max(away), np.median(away)


for nm, s in (("mu(z) - 5 eta", -5), ("mu(z) + 5 eta", +5)):
    w, b, mx, md = peak(c["DM"][~fp], (mz + s * eta[i])[~fp])
    print(f"  DESI modulus = {nm}: {w} markers coincide at one offset (dx {b[0]:+.3f}, dy {b[1]:+.2f}); elsewhere at most {mx}, typically {md:.0f}")

# 2. the red binned means of the lower panel, all galaxies
red = ((R > 190) & (G < 70) & (B < 70))[2195:2860]
L, n = nd.label(red)
pt = []
for q in range(1, n + 1):
    yy, xx = np.where(L == q)
    if len(yy) > 300:
        pt.append((X(xx.mean()), -(np.median(yy) + 2195 - 2525) / 135.2))
pt = np.array(sorted(pt))
half = np.median(np.diff(pt[:, 0])) / 2
print("published binned means of CF4 - DESI:", " ".join(f"{x:.2f}:{y:+.3f}" for x, y in pt))
jS = index_by(D["PGC"], c["PGC"])
mir = c["DM"] - 10 * np.where(sl, D["logdist_corr"][jS], 0)
for nm, hx, hy in (("CF4 as listed, DESI + 5 eta", c["DM"], mz + 5 * eta[i]), ("CF4 as listed, DESI - 5 eta", c["DM"], mz - 5 * eta[i]),
                   ("Sloan rows mirrored, DESI - 5 eta", mir, mz - 5 * eta[i])):
    v = []
    for x, y in pt:
        t = abs(hx - x) < half
        v.append((hx - hy)[t].mean() if t.sum() > 40 else np.nan)
    v = np.array(v)
    g = np.isfinite(v)
    off = np.mean(pt[g, 1] - v[g])
    print(f"  {nm:34s}", " ".join(f"{q:+.3f}" if np.isfinite(q) else "   -  " for q in v),
          f"| free offset {off:+.3f}, rms left {np.std(pt[g,1]-v[g]):.3f}, sd of all {np.std(hx-hy):.3f}")
