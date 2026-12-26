"""Local-smoothness residuals of nuclear masses, and NUBASE properties."""
from common import *
def residuals(a, win=3, minn=18, maxerr=100.):
    """Predict each nucleus from its measured neighbours only (itself left out):
    a quadratic surface in Z and N plus odd/even terms. Residual in keV."""
    m = {k: v for k, v in a.items() if not v[2] and v[1] <= maxerr and k[0] >= 8 and k[1] >= 8}
    out = {}
    for (Z, N), v in m.items():
        ks = [(Z + i, N + j) for i in range(-win, win + 1) for j in range(-win, win + 1) if (i or j) and abs(i) + abs(j) <= win + 1 and (Z + i, N + j) in m]
        if len(ks) < minn: continue
        z = np.array([k[0] - Z for k in ks]); n = np.array([k[1] - N for k in ks])
        if z.min() >= 0 or z.max() <= 0 or n.min() >= 0 or n.max() <= 0: continue
        pz, pn = (-1.)**(z + Z), (-1.)**(n + N)
        X = np.c_[np.ones(len(z)), z, n, z*z, z*n, n*n, pz, pn, pz*pn]
        y = np.array([m[k][0] for k in ks]) ; w = np.exp(-(z*z + n*n) / 8.)
        if np.linalg.matrix_rank(X) < 9: continue
        b = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)[0]
        out[(Z, N)] = v[0] - (b[0] + b[6] * (-1.)**Z + b[7] * (-1.)**N + b[8] * (-1.)**(Z + N))
    return out
U = dict(ys=1e-24, zs=1e-21, **{"as": 1e-18}, fs=1e-15, ps=1e-12, ns=1e-9, us=1e-6, ms=1e-3, s=1, m=60, h=3600, d=86400, y=31556926, ky=3.1556926e10, My=3.1556926e13, Gy=3.1556926e16, Ty=3.1556926e19, Py=3.1556926e22, Ey=3.1556926e25, Zy=3.1556926e28, Yy=3.1556926e31)
def nubase():
    gs, iso = {}, []
    for l in open(os.path.join(D, "ame/nubase20.txt"), encoding="latin1"):
        if l[0] == "#": continue
        l = l.rstrip("\n").ljust(210); A = int(l[:3]); Z = int(l[4:7]); i = l[7]
        t = l[69:78].strip(); u = l[78:80].strip(); T = None
        if t and re.match(r"^\d+\.?\d*$", t) and u in U: T = float(t) * U[u]
        J = re.match(r"\(?(\d+)(/2)?", l[88:102].strip()); 
        r = dict(Z=Z, N=A - Z, T=T, stable=t == "stbl", t=t, u=u, J=(float(J[1]) / (2 if J[2] else 1)) if J else None, year=int(l[114:118]) if l[114:118].strip().isdigit() else None, br=l[119:209])
        if i == "0": gs[(Z, A - Z)] = r
        elif l[16] in "mn":
            e = l[42:54].strip()
            if re.match(r"^\d+\.?\d*$", e): iso.append(dict(r, E=float(e)))
    return gs, iso
