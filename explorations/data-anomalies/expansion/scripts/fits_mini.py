"""Tiny reader for the plain binary tables in the DES release (no astropy needed)."""
import gzip, re, numpy as np
T = {"A":"S","J":">i4","I":">i2","K":">i8","E":">f4","D":">f8","L":"S","B":"u1"}
def read(path, want):
    f = gzip.open(path, "rb") if str(path).endswith("gz") else open(path, "rb")
    def head():
        h = {}
        while True:
            b = f.read(2880).decode("latin1")
            if not b: return None
            for k in range(0, 2880, 80):
                c = b[k:k+80]
                if c.startswith("END "): return h
                if c[8:10] == "= ": h[c[:8].strip()] = c[10:].split("/")[0].strip().strip("'").strip()
    head(); h = head(); n, w, nf = int(h["NAXIS2"]), int(h["NAXIS1"]), int(h["TFIELDS"])
    names, fmts, offs, o = [], [], [], 0
    for i in range(1, nf+1):
        r, t = re.match(r"(\d*)([A-Z])", h[f"TFORM{i}"]).groups(); r = int(r or 1)
        dt = np.dtype(f"S{r}") if t == "A" else np.dtype((T[t], (r,))) if r > 1 else np.dtype(T[t] if t != "L" else "S1")
        if h[f"TTYPE{i}"] in want: names.append(h[f"TTYPE{i}"]); fmts.append(dt); offs.append(o)
        o += dt.itemsize
    assert o == w, (o, w)
    dt = np.dtype(dict(names=names, formats=fmts, offsets=offs, itemsize=w)); out = []
    left = n
    while left:                                             # stream, keeps memory low
        k = min(left, 200000); a = np.frombuffer(f.read(k*w), dt); out.append(np.rec.fromarrays([a[c].copy() for c in names], names=names)); left -= k
    return np.concatenate(out), [h[f"TTYPE{i}"] for i in range(1, nf+1)]
