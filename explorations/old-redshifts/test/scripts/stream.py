"""Read a DESI redshift table from standard input, never storing it whole.
Usage: cat_url.sh URL TMPDIR | python -I stream.py OUT.npy col1,col2,...
Keeps the named columns for rows on real targets with redshift below 1, and prints the row count and the SHA-256 of the whole file."""
import sys, hashlib, numpy as np
out, want = sys.argv[1], sys.argv[2].split(',')
W = dict(L='S1', B='u1', I='>i2', J='>i4', K='>i8', E='>f4', D='>f8'); f = sys.stdin.buffer; H = hashlib.sha256()
def take(n):
    b = f.read(n); H.update(b); return b
def header():
    h = {}
    while True:
        b = take(2880).decode('ascii')
        for i in range(0, 2880, 80):
            c = b[i:i+80]
            if c[:8].strip() == 'END': return h
            if c[8:10] == '= ': h[c[:8].strip()] = c[10:].split('/')[0].strip().strip("'").strip()
header(); h = header(); t = []
for i in range(1, int(h['TFIELDS'])+1):
    q, n0 = h[f'TFORM{i}'], h[f'TTYPE{i}']; n = int(q[:-1] or 1)
    t.append((n0, f'S{n}') if q[-1] == 'A' else (n0, W[q[-1]]) if n == 1 else (n0, W[q[-1]], (n,)))
t = np.dtype(t); N, w = int(h['NAXIS2']), int(h['NAXIS1']); assert t.itemsize == w
keep = np.dtype([(c, t[c].newbyteorder('=')) for c in want]); seen = 0; parts = []
while seen < N:
    k = min(100000, N-seen); b = take(k*w)
    if len(b) != k*w: sys.exit(f'stream ended early at row {seen} of {N}')
    a = np.frombuffer(b, t); g = np.isfinite(a['Z']) & (a['Z'] < 1)
    if 'OBJTYPE' in t.names: g &= np.char.strip(a['OBJTYPE']) == b'TGT'
    a = a[g]; o = np.empty(len(a), keep)
    for c in want: o[c] = a[c]
    parts.append(o); seen += k
while (b := take(1 << 20)): pass
a = np.concatenate(parts); np.save(out, a); print(out, 'rows', N, 'kept', len(a), 'sha256', H.hexdigest(), flush=True)
